/*
 * contfrac.c — ContinuedFraction[x] and ContinuedFraction[x, n].
 *
 * Computes the *simple* continued-fraction expansion of x:
 *
 *     {a1, a2, a3, ...}  <->  a1 + 1/(a2 + 1/(a3 + ...))
 *
 * Four input regimes are handled, each with the appropriate exact or
 * precision-aware algorithm:
 *
 *  1. Exact rationals (Integer, BigInt, Rational[p, q]).
 *     The Euclidean algorithm with floor division produces the canonical
 *     terminating expansion (last term >= 2, never the {..., k-1, 1} form).
 *     A finite rational yields finitely many terms, so ContinuedFraction[x, n]
 *     may return fewer than n terms.
 *
 *  2. Quadratic irrationals of the form Sqrt[D], D a positive non-square
 *     integer.  The classic periodic surd recurrence
 *         m_{i+1} = a_i q_i - m_i,
 *         q_{i+1} = (D - m_{i+1}^2) / q_i,
 *         a_{i+1} = floor((a0 + m_{i+1}) / q_{i+1})
 *     is purely periodic after a0 for an integer square root, so the period
 *     is detected when the state (m, q) first repeats.  Without n the result
 *     is {a0, {b1, ..., bk}} (the bracketed list is the repeating block);
 *     with n the periodic sequence is unrolled to exactly n terms.
 *     General quadratic irrationals (e.g. (1 + Sqrt[5])/2, Sqrt[2/3]) are not
 *     recognised symbolically here — supply an explicit n to use the numeric
 *     path instead.
 *
 *  3. Inexact reals (machine Real, or arbitrary-precision MPFR).  Terms are
 *     extracted by repeated reciprocation while tracking the absolute
 *     uncertainty of the running value (initially |x| * 2^-prec).  Expansion
 *     stops as soon as the integer part of the value is no longer determined
 *     by the available precision — i.e. ContinuedFraction stops when it runs
 *     out of precision.  The iteration carries 64 guard bits so arithmetic
 *     round-off stays far below the modelled input uncertainty.
 *
 *  4. Exact symbolic reals with an explicit n (Pi, Sqrt[E], Exp[Pi Sqrt[163]],
 *     ...).  The value is numericised via N[x, digits] at successively
 *     doubled precision until n reliable terms are obtained.
 *
 * Anything else (an exact non-rational, non-quadratic with no n, or a
 * non-real numeric value) is left unevaluated (the builtin returns NULL).
 *
 * Attributes: Listable, Protected.
 */

#include "expr.h"
#include "linkedlist.h"
#include "symtab.h"
#include "eval.h"
#include "attr.h"
#include "sym_names.h"
#include "contfrac.h"
#include "numeric.h"   /* numeric_width_precision_bits */
#include "pack.h"      /* ndbuild_open_i64: packed term lists */

#include <gmp.h>
#include <stdlib.h>
#include <stdbool.h>
#include <math.h>
#include <float.h>   /* DBL_MANT_DIG */

#ifdef USE_MPFR
#include <mpfr.h>
#endif
#ifdef USE_FLINT
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/fmpz_vec.h>
#endif

/* ------------------------------------------------------------------ */
/* Growable vector of GMP integers (one continued-fraction term each). */
/* ------------------------------------------------------------------ */
typedef struct {
    mpz_t* v;
    size_t n;
    size_t cap;
} TermVec;

static void tv_init(TermVec* t) {
    t->v = NULL;
    t->n = 0;
    t->cap = 0;
}

static void tv_push(TermVec* t, const mpz_t z) {
    if (t->n == t->cap) {
        size_t ncap = t->cap ? t->cap * 2 : 16;
        mpz_t* nv = realloc(t->v, ncap * sizeof(mpz_t));
        if (!nv) return;            /* OOM: silently stop growing */
        t->v = nv;
        t->cap = ncap;
    }
    mpz_init_set(t->v[t->n], z);
    t->n++;
}

static void tv_clear(TermVec* t) {
    for (size_t i = 0; i < t->n; i++) mpz_clear(t->v[i]);
    free(t->v);
    t->v = NULL;
    t->n = t->cap = 0;
}

/* mpz -> Expr, demoting to a machine integer when it fits. */
static Expr* mpz_to_expr(const mpz_t z) {
    Expr* e = expr_new_bigint_from_mpz(z);
    return expr_bigint_normalize(e);
}

/* Build a flat List[...] expression from the accumulated terms. */
static Expr* tv_to_list(const TermVec* t) {
    size_t n = t->n;
    /* Every term a machine integer (the usual case: the terms of a random
     * rational are small): write a packed int64 buffer.  A boxed List of the
     * ~600 terms of a 1024-bit quotient cost 0.2 ms, most of it spent after
     * the expansion itself.  NULL (under the packing threshold, packing
     * off) builds the List as before. */
    bool words = n > 0;
    for (size_t i = 0; i < n && words; i++) words = mpz_fits_slong_p(t->v[i]) &&
        mpz_sizeinbase(t->v[i], 2) < 63;
    if (words) {
        int64_t* buf = NULL;
        Expr* node = ndbuild_open_i64((int64_t)n, &buf);
        if (node) {
            for (size_t i = 0; i < n; i++) buf[i] = (int64_t)mpz_get_si(t->v[i]);
            return node;
        }
    }
    Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) args[i] = mpz_to_expr(t->v[i]);
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), args, n);
    free(args);
    return list;
}

/* ------------------------------------------------------------------ */
/* Input recognisers.                                                  */
/* ------------------------------------------------------------------ */

/* If e is an exact rational (Integer / BigInt / Rational[int, int]), set
 * p, q (q > 0 not enforced here) and return true.  On true return both p
 * and q are mpz_init'd and the caller must mpz_clear them; on false return
 * neither is initialised. */
static bool expr_get_rational(const Expr* e, mpz_t p, mpz_t q) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) {
        expr_to_mpz(e, p);          /* initialises p */
        mpz_init_set_ui(q, 1);
        return true;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Rational &&
        e->data.function.arg_count == 2) {
        Expr* a = e->data.function.args[0];
        Expr* b = e->data.function.args[1];
        if (expr_is_integer_like(a) && expr_is_integer_like(b)) {
            expr_to_mpz(a, p);
            expr_to_mpz(b, q);
            return true;
        }
    }
    return false;
}

/* If e is Sqrt[D] = Power[D, Rational[1, 2]] with D a positive integer-like
 * value, set D and return true (D is mpz_init'd, caller clears).  Otherwise
 * return false with D untouched. */
static bool expr_is_sqrt_int(const Expr* e, mpz_t D) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    Expr* h = e->data.function.head;
    if (!h || h->type != EXPR_SYMBOL || h->data.symbol.name != SYM_Power ||
        e->data.function.arg_count != 2)
        return false;
    Expr* base = e->data.function.args[0];
    Expr* ex   = e->data.function.args[1];
    if (!expr_is_integer_like(base)) return false;
    /* exponent must be exactly Rational[1, 2] */
    if (!(ex->type == EXPR_FUNCTION && ex->data.function.head &&
          ex->data.function.head->type == EXPR_SYMBOL &&
          ex->data.function.head->data.symbol.name == SYM_Rational &&
          ex->data.function.arg_count == 2))
        return false;
    Expr* en = ex->data.function.args[0];
    Expr* ed = ex->data.function.args[1];
    if (!(en->type == EXPR_INTEGER && en->data.integer == 1 &&
          ed->type == EXPR_INTEGER && ed->data.integer == 2))
        return false;
    expr_to_mpz(base, D);
    if (mpz_sgn(D) <= 0) { mpz_clear(D); return false; }
    return true;
}

/* ------------------------------------------------------------------ */
/* 1. Exact rational expansion (Euclidean algorithm).                  */
/* ------------------------------------------------------------------ */
static void cf_rational(mpz_t p, mpz_t q, long nlimit, TermVec* out) {
    if (mpz_sgn(q) < 0) { mpz_neg(p, p); mpz_neg(q, q); }   /* keep q > 0 */
    mpz_t a, r;
    mpz_inits(a, r, (mpz_ptr)0);
    long count = 0;
    while (mpz_sgn(q) != 0) {
        if (nlimit > 0 && count >= nlimit) break;
        mpz_fdiv_qr(a, r, p, q);     /* a = floor(p/q), r = p - a*q in [0, q) */
        tv_push(out, a);
        count++;
        mpz_set(p, q);
        mpz_set(q, r);
    }
    mpz_clears(a, r, (mpz_ptr)0);
}

#ifdef USE_FLINT
/* A large rational (both parts >= 256 bits): FLINT's half-gcd expansion
 * (fmpq_get_cfrac) -- the same floor-convention terms as the loop above, in
 * O(M(n) log n) rather than a schoolbook division per term -- written straight
 * into the result: a packed int64 buffer when every term is a machine word,
 * else a List.  A 1024-bit quotient has ~600 terms; building an mpz and then
 * an Expr for each cost 0.2 ms, now ~0.05 ms.  NULL: not this case. */
static Expr* cf_rational_flint(const mpz_t p, const mpz_t q, long nlimit) {
    if (mpz_sizeinbase(q, 2) < 256 || mpz_sizeinbase(p, 2) < 256) return NULL;
    fmpq_t x, rem;
    fmpq_init(x);
    fmpq_init(rem);
    fmpz_set_mpz(fmpq_numref(x), p);
    fmpz_set_mpz(fmpq_denref(x), q);
    fmpq_canonicalise(x);
    /* A quotient of b-bit numbers has at most ~1.44 b + 2 terms. */
    slong cap = (slong)(1.5 * (double)(mpz_sizeinbase(p, 2) + mpz_sizeinbase(q, 2))) + 8;
    if (nlimit > 0 && nlimit < cap) cap = nlimit;
    fmpz* c = _fmpz_vec_init(cap);
    slong k = fmpq_get_cfrac(c, rem, x, cap);
    Expr* out = NULL;
    if (fmpq_is_zero(rem) || (nlimit > 0 && k == nlimit)) {
        bool words = k > 0;
        for (slong i = 0; i < k && words; i++) words = !COEFF_IS_MPZ(c[i]);
        int64_t* buf = NULL;
        if (words) out = ndbuild_open_i64((int64_t)k, &buf);
        if (out) {
            for (slong i = 0; i < k; i++) buf[i] = (int64_t)c[i];
        } else {
            Expr** args = malloc(sizeof(Expr*) * (size_t)(k ? k : 1));
            mpz_t t;
            mpz_init(t);
            for (slong i = 0; i < k; i++) { fmpz_get_mpz(t, c + i); args[i] = mpz_to_expr(t); }
            mpz_clear(t);
            out = expr_new_function(expr_new_symbol(SYM_List), args, (size_t)k);
            free(args);
        }
    }
    _fmpz_vec_clear(c, cap);
    fmpq_clear(x);
    fmpq_clear(rem);
    return out;
}
#endif

/* ------------------------------------------------------------------ */
/* 2. Quadratic surd Sqrt[D] (D positive integer).                     */
/* ------------------------------------------------------------------ */

/* Upper bound on the period length we are willing to materialise for the
 * no-count form.  The period of Sqrt[D] can be O(sqrt(D) log D), which is
 * astronomically large for big D; past this bound we decline to evaluate. */
#define CF_PERIOD_CAP 2000000L

typedef enum { CFSQ_OK, CFSQ_PERFECT_SQUARE, CFSQ_TOO_LONG } CfSqStatus;

/* Directly generate the first `count` surd terms a0, a1, ... into out (flat).
 * No period detection — bounded by `count`, so it is cheap even for huge D. */
static void cf_sqrt_terms(const mpz_t D, long count, TermVec* out) {
    if (count <= 0) return;
    if (mpz_perfect_square_p(D)) {   /* defensive: really an integer */
        mpz_t s;
        mpz_init(s);
        mpz_sqrt(s, D);
        tv_push(out, s);
        mpz_clear(s);
        return;
    }
    mpz_t a0, m, q, a, mnext, qnext, tmp;
    mpz_inits(a0, m, q, a, mnext, qnext, tmp, (mpz_ptr)0);
    mpz_sqrt(a0, D);
    mpz_set_ui(m, 0);
    mpz_set_ui(q, 1);
    mpz_set(a, a0);
    tv_push(out, a0);                /* a_0 */
    for (long i = 1; i < count; i++) {
        mpz_mul(mnext, a, q);
        mpz_sub(mnext, mnext, m);
        mpz_mul(tmp, mnext, mnext);
        mpz_sub(tmp, D, tmp);
        mpz_divexact(qnext, tmp, q);
        mpz_add(tmp, a0, mnext);
        mpz_fdiv_q(a, tmp, qnext);
        mpz_set(m, mnext);
        mpz_set(q, qnext);
        tv_push(out, a);
    }
    mpz_clears(a0, m, q, a, mnext, qnext, tmp, (mpz_ptr)0);
}

/* Compute a0 = floor(sqrt(D)) and the repeating block.  The expansion of an
 * integer square root is purely periodic after a0, so the period closes when
 * the state (m, q) first repeats.  a0_out is mpz_init'd by the caller; period
 * is an initialised empty TermVec. */
static CfSqStatus cf_sqrt_period(const mpz_t D, mpz_t a0_out, TermVec* period) {
    if (mpz_perfect_square_p(D)) return CFSQ_PERFECT_SQUARE;

    mpz_t a0, m, q, m1, q1, a, mnext, qnext, tmp;
    mpz_inits(a0, m, q, m1, q1, a, mnext, qnext, tmp, (mpz_ptr)0);

    mpz_sqrt(a0, D);                 /* floor(sqrt(D)) */
    mpz_set(a0_out, a0);
    mpz_set_ui(m, 0);                /* m_0 */
    mpz_set_ui(q, 1);                /* q_0 */
    mpz_set(a, a0);                  /* a_0 */

    CfSqStatus st = CFSQ_TOO_LONG;
    int first = 1;
    for (long step = 0; step < CF_PERIOD_CAP; step++) {
        mpz_mul(mnext, a, q);        /* m_{i+1} = a_i q_i - m_i */
        mpz_sub(mnext, mnext, m);
        mpz_mul(tmp, mnext, mnext);  /* q_{i+1} = (D - m_{i+1}^2) / q_i */
        mpz_sub(tmp, D, tmp);
        mpz_divexact(qnext, tmp, q);
        mpz_add(tmp, a0, mnext);     /* a_{i+1} = floor((a0 + m_{i+1}) / q_{i+1}) */
        mpz_fdiv_q(a, tmp, qnext);
        mpz_set(m, mnext);
        mpz_set(q, qnext);

        if (first) {
            mpz_set(m1, m);
            mpz_set(q1, q);
            first = 0;
        } else if (mpz_cmp(m, m1) == 0 && mpz_cmp(q, q1) == 0) {
            st = CFSQ_OK;            /* state repeated -> period complete */
            break;
        }
        tv_push(period, a);
    }

    mpz_clears(a0, m, q, m1, q1, a, mnext, qnext, tmp, (mpz_ptr)0);
    return st;
}

static Expr* cf_sqrt_build(const mpz_t D, long nlimit) {
    /* With an explicit count, generate exactly that many terms directly. */
    if (nlimit > 0) {
        TermVec out;
        tv_init(&out);
        cf_sqrt_terms(D, nlimit, &out);
        Expr* r = tv_to_list(&out);
        tv_clear(&out);
        return r;
    }

    /* No count: emit {a0, {period...}}. */
    mpz_t a0;
    mpz_init(a0);
    TermVec period;
    tv_init(&period);
    CfSqStatus st = cf_sqrt_period(D, a0, &period);

    if (st == CFSQ_PERFECT_SQUARE) {
        mpz_sqrt(a0, D);
        TermVec one;
        tv_init(&one);
        tv_push(&one, a0);
        Expr* r = tv_to_list(&one);
        tv_clear(&one);
        tv_clear(&period);
        mpz_clear(a0);
        return r;
    }
    if (st == CFSQ_TOO_LONG) {        /* period too long to materialise */
        tv_clear(&period);
        mpz_clear(a0);
        return NULL;
    }

    Expr* inner = tv_to_list(&period);
    Expr** args = malloc(sizeof(Expr*) * 2);
    args[0] = mpz_to_expr(a0);
    args[1] = inner;
    Expr* result = expr_new_function(expr_new_symbol(SYM_List), args, 2);
    free(args);

    tv_clear(&period);
    mpz_clear(a0);
    return result;
}

/* ------------------------------------------------------------------ */
/* 3. Inexact / numeric expansion.                                     */
/* ------------------------------------------------------------------ */
#ifdef USE_MPFR
/* Extract continued-fraction terms of x, whose absolute uncertainty is
 * |x| * 2^-pbits.  Stops at nlimit terms (nlimit <= 0 == unlimited) or when
 * the next integer part is no longer determined by the precision. */
static void cf_float_mpfr(const mpfr_t x, long pbits, long nlimit, TermVec* out) {
    if (mpfr_nan_p(x) || mpfr_inf_p(x)) return;

    mpfr_prec_t wp = (mpfr_prec_t)pbits + 64;   /* guard bits */
    mpfr_t v, frac, vlo, vhi, tmp, err;
    mpfr_inits2(wp, v, frac, vlo, vhi, tmp, (mpfr_ptr)0);
    mpfr_init2(err, 96);

    mpfr_set(v, x, MPFR_RNDN);
    mpfr_abs(tmp, x, MPFR_RNDN);
    mpfr_mul_2si(err, tmp, -pbits, MPFR_RNDU);  /* |x| * 2^-pbits */

    mpz_t a, alo, ahi;
    mpz_inits(a, alo, ahi, (mpz_ptr)0);

    /* Round-off scale at the working precision: a value this close to an
     * integer is integral up to arithmetic noise (e.g. 0.75 -> 1/(4/3-1)
     * lands at 3 + O(2^-wp)).  This is far tighter than `err`, so it only
     * fires on genuinely terminating quotients and never adds a spurious
     * term where precision is merely exhausted. */
    long count = 0;
    for (long i = 0; i < 1000000L; i++) {
        if (nlimit > 0 && count >= nlimit) break;
        /* Integral (within round-off) -> the expansion terminates here. */
        mpfr_get_z(a, v, MPFR_RNDN);            /* nearest integer */
        mpfr_sub_z(frac, v, a, MPFR_RNDN);      /* signed distance to it */
        mpfr_abs(frac, frac, MPFR_RNDN);
        mpfr_abs(tmp, v, MPFR_RNDN);
        mpfr_mul_2si(tmp, tmp, -(long)(wp - 4), MPFR_RNDU);  /* round-off scale */
        if (mpfr_cmp(frac, tmp) <= 0) {
            tv_push(out, a);
            count++;
            break;
        }
        /* Is floor(v) determined?  [v-err, v+err] must not straddle an int. */
        mpfr_sub(vlo, v, err, MPFR_RNDN);
        mpfr_add(vhi, v, err, MPFR_RNDN);
        mpfr_get_z(alo, vlo, MPFR_RNDD);
        mpfr_get_z(ahi, vhi, MPFR_RNDD);
        if (mpz_cmp(alo, ahi) != 0) {
            /* The uncertainty interval holds an integer.  When it is small
             * and that integer is the nearest one (`a`, already computed),
             * the value IS that integer to the input's precision: the
             * expansion terminates with it.  0.1 -> 1/0.1 = 10.0000000000000006
             * +/- 1e-15 ends {0, 10}; breaking here dropped the 10 and gave
             * {0} (ContinuedFraction#1 of the 2026-11 audit).  A wide
             * interval (err >= 1/16) means precision is genuinely exhausted. */
            mpfr_sub_z(frac, v, a, MPFR_RNDN);
            mpfr_abs(frac, frac, MPFR_RNDN);
            if (mpfr_cmp(frac, err) <= 0 && mpfr_cmp_d(err, 0.0625) < 0) {
                tv_push(out, a);
                count++;
            }
            break;                              /* precision exhausted */
        }

        mpfr_get_z(a, v, MPFR_RNDD);            /* a = floor(v) */
        tv_push(out, a);
        count++;

        mpfr_sub_z(frac, v, a, MPFR_RNDN);      /* frac in [0, 1) */
        if (mpfr_cmp(frac, err) <= 0) break;    /* terminates (within noise) */

        mpfr_ui_div(v, 1, frac, MPFR_RNDN);     /* v <- 1/frac */
        mpfr_div(err, err, frac, MPFR_RNDU);    /* err <- err / frac^2 */
        mpfr_div(err, err, frac, MPFR_RNDU);
    }

    mpz_clears(a, alo, ahi, (mpz_ptr)0);
    mpfr_clears(v, frac, vlo, vhi, tmp, (mpfr_ptr)0);
    mpfr_clear(err);
}

/* Run the float expansion on an Expr that is a Real or MPFR value. */
static void cf_float_expr(const Expr* x, long nlimit, TermVec* out) {
    if (x->type == EXPR_MPFR) {
        /* uncertainty from its precision, not its guard-padded width */
        cf_float_mpfr(x->data.mpfr,
                      numeric_width_precision_bits((long)mpfr_get_prec(x->data.mpfr)),
                      nlimit, out);
    } else { /* EXPR_REAL */
        mpfr_t v;
        mpfr_init2(v, DBL_MANT_DIG);
        mpfr_set_d(v, x->data.real, MPFR_RNDN);
        cf_float_mpfr(v, DBL_MANT_DIG, nlimit, out);
        mpfr_clear(v);
    }
}

#else  /* !USE_MPFR : machine-double fallback (degraded precision) */

static void cf_float_double(double x, long nlimit, TermVec* out) {
    if (!isfinite(x)) return;
    double v = x;
    double err = fabs(x) * ldexp(1.0, -(DBL_MANT_DIG - 1));
    mpz_t a;
    mpz_init(a);
    long count = 0;
    for (long i = 0; i < 100000L; i++) {
        if (nlimit > 0 && count >= nlimit) break;
        double k = floor(v + 0.5);        /* nearest integer */
        if (fabs(v - k) <= fabs(v) * 8.0 * DBL_EPSILON) {  /* integral -> terminates */
            mpz_set_d(a, k);
            tv_push(out, a);
            count++;
            break;
        }
        if (floor(v - err) != floor(v + err)) {
            /* Integral to the input's precision: terminate with it (see the
             * MPFR expansion above). */
            if (fabs(v - k) <= err && err < 0.0625) {
                mpz_set_d(a, k);
                tv_push(out, a);
                count++;
            }
            break;
        }
        double af = floor(v);
        mpz_set_d(a, af);
        tv_push(out, a);
        count++;
        double frac = v - af;
        if (frac <= err) break;
        v = 1.0 / frac;
        err = err / (frac * frac);
    }
    mpz_clear(a);
}

static void cf_float_expr(const Expr* x, long nlimit, TermVec* out) {
    /* Without MPFR only machine Real values are inexact. */
    cf_float_double(x->data.real, nlimit, out);
}
#endif

static Expr* cf_inexact(const Expr* x, long nlimit) {
    TermVec out;
    tv_init(&out);
    cf_float_expr(x, nlimit, &out);
    Expr* r = tv_to_list(&out);
    tv_clear(&out);
    return r;
}

#ifdef USE_MPFR
/* Do TermVecs a and b agree on their first n terms? */
static bool tv_prefix_eq(const TermVec* a, const TermVec* b, long n) {
    if ((long)a->n < n || (long)b->n < n) return false;
    for (long i = 0; i < n; i++)
        if (mpz_cmp(a->v[i], b->v[i]) != 0) return false;
    return true;
}
#endif

/* 4. Adaptive numeric expansion for an exact symbolic real with explicit n.
 *
 * The precision tag of N[x, digits] can overstate the value's true accuracy
 * (e.g. exp amplifies the error of its argument), so the term nearest the
 * precision boundary cannot be trusted on a single evaluation.  Instead we
 * raise the precision until two consecutive evaluations agree on all n
 * terms — convergence that no single-precision boundary artefact survives. */
static Expr* cf_exact_numeric(const Expr* x, long nlimit) {
#ifdef USE_MPFR
    long digits = nlimit > 24 ? nlimit : 24;
    TermVec prev;
    tv_init(&prev);
    bool have_prev = false;

    for (int tries = 0; tries < 48 && digits <= 400000; tries++, digits *= 2) {
        Expr* nexpr = expr_new_function(
            expr_new_symbol(SYM_N),
            (Expr*[]){ expr_copy((Expr*)x), expr_new_integer(digits) }, 2);
        Expr* val = eval_and_free(nexpr);
        if (!val) { tv_clear(&prev); return NULL; }

        if (val->type == EXPR_MPFR || val->type == EXPR_REAL) {
            if (val->type == EXPR_REAL && !isfinite(val->data.real)) {
                expr_free(val);
                tv_clear(&prev);
                return NULL;
            }
            TermVec out;
            tv_init(&out);
            cf_float_expr(val, nlimit, &out);
            expr_free(val);
            if ((long)out.n >= nlimit) {
                if (have_prev && tv_prefix_eq(&prev, &out, nlimit)) {
                    Expr* r = tv_to_list(&out);   /* exactly nlimit terms */
                    tv_clear(&out);
                    tv_clear(&prev);
                    return r;
                }
                /* remember this precision's terms and require confirmation */
                tv_clear(&prev);
                tv_init(&prev);
                for (size_t i = 0; i < out.n; i++) tv_push(&prev, out.v[i]);
                have_prev = true;
            }
            tv_clear(&out);
            continue;                /* not yet confirmed -> more precision */
        }

        /* N produced an exact integer/rational: expand exactly. */
        {
            mpz_t p, q;
            if (expr_get_rational(val, p, q)) {
                TermVec out;
                tv_init(&out);
                cf_rational(p, q, nlimit, &out);
                Expr* r = tv_to_list(&out);
                tv_clear(&out);
                mpz_clears(p, q, (mpz_ptr)0);
                expr_free(val);
                tv_clear(&prev);
                return r;
            }
        }
        /* Not a real number -> cannot expand. */
        expr_free(val);
        tv_clear(&prev);
        return NULL;
    }
    tv_clear(&prev);
    return NULL;
#else
    /* Machine-only build: a single N pass at machine precision. */
    Expr* nexpr = expr_new_function(expr_new_symbol(SYM_N),
                                    (Expr*[]){ expr_copy((Expr*)x) }, 1);
    Expr* val = eval_and_free(nexpr);
    if (val && val->type == EXPR_REAL && isfinite(val->data.real)) {
        Expr* r = cf_inexact(val, nlimit);
        expr_free(val);
        return r;
    }
    if (val) expr_free(val);
    return NULL;
#endif
}

/* ------------------------------------------------------------------ */
/* Dispatcher.                                                         */
/* ------------------------------------------------------------------ */
Expr* builtin_continued_fraction(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t ac = res->data.function.arg_count;
    if (ac < 1 || ac > 2) return NULL;

    Expr* x = res->data.function.args[0];

    long nlimit = 0;                 /* 0 == "all determinable terms" */
    if (ac == 2) {
        Expr* nn = res->data.function.args[1];
        if (nn->type != EXPR_INTEGER || nn->data.integer <= 0) return NULL;
        nlimit = (long)nn->data.integer;
    }

    /* 1. exact rational */
    {
        mpz_t p, q;
        if (expr_get_rational(x, p, q)) {
#ifdef USE_FLINT
            if (mpz_sgn(q) > 0) {
                Expr* fr = cf_rational_flint(p, q, nlimit);
                if (fr) { mpz_clears(p, q, (mpz_ptr)0); return fr; }
            }
#endif
            TermVec out;
            tv_init(&out);
            cf_rational(p, q, nlimit, &out);
            Expr* r = tv_to_list(&out);
            tv_clear(&out);
            mpz_clears(p, q, (mpz_ptr)0);
            return r;
        }
    }

    /* 2. quadratic surd Sqrt[D] */
    {
        mpz_t D;
        if (expr_is_sqrt_int(x, D)) {
            Expr* r = cf_sqrt_build(D, nlimit);
            mpz_clear(D);
            return r;
        }
    }

    /* 3. inexact real */
    if (x->type == EXPR_REAL
#ifdef USE_MPFR
        || x->type == EXPR_MPFR
#endif
       ) {
        if (x->type == EXPR_REAL && !isfinite(x->data.real)) return NULL;
        return cf_inexact(x, nlimit);
    }

    /* 4. exact symbolic real with explicit n -> adaptive numeric */
    if (nlimit > 0) {
        return cf_exact_numeric(x, nlimit);
    }

    /* 5. cannot determine (e.g. ContinuedFraction[Pi] with no count) */
    return NULL;
}

/* ================================================================== */
/* FromContinuedFraction — the inverse of ContinuedFraction.           */
/* ================================================================== */
/*
 * FromContinuedFraction[{a1, a2, ..., an}] reconstructs the value
 *     a1 + 1/(a2 + 1/(a3 + ... + 1/an)).
 * The terms a_i may be symbolic; the result is the convergent h_n / k_n
 * built from the fundamental recurrence
 *     h_i = a_i h_{i-1} + h_{i-2},   k_i = a_i k_{i-1} + k_{i-2},
 * with h_{-1}=1, h_{-2}=0, k_{-1}=0, k_{-2}=1.  Building the numerator and
 * denominator separately (rather than collapsing the nested fraction) yields
 * the Horner-nested polynomial form, e.g.
 *     FromContinuedFraction[{a,b,c,d}]
 *         = (1 + a b + (a + (1 + a b) c) d) / (b + (1 + b c) d).
 *
 * FromContinuedFraction[{a1, ..., am, {b1, ..., bk}}] reconstructs the exact
 * quadratic irrational whose continued-fraction terms begin with the a_i and
 * then cycle through the b_i forever.  The purely periodic tail
 * x = [b1; b2, ..., bk, b1, ...] satisfies x = (h_{k-1} x + h_{k-2}) /
 * (k_{k-1} x + k_{k-2}) (h, k the period's convergents), i.e. the quadratic
 *     k_{k-1} x^2 + (k_{k-2} - h_{k-1}) x - h_{k-2} = 0,
 * whose positive root x = (P + Q sqrt(R)) / S is then pushed through the
 * leading terms by a Mobius transform (H x + H')/(K x + K') and rationalised
 * to a single (P + Q sqrt(R)) / S in lowest terms.  All leading and period
 * terms must be exact integers in this form.
 */

/* Build f[a]. */
static Expr* fcf_un(const char* head, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(expr_new_symbol(head), args, 1);
}
/* Build f[a, b]. */
static Expr* fcf_bin(const char* head, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(expr_new_symbol(head), args, 2);
}

/* Is e a List[...] expression? */
static bool fcf_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_List;
}

/* Term i of a List (its argument, borrowed) or a LinkedList (its slot, held
 * in *hold until the next read; the caller frees *hold): the terms are read
 * one at a time, never gathered. */
static Expr* fcf_at(const Expr* seq, size_t i, Expr** hold) {
    if (seq->type != EXPR_LINKEDLIST) return seq->data.function.args[i];
    expr_free(*hold);
    *hold = ll_get(seq->data.llist, (int64_t)i);
    return *hold;
}

/* --- Simple (possibly symbolic) convergent h_{n-1} / k_{n-1}. --- */
static Expr* fcf_simple(const Expr* seq, size_t n) {
    Expr* hold = NULL;
    if (n == 0) return expr_new_integer(0);

    Expr* hp2 = expr_new_integer(0);   /* h_{-2} */
    Expr* hp1 = expr_new_integer(1);   /* h_{-1} */
    Expr* kp2 = expr_new_integer(1);   /* k_{-2} */
    Expr* kp1 = expr_new_integer(0);   /* k_{-1} */

    for (size_t i = 0; i < n; i++) {
        Expr* t = fcf_at(seq, i, &hold);
        /* h_i = t h_{i-1} + h_{i-2}, evaluated each step to keep trees small
         * (numeric terms collapse; symbolic ones stay in convergent form). */
        Expr* h = eval_and_free(fcf_bin("Plus",
            fcf_bin("Times", expr_copy(t), expr_copy(hp1)), expr_copy(hp2)));
        Expr* k = eval_and_free(fcf_bin("Plus",
            fcf_bin("Times", expr_copy(t), expr_copy(kp1)), expr_copy(kp2)));
        expr_free(hp2); hp2 = hp1; hp1 = h;
        expr_free(kp2); kp2 = kp1; kp1 = k;
    }

    expr_free(hold);
    /* result = h_{n-1} / k_{n-1}; consumes hp1 and kp1. */
    Expr* result = eval_and_free(fcf_bin("Times", hp1,
        fcf_bin("Power", kp1, expr_new_integer(-1))));
    expr_free(hp2);
    expr_free(kp2);
    return result;
}

/* Largest-square extraction: in = f^2 * sf with sf squarefree (best effort).
 * f and sf are mpz_init'd by the caller.  Trial division handles every prime
 * factor up to FCF_SF_CAP; a residual that is itself a perfect square is then
 * folded into f.  (A residual of the form p^2 q with both p, q > FCF_SF_CAP is
 * left un-reduced — astronomically unlikely for reconstructed CF data.) */
#define FCF_SF_CAP 1000000UL
static void fcf_extract_square(const mpz_t in, mpz_t f, mpz_t sf) {
    mpz_t r, dd;
    mpz_init_set(r, in);
    mpz_init(dd);
    mpz_set_ui(f, 1);
    mpz_set_ui(sf, 1);

    for (unsigned long d = 2; d <= FCF_SF_CAP; d++) {
        mpz_set_ui(dd, d);
        mpz_mul(dd, dd, dd);            /* d^2 */
        if (mpz_cmp(dd, r) > 0) break;  /* d^2 > remaining -> done */
        if (mpz_divisible_ui_p(r, d)) {
            int e = 0;
            while (mpz_divisible_ui_p(r, d)) { mpz_divexact_ui(r, r, d); e++; }
            for (int j = 0; j < e / 2; j++) mpz_mul_ui(f, f, d);
            if (e & 1) mpz_mul_ui(sf, sf, d);
        }
    }
    if (mpz_cmp_ui(r, 1) > 0) {
        if (mpz_perfect_square_p(r)) {
            mpz_t s; mpz_init(s);
            mpz_sqrt(s, r);
            mpz_mul(f, f, s);
            mpz_clear(s);
        } else {
            mpz_mul(sf, sf, r);
        }
    }
    mpz_clear(r);
    mpz_clear(dd);
}

/* Emit the value (P + Q sqrt(R)) / S in lowest terms.  R is squarefree; the
 * value is rational when Q == 0 or R == 1.  Consumes nothing; reads P,Q,S,R
 * (and may mutate them as scratch).  Returns NULL only if S == 0. */
static Expr* fcf_qirr_to_expr(mpz_t P, mpz_t Q, mpz_t S, mpz_t R) {
    if (mpz_sgn(S) == 0) return NULL;
    if (mpz_sgn(S) < 0) { mpz_neg(P, P); mpz_neg(Q, Q); mpz_neg(S, S); }

    bool rational = (mpz_sgn(Q) == 0) || (mpz_cmp_ui(R, 1) == 0);
    if (rational) {
        if (mpz_cmp_ui(R, 1) == 0 && mpz_sgn(Q) != 0) {  /* sqrt(1) = 1 */
            mpz_add(P, P, Q);
            mpz_set_ui(Q, 0);
        }
        Expr* num = mpz_to_expr(P);
        if (mpz_cmp_ui(S, 1) == 0) return num;
        return eval_and_free(fcf_bin("Times", num,
            fcf_bin("Power", mpz_to_expr(S), expr_new_integer(-1))));
    }

    /* Irrational: divide P, Q, S by their common gcd (keeps S > 0). */
    mpz_t g;
    mpz_init(g);
    mpz_gcd(g, P, Q);
    mpz_gcd(g, g, S);
    if (mpz_cmp_ui(g, 1) > 0) {
        mpz_divexact(P, P, g);
        mpz_divexact(Q, Q, g);
        mpz_divexact(S, S, g);
    }
    mpz_clear(g);

    /* inner = P + Q Sqrt[R]; the evaluator drops a zero P and a unit Q. */
    Expr* inner = eval_and_free(fcf_bin("Plus", mpz_to_expr(P),
        fcf_bin("Times", mpz_to_expr(Q), fcf_un("Sqrt", mpz_to_expr(R)))));
    if (mpz_cmp_ui(S, 1) == 0) return inner;
    return eval_and_free(fcf_bin("Times",
        fcf_bin("Power", mpz_to_expr(S), expr_new_integer(-1)), inner));
}

/* --- Periodic (eventually cyclic) -> exact quadratic irrational. --- */
static Expr* fcf_periodic(const Expr* lseq, size_t m, const Expr* pseq, size_t k) {
    Expr* hold = NULL;
    /* Period convergents: after the loop hp1=h_{k-1}, hp2=h_{k-2}, etc. */
    mpz_t hp2, hp1, kp2, kp1, h, kk;
    mpz_inits(hp2, hp1, kp2, kp1, h, kk, (mpz_ptr)0);
    mpz_set_ui(hp2, 0); mpz_set_ui(hp1, 1);
    mpz_set_ui(kp2, 1); mpz_set_ui(kp1, 0);
    for (size_t i = 0; i < k; i++) {
        mpz_t t; expr_to_mpz(fcf_at(pseq, i, &hold), t);
        mpz_mul(h, t, hp1);  mpz_add(h, h, hp2);
        mpz_mul(kk, t, kp1); mpz_add(kk, kk, kp2);
        mpz_set(hp2, hp1); mpz_set(hp1, h);
        mpz_set(kp2, kp1); mpz_set(kp1, kk);
        mpz_clear(t);
    }

    /* Quadratic A x^2 + B x + C = 0 for the purely periodic tail. */
    mpz_t A, B, C, Delta, P, Q, S, R, f, sf, tmp;
    mpz_inits(A, B, C, Delta, P, Q, S, R, f, sf, tmp, (mpz_ptr)0);
    mpz_set(A, kp1);                 /* k_{k-1} */
    mpz_sub(B, kp2, hp1);            /* k_{k-2} - h_{k-1} */
    mpz_neg(C, hp2);                 /* -h_{k-2} */
    mpz_mul(Delta, B, B);
    mpz_mul(tmp, A, C); mpz_mul_ui(tmp, tmp, 4);
    mpz_sub(Delta, Delta, tmp);      /* B^2 - 4AC */

    Expr* result = NULL;
    if (mpz_sgn(A) != 0 && mpz_sgn(Delta) >= 0) {
        mpz_neg(P, B);               /* x = (-B + Q sqrt(R)) / S */
        mpz_mul_ui(S, A, 2);
        if (mpz_sgn(Delta) == 0) {
            mpz_set_ui(Q, 0); mpz_set_ui(R, 1);
        } else {
            fcf_extract_square(Delta, f, sf);
            mpz_set(Q, f); mpz_set(R, sf);
            /* The value is the ATTRACTING fixed point of the period's Mobius
             * map M(x) = (h x + h') / (k x + k'), |M'(x)| = 1/(k x + k')^2
             * < 1, i.e. the root with the larger |k x + k'| =
             * |h + k' +/- sqrt(Delta)| / 2: the sign of the root is the sign
             * of h + k'.  Positive terms always give +; FromContinuedFraction
             * [{{-1}}] is (-1 - Sqrt[5])/2, the limit of its convergents. */
            mpz_add(tmp, hp1, kp2);
            if (mpz_sgn(tmp) < 0) mpz_neg(Q, Q);
            if (mpz_cmp_ui(R, 1) == 0) {     /* perfect square -> rational */
                mpz_add(P, P, Q); mpz_set_ui(Q, 0);
            }
        }

        /* Leading-term convergents (Mobius (H x + H') / (K x + K')). */
        mpz_t Hp2, Hp1, Kp2, Kp1, th, tk;
        mpz_inits(Hp2, Hp1, Kp2, Kp1, th, tk, (mpz_ptr)0);
        mpz_set_ui(Hp2, 0); mpz_set_ui(Hp1, 1);
        mpz_set_ui(Kp2, 1); mpz_set_ui(Kp1, 0);
        for (size_t i = 0; i < m; i++) {
            mpz_t t; expr_to_mpz(fcf_at(lseq, i, &hold), t);
            mpz_mul(th, t, Hp1); mpz_add(th, th, Hp2);
            mpz_mul(tk, t, Kp1); mpz_add(tk, tk, Kp2);
            mpz_set(Hp2, Hp1); mpz_set(Hp1, th);
            mpz_set(Kp2, Kp1); mpz_set(Kp1, tk);
            mpz_clear(t);
        }

        /* (a + b sqrt R) / (c + d sqrt R), rationalised. */
        mpz_t a, b, c, d, Pn, Qn, Sn, t1;
        mpz_inits(a, b, c, d, Pn, Qn, Sn, t1, (mpz_ptr)0);
        mpz_mul(a, Hp1, P); mpz_mul(t1, Hp2, S); mpz_add(a, a, t1);
        mpz_mul(b, Hp1, Q);
        mpz_mul(c, Kp1, P); mpz_mul(t1, Kp2, S); mpz_add(c, c, t1);
        mpz_mul(d, Kp1, Q);
        mpz_mul(Pn, a, c); mpz_mul(t1, b, d); mpz_mul(t1, t1, R); mpz_sub(Pn, Pn, t1);
        mpz_mul(Qn, b, c); mpz_mul(t1, a, d); mpz_sub(Qn, Qn, t1);
        mpz_mul(Sn, c, c); mpz_mul(t1, d, d); mpz_mul(t1, t1, R); mpz_sub(Sn, Sn, t1);
        mpz_set(P, Pn); mpz_set(Q, Qn); mpz_set(S, Sn);
        mpz_clears(a, b, c, d, Pn, Qn, Sn, t1, (mpz_ptr)0);
        mpz_clears(Hp2, Hp1, Kp2, Kp1, th, tk, (mpz_ptr)0);

        result = fcf_qirr_to_expr(P, Q, S, R);
    }

    mpz_clears(hp2, hp1, kp2, kp1, h, kk, (mpz_ptr)0);
    mpz_clears(A, B, C, Delta, P, Q, S, R, f, sf, tmp, (mpz_ptr)0);
    expr_free(hold);
    return result;
}

static Expr* fcf_terms(const Expr* seq, size_t n);

Expr* builtin_from_continued_fraction(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 1) return NULL;

    Expr* arg = res->data.function.args[0];
    /* the terms of a List, or of a LinkedList read one at a time */
    if (!fcf_is_list(arg) && arg->type != EXPR_LINKEDLIST) return NULL;
    return fcf_terms(arg, (size_t)ll_seq_len(arg));
}

/* FromContinuedFraction over the terms terms[0..n). */
static Expr* fcf_terms(const Expr* seq, size_t n) {
    if (n == 0) return expr_new_integer(0);   /* {} -> 0 */
    Expr* hold = NULL;

    /* An Infinity term ends the fraction: 1/(Infinity + ...) is 0, so
     * {a0, ..., a(k-1), Infinity, ...} is {a0, ..., a(k-1)} (and a leading
     * Infinity is the value itself). Audit FromContinuedFraction#2. */
    for (size_t i = 0; i < n; i++) {
        Expr* t = fcf_at(seq, i, &hold);
        bool inf = t->type == EXPR_SYMBOL && t->data.symbol.name == SYM_Infinity;
        expr_free(hold); hold = NULL;
        if (inf) return i == 0 ? expr_new_symbol(SYM_Infinity) : fcf_terms(seq, i);
    }

    /* A trailing sub-list marks the cyclic (period) block. */
    for (size_t i = 0; i + 1 < n; i++)
        if (fcf_is_list(fcf_at(seq, i, &hold))) { expr_free(hold); return NULL; }   /* sub-list only allowed last */
    Expr* lastv = fcf_at(seq, n - 1, &hold);
    Expr* block = fcf_is_list(lastv) ? expr_copy(lastv) : NULL;

    if (!block) { expr_free(hold); return fcf_simple(seq, n); }

    /* Periodic: leading terms[0..n-2], period = terms[n-1]. */
    Expr* r = NULL;
    size_t k = block->data.function.arg_count;
    bool ok = k > 0;                           /* empty period block */
    /* The quadratic-irrational path requires exact integer terms throughout. */
    for (size_t i = 0; ok && i + 1 < n; i++)
        ok = expr_is_integer_like(fcf_at(seq, i, &hold));
    for (size_t i = 0; ok && i < k; i++)
        ok = expr_is_integer_like(block->data.function.args[i]);
    expr_free(hold);
    if (ok) r = fcf_periodic(seq, n - 1, block, k);
    expr_free(block);
    return r;
}

/* ------------------------------------------------------------------ */
/* Convergents.                                                        */
/* ------------------------------------------------------------------ */

/* The terms of a continued fraction as a plain List (a packed buffer is
 * materialised), or NULL when e is not a flat list -- a periodic expansion
 * {a0, {block}} has no finite list of convergents. */
static Expr* conv_terms(Expr* e) {
    Expr* l = (e->type == EXPR_NDARRAY) ? pack_unpack(e) : expr_copy(e);
    if (!l || l->type != EXPR_FUNCTION || l->data.function.head->type != EXPR_SYMBOL ||
        l->data.function.head->data.symbol.name != SYM_List) {
        if (l) expr_free(l);
        return NULL;
    }
    for (size_t i = 0; i < l->data.function.arg_count; i++) {
        const Expr* t = l->data.function.args[i];
        if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
            t->data.function.head->data.symbol.name == SYM_List) { expr_free(l); return NULL; }
    }
    return l;
}

/* p_k / q_k from p_k = a_k p_{k-1} + p_{k-2}, q_k = a_k q_{k-1} + q_{k-2},
 * with (p_{-1}, q_{-1}) = (1, 0) and (p_{-2}, q_{-2}) = (0, 1).  Integer
 * terms run in GMP; NULL when a denominator vanishes (the generic path then
 * says so). */
static Expr* conv_integer(const Expr* l) {
    size_t n = l->data.function.arg_count;
    mpz_t p0, p1, q0, q1, a, t;
    mpz_inits(p1, q0, a, t, (mpz_ptr)0);
    mpz_init_set_ui(p0, 1);          /* p_{k-1} */
    mpz_init_set_ui(q1, 1);          /* q_{k-2}; p1 = p_{k-2} = 0, q0 = q_{k-1} = 0 */
    mpq_t r;
    mpq_init(r);
    Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
    size_t k = 0;
    for (; k < n; k++) {
        expr_set_mpz(l->data.function.args[k], a);
        mpz_mul(t, a, p0); mpz_add(t, t, p1); mpz_swap(p1, p0); mpz_swap(p0, t);
        mpz_mul(t, a, q0); mpz_add(t, t, q1); mpz_swap(q1, q0); mpz_swap(q0, t);
        if (mpz_sgn(q0) == 0) break;
        /* p_k q_{k-1} - p_{k-1} q_k = (-1)^(k+1) for integer terms, so p_k
         * and q_k are coprime: only the sign needs normalising, no gcd. */
        mpz_set(mpq_numref(r), p0);
        mpz_set(mpq_denref(r), q0);
        if (mpz_sgn(q0) < 0) { mpz_neg(mpq_numref(r), mpq_numref(r)); mpz_neg(mpq_denref(r), mpq_denref(r)); }
        Expr* num = mpz_to_expr(mpq_numref(r));
        if (mpz_cmp_ui(mpq_denref(r), 1) == 0) out[k] = num;
        else {
            Expr* rr[2] = { num, mpz_to_expr(mpq_denref(r)) };
            out[k] = expr_new_function(expr_new_symbol(SYM_Rational), rr, 2);
        }
    }
    Expr* res = NULL;
    if (k == n) res = expr_new_function(expr_new_symbol(SYM_List), out, n);
    else for (size_t i = 0; i < k; i++) expr_free(out[i]);
    free(out);
    mpq_clear(r);
    mpz_clears(p0, p1, q0, q1, a, t, (mpz_ptr)0);
    return res;
}

/* Any other terms (rationals, symbols): the same recurrences in the
 * evaluator, numerator and denominator expanded, each convergent p/q. */
static Expr* conv_generic(const Expr* l) {
    size_t n = l->data.function.arg_count;
    Expr *p0 = expr_new_integer(1), *p1 = expr_new_integer(0);   /* p_{k-1}, p_{k-2} */
    Expr *q0 = expr_new_integer(0), *q1 = expr_new_integer(1);
    Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t k = 0; k < n; k++) {
        Expr* a = l->data.function.args[k];
        Expr* pa = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
            expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_copy(a), expr_copy(p0) }, 2),
            expr_copy(p1) }, 2);
        Expr* qa = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
            expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_copy(a), expr_copy(q0) }, 2),
            expr_copy(q1) }, 2);
        Expr* pn = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand), &pa, 1));
        Expr* qn = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand), &qa, 1));
        expr_free(p1); p1 = p0; p0 = expr_copy(pn);
        expr_free(q1); q1 = q0; q0 = expr_copy(qn);
        Expr* inv = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ qn, expr_new_integer(-1) }, 2);
        out[k] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ pn, inv }, 2));
    }
    Expr* res = expr_new_function(expr_new_symbol(SYM_List), out, n);
    free(out);
    expr_free(p0); expr_free(p1); expr_free(q0); expr_free(q1);
    return res;
}

/* Convergents[{a0, a1, ...}], Convergents[x], Convergents[x, n]. */
Expr* builtin_convergents(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t ac = res->data.function.arg_count;
    if (ac < 1 || ac > 2) return NULL;
    Expr* x = res->data.function.args[0];
    Expr* src;
    if (ac == 2) {
        Expr* nn = res->data.function.args[1];
        if (nn->type != EXPR_INTEGER || nn->data.integer <= 0) return NULL;
        bool is_list = x->type == EXPR_NDARRAY ||
            (x->type == EXPR_FUNCTION && x->data.function.head->type == EXPR_SYMBOL &&
             x->data.function.head->data.symbol.name == SYM_List);
        Expr* a[2] = { expr_copy(x), expr_copy(nn) };
        src = eval_and_free(expr_new_function(expr_new_symbol(is_list ? "Take" : SYM_ContinuedFraction), a, 2));
    } else if (x->type == EXPR_NDARRAY ||
               (x->type == EXPR_FUNCTION && x->data.function.head->type == EXPR_SYMBOL &&
                x->data.function.head->data.symbol.name == SYM_List)) {
        src = expr_copy(x);
    } else {
        Expr* a[1] = { expr_copy(x) };
        src = eval_and_free(expr_new_function(expr_new_symbol(SYM_ContinuedFraction), a, 1));
    }
    Expr* l = src ? conv_terms(src) : NULL;
    if (src) expr_free(src);
    if (!l) return NULL;
    bool ints = true;
    for (size_t i = 0; i < l->data.function.arg_count && ints; i++)
        ints = expr_is_integer_like(l->data.function.args[i]);
    Expr* r = ints ? conv_integer(l) : NULL;
    if (!r) r = conv_generic(l);
    expr_free(l);
    return r;
}

/* ------------------------------------------------------------------ */
/* Registration.                                                       */
/* ------------------------------------------------------------------ */
void contfrac_init(void) {
    symtab_add_builtin("ContinuedFraction", builtin_continued_fraction);
    symtab_get_def("ContinuedFraction")->attributes |=
        ATTR_LISTABLE | ATTR_PROTECTED;

    symtab_add_builtin("FromContinuedFraction", builtin_from_continued_fraction);
    symtab_get_def("FromContinuedFraction")->attributes |= ATTR_PROTECTED;

    symtab_add_builtin(SYM_Convergents, builtin_convergents);
    symtab_get_def(SYM_Convergents)->attributes |= ATTR_PROTECTED;
}
