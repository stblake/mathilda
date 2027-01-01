/* Mathilda -- the Lerch transcendent LerchPhi.
 *
 *   LerchPhi[z, s, a]   Phi(z, s, a) = Sum_{k>=0} z^k / (k + a)^s
 *                       (|z| < 1; analytic continuation elsewhere, branch cut
 *                        z in [1, Infinity))
 *
 * For Re(a) < 0 the principal value uses the symmetric power ((k+a)^2)^(-s/2),
 * and any term with k + a = 0 is excluded.  LerchPhi is the common
 * generalization of Zeta, HurwitzZeta and PolyLog:
 *
 *   Phi(1, s, a) = Zeta[s, a],      z Phi(z, s, 1) = PolyLog[s, z].
 *
 * The evaluator routes each kind of argument to the cheapest exact or fastest
 * numeric path (mirroring src/special_functions/{zeta,hurwitzzeta,polylog}.c):
 *
 *   exact reductions (any z, s, a):
 *       z = 0                  ->  a^-s                        (the k = 0 term)
 *       s = 0                  ->  1/(1 - z)                   (geometric sum)
 *       z = 1                  ->  Zeta[s, a]
 *       z = -1                 ->  2^-s (Zeta[s,a/2] - Zeta[s,(a+1)/2])
 *       a positive integer m   ->  z^-m (PolyLog[s,z] - Sum_{j<m} z^j j^-s)
 *       s negative integer -n  ->  (z d/dz + a)^n [1/(1-z)]    (rational in z)
 *   options:
 *       IncludeSingularTerm->True at a non-positive integer a  ->  ComplexInfinity
 *       DoublyInfinite->True   ->  Phi(z,s,a) + z^-1 Phi(1/z, s, 1-a)
 *   numeric (>= 1 inexact operand):
 *       large a, 1/4 < |z| <= 4 off the cut
 *                              ->  the Watson-lemma expansion a^-s Sum d_n (s)_n a^-n
 *                                  (machine kernel and lp_large_a_cx), first
 *       |z| <= 1               ->  arb (arbitrary precision) / complex-MPFR series
 *       |z| > 1, off [1, Inf)  ->  analytic continuation: arb, else Erdelyi
 *                                  (Re a < 0 shifted to the symmetric convention)
 *       z on the cut (1, Inf)  ->  arb: the limit from below, Phi(x - i0, s, a)
 *                                  (so z Phi(z, s, 1) = PolyLog[s, z] there too)
 *   everything else            ->  stays symbolic (return NULL)
 *
 * Options: DoublyInfinite -> False, IncludeSingularTerm -> False.
 * Attributes: Listable, NumericFunction, Protected.
 */
#include "lerchphi.h"
#include "sym_names.h"

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <gmp.h>

#include "arithmetic.h"   /* is_rational, make_rational, is_complex, make_complex */
#include "numeric.h"      /* numeric_min_inexact_bits */
#include "attr.h"
#include "eval.h"          /* eval_and_free */
#include "core.h"          /* leaf_count_internal */
#include "symtab.h"
#include "ndarray.h"   /* is_ndarray, ndarray_delist_and_reeval, ndt_get/_set */
#include "sf_machine.h" /* sf_machine_lerchphi (shared double kernel) */
#include "sf_machine_zeta.h" /* sf_lerch_c: the complex double kernel */
#include "sf_scalar.h"       /* sf_machine_scalar_args: the machine-scalar gate */
#include "flint_num_bridge.h" /* flint_num_lerchphi (arb acb_dirichlet_lerch_phi) */
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "options.h"   /* options_parse_bools */
#include "funcprog.h"  /* abort_protect_push/pop */

#ifdef USE_MPFR
#include <mpfr.h>
#define LRND MPFR_RNDN
#endif

/* M_PI is POSIX, not C99 -- provide a fallback (see CLAUDE.md). */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Largest positive integer a expanded into the PolyLog reduction. */
#define LP_POS_A_CAP   100000L
/* Largest number of head terms peeled off a negative non-integer a. */
#define LP_SHIFT_CAP   1000
/* Largest n for which LerchPhi[z, -n, a] is expanded into its rational form. */
#define LP_NEG_S_CAP   200L

/* ------------------------------------------------------------------ */
/* Small predicates / coercions                                        */
/* ------------------------------------------------------------------ */

/* Inexactness predicates. They gate both the machine fast path and the MPFR
 * path, so they are compiled in every build; only the EXPR_MPFR leaf type is
 * MPFR-only. */
/* True if `e` is an inexact numeric leaf (Real or MPFR). */
static bool lp_is_inexact(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    return false;
}

/* True if any leaf of `e` (including the parts of a Complex) is inexact. */
static bool lp_has_inexact(Expr* e) {
    if (!e) return false;
    if (lp_is_inexact(e)) return true;
    Expr *re, *im;
    if (is_complex(e, &re, &im)) return lp_is_inexact(re) || lp_is_inexact(im);
    return false;
}

/* Extract an exact machine integer from `e` (Integer, or BigInt fitting a
 * signed long). Inexact reals do NOT count. */
static bool lp_exact_int(const Expr* e, long* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) {   /* round trip: `long` is 32 bits on LLP64 */
        if ((int64_t)(long)e->data.integer != e->data.integer) return false;
        *out = (long)e->data.integer; return true;
    }
    if (e->type == EXPR_BIGINT && mpz_fits_slong_p(e->data.bigint)) {
        *out = mpz_get_si(e->data.bigint); return true;
    }
    return false;
}

/* True if `e` is exactly the integer value `v`. */
static bool lp_is_int(const Expr* e, long v) {
    long n;
    return lp_exact_int(e, &n) && n == v;
}

/* Strict machine-real leaf -> double, for the machine fast path only: a Real or
 * exact (machine) Integer. Declines EXPR_MPFR / BigInt / Rational / complex /
 * symbolic so an arbitrary-precision or non-real argument still takes the MPFR
 * path. Mirrors whit_leaf_double. */
static bool lp_leaf_double(const Expr* e, double* out) {
    if (!e) return false;
    if (e->type == EXPR_REAL)    { *out = e->data.real;            return true; }
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    return false;
}

/* Does e contain a subexpression headed by the interned symbol `h`? */
static bool lp_contains_head(const Expr* e, const char* h) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* hd = e->data.function.head;
    if (hd->type == EXPR_SYMBOL && hd->data.symbol.name == h) return true;
    if (lp_contains_head(hd, h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (lp_contains_head(e->data.function.args[i], h)) return true;
    return false;
}

/* ------------------------------------------------------------------ */
/* Small Expr builders                                                 */
/* ------------------------------------------------------------------ */

static Expr* lp_pow(Expr* base, Expr* expo) {     /* base^expo, both consumed */
    return expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ base, expo }, 2);
}
static Expr* lp_times(Expr* a, Expr* b) {         /* a b, both consumed */
    return expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ a, b }, 2);
}
static Expr* lp_neg_s(Expr* s) {                  /* -s = Times[-1, s], s consumed */
    return lp_times(expr_new_integer(-1), s);
}
static Expr* lp_zeta2(Expr* s, Expr* a) {         /* Zeta[s, a], both consumed */
    return expr_new_function(expr_new_symbol(SYM_Zeta), (Expr*[]){ s, a }, 2);
}

/* ------------------------------------------------------------------ */
/* Exact reductions                                                    */
/* ------------------------------------------------------------------ */

/* Re a < 0, decided exactly (a real leaf by its sign, otherwise Negative[Re[a]]
 * must evaluate to True). */
static bool lp_re_negative(Expr* a) {
    int64_t n, d;
    if (is_rational(a, &n, &d)) return n < 0;
    if (a->type == EXPR_REAL) return a->data.real < 0.0;
    Expr* re = expr_new_function(expr_new_symbol(SYM_Re), (Expr*[]){ expr_copy(a) }, 1);
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Negative), &re, 1));
    bool t = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return t;
}

/* z = 0: only the k = 0 term survives, Phi(0, s, a) = a^-s -- for Re a < 0 the
 * symmetric (a^2)^(-s/2) of the convention (LerchPhi[0, 1/2, -1/2] = Sqrt[2],
 * not the principal -I Sqrt[2]). */
static Expr* lp_z_zero(Expr* s, Expr* a) {
    if (lp_re_negative(a)) {
        Expr* a2 = lp_pow(expr_copy(a), expr_new_integer(2));
        Expr* e  = lp_times(make_rational(-1, 2), expr_copy(s));
        return eval_and_free(lp_pow(a2, e));
    }
    return eval_and_free(lp_pow(expr_copy(a), lp_neg_s(expr_copy(s))));
}

/* s = 0: Phi(z, 0, a) = Sum z^k = 1/(1 - z), independent of a. */
static Expr* lp_s_zero(Expr* z) {
    Expr* omz = expr_new_function(expr_new_symbol(SYM_Subtract),
                    (Expr*[]){ expr_new_integer(1), expr_copy(z) }, 2);
    return eval_and_free(lp_pow(omz, expr_new_integer(-1)));
}

/* z = 1: Phi(1, s, a) = Zeta[s, a] (same symmetric convention as two-arg Zeta). */
static Expr* lp_z_one(Expr* s, Expr* a) {
    return eval_and_free(lp_zeta2(expr_copy(s), expr_copy(a)));
}

/* PolyGamma[0, x], x consumed. */
static Expr* lp_digamma(Expr* x) {
    return expr_new_function(expr_new_symbol(SYM_PolyGamma),
               (Expr*[]){ expr_new_integer(0), x }, 2);
}

/* Dirichlet-beta reduction of Phi(-1, s, a) at half-integer a = num/2 (num odd,
 * num >= 1) and integer s >= 2.  The base at a = 1/2 is Phi(-1,s,1/2) = 2^s beta(s):
 *   s = 2  -> 4 Catalan;
 *   s odd  -> (-1)^((s-1)/2) EulerE[s-1] Pi^s / (2 (s-1)!)  (a rational * Pi^s);
 * even s >= 4 has no elementary beta value -> NULL (caller uses the Zeta form).
 * Higher half-integers reduce to the base via  Phi(-1,s,b+1) = b^-s - Phi(-1,s,b). */
static Expr* lp_beta_half(long s, int64_t num) {
    Expr* base;
    if (s == 2) {
        base = lp_times(expr_new_integer(4), expr_new_symbol(SYM_Catalan));
    } else if (s % 2 == 1) {
        int sign = ((((s - 1) / 2) % 2) == 0) ? 1 : -1;
        Expr* eulerE = expr_new_function(expr_new_symbol(SYM_EulerE),
                           (Expr*[]){ expr_new_integer(s - 1) }, 1);
        Expr* pis  = lp_pow(expr_new_symbol(SYM_Pi), expr_new_integer(s));
        Expr* fact = expr_new_function(expr_new_symbol(SYM_Factorial),
                         (Expr*[]){ expr_new_integer(s - 1) }, 1);
        Expr* denom = lp_pow(lp_times(expr_new_integer(2), fact), expr_new_integer(-1));
        base = lp_times(lp_times(expr_new_integer(sign), eulerE), lp_times(pis, denom));
    } else {
        return NULL;
    }
    int64_t m = (num - 1) / 2;   /* steps above a = 1/2 */
    Expr* cur = base;
    for (int64_t t = 0; t < m; t++) {
        Expr* bnegs = lp_pow(make_rational(2 * t + 1, 2), expr_new_integer(-s));
        cur = expr_new_function(expr_new_symbol(SYM_Plus),
                  (Expr*[]){ bnegs, lp_times(expr_new_integer(-1), cur) }, 2);
    }
    return eval_and_free(cur);
}

/* z = -1: Phi(-1, s, a) = 2^-s (Zeta[s, a/2] - Zeta[s, (a+1)/2]).
 *
 * The s = 1 case is special: both Hurwitz zetas Zeta[1, .] are individually
 * poles (the two-Zeta form is a 0/0 that N cannot resolve).  Their difference is
 * finite and equals the digamma reduction
 *   Phi(-1, 1, a) = Sum_{k>=0} (-1)^k/(k+a) = (1/2)(psi((a+1)/2) - psi(a/2)),
 * which stays elementary (the Gauss digamma theorem then reduces rational a). */
static Expr* lp_z_minus_one(Expr* s, Expr* a) {
    if (lp_is_int(s, 1)) {
        Expr* ap1 = expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ expr_copy(a), expr_new_integer(1) }, 2);
        Expr* psi_hi = lp_digamma(lp_times(ap1, make_rational(1, 2)));       /* psi((a+1)/2) */
        Expr* psi_lo = lp_digamma(lp_times(expr_copy(a), make_rational(1, 2))); /* psi(a/2) */
        Expr* diff = expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ psi_hi, lp_times(expr_new_integer(-1), psi_lo) }, 2);
        Expr* out = eval_and_free(lp_times(make_rational(1, 2), diff));
        /* Rational a: the Gauss digamma theorem (FunctionExpand) reduces the
         * difference, often to something smaller -- Phi(-1, 1, 1/2) =
         * (psi(3/4) - psi(1/4))/2 = Pi/2 (LerchPhi#5).  Kept only when it is
         * no larger than the digamma form. */
        int64_t rn, rd;
        if (is_rational(a, &rn, &rd) && rd > 1 && rd <= 12) {
            Expr* fe = eval_and_free(expr_new_function(expr_new_symbol(SYM_FunctionExpand),
                                                       (Expr*[]){ expr_copy(out) }, 1));
            if (fe && leaf_count_internal(fe, true) <= leaf_count_internal(out, true)) {
                expr_free(out);
                return fe;
            }
            expr_free(fe);
        }
        return out;
    }

    /* Half-integer a with integer s >= 2: Dirichlet-beta closed form (Catalan for
     * s = 2, rational*Pi^s for odd s) instead of the un-reducing two-Zeta form. */
    {
        int64_t rn, rd; long si;
        if (lp_exact_int(s, &si) && si >= 2 && is_rational(a, &rn, &rd)
            && rd == 2 && rn >= 1 && (rn % 2 == 1)) {
            Expr* r = lp_beta_half(si, rn);
            if (r) return r;
        }
    }

    Expr* twonegs = lp_pow(expr_new_integer(2), lp_neg_s(expr_copy(s)));
    Expr* ah  = lp_times(expr_copy(a), make_rational(1, 2));               /* a/2 */
    Expr* ap1 = expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_copy(a), expr_new_integer(1) }, 2);
    Expr* ah2 = lp_times(ap1, make_rational(1, 2));                        /* (a+1)/2 */
    Expr* z1  = lp_zeta2(expr_copy(s), ah);
    Expr* z2  = lp_zeta2(expr_copy(s), ah2);
    Expr* diff = expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ z1, lp_times(expr_new_integer(-1), z2) }, 2);
    return eval_and_free(lp_times(twonegs, diff));
}

/* a = m, a positive integer: shift the index down to the PolyLog series,
 *   Phi(z, s, m) = z^-m (PolyLog[s, z] - Sum_{j=1}^{m-1} z^j j^-s).
 * Reuses the PolyLog engine (so exact / symbolic / numeric all follow). NULL
 * past the cap. */
static Expr* lp_pos_int_a(Expr* z, Expr* s, long m) {
    if (m < 1 || m > LP_POS_A_CAP) return NULL;

    Expr* poly = expr_new_function(expr_new_symbol(SYM_PolyLog),
                     (Expr*[]){ expr_copy(s), expr_copy(z) }, 2);
    Expr* bracket;
    if (m == 1) {
        bracket = poly;                            /* empty subtracted sum */
    } else {
        size_t terms = (size_t)m;                  /* poly + (m-1) subtracted terms */
        Expr** parts = (Expr**)malloc(terms * sizeof(Expr*));
        if (!parts) { expr_free(poly); return NULL; }
        parts[0] = poly;
        for (long j = 1; j < m; j++) {
            /* -(z^j j^-s) = Times[-1, Power[z, j], Power[j, -s]]. */
            Expr* zj = lp_pow(expr_copy(z), expr_new_integer(j));
            Expr* js = lp_pow(expr_new_integer(j), lp_neg_s(expr_copy(s)));
            parts[(size_t)j] = expr_new_function(expr_new_symbol(SYM_Times),
                                   (Expr*[]){ expr_new_integer(-1), zj, js }, 3);
        }
        bracket = expr_new_function(expr_new_symbol(SYM_Plus), parts, terms);
        free(parts);
    }
    Expr* zinv = lp_pow(expr_copy(z), expr_new_integer(-m));
    return eval_and_free(lp_times(zinv, bracket));
}

/* a = -m, m >= 0 (a a non-positive integer).  By Mathematica's convention the
 * singular k = m term (the one with k + a = 0) is dropped, so shifting the index
 * j = k - m onto the PolyLog series gives
 *   Phi(z, s, -m) = z^m PolyLog[s, z] + Sum_{j=1}^{m} z^(m-j) (-j)^-s.
 * For m = 0 this is just PolyLog[s, z] (so Phi(z, s, 0) = PolyLog[s, z], and in
 * particular Phi(0, s, 0) = 0).  NULL past the cap. */
static Expr* lp_nonpos_int_a(Expr* z, Expr* s, long m) {
    if (m < 0 || m > LP_POS_A_CAP) return NULL;

    Expr* poly = expr_new_function(expr_new_symbol(SYM_PolyLog),
                     (Expr*[]){ expr_copy(s), expr_copy(z) }, 2);
    if (m == 0) return eval_and_free(poly);          /* Phi(z, s, 0) = PolyLog[s, z] */

    Expr* main = lp_times(lp_pow(expr_copy(z), expr_new_integer(m)), poly);

    size_t terms = (size_t)m + 1;                    /* main + m extra terms */
    Expr** parts = (Expr**)malloc(terms * sizeof(Expr*));
    if (!parts) { expr_free(main); return NULL; }
    parts[0] = main;
    for (long j = 1; j <= m; j++) {
        /* The k = m - j term z^(m-j) ((-j)^2)^(-s/2) = z^(m-j) j^-s: the
         * symmetric power of the convention, NOT the principal (-j)^-s (which
         * flipped the sign of every odd-s head term: LerchPhi[1/2, 3, -2] came
         * out -0.49 against the series' 0.759). The k = 0 term (j = m) carries
         * no z power, so z = 0 leaves it as |a|^-s instead of 0^0. */
        Expr* jpow = lp_pow(expr_new_integer(j), lp_neg_s(expr_copy(s)));
        parts[(size_t)j] = (j == m) ? jpow
            : lp_times(lp_pow(expr_copy(z), expr_new_integer(m - j)), jpow);
    }
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), parts, terms);
    free(parts);
    return eval_and_free(sum);
}

/* s = -n, n >= 1: Phi(z, -n, a) = Sum_{k>=0} (k+a)^n z^k = (z d/dz + a)^n
 * applied to 1/(1-z), a rational function of z.  Built by applying the Euler
 * operator theta = z d/dz n times, then Together. NULL past the cap. */
static Expr* lp_neg_int_s(Expr* z, Expr* a, long n) {
    if (n < 1 || n > LP_NEG_S_CAP) return NULL;

    /* Apply the operator against a fresh placeholder symbol so that
     * differentiation works even when z is a concrete number (a literal value
     * would collapse 1/(1-z) to a constant and lose every derivative); the real
     * z is substituted only after the operator has been applied. */
    Expr* zv = expr_new_symbol("$LerchPhiZ");

    /* cur = 1/(1 - zv). */
    Expr* omz = expr_new_function(expr_new_symbol(SYM_Subtract),
                    (Expr*[]){ expr_new_integer(1), expr_copy(zv) }, 2);
    Expr* cur = eval_and_free(lp_pow(omz, expr_new_integer(-1)));

    for (long i = 0; i < n; i++) {
        /* dz = D[cur, zv]. */
        Expr* dz = eval_and_free(expr_new_function(expr_new_symbol(SYM_D),
                       (Expr*[]){ expr_copy(cur), expr_copy(zv) }, 2));
        Expr* term1 = lp_times(expr_copy(zv), dz);    /* zv d/dzv cur */
        Expr* term2 = lp_times(expr_copy(a), cur);    /* a cur (consumes cur) */
        cur = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                       (Expr*[]){ term1, term2 }, 2));
    }

    /* Substitute zv -> z, then Together. */
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                     (Expr*[]){ expr_copy(zv), expr_copy(z) }, 2);
    cur = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                     (Expr*[]){ cur, rule }, 2));
    expr_free(zv);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Together),
                       (Expr*[]){ cur }, 1));
}

#ifdef USE_MPFR
/* ------------------------------------------------------------------ */
/* Complex-MPFR toolkit (pairs of mpfr_t; no MPC library available).   */
/* Mirrors the `pcx`/`zcx` helpers -- alias-safe, explicit precision p. */
/* ------------------------------------------------------------------ */

typedef struct { mpfr_t re, im; } lcx;

static void lcx_init(lcx* z, mpfr_prec_t p) { mpfr_init2(z->re, p); mpfr_init2(z->im, p); }
static void lcx_clear(lcx* z)               { mpfr_clear(z->re);    mpfr_clear(z->im);    }
static void lcx_set(lcx* d, const lcx* s)   { mpfr_set(d->re, s->re, LRND); mpfr_set(d->im, s->im, LRND); }

static void lcx_add(lcx* out, const lcx* a, const lcx* b) {
    mpfr_add(out->re, a->re, b->re, LRND);
    mpfr_add(out->im, a->im, b->im, LRND);
}

static void lcx_abs(mpfr_t mag, const lcx* z) { mpfr_hypot(mag, z->re, z->im, LRND); }

static void lcx_mul(lcx* out, const lcx* a, const lcx* b, mpfr_prec_t p) {
    mpfr_t ac, bd, ad, bc;
    mpfr_inits2(p, ac, bd, ad, bc, (mpfr_ptr)0);
    mpfr_mul(ac, a->re, b->re, LRND);
    mpfr_mul(bd, a->im, b->im, LRND);
    mpfr_mul(ad, a->re, b->im, LRND);
    mpfr_mul(bc, a->im, b->re, LRND);
    mpfr_sub(out->re, ac, bd, LRND);
    mpfr_add(out->im, ad, bc, LRND);
    mpfr_clears(ac, bd, ad, bc, (mpfr_ptr)0);
}

static void lcx_exp(lcx* out, const lcx* z, mpfr_prec_t p) {
    mpfr_t ea, c, s;
    mpfr_inits2(p, ea, c, s, (mpfr_ptr)0);
    mpfr_exp(ea, z->re, LRND);
    mpfr_sin_cos(s, c, z->im, LRND);
    mpfr_mul(out->re, ea, c, LRND);
    mpfr_mul(out->im, ea, s, LRND);
    mpfr_clears(ea, c, s, (mpfr_ptr)0);
}

/* out = Log(z), principal branch: ln|z| + i Arg(z). */
static void lcx_log(lcx* out, const lcx* z, mpfr_prec_t p) {
    mpfr_t mag, ang;
    mpfr_inits2(p, mag, ang, (mpfr_ptr)0);
    mpfr_hypot(mag, z->re, z->im, LRND);
    mpfr_atan2(ang, z->im, z->re, LRND);
    mpfr_log(out->re, mag, LRND);
    mpfr_set(out->im, ang, LRND);
    mpfr_clears(mag, ang, (mpfr_ptr)0);
}

/* out = base^expo (principal branch) = exp(expo * Log(base)). */
static void lcx_pow(lcx* out, const lcx* base, const lcx* expo, mpfr_prec_t p) {
    lcx lg, prod;
    lcx_init(&lg, p); lcx_init(&prod, p);
    lcx_log(&lg, base, p);
    lcx_mul(&prod, expo, &lg, p);
    lcx_exp(out, &prod, p);
    lcx_clear(&lg); lcx_clear(&prod);
}

/* ------------------------------------------------------------------ */
/* MPFR coercion / result builders                                     */
/* ------------------------------------------------------------------ */

/* Set an already-init2'd mpfr from an exact-or-real leaf. */
static bool lp_set_mpfr(mpfr_t out, const Expr* e) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: mth_mpfr_set_i64(out, e->data.integer, LRND); return true;
        case EXPR_REAL:    mpfr_set_d (out, e->data.real,          LRND); return true;
        case EXPR_BIGINT:  mpfr_set_z (out, e->data.bigint,        LRND); return true;
        case EXPR_MPFR:    mpfr_set   (out, e->data.mpfr,          LRND); return true;
        default: break;
    }
    int64_t n, d;
    if (is_rational(e, &n, &d)) {
        mth_mpfr_set_i64(out, n, LRND);
        mth_mpfr_div_i64(out, out, d, LRND);
        return true;
    }
    return false;
}

/* Result precision (bits) under Mathematica contagion: the minimum precision
 * among the inexact leaves of z, s, a, floored at machine (53). */
static mpfr_prec_t lp_out_prec(const Expr* z, const Expr* s, const Expr* a) {
    long p[3];
    p[0] = numeric_min_inexact_bits((Expr*)z);
    p[1] = numeric_min_inexact_bits((Expr*)s);
    p[2] = numeric_min_inexact_bits((Expr*)a);
    long m = 0;
    for (int i = 0; i < 3; i++)
        if (p[i] && (m == 0 || p[i] < m)) m = p[i];
    return m < 53 ? 53 : (mpfr_prec_t)m;
}

/* Build the numeric result: Real / Complex[Real,Real] at machine precision,
 * MPFR parts at arbitrary precision; `real_only` forces a real result. */
static bool lp_fits_double(const mpfr_t v) {
    if (mpfr_zero_p(v)) return true;
    double d = mpfr_get_d(v, LRND);
    return isfinite(d) && fabs(d) >= DBL_MIN;
}

static Expr* lp_result(const mpfr_t re, const mpfr_t im,
                       mpfr_prec_t out_prec, bool real_only) {
    if (out_prec <= 53 && lp_fits_double(re) && (real_only || lp_fits_double(im))) {
        Expr* rr = expr_new_real(mpfr_get_d(re, LRND));
        if (real_only) return rr;
        return make_complex(rr, expr_new_real(mpfr_get_d(im, LRND)));
    }
    /* A machine call whose value lies outside the normal double range is a
     * 53-bit MPFR (the extended-exponent machine number), never a flushed 0.
     * or a subnormal with its bits truncated. */
    if (out_prec < 53) out_prec = 53;
    Expr* rr = expr_new_mpfr_bits(out_prec);
    mpfr_set(rr->data.mpfr, re, LRND);
    if (real_only) return rr;
    Expr* ii = expr_new_mpfr_bits(out_prec);
    mpfr_set(ii->data.mpfr, im, LRND);
    return make_complex(rr, ii);
}

/* Decompose a numeric value into borrowed (re, im); plain real -> (value, zero). */
static void lp_decompose(Expr* v, Expr* zero, Expr** re, Expr** im) {
    Expr *r, *i;
    if (is_complex(v, &r, &i)) { *re = r; *im = i; }
    else { *re = v; *im = zero; }
}

/* ------------------------------------------------------------------ */
/* Large-a expansion (arbitrary precision)                             */
/* ------------------------------------------------------------------ */

/* Most terms of the large-a expansion before it declines. */
#define LP_LA_NMAX 600

/* Phi(z, s, a) for Re a > 0, |Im a| <= Re a, 1/4 < |z| <= 4, z off [1, Inf), by the
 * Watson-lemma expansion of DLMF 25.14.5 (the machine kernel's
 * zm_lerch_large_a, sf_machine_zeta.c, derives it):
 *     Phi(z, s, a) ~ a^-s Sum_n d_n (s)_n a^-n,
 *     d_0 = 1/(1 - z),   d_n = z/(1 - z) Sum_{j=1..n} (-1)^j d_(n-j) / j!,
 * whose optimally truncated error is ~e^(-r Re a), r = |Log z|. Used only
 * where r Re a already exceeds the target T ~ (wp + 16) log 2 + 3|s| (plus
 * the terms for a large Re s and a z near the cut), so
 * the terms fall below 2^-wp of the sum well before they turn: a huge a, where
 * everything else fails -- the z = -1 digamma / two-Zeta forms and the
 * positive-integer-a PolyLog reduction cancel catastrophically
 * (LerchPhi[-1, 1, 10^40`30] was 0``28, LerchPhi[0.5`30, 2, 1000] was
 * 8.9*10^264 for 2.0*10^-6), and the defining series or arb take 10^2+ terms
 * or decline. Writes `out` (precision wp) and returns true, or false to
 * decline (outside the domain, a too small, or no convergence within
 * LP_LA_NMAX terms). */
static bool lp_large_a_cx(lcx* out, const lcx* Z, const lcx* s, const lcx* a,
                          mpfr_prec_t wp) {
    if (mpfr_sgn(a->re) <= 0) return false;
    if (mpfr_cmpabs(a->im, a->re) > 0) return false;
    if (mpfr_cmp_ui(Z->re, 1) == 0 && mpfr_zero_p(Z->im)) return false;

    bool ok = false;
    mpfr_t t, u, r, eps, mag, prev, pair, pair_prev, smag, rho, fac;
    mpfr_inits2(wp, t, u, r, eps, mag, prev, pair, pair_prev, smag, rho, fac, (mpfr_ptr)0);
    lcx L, w, q, c, S, tmp, sn, pw;
    lcx_init(&L, wp); lcx_init(&w, wp); lcx_init(&q, wp); lcx_init(&c, wp);
    lcx_init(&S, wp); lcx_init(&tmp, wp); lcx_init(&sn, wp); lcx_init(&pw, wp);
    lcx* d = NULL;
    mpfr_t* ifact = NULL;
    int nd = 0;

    /* domain: 1/4 < |z| <= 4, z off the cut [1, Infinity) */
    lcx_abs(t, Z);
    if (mpfr_cmp_d(t, 0.25) <= 0 || mpfr_cmp_ui(t, 4) > 0) goto done;
    if (mpfr_zero_p(Z->im) && mpfr_cmp_ui(Z->re, 1) >= 0) goto done;
    /* r Re a >= T: the terms Gamma(n + s)/Gamma(s) (r Re a)^-n reach 2^-wp
     * before they turn (the (Re s - 1/2) log term covers a large s), with
     * log(1/dist) for the bound of 1/(1 - z e^-t) along t >= 0 */
    lcx_log(&L, Z, wp);
    lcx_abs(r, &L);
    if (mpfr_zero_p(r)) goto done;
    {
        double zr = mpfr_get_d(Z->re, LRND), zi = mpfr_get_d(Z->im, LRND);
        double zm2 = zr * zr + zi * zi, wfoot = zr / zm2;
        double dist = fmin(hypot(1.0 - zr, zi), 1.0);
        if (wfoot > 0.0 && wfoot < 1.0) dist = fmin(dist, fabs(zi) / sqrt(zm2));
        lcx_abs(t, s);
        double base = ((double)wp + 16.0) * 0.6931471805599453 + 8.0 + 3.0 * mpfr_get_d(t, LRND);
        double T = base + fmax(0.0, mpfr_get_d(s->re, LRND) - 0.5) * log(base)
                 + fmax(0.0, -log(dist));
        mpfr_mul(u, r, a->re, LRND);
        if (!(mpfr_cmp_d(u, T) >= 0)) goto done;
    }
    /* each term is measured against Re a (the error bound's scale), not |a| */
    lcx_abs(rho, a);
    mpfr_div(rho, rho, a->re, LRND);
    mpfr_set_ui(fac, 1, LRND);

    d = (lcx*)malloc(sizeof(lcx) * LP_LA_NMAX);
    ifact = (mpfr_t*)malloc(sizeof(mpfr_t) * LP_LA_NMAX);
    if (!d || !ifact) goto done;

    /* d_0 = 1/(1 - z), w = z d_0 */
    lcx_init(&d[0], wp); mpfr_init2(ifact[0], wp); nd = 1;
    mpfr_ui_sub(tmp.re, 1, Z->re, LRND);
    mpfr_neg(tmp.im, Z->im, LRND);
    mpfr_sqr(t, tmp.re, LRND);
    mpfr_sqr(u, tmp.im, LRND);
    mpfr_add(t, t, u, LRND);                          /* |1 - z|^2 */
    mpfr_div(d[0].re, tmp.re, t, LRND);
    mpfr_div(d[0].im, tmp.im, t, LRND);
    mpfr_neg(d[0].im, d[0].im, LRND);
    lcx_mul(&w, Z, &d[0], wp);
    mpfr_set_ui(ifact[0], 1, LRND);

    mpfr_set_ui(eps, 1, LRND);
    mpfr_div_2ui(eps, eps, (unsigned long)(wp - 4), LRND);
    mpfr_set_ui(q.re, 1, LRND); mpfr_set_ui(q.im, 0, LRND);     /* (s)_n / a^n */
    lcx_set(&S, &d[0]);
    lcx_abs(prev, &S);
    mpfr_set_inf(pair_prev, 1);

    for (int n = 1; n < LP_LA_NMAX; n++) {
        if (tc_deadline_passed()) break;               /* cooperative timeout */
        lcx_init(&d[n], wp); mpfr_init2(ifact[n], wp); nd = n + 1;
        mpfr_div_ui(ifact[n], ifact[n - 1], (unsigned long)n, LRND);
        mpfr_set_ui(tmp.re, 0, LRND); mpfr_set_ui(tmp.im, 0, LRND);
        for (int j = 1; j <= n; j++) {                 /* Sum (-1)^j d_(n-j)/j! */
            mpfr_mul(t, d[n - j].re, ifact[j], LRND);
            mpfr_mul(u, d[n - j].im, ifact[j], LRND);
            if (j & 1) { mpfr_sub(tmp.re, tmp.re, t, LRND); mpfr_sub(tmp.im, tmp.im, u, LRND); }
            else       { mpfr_add(tmp.re, tmp.re, t, LRND); mpfr_add(tmp.im, tmp.im, u, LRND); }
        }
        lcx_mul(&d[n], &w, &tmp, wp);
        /* q *= (s + n - 1) / a */
        mpfr_add_ui(sn.re, s->re, (unsigned long)(n - 1), LRND);
        mpfr_set(sn.im, s->im, LRND);
        lcx_mul(&tmp, &q, &sn, wp);
        mpfr_sqr(t, a->re, LRND);
        mpfr_sqr(u, a->im, LRND);
        mpfr_add(t, t, u, LRND);                       /* |a|^2 */
        mpfr_mul(u, tmp.re, a->re, LRND);
        mpfr_fma(u, tmp.im, a->im, u, LRND);           /* Re(tmp conj a) */
        mpfr_mul(q.im, tmp.im, a->re, LRND);
        mpfr_fms(q.im, tmp.re, a->im, q.im, LRND);     /* Re a Im tmp - ... */
        mpfr_neg(q.im, q.im, LRND);                    /* Im(tmp conj a) */
        mpfr_div(q.re, u, t, LRND);
        mpfr_div(q.im, q.im, t, LRND);
        lcx_mul(&c, &d[n], &q, wp);
        lcx_add(&S, &S, &c);
        lcx_abs(mag, &c);
        mpfr_mul(fac, fac, rho, LRND);
        mpfr_mul(mag, mag, fac, LRND);
        mpfr_add(pair, mag, prev, LRND);
        lcx_abs(smag, &S);
        mpfr_mul(smag, smag, eps, LRND);
        if (mpfr_cmp(pair, smag) <= 0) { ok = true; break; }
        if (n >= 4 && mpfr_cmp(pair, pair_prev) > 0) break;   /* diverging first */
        mpfr_set(pair_prev, pair, LRND);
        mpfr_set(prev, mag, LRND);
    }
    if (ok) {
        /* a^-s */
        mpfr_neg(sn.re, s->re, LRND);
        mpfr_neg(sn.im, s->im, LRND);
        lcx_pow(&pw, a, &sn, wp);
        lcx_mul(out, &pw, &S, wp);
        ok = mpfr_number_p(out->re) && mpfr_number_p(out->im);
    }

done:
    if (d)     for (int i = 0; i < nd; i++) lcx_clear(&d[i]);
    if (ifact) for (int i = 0; i < nd; i++) mpfr_clear(ifact[i]);
    free(d); free(ifact);
    mpfr_clears(t, u, r, eps, mag, prev, pair, pair_prev, smag, rho, fac, (mpfr_ptr)0);
    lcx_clear(&L); lcx_clear(&w); lcx_clear(&q); lcx_clear(&c);
    lcx_clear(&S); lcx_clear(&tmp); lcx_clear(&sn); lcx_clear(&pw);
    return ok;
}

/* Numeric LerchPhi by the large-a expansion alone (lp_large_a_cx), for the
 * callers that must try it ahead of a cancelling closed form. Returns the
 * Real/Complex/MPFR value, or NULL when the expansion does not apply. */
static Expr* lp_large_a_numeric(Expr* z, Expr* s, Expr* a) {
    Expr* zero = expr_new_integer(0);
    Expr *zre, *zim, *sre, *sim, *are, *aim;
    lp_decompose(z, zero, &zre, &zim);
    lp_decompose(s, zero, &sre, &sim);
    lp_decompose(a, zero, &are, &aim);
    mpfr_prec_t out_prec = lp_out_prec(z, s, a);
    mpfr_prec_t wp = out_prec + 64;
    bool real_only = (zim == zero) && (sim == zero) && (aim == zero);
    lcx Z, sc, ac, res;
    lcx_init(&Z, wp); lcx_init(&sc, wp); lcx_init(&ac, wp); lcx_init(&res, wp);
    Expr* out = NULL;
    if (lp_set_mpfr(Z.re, zre) && lp_set_mpfr(Z.im, zim) &&
        lp_set_mpfr(sc.re, sre) && lp_set_mpfr(sc.im, sim) &&
        lp_set_mpfr(ac.re, are) && lp_set_mpfr(ac.im, aim)) {
        /* evaluator-free: abort-protected, so a TimeConstrained backstop
         * never unwinds through (and leaks) its MPFR arrays; it polls the
         * deadline itself and the timeout is taken on the way out */
        abort_protect_push();
        bool ok = lp_large_a_cx(&res, &Z, &sc, &ac, wp);
        abort_protect_pop();
        if (tc_deadline_passed()) { tc_note_deadline(); ok = false; }
        if (ok) out = lp_result(res.re, res.im, out_prec, real_only);
    }
    lcx_clear(&Z); lcx_clear(&sc); lcx_clear(&ac); lcx_clear(&res);
    expr_free(zero);
    return out;
}

/* ------------------------------------------------------------------ */
/* Numeric power-series kernel                                         */
/* ------------------------------------------------------------------ */

enum { LP_OK = 0, LP_NOCONV = 1, LP_SINGULAR = 2 };

/* Phi(z, s, a) = Sum_{k>=0} z^k (k+a)^-s into `out` (precision wp).  Uses the
 * symmetric power ((k+a)^2)^(-s/2) when Re(a) < 0, else the principal (k+a)^-s.
 * A term with k + a == 0 is excluded unless `include_singular` (then the result
 * is singular).  Converges only for |z| < 1 (the caller guards |z| > 1).
 * Returns LP_OK / LP_NOCONV / LP_SINGULAR. */
static int lp_series_cx(lcx* out, const lcx* Z, const lcx* s, const lcx* a,
                        bool include_singular, mpfr_prec_t wp) {
    bool symmetric = (mpfr_sgn(a->re) < 0);

    lcx S, zk, base, b2, val, term, expo;
    lcx_init(&S, wp); lcx_init(&zk, wp); lcx_init(&base, wp); lcx_init(&b2, wp);
    lcx_init(&val, wp); lcx_init(&term, wp); lcx_init(&expo, wp);

    /* expo = -s (principal) or -s/2 (symmetric). */
    mpfr_neg(expo.re, s->re, LRND);
    mpfr_neg(expo.im, s->im, LRND);
    if (symmetric) { mpfr_div_2ui(expo.re, expo.re, 1, LRND);
                     mpfr_div_2ui(expo.im, expo.im, 1, LRND); }

    mpfr_t eps, mag, at, as;
    mpfr_inits2(wp, eps, mag, at, as, (mpfr_ptr)0);
    mpfr_set_ui(eps, 1, LRND);
    mpfr_div_2ui(eps, eps, (unsigned long)(wp > 12 ? wp - 8 : 1), LRND);
    /* the tail after a small term is ~1/(1 - |z|) such terms: fold that
     * factor into the stopping threshold (|z| < 1) */
    lcx_abs(mag, Z);
    if (mpfr_cmp_ui(mag, 1) < 0) {
        mpfr_ui_sub(mag, 1, mag, LRND);
        mpfr_mul(eps, eps, mag, LRND);
    }

    mpfr_set_ui(S.re, 0, LRND); mpfr_set_ui(S.im, 0, LRND);
    mpfr_set_ui(zk.re, 1, LRND); mpfr_set_ui(zk.im, 0, LRND);   /* z^0 */

    int code = LP_NOCONV;
    int patience = 0;
    unsigned long hard_cap = (unsigned long)wp * 64UL + 100000UL;
    for (unsigned long k = 0; k < hard_cap; k++) {
        mpfr_add_ui(base.re, a->re, k, LRND);
        mpfr_set(base.im, a->im, LRND);
        lcx_abs(mag, &base);
        if (mpfr_sgn(mag) == 0) {                  /* k + a == 0 */
            if (include_singular) { code = LP_SINGULAR; break; }
            lcx_mul(&zk, &zk, Z, wp);              /* skip term, advance z^k */
            continue;
        }
        if (symmetric) {
            lcx_mul(&b2, &base, &base, wp);        /* (k+a)^2 */
            lcx_pow(&val, &b2, &expo, wp);         /* ((k+a)^2)^(-s/2) */
        } else {
            lcx_pow(&val, &base, &expo, wp);       /* (k+a)^-s */
        }
        lcx_mul(&term, &zk, &val, wp);
        lcx_add(&S, &S, &term);

        if (k >= 2) {
            lcx_abs(at, &term);
            lcx_abs(as, &S);
            mpfr_mul(as, as, eps, LRND);
            if (mpfr_cmp(at, as) < 0) {
                if (++patience >= 2) { code = LP_OK; break; }
            } else {
                patience = 0;
            }
        }
        lcx_mul(&zk, &zk, Z, wp);
    }

    if (code == LP_OK && !(mpfr_number_p(S.re) && mpfr_number_p(S.im)))
        code = LP_NOCONV;
    if (code == LP_OK) lcx_set(out, &S);

    mpfr_clears(eps, mag, at, as, (mpfr_ptr)0);
    lcx_clear(&S); lcx_clear(&zk); lcx_clear(&base); lcx_clear(&b2);
    lcx_clear(&val); lcx_clear(&term); lcx_clear(&expo);
    return code;
}

/* Evaluate the Expr `e` (consumed) to a complex value via N[e, digits] (machine
 * N when digits <= 0) and read its real/imaginary parts into the pre-init'd
 * `out`.  Returns false if the result is not a concrete number. */
static bool lp_eval_to_lcx(Expr* e, long digits, lcx* out) {
    Expr* ncall = (digits > 0)
        ? expr_new_function(expr_new_symbol(SYM_N),
              (Expr*[]){ e, expr_new_integer(digits) }, 2)
        : expr_new_function(expr_new_symbol(SYM_N), (Expr*[]){ e }, 1);
    Expr* v = eval_and_free(ncall);
    Expr* zero = expr_new_integer(0);
    Expr *re, *im;
    lp_decompose(v, zero, &re, &im);
    bool ok = lp_set_mpfr(out->re, re) && lp_set_mpfr(out->im, im);
    expr_free(v); expr_free(zero);
    return ok;
}

/* |z| > 1 numeric continuation via the Lerch/Erdelyi expansion
 * (Erdelyi, Higher Transcendental Functions I, 1.11(8)):
 *   Phi(z,s,a) = z^-a [ Gamma(1-s) (-Log z)^(s-1)
 *                       + Sum_{n>=0} HurwitzZeta(s-n, a) (Log z)^n / n! ],
 * valid for |Log z| < 2pi, s not a positive integer, a not a non-positive
 * integer.  The HurwitzZeta values grow factorially, so the (convergent) series
 * is summed with optimal truncation: once a term stops shrinking, machine /
 * working-precision noise dominates and we stop -- which at the working
 * precision already yields full accuracy.  HurwitzZeta and Gamma are evaluated
 * through the ordinary numeric kernels (via N).  The caller has verified
 * |z| > 1 and that z is off the branch cut [1, Infinity).  This is the
 * principal-branch Phi (HurwitzZeta sums (k+a)^-s), so the caller shifts a into
 * Re(a) >= 0 first.  Writes `res` and returns true, or false on any failure. */
static bool lp_erdelyi_large_z(lcx* res, Expr* s_e, Expr* a_e,
                               const lcx* Z, const lcx* S, const lcx* A,
                               mpfr_prec_t out_prec, mpfr_prec_t wp) {
    long digits = (long)(out_prec / 3.3219) + 12;
    if (digits < 20) digits = 20;
    const long NMAX = 2000;

    lcx Lz, lnzp, term, zeta_n, tmp, sumz, negLz, sm1, zpow, negA, inner, result;
    lcx_init(&Lz, wp); lcx_init(&lnzp, wp); lcx_init(&term, wp); lcx_init(&zeta_n, wp);
    lcx_init(&tmp, wp); lcx_init(&sumz, wp); lcx_init(&negLz, wp);
    lcx_init(&sm1, wp); lcx_init(&zpow, wp); lcx_init(&negA, wp); lcx_init(&inner, wp);
    lcx_init(&result, wp);

    lcx_log(&Lz, Z, wp);                            /* Log z */
    mpfr_set_ui(sumz.re, 0, LRND); mpfr_set_ui(sumz.im, 0, LRND);
    mpfr_set_ui(lnzp.re, 1, LRND); mpfr_set_ui(lnzp.im, 0, LRND);  /* (Log z)^0 */

    mpfr_t fact, mag, minmag, smag, eps, lim;
    mpfr_inits2(wp, fact, mag, minmag, smag, eps, lim, (mpfr_ptr)0);
    mpfr_set_ui(fact, 1, LRND);
    mpfr_set_inf(minmag, 1);
    /* Stop at 2^-(out_prec + 24) of the sum: the terms fall only like
     * (|Log z|/2pi)^n (>= 1/2 on the negative real axis), so converging to the
     * full working precision would cost ~2x the HurwitzZeta evaluations for
     * bits that lp_result rounds away. */
    mpfr_set_ui(eps, 1, LRND);
    mpfr_div_2ui(eps, eps, (unsigned long)(out_prec + 24), LRND);

    bool ok = true;
    int patience = 0;
    for (long n = 0; n <= NMAX; n++) {
        Expr* smn = expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ expr_copy(s_e), expr_new_integer(-n) }, 2);
        Expr* hz = expr_new_function(expr_new_symbol(SYM_HurwitzZeta),
                        (Expr*[]){ smn, expr_copy(a_e) }, 2);
        if (!lp_eval_to_lcx(hz, digits, &zeta_n)) { ok = false; break; }

        /* term = zeta_n * (Log z)^n / n!. */
        lcx_mul(&term, &zeta_n, &lnzp, wp);
        mpfr_div(term.re, term.re, fact, LRND);
        mpfr_div(term.im, term.im, fact, LRND);
        lcx_add(&sumz, &sumz, &term);

        lcx_abs(mag, &term);
        lcx_abs(smag, &sumz);
        mpfr_mul(smag, smag, eps, LRND);
        if (mpfr_cmp(mag, smag) < 0) {
            if (++patience >= 2) break;             /* converged */
        } else {
            patience = 0;
        }
        /* Optimal-truncation safeguard: once terms climb well past their
         * minimum the series can no longer improve at this precision. */
        if (mpfr_cmp(mag, minmag) < 0) {
            mpfr_set(minmag, mag, LRND);
        } else if (n > 2) {
            mpfr_mul_ui(lim, minmag, 1000000UL, LRND);
            if (mpfr_cmp(mag, lim) > 0) break;
        }

        lcx_mul(&tmp, &lnzp, &Lz, wp);              /* advance (Log z)^n */
        lcx_set(&lnzp, &tmp);
        mpfr_mul_ui(fact, fact, (unsigned long)(n + 1), LRND);  /* advance n! */
    }

    bool out = false;
    if (ok) {
        /* gpart = Gamma[1-s] * (-Log z)^(s-1). */
        Expr* oneMs = expr_new_function(expr_new_symbol(SYM_Subtract),
                          (Expr*[]){ expr_new_integer(1), expr_copy(s_e) }, 2);
        Expr* gam = expr_new_function(expr_new_symbol(SYM_Gamma),
                          (Expr*[]){ oneMs }, 1);
        lcx gval; lcx_init(&gval, wp);
        if (lp_eval_to_lcx(gam, digits, &gval)) {
            mpfr_neg(negLz.re, Lz.re, LRND); mpfr_neg(negLz.im, Lz.im, LRND);
            mpfr_sub_ui(sm1.re, S->re, 1, LRND); mpfr_set(sm1.im, S->im, LRND);
            lcx_pow(&tmp, &negLz, &sm1, wp);        /* (-Log z)^(s-1) */
            lcx_mul(&inner, &gval, &tmp, wp);       /* Gamma(1-s)(-Log z)^(s-1) */
            lcx_add(&inner, &inner, &sumz);
            mpfr_neg(negA.re, A->re, LRND); mpfr_neg(negA.im, A->im, LRND);
            lcx_pow(&zpow, Z, &negA, wp);           /* z^-a */
            lcx_mul(&result, &zpow, &inner, wp);
            if (mpfr_number_p(result.re) && mpfr_number_p(result.im)) {
                lcx_set(res, &result);
                out = true;
            }
        }
        lcx_clear(&gval);
    }

    mpfr_clears(fact, mag, minmag, smag, eps, lim, (mpfr_ptr)0);
    lcx_clear(&Lz); lcx_clear(&lnzp); lcx_clear(&term); lcx_clear(&zeta_n);
    lcx_clear(&tmp); lcx_clear(&sumz); lcx_clear(&negLz);
    lcx_clear(&sm1); lcx_clear(&zpow); lcx_clear(&negA); lcx_clear(&inner);
    lcx_clear(&result);
    return out;
}

/* A complex-MPFR value as an Expr at precision p: an MPFR Real, or
 * Complex[MPFR, MPFR] when the imaginary part is non-zero. */
static Expr* lp_lcx_to_expr(const lcx* v, mpfr_prec_t p) {
    Expr* re = expr_new_mpfr_bits(p);
    mpfr_set(re->data.mpfr, v->re, LRND);
    if (mpfr_zero_p(v->im)) return re;
    Expr* im = expr_new_mpfr_bits(p);
    mpfr_set(im->data.mpfr, v->im, LRND);
    return make_complex(re, im);
}

/* |z| > 1 continuation in Mathematica's convention.  For Re(a) < 0 the
 * defining sum uses the symmetric power ((k+a)^2)^(-s/2), which the analytic
 * continuations below (principal (k+a)^-s) do not see.  Shift a by
 * m = ceil(-Re a) first (one more if a + m lands on 0):
 *   Phi(z, s, a) = Sum_{k<m, k+a != 0} z^k ((k+a)^2)^(-s/2) + z^m Phi(z, s, a+m),
 * with Re(a+m) >= 0, where both conventions agree.  (LerchPhi[-1.5, 1.5, -0.5]
 * returned the principal -3.48173 instead of -0.653307.)
 *
 * The tail Phi(z, s, a+m) comes from arb's acb_dirichlet_lerch_phi, which is
 * rigorous (its precision ladder sees any cancellation) and covers every
 * |z| > 1 -- integer s and |Log z| >= 2pi included, and the cut (1, Infinity),
 * where it returns the limit from below -- in a few ms.
 * Without it (no FLINT, or a decline) the Erdelyi expansion is used where valid
 * (`erdelyi_ok`).  Returns the result Expr, or NULL to stay symbolic. */
static Expr* lp_large_z_shifted(Expr* z_e, Expr* s_e, Expr* a_e,
                                const lcx* Z, const lcx* S, const lcx* A,
                                mpfr_prec_t out_prec, mpfr_prec_t wp,
                                bool erdelyi_ok, bool real_only) {
    long m = 0;
    if (mpfr_sgn(A->re) < 0 || (mpfr_zero_p(A->re) && mpfr_zero_p(A->im))) {
        mpfr_t c; mpfr_init2(c, wp);
        mpfr_neg(c, A->re, LRND);
        mpfr_ceil(c, c);
        if (!mpfr_fits_slong_p(c, LRND) || mpfr_cmp_ui(c, 1000000UL) > 0) {
            mpfr_clear(c); return NULL;
        }
        m = mpfr_get_si(c, LRND);
        mpfr_clear(c);
        /* a a non-positive integer: k = -a is the excluded singular term, so
         * the head sum covers it and the tail starts at a + m = 1. */
        if (mpfr_integer_p(A->re) && mpfr_zero_p(A->im)) m++;
    }

    lcx head, zk, base, b2, val, hexpo, Am, tail;
    lcx_init(&head, wp); lcx_init(&zk, wp); lcx_init(&base, wp); lcx_init(&b2, wp);
    lcx_init(&val, wp); lcx_init(&hexpo, wp); lcx_init(&Am, wp); lcx_init(&tail, wp);
    mpfr_set_ui(head.re, 0, LRND); mpfr_set_ui(head.im, 0, LRND);
    mpfr_set_ui(zk.re, 1, LRND);   mpfr_set_ui(zk.im, 0, LRND);       /* z^0 */
    mpfr_neg(hexpo.re, S->re, LRND); mpfr_div_2ui(hexpo.re, hexpo.re, 1, LRND);
    mpfr_neg(hexpo.im, S->im, LRND); mpfr_div_2ui(hexpo.im, hexpo.im, 1, LRND);
    for (long k = 0; k < m; k++) {
        mpfr_add_si(base.re, A->re, k, LRND);
        mpfr_set(base.im, A->im, LRND);
        if (!(mpfr_zero_p(base.re) && mpfr_zero_p(base.im))) {
            lcx_mul(&b2, &base, &base, wp);
            lcx_pow(&val, &b2, &hexpo, wp);        /* ((k+a)^2)^(-s/2) */
            lcx_mul(&val, &val, &zk, wp);
            lcx_add(&head, &head, &val);
        }
        lcx_mul(&zk, &zk, Z, wp);                  /* ends at z^m */
    }
    mpfr_add_si(Am.re, A->re, m, LRND);
    mpfr_set(Am.im, A->im, LRND);

    Expr* am_e = (m == 0) ? expr_copy(a_e)
        : eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
              (Expr*[]){ expr_copy(a_e), expr_new_integer(m) }, 2));
    Expr* out = NULL;
    bool have_tail = false;
    {
        /* With a head sum, hand arb the operands at the WORKING precision
         * (their values taken as exact): the head can cancel the tail, so a
         * tail good to only out_prec bits would cost the result its last few.
         * Without one (m = 0) the call's own operands set arb's precision, half
         * the cost at machine precision. */
        Expr* fv;
        if (m == 0) {
            fv = flint_num_lerchphi(z_e, s_e, a_e);
        } else {
            Expr* zw = lp_lcx_to_expr(Z, wp);
            Expr* sw = lp_lcx_to_expr(S, wp);
            Expr* aw = lp_lcx_to_expr(&Am, wp);
            fv = flint_num_lerchphi(zw, sw, aw);
            expr_free(zw); expr_free(sw); expr_free(aw);
        }
        if (fv) {
            Expr* zero = expr_new_integer(0);
            Expr *fre, *fim;
            lp_decompose(fv, zero, &fre, &fim);
            have_tail = lp_set_mpfr(tail.re, fre) && lp_set_mpfr(tail.im, fim);
            expr_free(zero);
            expr_free(fv);
        }
    }
    if (!have_tail && erdelyi_ok)
        have_tail = lp_erdelyi_large_z(&tail, s_e, am_e, Z, S, &Am, out_prec, wp);
    if (have_tail) {
        lcx_mul(&tail, &tail, &zk, wp);            /* z^m Phi(z, s, a+m) */
        lcx_add(&tail, &tail, &head);
        if (mpfr_number_p(tail.re) && mpfr_number_p(tail.im))
            out = lp_result(tail.re, tail.im, out_prec, real_only);
    }
    expr_free(am_e);
    lcx_clear(&head); lcx_clear(&zk); lcx_clear(&base); lcx_clear(&b2);
    lcx_clear(&val); lcx_clear(&hexpo); lcx_clear(&Am); lcx_clear(&tail);
    return out;
}

/* Numeric LerchPhi[z, s, a] (at least one inexact operand).  Returns a
 * Real/Complex/MPFR result, ComplexInfinity at an included singular term, or
 * NULL to stay symbolic (non-numeric parts, or |z| > 1 outside the Erdelyi
 * continuation's domain). */
static Expr* lp_numeric(Expr* z, Expr* s, Expr* a, bool include_singular) {
    Expr* zero = expr_new_integer(0);
    Expr *zre, *zim, *sre, *sim, *are, *aim;
    lp_decompose(z, zero, &zre, &zim);
    lp_decompose(s, zero, &sre, &sim);
    lp_decompose(a, zero, &are, &aim);

    mpfr_prec_t out_prec = lp_out_prec(z, s, a);
    mpfr_prec_t wp = out_prec + 64;

    bool real_only = (zim == zero) && (sim == zero) && (aim == zero);

    lcx Z, sc, ac, res;
    lcx_init(&Z, wp); lcx_init(&sc, wp); lcx_init(&ac, wp); lcx_init(&res, wp);
    bool ok = lp_set_mpfr(Z.re, zre) && lp_set_mpfr(Z.im, zim) &&
              lp_set_mpfr(sc.re, sre) && lp_set_mpfr(sc.im, sim) &&
              lp_set_mpfr(ac.re, are) && lp_set_mpfr(ac.im, aim);

    Expr* out = NULL;
    if (ok) {
        /* |z| <= 1: the defining series (|z| = 1 converges when Re(s) > 1);
         * |z| > 1: the analytic continuation below. */
        mpfr_t zmag; mpfr_init2(zmag, wp);
        lcx_abs(zmag, &Z);
        bool diverges = mpfr_cmp_d(zmag, 1.0 + 1e-12) > 0;
        /* The series needs ~wp log 2 / -log|z| terms (|z| < 1), or terms
         * k^-Re s below 2^-wp (|z| = 1); past its hard cap it cannot
         * converge, so the call goes straight to arb instead of first running
         * 10^5 complex-MPFR terms (0.8 s at machine precision). */
        double zm_d = mpfr_get_d(zmag, LRND);
        double cap_d = (double)wp * 64.0 + 100000.0;
        bool series_hopeless = !include_singular &&
            (zm_d < 1.0 ? (double)wp * 0.6931471805599453 / -log(zm_d) > cap_d
                        : mpfr_get_d(sc.re, LRND) * log2(cap_d) < (double)wp);
        mpfr_clear(zmag);
        if (!diverges) {
            /* Arbitrary precision, default convention: arb's acb_dirichlet_lerch_phi
             * (arg order z, s, a matches) is faster than the hand-rolled complex
             * series. |z| <= 1 here, so there is no branch-cut placement issue; a
             * decline falls through to the series. */
            Expr* fv = (out_prec > 53 && !include_singular)
                       ? flint_num_lerchphi(z, s, a) : NULL;
            if (fv) {
                out = fv;
            } else {
                int code = series_hopeless ? LP_NOCONV
                         : lp_series_cx(&res, &Z, &sc, &ac, include_singular, wp);
                if (code == LP_OK)            out = lp_result(res.re, res.im, out_prec, real_only);
                else if (code == LP_SINGULAR) out = expr_new_symbol(SYM_ComplexInfinity);
                /* A machine call whose series did not converge (z within
                 * ~10^-5 of 1, where it needs 10^6+ terms, and no faster
                 * machine method applied): arb as well, rather than stay
                 * unevaluated (LerchPhi[0.99999, 2., 100.], 14 ms). Only for
                 * |a| <= 200: arb's integral there grows with a -- 4 s at
                 * a = 1000, minutes at 10^6 -- and cannot be interrupted
                 * cleanly, so a larger a stays unevaluated as before. */
                else if (out_prec <= 53 && !include_singular &&
                         mpfr_cmp_ui(ac.re, 200) <= 0 && mpfr_cmp_si(ac.re, -200) >= 0 &&
                         mpfr_cmp_ui(ac.im, 200) <= 0 && mpfr_cmp_si(ac.im, -200) >= 0) {
                    fv = flint_num_lerchphi(z, s, a);
                    if (fv) out = numeric_lower_mpfr_to_machine(fv);
                }
            }
        } else {
            /* |z| > 1: arb's continuation, which on the cut (1, Infinity) gives
             * the limit from below (the PolyLog convention). Without arb, the
             * Lerch/Erdelyi expansion, valid for s not a positive integer, z
             * off the cut and |Log z| < 2pi; otherwise stay symbolic. */
            double sre_d = mpfr_get_d(sc.re, LRND), sim_d = mpfr_get_d(sc.im, LRND);
            double zre_d = mpfr_get_d(Z.re, LRND),  zim_d = mpfr_get_d(Z.im, LRND);
            long sr = (long)floor(sre_d + 0.5);
            bool s_posint    = fabs(sim_d) < 1e-9 && sr >= 1 && fabs(sre_d - sr) < 1e-9;
            bool on_cut      = fabs(zim_d) < 1e-12 && zre_d > 1.0;

            mpfr_t lzmag; mpfr_init2(lzmag, wp);
            lcx Lz; lcx_init(&Lz, wp);
            lcx_log(&Lz, &Z, wp);
            lcx_abs(lzmag, &Lz);
            bool small_logz = mpfr_cmp_d(lzmag, 2.0 * M_PI - 1e-6) < 0;
            lcx_clear(&Lz);
            mpfr_clear(lzmag);

            /* Real z < -1 with real s, a: Phi is real-analytic along
             * (-Infinity, 1), so the continuation is real; drop the
             * working-precision imaginary residue. */
            out = lp_large_z_shifted(z, s, a, &Z, &sc, &ac, out_prec, wp,
                                     !s_posint && small_logz && !on_cut,
                                     real_only && zre_d < 0.0);
        }
    }
    lcx_clear(&Z); lcx_clear(&sc); lcx_clear(&ac); lcx_clear(&res);
    expr_free(zero);
    return out;
}
#endif /* USE_MPFR */

/* ------------------------------------------------------------------ */
/* Core dispatch                                                       */
/* ------------------------------------------------------------------ */

static Expr* lerchphi_core(Expr* z, Expr* s, Expr* a,
                           bool doubly_infinite, bool include_singular);

/* DoublyInfinite -> True:  Phi_DI(z,s,a) = Phi(z,s,a) + z^-1 Phi(1/z, s, 1-a).
 * The two single sums re-enter the builtin with default options. */
static Expr* lp_doubly_infinite(Expr* z, Expr* s, Expr* a, bool include_singular) {
    Expr* main = lerchphi_core(z, s, a, false, include_singular);
    if (!main) return NULL;                        /* one half symbolic -> stay symbolic */

    Expr* zinv = lp_pow(expr_copy(z), expr_new_integer(-1));        /* 1/z */
    Expr* oma  = expr_new_function(expr_new_symbol(SYM_Subtract),
                     (Expr*[]){ expr_new_integer(1), expr_copy(a) }, 2);  /* 1 - a */
    Expr* refl = expr_new_function(expr_new_symbol(SYM_LerchPhi),
                     (Expr*[]){ expr_copy(zinv), expr_copy(s), oma }, 3);
    Expr* tail = eval_and_free(lp_times(zinv, refl));
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                     (Expr*[]){ main, tail }, 2));
}

/* True if `e` is the integer v exactly, or an inexact real equal to it. */
static bool lp_value_is(const Expr* e, long v) {
    if (lp_is_int(e, v)) return true;
    if (e->type == EXPR_REAL) return e->data.real == (double)v;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return mpfr_cmp_si(e->data.mpfr, v) == 0;
#endif
    return false;
}

/* Numeric LerchPhi for a call with at least one inexact operand: the shared
 * double kernel sf_machine_lerchphi when all three are real machine leaves
 * (also the NDArray / Compile kernel, ~650x faster than the MPFR series; its
 * declines fall through), then the arbitrary-precision lp_numeric. NULL when
 * neither answers. The MPFR-free build keeps only the machine kernel. */
static Expr* lp_inexact_numeric(Expr* z, Expr* s, Expr* a, bool include_singular) {
    double zd, sd, ad, v;
    if (!include_singular &&
        lp_leaf_double(z, &zd) && lp_leaf_double(s, &sd) &&
        lp_leaf_double(a, &ad) && sf_machine_lerchphi(zd, sd, ad, &v))
        return expr_new_real(v);
#ifdef USE_MPFR
    return lp_numeric(z, s, a, include_singular);
#else
    (void)include_singular;
    return NULL;
#endif
}

/* Single-sum dispatch (DoublyInfinite already peeled off). */
static Expr* lerchphi_single(Expr* z, Expr* s, Expr* a, bool include_singular) {
    long m;
    bool inexact = lp_has_inexact(z) || lp_has_inexact(s) || lp_has_inexact(a);

#ifdef USE_MPFR
    /* A large a (r Re a past the precision target, r = |Log z|) goes to the
     * large-a expansion before anything else: it is exact to the last digit
     * there, where the closed forms below cancel catastrophically and the
     * series / arb take 10^2+ terms or decline. */
    if (inexact) {
        Expr* r = lp_large_a_numeric(z, s, a);
        if (r) return r;
    }
#endif

    /* An inexact call at exact z = -1 (any s), or at an exact positive integer
     * a: numerics first. The closed forms these would take -- 2^-s (Zeta[s,
     * a/2] - Zeta[s, (a+1)/2]), its digamma limit at s = 1, and z^-m
     * (PolyLog[s, z] - Sum_{j<m} z^j j^-s) -- subtract nearly equal numbers,
     * losing ~log10(a) and ~m log10(1/|z|) digits while still claiming them
     * all (LerchPhi[0.5`30, 2, 50] kept 15 correct digits of 30). They remain
     * the fallback when the numerics decline. */
    if (inexact && !include_singular &&
        (lp_value_is(z, -1) || (lp_exact_int(a, &m) && m >= 1))) {
        Expr* r = lp_inexact_numeric(z, s, a, include_singular);
        if (r) return r;
    }

    /* z = -1, s = 1 named inexactly: the alternating series converges to
     * the digamma form (psi((a+1)/2) - psi(a/2))/2 that the exact call
     * takes, where the generic two-Zeta form is Zeta[1., ..] - Zeta[1., ..]
     * = Indeterminate (LerchPhi#4 of the 2026-11 audit). */
    if (lp_value_is(z, -1) && lp_value_is(s, 1) && (lp_has_inexact(z) || lp_has_inexact(s))
        && !(lp_exact_int(a, &m) && m <= 0) && expr_is_numeric_quantity(a)) {
        Expr* one = expr_new_integer(1);
        Expr* r = lp_z_minus_one(one, a);
        expr_free(one);
        if (r) {
            long bits = numeric_min_inexact_bits(z);
            long b2 = numeric_min_inexact_bits(s);
            long b3 = numeric_min_inexact_bits(a);
            if (bits == 0 || (b2 != 0 && b2 < bits)) bits = b2;
            if (bits == 0 || (b3 != 0 && b3 < bits)) bits = b3;
            NumericSpec spec = numeric_machine_spec();
#ifdef USE_MPFR
            if (bits > 53) { spec.mode = NUMERIC_MODE_MPFR; spec.bits = bits; }
#endif
            Expr* nv = numericalize(r, spec);
            expr_free(r);
            if (nv) return nv;
        }
    }

    /* IncludeSingularTerm at a non-positive integer a -> the k = -a term blows
     * up (0^-s) for any s. */
    if (include_singular && lp_exact_int(a, &m) && m <= 0)
        return expr_new_symbol(SYM_ComplexInfinity);

    /* a non-positive integer (default convention drops the singular term):
     * Phi(z, s, -m) reduces onto PolyLog.  Checked before the z special cases
     * so that a = 0 wins over z = 0 (Phi(0, s, 0) = 0, not 0^-s). */
    if (lp_exact_int(a, &m) && m <= 0) {
        Expr* r = lp_nonpos_int_a(z, s, -m);
        if (r) return r;
    }

    /* a a negative non-integer rational, exact z and s: peel the K = ceil(-a)
     * terms with k + a < 0 -- each z^k |k + a|^-s under the symmetric
     * convention -- onto Phi(z, s, a + K), a + K in (0, 1):
     *   Phi(z, s, a) = Sum_{k<K} z^k |k + a|^-s + z^K Phi(z, s, a + K).
     * The closed forms below (z = -1's digamma / two-Zeta forms, the
     * s = -n rational function) are principal-power identities, valid only
     * for Re a > 0. Kept only when the shifted call reduces, so an irreducible
     * LerchPhi[z, s, -1/2] stays as written. z = 1 (Zeta[s, a]) and s = 0
     * (1/(1 - z), nothing excluded) need no shift. */
    {
        int64_t rn, rd;
        if (is_rational(a, &rn, &rd) && rd > 1 && rn < 0 && rn > -INT64_MAX &&
            !lp_has_inexact(z) && !lp_has_inexact(s) &&
            !lp_is_int(z, 1) && !lp_is_int(s, 0)) {
            int64_t K = (-rn + rd - 1) / rd;                 /* ceil(-a) */
            if (K <= LP_SHIFT_CAP) {
                Expr* ak = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                               (Expr*[]){ expr_copy(a), expr_new_integer(K) }, 2));
                Expr* sh = eval_and_free(expr_new_function(expr_new_symbol(SYM_LerchPhi),
                               (Expr*[]){ expr_copy(z), expr_copy(s), ak }, 3));
                if (sh && !lp_contains_head(sh, SYM_LerchPhi)) {
                    size_t nt = (size_t)K + 1;
                    Expr** parts = (Expr**)malloc(nt * sizeof(Expr*));
                    if (parts) {
                        for (int64_t k = 0; k < K; k++) {
                            /* |k + a| = -(rn + k rd)/rd > 0 */
                            Expr* mag = make_rational(-(rn + k * rd), rd);
                            Expr* t = lp_pow(mag, lp_neg_s(expr_copy(s)));
                            parts[k] = (k == 0) ? t
                                : lp_times(lp_pow(expr_copy(z), expr_new_integer(k)), t);
                        }
                        parts[K] = lp_times(lp_pow(expr_copy(z), expr_new_integer(K)), sh);
                        Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), parts, nt);
                        free(parts);
                        return eval_and_free(sum);
                    }
                }
                if (sh) expr_free(sh);
            }
        }
    }

    /* z = 0: a^-s. */
    if (lp_is_int(z, 0)) return lp_z_zero(s, a);

    /* s = 0: 1/(1 - z) (also handles z = 1 -> ComplexInfinity). */
    if (lp_is_int(s, 0)) return lp_s_zero(z);

    /* z = 1: Zeta[s, a] (kept ahead of the positive-integer-a reduction so the
     * clean Hurwitz form is preferred for z = 1). */
    if (lp_is_int(z, 1)) return lp_z_one(s, a);

    /* a positive integer: PolyLog reduction.  Ahead of z = -1 so that integer a
     * routes through PolyLog (e.g. Phi(-1, 1, 1) = Log[2]) instead of the
     * two-Zeta form, which is indeterminate at integer s. */
    if (lp_exact_int(a, &m) && m >= 1) {
        Expr* r = lp_pos_int_a(z, s, m);
        if (r) return r;
    }

    /* z = -1: 2^-s (Zeta[s,a/2] - Zeta[s,(a+1)/2]) (non-integer a). */
    if (lp_is_int(z, -1)) return lp_z_minus_one(s, a);

    /* s negative integer: rational function of z. */
    if (lp_exact_int(s, &m) && m < 0) {
        Expr* r = lp_neg_int_s(z, a, -m);
        if (r) return r;
    }

    /* Numeric: at least one inexact operand. */
    if (inexact) {
        Expr* out = lp_inexact_numeric(z, s, a, include_singular);
        if (out) return out;
    }

    return NULL; /* leave symbolic */
}

static Expr* lerchphi_core(Expr* z, Expr* s, Expr* a,
                           bool doubly_infinite, bool include_singular) {
    if (doubly_infinite) return lp_doubly_infinite(z, s, a, include_singular);
    return lerchphi_single(z, s, a, include_singular);
}

/* ------------------------------------------------------------------ */
/* Builtin entry point                                                */
/* ------------------------------------------------------------------ */

static Expr* lp_emit_argrx(size_t argc) {
    mth_message("LerchPhi", "argrx", "LerchPhi called with %zu argument%s; 3 arguments are expected.", argc, argc == 1 ? "" : "s");
    return NULL;
}

/* Thread sf_machine_lerchphi over a single NDArray argument (the other two are
 * machine-real scalars), mirroring whittaker_w_ndarray. Returns a packed result,
 * or NULL to let the caller delist: more than one array arg, an int64/bool/complex
 * buffer, a non-machine scalar, non-default options, or any declined element. */
static Expr* lerchphi_ndarray(const Expr* z, const Expr* s, const Expr* a,
                              bool doubly_infinite, bool include_singular) {
    if (doubly_infinite || include_singular) return NULL;
    const Expr* arg[3] = { z, s, a };
    int ai = -1, ncount = 0;
    for (int i = 0; i < 3; i++) if (is_ndarray(arg[i])) { ai = i; ncount++; }
    if (ncount != 1) return NULL;
    const Expr* nd = arg[ai];
    NDType dt = nd->data.ndarray.dtype;
    if (dt == NDT_INT64 || dt == NDT_BOOL || ndt_is_complex(dt)) return NULL;
    double sc[3] = { 0.0, 0.0, 0.0 };
    for (int i = 0; i < 3; i++)
        if (i != ai && !lp_leaf_double(arg[i], &sc[i])) return NULL;
    size_t n = ndarray_size(nd);
    void* out = malloc(ndt_elem_size(dt) * (n ? n : 1));
    if (!out) return NULL;
    bool ok = true;
    for (size_t k = 0; k < n && ok; k++) {
        double xr, xi, v = 0.0;
        ndt_get(nd->data.ndarray.data, k, dt, &xr, &xi);
        double zz = (ai == 0) ? xr : sc[0];
        double ss = (ai == 1) ? xr : sc[1];
        double aa = (ai == 2) ? xr : sc[2];
        ok = sf_machine_lerchphi(zz, ss, aa, &v);
        if (ok) ndt_set(out, k, dt, v, 0.0);
    }
    if (ok)
        return expr_new_ndarray_like(nd, nd->data.ndarray.rank,
                                     nd->data.ndarray.dims, out, dt);
    free(out);   /* a declined element -> caller delists for the accurate route */
    return NULL;
}

Expr* builtin_lerchphi(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr** args = res->data.function.args;

    if (argc < 3) return lp_emit_argrx(argc);

    /* Machine-precision call with default options: the raw-double kernels
     * shared with the NDArray / packed / Compile[] surfaces -- the real series
     * sf_machine_lerchphi, or sf_lerch_c for complex arguments. Ahead of the
     * exact special-value ladder so every surface computes the same way; a
     * decline (|z| >= 1, a <= 0, overflow) falls through unchanged. */
    if (argc == 3) {
        SFMachineArgs ma;
        if (sf_machine_scalar_args(res, &ma)) {
            if (ma.any_complex) {
                double vr, vi;
                if (sf_lerch_c(ma.re[0], ma.im[0], ma.re[1], ma.im[1],
                               ma.re[2], ma.im[2], &vr, &vi))
                    return sf_machine_complex_result(vr, vi);
            } else {
                double v;
                if (sf_machine_lerchphi(ma.re[0], ma.re[1], ma.re[2], &v))
                    return expr_new_real(v);
            }
        }
    }

    /* Trailing options: DoublyInfinite, IncludeSingularTerm (True/False),
     * with LerchPhi::nonopt / ::optx / ::opttf on a bad one. */
    bool flags[2] = { false, false };
    if (argc > 3) {
        const char* names[2] = { SYM_DoublyInfinite, SYM_IncludeSingularTerm };
        size_t npos;
        if (!options_parse_bools(res, "LerchPhi", 3, names, flags, 2, &npos)) return NULL;
        if (npos < 3) return lp_emit_argrx(npos);
    }
    bool doubly_infinite = flags[0], include_singular = flags[1];

    /* An NDArray (or packed buffer) in any slot: thread the double kernel over it
     * (fast path), else delist and re-evaluate so Listable threads each element
     * through the accurate scalar path -- never leave a visible NDArray inert. */
    if (is_ndarray(args[0]) || is_ndarray(args[1]) || is_ndarray(args[2])) {
        Expr* nd = lerchphi_ndarray(args[0], args[1], args[2],
                                    doubly_infinite, include_singular);
        if (nd) return nd;
        return ndarray_delist_and_reeval(res);
    }

    return lerchphi_core(args[0], args[1], args[2], doubly_infinite, include_singular);
}

/* ------------------------------------------------------------------ */
/* Registration                                                       */
/* ------------------------------------------------------------------ */

void lerchphi_init(void) {
    symtab_add_builtin("LerchPhi", builtin_lerchphi);
    symtab_get_def("LerchPhi")->attributes |=
        (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED);
    symtab_set_options("LerchPhi", expr_new_function(expr_new_symbol(SYM_List),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Rule),
                       (Expr*[]){ expr_new_symbol(SYM_DoublyInfinite),
                                  expr_new_symbol(SYM_False) }, 2),
                   expr_new_function(expr_new_symbol(SYM_Rule),
                       (Expr*[]){ expr_new_symbol(SYM_IncludeSingularTerm),
                                  expr_new_symbol(SYM_False) }, 2) }, 2));
    /* Docstring lives in info.c (info_init). */
}
