/* Mathilda — Rationalize implementation.
 *
 * Algorithm sketch
 * ----------------
 * The core of Rationalize is the classical "best rational approximation"
 * problem. Two flavours are needed:
 *
 *   (A) Rationalize[x, dx] — given a tolerance dx ≥ 0, find the rational
 *       p/q with the smallest q satisfying |p/q − x| ≤ dx.
 *
 *       This is solved by the Stern–Brocot / continued-fraction "simplest
 *       rational in interval" algorithm. We compute the continued fraction
 *       of x by repeatedly extracting integer parts of the lower and
 *       upper bound, descending until the integer parts diverge — at which
 *       point the smallest integer in the lower interval is the simplest
 *       rational. We use GMP throughout so denominators that exceed
 *       int64_t (achievable for very small dx, e.g. dx = 0) are handled.
 *
 *   (B) Rationalize[x] — no tolerance: walk the convergents of the
 *       continued-fraction expansion of x, returning the first p/q whose
 *       error satisfies |p/q − x| < 10^-4 / q^2 and agrees with x to all
 *       but its last 12 bits, below a noise bound on q (rz_default). If
 *       none qualifies, the caller is told (returns false) and leaves x.
 *
 * dx = 0 takes the first convergent within 2^-prec |x|
 * (rz_zero_convergent) — so `Rationalize[N[Pi], 0]` is 245850922/78256779
 * rather than the bit-exact 884279719003555/281474976710656.
 *
 * Threading
 * ---------
 * Rationalize maps over expression structure. The descent picks one of
 * two strategies per node:
 *   - Compound expressions that are themselves a NumericQ (e.g. Sqrt[2],
 *     Pi, Exp[Sqrt[2]]) are first numericalised via the existing N
 *     pipeline, then rationalised end-to-end. This is what makes
 *     `Rationalize[Exp[Sqrt[2]], 2^-12]` collapse to 218/53.
 *   - Otherwise the head and arguments are recursively rationalised
 *     and then re-evaluated, so e.g. `Rationalize[1.2 + 6.7 x]` becomes
 *     `6/5 + (67 x)/10` after Plus/Times re-canonicalise.
 *
 * In default mode (no dx) only inexact leaves (EXPR_REAL / EXPR_MPFR) get
 * converted. Exact numbers and symbolic atoms pass through. This matches
 * Mathematica: Rationalize[Pi] = Pi, Rationalize[3.14] = 157/50, ...
 *
 * Memory
 * ------
 * The core algorithm allocates / clears its own mpz_t scratch. The caller
 * owns the returned Expr from internal_rationalize_expr / builtin_*. The
 * builtin returns NULL when its input is malformed (caller retains the
 * res Expr); on a successful conversion it returns a fresh Expr and the
 * evaluator releases res itself — the builtin must not free res.
 */

#include "common.h"   /* common_numericalize_keep_exp */
#include "linkedlist.h"
#include "rationalize.h"

#include "arithmetic.h"
#include "attr.h"
#include "eval.h"
#include "numeric.h"
#include "symtab.h"
#include "sym_names.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------------
 *  Numeric extraction
 *
 *  Pull a `double` out of any concrete numeric Expr we know how to handle.
 *  Returns true on success.
 * ---------------------------------------------------------------------- */
static bool extract_double(const Expr* e, double* out) {
    if (!e || !out) return false;
    int64_t n, d;
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer;       return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint);     return true;
        case EXPR_REAL:    *out = e->data.real;                  return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        case EXPR_FUNCTION:
            if (is_rational((Expr*)e, &n, &d)) {
                *out = (double)n / (double)d;
                return true;
            }
            return false;
        default:
            return false;
    }
}

/* True iff `e` is an inexact numeric leaf (EXPR_REAL or EXPR_MPFR). */
static bool is_inexact_leaf(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    return false;
}

/* True iff `e` is one of the hold heads N already passes through unchanged. */
static bool is_hold_head_sym(const Expr* head) {
    if (!head || head->type != EXPR_SYMBOL) return false;
    const char* s = head->data.symbol.name;
    return s == SYM_Hold
        || s == SYM_HoldForm
        || s == SYM_HoldComplete
        || s == SYM_HoldPattern
        || s == SYM_Unevaluated;
}

/* True iff `e` would be considered a NumericQ — borrowed from core.c's
 * is_numeric_quantity but inlined here since that helper is file-static.
 * Recognises Integer/Real/BigInt, named constants, and NumericFunction
 * heads with all-numeric arguments. */
static bool is_numeric_quantity(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL || e->type == EXPR_BIGINT) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type == EXPR_SYMBOL) {
        const char* name = e->data.symbol.name;
        return name == SYM_Pi || name == SYM_E || name == SYM_I
            || name == SYM_EulerGamma || name == SYM_GoldenRatio
            || name == SYM_Catalan || name == SYM_Degree
            || name == SYM_GoldenAngle || name == SYM_Glaisher
            || name == SYM_Khinchin || name == SYM_MachinePrecision;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* head_name = e->data.function.head->data.symbol.name;
        if (head_name == SYM_Complex || head_name == SYM_Rational) {
            for (size_t i = 0; i < e->data.function.arg_count; i++) {
                if (!is_numeric_quantity(e->data.function.args[i])) return false;
            }
            return true;
        }
        SymbolDef* def = symtab_get_def(head_name);
        if (def && (def->attributes & ATTR_NUMERICFUNCTION)) {
            for (size_t i = 0; i < e->data.function.arg_count; i++) {
                if (!is_numeric_quantity(e->data.function.args[i])) return false;
            }
            return true;
        }
    }
    return false;
}

/* ------------------------------------------------------------------------
 *  Build an Expr from an mpz_t pair (n, d) representing n/d.
 *
 *  Promotes to BigInt when out of int64_t range; otherwise produces a
 *  plain Integer or Rational[n,d] via make_rational. Sign is normalised
 *  so the denominator is positive.
 * ---------------------------------------------------------------------- */
static Expr* expr_from_mpz_int(const mpz_t z) {
    int64_t v;
    /* Not mpz_fits_slong_p: `long` is 32 bits on LLP64 Windows. */
    if (expr_mpz_get_int64(z, &v)) return expr_new_integer(v);
    return expr_new_bigint_from_mpz(z);
}

static Expr* expr_from_mpz_rational(const mpz_t n, const mpz_t d) {
    /* Normalise sign so d > 0. */
    mpz_t nn, dd, g;
    mpz_init_set(nn, n);
    mpz_init_set(dd, d);
    if (mpz_sgn(dd) < 0) {
        mpz_neg(nn, nn);
        mpz_neg(dd, dd);
    }
    mpz_init(g);
    mpz_gcd(g, nn, dd);
    if (mpz_cmp_ui(g, 1) > 0) {
        mpz_divexact(nn, nn, g);
        mpz_divexact(dd, dd, g);
    }
    Expr* result;
    if (mpz_cmp_ui(dd, 1) == 0) {
        result = expr_from_mpz_int(nn);
    } else {
        Expr* n_expr = expr_from_mpz_int(nn);
        Expr* d_expr = expr_from_mpz_int(dd);
        Expr* args[2] = { n_expr, d_expr };
        result = expr_new_function(expr_new_symbol(SYM_Rational), args, 2);
    }
    mpz_clear(nn); mpz_clear(dd); mpz_clear(g);
    return result;
}

/* ------------------------------------------------------------------------
 *  The exact core.
 *
 *  Every mode works on the EXACT value of the number, in GMP rationals.
 *  A double or an MPFR value is a dyadic rational m 2^e, so nothing is lost
 *  by converting it, and nothing below ever rounds.  The earlier core ran
 *  its continued fractions in doubles, and that broke at both ends of the
 *  range and at every precision above machine:
 *
 *    - Rationalize[1.*^-300, 0] was 0 -- the fractional-part underflow
 *      guard (frac <= 1e-300) accepted the zeroth convergent 0/1 -- so
 *      Rationalize[1.*^300 + 1.*^-300 x, 0] dropped the x term;
 *    - Rationalize[1.*^20, 0] and Rationalize[1.*^300, 0] stayed inexact
 *      (a partial quotient above 1e18 aborted the walk);
 *    - Rationalize[N[Pi, 30], 0] was accurate to 1e-17 only (the MPFR value
 *      was read through a double), and Rationalize[N[Pi, 30], 10^-20] did
 *      not evaluate at all (a tolerance with a bignum denominator was not
 *      read);
 *    - Rationalize[10^30 + 1, 1/2] went through a double as well.
 *
 *  The precision of a leaf is its own: 53 bits for a machine real, the MPFR
 *  precision otherwise.
 * ---------------------------------------------------------------------- */

/* Simplest rational (smallest denominator) in the closed interval
 * [lo, hi], 0 < lo <= hi, by the continued-fraction descent: take the
 * integer part a of lo; stop at lo itself if it is an integer, or at a + 1
 * if that lies in the interval; otherwise recurse on (1/(hi-a), 1/(lo-a)).
 * The convergent recurrence accumulates the answer.  `lo` and `hi` are
 * clobbered. */
static void simplest_rational_between(mpq_t lo, mpq_t hi, mpz_t num, mpz_t den) {
    mpz_t a, h0, h1, k0, k1, t;
    mpz_inits(a, h0, h1, k0, k1, t, NULL);
    mpz_set_ui(h0, 0); mpz_set_ui(h1, 1);       /* h_{-2}, h_{-1} */
    mpz_set_ui(k0, 1); mpz_set_ui(k1, 0);       /* k_{-2}, k_{-1} */
    mpq_t q;
    mpq_init(q);
    for (;;) {
        mpz_fdiv_q(a, mpq_numref(lo), mpq_denref(lo));
        bool done = false;
        if (mpz_cmp_ui(mpq_denref(lo), 1) == 0) {
            done = true;                                   /* lo is an integer */
        } else {
            mpq_set_z(q, a);
            mpz_add_ui(mpq_numref(q), mpq_numref(q), 1);   /* q = a + 1 */
            if (mpq_cmp(q, hi) <= 0) { mpz_add_ui(a, a, 1); done = true; }
        }
        /* h = a h1 + h0, k = a k1 + k0 */
        mpz_mul(t, a, h1); mpz_add(t, t, h0); mpz_set(h0, h1); mpz_set(h1, t);
        mpz_mul(t, a, k1); mpz_add(t, t, k0); mpz_set(k0, k1); mpz_set(k1, t);
        if (done) break;
        mpq_set_z(q, a);
        mpq_sub(lo, lo, q);                        /* lo - a > 0 */
        mpq_sub(hi, hi, q);                        /* hi - a >= lo - a */
        mpq_inv(q, hi);
        mpq_inv(hi, lo);
        mpq_set(lo, q);
    }
    mpz_set(num, h1);
    mpz_set(den, k1);
    mpq_clear(q);
    mpz_clears(a, h0, h1, k0, k1, t, NULL);
}

/* The simplest rational with magnitude in [|x| - wlo, |x| + whi] (wlo, whi
 * >= 0), with the sign of x, into the initialised (num, den).  An interval
 * holding 0 answers 0. */
static void rz_simplest_around2(const mpq_t x, const mpq_t wlo, const mpq_t whi,
                                mpz_t num, mpz_t den) {
    mpq_t lo, hi;
    mpq_inits(lo, hi, NULL);
    mpq_abs(lo, x);
    mpq_set(hi, lo);
    mpq_sub(lo, lo, wlo);
    mpq_add(hi, hi, whi);
    if (mpq_sgn(lo) <= 0) {
        mpz_set_ui(num, 0);
        mpz_set_ui(den, 1);
    } else {
        simplest_rational_between(lo, hi, num, den);
        if (mpq_sgn(x) < 0) mpz_neg(num, num);
    }
    mpq_clears(lo, hi, NULL);
}

static void rz_simplest_around(const mpq_t x, const mpq_t w, mpz_t num, mpz_t den) {
    rz_simplest_around2(x, w, w, num, den);
}

/* log2 of a positive mpz, to double accuracy, at any magnitude. */
static double rz_log2_z(const mpz_t z) {
    long e;
    double d = mpz_get_d_2exp(&e, z);
    return log2(d) + (double)e;
}

/* Rationalize[x] with no tolerance: the first continued-fraction
 * convergent h/k of |x|, walked exactly, that passes all three of
 *   (1) |h/k - x| < 10^-4 / k^2           (the documented closeness test);
 *   (2) |h/k - x| < 2^(12 - prec) |x|     (agreement to all but the last
 *       12 bits of x: a rational that is merely close, e.g. 100/81 for
 *       1.23456789 or 1 for 1.0000001, is not what the digits of x say);
 *   (3) k^2 |x| <= 2^(prec - 15)          (the noise threshold: past it a
 *       convergent's "match" is an artefact of the last bits of x, so N[Pi]
 *       and 1.*^12 are left alone, while 1.*^11 becomes an integer).
 * The three constants were measured on the reference kernel, which agrees
 * with this rule on all 962 probes of the 2026-12 review (machine numbers at
 * 1 to 9 decimals and random doubles, magnitudes 1e-20 to 1e12, and MPFR
 * numbers at 20, 30 and 50 digits): the 2^-41 relative bound sits between
 * Rationalize[N[100/81 (1 + 4 10^-13)]] = 100/81 and the 5 10^-13 case that
 * stays a Real, and scales with the precision (2^-88 at 30 digits); the
 * integer boundary of (3) is |x| = 2^38 for a machine number.  The previous
 * rule, test (1) alone with k_max = sqrt(10^-4 / (eps |x|)) and the integer
 * convergent always eligible, answered 100/81, 1, 1/7 and 1000000000000
 * where the reference keeps 1.23456789, 1.0000001, 142857/1000000 and
 * 1.*^12.  A zero convergent never stands for a nonzero x
 * (Rationalize[0.000001] is not 0).  Returns false when no convergent
 * qualifies. */
#define RZ_LOG2_10 3.3219280948873626   /* log2(10) */

/* The precision of a leaf in (fractional) bits.  N[x, d] carries
 * ceil(d log2 10) bits, but its precision is d decimal digits, d log2 10
 * bits, and the thresholds are measured against that (at 20 digits the
 * default rule's relative bound is 2^-54.4, not 2^-55). */
static double rz_precision_bits(long prec) {
    if (prec != (long)DBL_MANT_DIG) {
        long dg = (long)floor((double)prec / RZ_LOG2_10 + 1e-9);
        if (dg >= 1 && numeric_width_precision_bits(numeric_digits_to_bits((double)dg)) == prec)
            return (double)dg * RZ_LOG2_10;
    }
    return (double)prec;
}

static bool rz_default(const mpq_t x, long prec, mpz_t num, mpz_t den) {
    if (mpq_sgn(x) == 0) { mpz_set_ui(num, 0); mpz_set_ui(den, 1); return true; }
    mpz_t A, B, a, r, h0, h1, k0, k1, t, u;
    mpz_inits(A, B, a, r, h0, h1, k0, k1, t, u, NULL);
    mpz_abs(A, mpq_numref(x));
    mpz_set(B, mpq_denref(x));
    mpz_t XA, XB;                                /* |x| = XA / XB, kept */
    mpz_init_set(XA, A);
    mpz_init_set(XB, B);
    const double precd = rz_precision_bits(prec);
    /* (3): log2 k <= (prec - 15 - log2 |x|) / 2 */
    const double log2_kmax = 0.5 * ((precd - 15.0)
                                    - (rz_log2_z(XA) - rz_log2_z(XB)));
    /* (2): 2^(12 - prec) as an exact dyadic: d 2^floor(prec-12) < k XA,
     * with the fractional part of the exponent folded in by comparing
     * d 2^shift against k XA 2^-frac in doubles only when it matters. */
    const long rel_shift = (long)floor(precd - 12.0);
    const double rel_frac = (precd - 12.0) - (double)rel_shift;   /* in [0, 1) */
    mpz_t d, w;
    mpz_inits(d, w, NULL);
    mpz_set_ui(h0, 0); mpz_set_ui(h1, 1);        /* h_{-2}, h_{-1} */
    mpz_set_ui(k0, 1); mpz_set_ui(k1, 0);        /* k_{-2}, k_{-1} */
    bool found = false;
    while (mpz_sgn(B) != 0) {
        mpz_fdiv_qr(a, r, A, B);                 /* A/B = a + r/B */
        mpz_mul(t, a, h1); mpz_add(t, t, h0); mpz_set(h0, h1); mpz_set(h1, t);
        mpz_mul(t, a, k1); mpz_add(t, t, k0); mpz_set(k0, k1); mpz_set(k1, t);
        if (rz_log2_z(k1) > log2_kmax) break;    /* k only grows from here */
        if (mpz_sgn(h1) > 0) {
            /* d = |h XB - k XA|, so |h/k - x| = d / (k XB) */
            mpz_mul(d, h1, XB);
            mpz_mul(u, k1, XA);
            mpz_sub(d, d, u);
            mpz_abs(d, d);
            /* (1) |h/k - x| < 1/(10^4 k^2)  <=>  d k 10^4 < XB */
            mpz_mul(t, d, k1);
            mpz_mul_ui(t, t, 10000);
            /* (2) |h/k - x| < 2^(12-prec) XA/XB  <=>  d 2^(prec-12) < k XA */
            mpz_mul(w, k1, XA);
            if (rel_shift >= 0) mpz_mul_2exp(u, d, (mp_bitcnt_t)rel_shift);
            else { mpz_set(u, d); mpz_mul_2exp(w, w, (mp_bitcnt_t)(-rel_shift)); }
            bool rel_ok = (rel_frac == 0.0 || mpz_sgn(u) == 0)
                              ? mpz_cmp(u, w) < 0
                              : rz_log2_z(u) + rel_frac < rz_log2_z(w);
            if (mpz_cmp(t, XB) < 0 && rel_ok) { found = true; break; }
        }
        mpz_set(A, B);
        mpz_set(B, r);
    }
    if (found) {
        mpz_set(num, h1);
        if (mpq_sgn(x) < 0) mpz_neg(num, num);
        mpz_set(den, k1);
    }
    mpz_clears(A, B, a, r, h0, h1, k0, k1, t, u, XA, XB, d, w, NULL);
    return found;
}

/* One number, exactly: its value `x`, and for an inexact one its precision
 * in bits and the exponents of the gaps to its neighbours: the next larger
 * magnitude is 2^ulp_e away, the next smaller 2^ulp_lo_e (half as far when
 * |x| is a power of two, except among the subnormals, whose spacing is
 * fixed).  Exact numbers (Integer, BigInt, Rational with any size of parts)
 * report prec = 0.  False for anything that is not a finite number. */
static bool rz_number2(const Expr* e, mpq_t x, long* prec, long* ulp_e, long* ulp_lo_e) {
    long dummy;
    if (!ulp_lo_e) ulp_lo_e = &dummy;
    *prec = 0;
    *ulp_e = 0;
    *ulp_lo_e = 0;
    switch (e->type) {
        case EXPR_INTEGER: mth_mpq_set_i64(x, e->data.integer, 1UL); return true;
        case EXPR_BIGINT:  mpq_set_z(x, e->data.bigint);              return true;
        case EXPR_REAL: {
            double v = e->data.real;
            if (!isfinite(v)) return false;
            mpq_set_d(x, v);                       /* exact */
            int E = 0;
            if (v != 0.0) (void)frexp(v, &E);      /* |v| = f 2^E, f in [1/2, 1) */
            const long umin = DBL_MIN_EXP - DBL_MANT_DIG;   /* subnormal spacing */
            long ue = (long)E - DBL_MANT_DIG;
            if (ue < umin) ue = umin;
            long le = ue;
            if (v != 0.0 && fabs(v) == ldexp(1.0, E - 1) && ue - 1 >= umin) le = ue - 1;
            *prec = DBL_MANT_DIG;
            *ulp_e = ue;
            *ulp_lo_e = le;
            return true;
        }
#ifdef USE_MPFR
        case EXPR_MPFR: {
            mpfr_srcptr v = e->data.mpfr;
            if (!mpfr_number_p(v)) return false;
            /* the precision (rz_default's noise threshold), not the width:
             * the guard bits below it are not digits (numeric.h) */
            *prec = numeric_width_precision_bits((long)mpfr_get_prec(v));
            if (mpfr_zero_p(v)) { mpq_set_ui(x, 0, 1); return true; }
            mpz_t m;
            mpz_init(m);
            mpfr_exp_t ex = mpfr_get_z_2exp(m, v);   /* v = m 2^ex, m has prec bits */
            mpz_abs(m, m);
            *ulp_lo_e = (mpz_popcount(m) == 1) ? (long)ex - 1 : (long)ex;
            if (mpfr_sgn(v) < 0) mpz_neg(m, m);
            mpq_set_z(x, m);
            if (ex >= 0) mpq_mul_2exp(x, x, (mp_bitcnt_t)ex);
            else         mpq_div_2exp(x, x, (mp_bitcnt_t)(-ex));
            mpz_clear(m);
            *ulp_e = (long)ex;
            return true;
        }
#endif
        case EXPR_FUNCTION:
            if (is_rational_like(e)) {
                mpz_t n, d;
                mpz_inits(n, d, NULL);
                expr_to_mpz(e->data.function.args[0], n);
                expr_to_mpz(e->data.function.args[1], d);
                bool ok = mpz_sgn(d) != 0;
                if (ok) {
                    mpz_set(mpq_numref(x), n);
                    mpz_set(mpq_denref(x), d);
                    mpq_canonicalize(x);
                }
                mpz_clears(n, d, NULL);
                return ok;
            }
            return false;
        default:
            return false;
    }
}

static bool rz_number(const Expr* e, mpq_t x, long* prec, long* ulp_e) {
    return rz_number2(e, x, prec, ulp_e, NULL);
}

/* Rationalize[x, 0]: the first continued-fraction convergent h/k of x,
 * walked exactly, with |h/k - x| < 2^-prec |x|.  The reference answers a
 * convergent of the binary value every time (912 machine and 98 MPFR probes
 * in the 2026-12 review), and this bound reproduces 96% of its machine
 * answers and 94 of the 98 MPFR ones: Rationalize[1.000000001, 0] =
 * 999999918/999999917, Rationalize[N[E], 0] = 325368125/119696244.  The
 * remaining cases differ in which of two neighbouring convergents, both
 * within an ulp, is taken; no tolerance on the error alone separates them.
 * The rule this replaces -- the simplest rational strictly inside the
 * rounding interval -- returned an intermediate fraction (999999808/
 * 999999807) in a third of the probes. */
static bool rz_zero_convergent(const mpq_t x, long prec, mpz_t num, mpz_t den) {
    const double precd = rz_precision_bits(prec);
    mpz_t A, B, a, r, h0, h1, k0, k1, t, d, w, XA, XB;
    mpz_inits(A, B, a, r, h0, h1, k0, k1, t, d, w, XA, XB, NULL);
    mpz_abs(A, mpq_numref(x));
    mpz_set(B, mpq_denref(x));
    mpz_set(XA, A);                              /* |x| = XA / XB, kept */
    mpz_set(XB, B);
    mpz_set_ui(h0, 0); mpz_set_ui(h1, 1);        /* h_{-2}, h_{-1} */
    mpz_set_ui(k0, 1); mpz_set_ui(k1, 0);        /* k_{-2}, k_{-1} */
    while (mpz_sgn(B) != 0) {
        mpz_fdiv_qr(a, r, A, B);                 /* A/B = a + r/B */
        mpz_mul(t, a, h1); mpz_add(t, t, h0); mpz_set(h0, h1); mpz_set(h1, t);
        mpz_mul(t, a, k1); mpz_add(t, t, k0); mpz_set(k0, k1); mpz_set(k1, t);
        /* |h/k - x| = d / (k XB) < 2^-prec XA / XB  <=>  d 2^prec < k XA */
        mpz_mul(d, h1, XB);
        mpz_mul(w, k1, XA);
        mpz_sub(d, d, w);
        mpz_abs(d, d);
        if (mpz_sgn(d) == 0 || rz_log2_z(d) + precd < rz_log2_z(w)) break;
        mpz_set(A, B);
        mpz_set(B, r);
    }
    mpz_set(num, h1);                            /* the last convergent is x */
    if (mpq_sgn(x) < 0) mpz_neg(num, num);
    mpz_set(den, k1);
    mpz_clears(A, B, a, r, h0, h1, k0, k1, t, d, w, XA, XB, NULL);
    return true;
}

/* The rationalised value of the number `x` (precision `prec`, ulp 2^ulp_e;
 * prec == 0 for an exact one) into the initialised (num, den), in `mode`
 * with tolerance `dx` (TOLERANCE only).  False only in DEFAULT mode, when
 * no convergent qualifies and the caller keeps the leaf. */
static bool rz_core(const mpq_t x, long prec, long ulp_e,
                    RationalizeMode mode, const mpq_t dx, mpz_t num, mpz_t den) {
    if (mode == RATIONALIZE_TOLERANCE) {
        rz_simplest_around(x, dx, num, den);
        return true;
    }
    /* No tolerance: the convergent rule decides even an integer-valued x
     * (Rationalize[1.*^11] = 100000000000, Rationalize[1.*^16] stays). */
    if (mode == RATIONALIZE_DEFAULT && prec != 0 && mpq_sgn(x) != 0)
        return rz_default(x, prec, num, den);
    /* An exact number is already rational; so is an inexact one whose ulp
     * is at least 1 (every such value is an integer, held exactly). */
    if (prec == 0 || ulp_e >= 0 || mpq_sgn(x) == 0) {
        mpz_set(num, mpq_numref(x));
        mpz_set(den, mpq_denref(x));
        return true;
    }
    return rz_zero_convergent(x, prec, num, den);
}

/* ------------------------------------------------------------------------
 *  Public core: one double.
 * ---------------------------------------------------------------------- */
bool internal_rationalize_double(double x, double dx, RationalizeMode mode,
                                 mpz_t out_n, mpz_t out_d) {
    if (!isfinite(x)) return false;
    if (mode == RATIONALIZE_TOLERANCE && !isfinite(dx)) return false;
    Expr leaf;
    memset(&leaf, 0, sizeof leaf);
    leaf.type = EXPR_REAL;
    leaf.data.real = x;
    mpq_t q, w;
    mpq_inits(q, w, NULL);
    long prec, ulp_e;
    (void)rz_number2(&leaf, q, &prec, &ulp_e, NULL);
    mpq_set_d(w, fabs(dx));
    mpz_init(out_n);
    mpz_init(out_d);
    bool ok = rz_core(q, prec, ulp_e, mode, w, out_n, out_d);
    if (!ok) { mpz_clear(out_n); mpz_clear(out_d); }
    mpq_clears(q, w, NULL);
    return ok;
}

/* ------------------------------------------------------------------------
 *  Expression-level threading.
 * ---------------------------------------------------------------------- */

/* Convert a numeric leaf to its rationalised form. On success returns a
 * fresh Expr (Integer or Rational[n,d]); on failure returns NULL meaning
 * "leave the leaf as-is".  In DEFAULT mode an exact number is returned
 * unchanged; in ZERO mode too (it is its own exact value). */
static Expr* rationalize_number_leaf(const Expr* e, const mpq_t dx, RationalizeMode mode) {
    if (mode != RATIONALIZE_TOLERANCE && !is_inexact_leaf(e)) {
        return expr_copy((Expr*)e);
    }
    mpq_t x;
    mpq_init(x);
    long prec, ulp_e;
    if (!rz_number2(e, x, &prec, &ulp_e, NULL)) { mpq_clear(x); return NULL; }
    mpz_t n, d;
    mpz_inits(n, d, NULL);
    Expr* out = NULL;
    if (rz_core(x, prec, ulp_e, mode, dx, n, d)) out = expr_from_mpz_rational(n, d);
    mpz_clears(n, d, NULL);
    mpq_clear(x);
    return out;
}

/* Rationalise a numeric quantity (NumericQ) end-to-end: numericalise it,
 * then rationalise the number.  Used in tolerance / zero modes when the
 * subexpression is provably numeric (e.g. Sqrt[2], Exp[Sqrt[2]], Pi).
 * Machine precision unless the tolerance is finer than a double resolves:
 * Rationalize[Sqrt[2], 10^-30] numericalises at enough bits that the
 * answer is within 10^-30 of Sqrt[2] itself, not of N[Sqrt[2]]. */
static Expr* rationalize_numeric_quantity(const Expr* e, const mpq_t dx,
                                          RationalizeMode mode) {
    Expr* n_expr = numericalize(e, numeric_machine_spec());
    if (!n_expr) return NULL;
#ifdef USE_MPFR
    if (mode == RATIONALIZE_TOLERANCE && mpq_sgn(dx) > 0) {
        double mag = 1.0;                          /* |x| at machine precision */
        Expr *re0, *im0;
        double v;
        if (is_complex(n_expr, &re0, &im0)) {
            double a = 0, b = 0;
            if (extract_double(re0, &a) && extract_double(im0, &b)) mag = fmax(fabs(a), fabs(b));
        } else if (extract_double(n_expr, &v)) {
            mag = fabs(v);
        }
        if (!(mag >= 1.0) || !isfinite(mag)) mag = 1.0;
        double log2_dx = rz_log2_z(mpq_numref(dx)) - rz_log2_z(mpq_denref(dx));
        double need = log2(mag) - log2_dx + 16.0;  /* bits to resolve dx, with margin */
        if (need > (double)DBL_MANT_DIG && need < 1.0e7) {
            NumericSpec spec;
            spec.mode = NUMERIC_MODE_MPFR;
            spec.bits = (long)ceil(need);
            Expr* hp = numericalize(e, spec);
            if (hp) { expr_free(n_expr); n_expr = hp; }
        }
    }
#endif

    /* If numericalisation produced a Complex with real components,
     * rationalise both parts. */
    Expr *re_part, *im_part;
    if (is_complex(n_expr, &re_part, &im_part)) {
        Expr* nre = rationalize_number_leaf(re_part, dx, mode);
        Expr* nim = rationalize_number_leaf(im_part, dx, mode);
        if (!nre) nre = expr_copy(re_part);
        if (!nim) nim = expr_copy(im_part);
        Expr* r = make_complex(nre, nim);
        expr_free(n_expr);
        /* make_complex returns Complex[re, im]; let the evaluator simplify
         * (it strips the wrapper when im == 0 etc.). */
        return eval_and_free(r);
    }

    /* Plain numeric leaf path. */
    Expr* leaf = rationalize_number_leaf(n_expr, dx, mode);
    if (leaf) {
        expr_free(n_expr);
        return leaf;
    }
    /* Not a finite number (an overflowed or Indeterminate value): keep
     * the original. */
    expr_free(n_expr);
    return expr_copy((Expr*)e);
}

typedef struct { const __mpq_struct* dx; RationalizeMode mode; } RzLLCtx;
static Expr* rationalize_walk(const Expr* e, const mpq_t dx, RationalizeMode mode);
/* ll_walk adapter: Rationalize of one LinkedList element. */
static Expr* rationalize_ll_elem(const Expr* el, void* ctx) {
    const RzLLCtx* c = (const RzLLCtx*)ctx;
    return rationalize_walk(el, c->dx, c->mode);
}

static Expr* rationalize_walk(const Expr* e, const mpq_t dx, RationalizeMode mode) {
    if (!e) return NULL;

    /* A LinkedList is the List of its elements: walked element by element
     * into a new LinkedList (the list itself when nothing changes). */
    if (e->type == EXPR_LINKEDLIST) {
        RzLLCtx c = { dx, mode };
        return ll_walk(e, rationalize_ll_elem, &c);
    }

    /* Numeric leaves: handle directly. */
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT
        || e->type == EXPR_REAL
#ifdef USE_MPFR
        || e->type == EXPR_MPFR
#endif
        ) {
        Expr* r = rationalize_number_leaf(e, dx, mode);
        return r ? r : expr_copy((Expr*)e);
    }

    /* Symbols (Pi, x, etc.) — pass through in default mode; in
     * tolerance / zero modes, named numeric constants are converted. */
    if (e->type == EXPR_SYMBOL) {
        if (mode != RATIONALIZE_DEFAULT && is_numeric_quantity(e)) {
            return rationalize_numeric_quantity(e, dx, mode);
        }
        return expr_copy((Expr*)e);
    }

    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);

    /* Rational[n, d] (either part a bignum) — a number in its own right:
     * unchanged unless a tolerance asks for a simpler one. */
    if (is_rational_like(e)) {
        Expr* r = rationalize_number_leaf(e, dx, mode);
        return r ? r : expr_copy((Expr*)e);
    }

    /* Complex[re, im] — recurse componentwise. This handles the
     * `Rationalize[N[Pi + 33/211 E I], 0]` case directly since that
     * evaluates to Complex[N[Pi], N[33 E / 211]]. */
    Expr *re_arg, *im_arg;
    if (is_complex((Expr*)e, &re_arg, &im_arg)) {
        Expr* nre = rationalize_walk(re_arg, dx, mode);
        Expr* nim = rationalize_walk(im_arg, dx, mode);
        Expr* c = make_complex(nre, nim);
        return eval_and_free(c);
    }

    /* Hold-form heads pass through. */
    if (is_hold_head_sym(e->data.function.head)) {
        return expr_copy((Expr*)e);
    }

    /* In tolerance / zero modes, fully-numeric subexpressions get
     * numericalised and rationalised as a unit. This is what makes
     * Rationalize[Sqrt[2], 0.01] → 99/70 work. */
    if (mode != RATIONALIZE_DEFAULT && is_numeric_quantity(e)) {
        return rationalize_numeric_quantity(e, dx, mode);
    }

    /* General compound: rebuild with each part rationalised, then
     * re-evaluate so Plus/Times can re-canonicalise. */
    const size_t n = e->data.function.arg_count;
    Expr* new_head = rationalize_walk(e->data.function.head, dx, mode);
    Expr** new_args = NULL;
    if (n > 0) {
        new_args = (Expr**)malloc(sizeof(Expr*) * n);
        if (!new_args) {
            expr_free(new_head);
            return expr_copy((Expr*)e);
        }
        for (size_t i = 0; i < n; i++) {
            new_args[i] = rationalize_walk(e->data.function.args[i], dx, mode);
        }
    }
    Expr* rebuilt = expr_new_function(new_head, new_args, n);
    free(new_args);
    return eval_and_free(rebuilt);
}

Expr* internal_rationalize_expr(const Expr* e, double dx, RationalizeMode mode) {
    if (!e) return NULL;
    mpq_t w;
    mpq_init(w);
    if (isfinite(dx)) mpq_set_d(w, fabs(dx));
    Expr* r = rationalize_walk(e, w, mode);
    mpq_clear(w);
    return r;
}

/* ------------------------------------------------------------------------
 *  Builtin entry point.
 * ---------------------------------------------------------------------- */
Expr* builtin_rationalize(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    const size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;

    Expr* x = res->data.function.args[0];

    /* Ownership: the evaluator frees `res` after a non-NULL return
     * (see eval.c, the builtin-dispatch site). We must not free it
     * ourselves. Returning NULL keeps `res` alive and unevaluated. */
    if (argc == 1) {
        return internal_rationalize_expr(x, 0.0, RATIONALIZE_DEFAULT);
    }

    /* The tolerance, exactly: 10^-20 (a bignum denominator) or N[10^-40, 50]
     * are read as given, not through a double. */
    mpq_t dx;
    mpq_init(dx);
    long prec, ulp_e;
    if (!rz_number(res->data.function.args[1], dx, &prec, &ulp_e) || mpq_sgn(dx) < 0) {
        /* Non-numeric or negative tolerance — leave unevaluated. */
        mpq_clear(dx);
        return NULL;
    }
    RationalizeMode mode = (mpq_sgn(dx) == 0) ? RATIONALIZE_ZERO : RATIONALIZE_TOLERANCE;
    Expr* r = rationalize_walk(x, dx, mode);
    mpq_clear(dx);
    return r;
}

/* ------------------------------------------------------------------------
 *  Helpers exposed to other modules.
 *
 *  The exact-only symbolic functions (PolynomialGCD, PolynomialLCM,
 *  Together, Cancel, Apart, Factor, FactorSquareFree, Simplify, Series,
 *  Limit, …) cannot reason about EXPR_REAL / EXPR_MPFR coefficients —
 *  their algorithms assume rational arithmetic. The standard fix in a
 *  Mathematica-style CAS is "force-rationalize on the way in,
 *  numericalize on the way out": treat 1.5 as 3/2 internally so the
 *  algebraic algorithms work, then re-numericalize the result so the
 *  caller still observes an approximate-in / approximate-out
 *  signature.
 *
 *  These three helpers package that pattern.
 * ---------------------------------------------------------------------- */

bool internal_contains_inexact(const Expr* e) {
    if (!e) return false;
    if (is_inexact_leaf(e)) return true;
    if (e->type == EXPR_LINKEDLIST) {
        /* the List of its elements: a machine-real/complex list is inexact,
         * a machine-integer one exact, a boxed one as its elements are */
        const LinkedList* ll = e->data.llist;
        LLKind k = ll_kind(ll);
        if (k == LL_REAL || k == LL_CPLX) return true;
        if (k != LL_BOXED) return false;
        for (int64_t i = 0, n = ll_length(ll); i < n; i++)
            if (internal_contains_inexact(ll_peek_boxed(ll, i))) return true;
        return false;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (internal_contains_inexact(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (internal_contains_inexact(e->data.function.args[i])) return true;
    }
    return false;
}

bool internal_args_contain_inexact(const Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < res->data.function.arg_count; i++) {
        if (internal_contains_inexact(res->data.function.args[i])) return true;
    }
    return false;
}

/* Force-rationalise a single inexact leaf.
 *
 * Common to all modes: we always try `RATIONALIZE_DEFAULT` first (the
 * relaxed convergent-bound algorithm) so a clean rational like `1.5`
 * recovers as `3/2` rather than its bit-exact double form, and `1/9.`
 * recovers as `1/9`.  The mode parameter only affects the *fallback*
 * for cases where no convergent meets the c/q² bound (typically honest
 * transcendentals like N[Pi]):
 *
 *   bits == 0           -- legacy default.  Fall back to RATIONALIZE_ZERO
 *                          (½-ulp at the input's double precision).  The
 *                          resulting rational round-trips exactly through
 *                          double.
 *
 *   1 ≤ bits < 52       -- sub-machine precision (only seen when the
 *                          caller has an MPFR leaf with explicit low
 *                          precision).  Fall back to RATIONALIZE_TOLERANCE
 *                          with dx = 2^(-bits): the smallest-denominator
 *                          rational in [x - 2^(-bits), x + 2^(-bits)].
 *                          This is no tighter than the requested precision,
 *                          giving short denominators when the caller
 *                          accepts a coarse approximation.
 *
 *   bits ≥ 52           -- at or above machine precision.  TOLERANCE with
 *                          dx ≤ ulp(x) loses precision in the interval
 *                          arithmetic, so we use
 *                          the same RATIONALIZE_ZERO fallback as the
 *                          legacy path.  The output is bit-exact at
 *                          double precision; if the caller wants more
 *                          precision than that, they will recover it
 *                          when numericalising the eventual result at
 *                          MPFR. */
#ifdef USE_MPFR
/* An MPFR leaf made exact at `bits` of precision (its own, if lower): the
 * simplest rational within a quarter unit in the last place, so it rounds
 * back to the same value, and short when the value is (2.`30 -> 2,
 * 0.1`30 -> 1/10).  Going through a double, as the machine path does, threw
 * away every digit past the 16th -- Factor[N[Pi, 50] x + 1] came back as
 * 245850922/78256779 (issue #124). */
static Expr* force_rationalize_mpfr(const Expr* e, long bits) {
    mpfr_srcptr x = e->data.mpfr;
    if (!mpfr_number_p(x)) return expr_copy((Expr*)e);
    if (mpfr_zero_p(x)) return expr_new_integer(0);
    long p = (long)mpfr_get_prec(x);
    long s = (bits > 0 && bits < p) ? p - bits : 0;   /* coarser than its own */
    mpz_t m, num, den;
    mpz_inits(m, num, den, NULL);
    mpfr_exp_t ex = mpfr_get_z_2exp(m, x);           /* x = m 2^ex exactly */
    int sign = mpz_sgn(m);
    mpz_abs(m, m);
    /* [lo, hi] = (4m -+ 2^s) 2^(ex-2) */
    mpq_t lo, hi;
    mpq_inits(lo, hi, NULL);
    mpz_mul_2exp(m, m, 2);
    mpz_t w;
    mpz_init_set_ui(w, 1);
    mpz_mul_2exp(w, w, (mp_bitcnt_t)s);
    mpz_sub(mpq_numref(lo), m, w);
    mpz_add(mpq_numref(hi), m, w);
    mpz_clear(w);
    long sh = (long)ex - 2;
    mpz_set_ui(mpq_denref(lo), 1);
    mpz_set_ui(mpq_denref(hi), 1);
    if (sh >= 0) {
        mpz_mul_2exp(mpq_numref(lo), mpq_numref(lo), (mp_bitcnt_t)sh);
        mpz_mul_2exp(mpq_numref(hi), mpq_numref(hi), (mp_bitcnt_t)sh);
    } else {
        mpz_mul_2exp(mpq_denref(lo), mpq_denref(lo), (mp_bitcnt_t)(-sh));
        mpz_mul_2exp(mpq_denref(hi), mpq_denref(hi), (mp_bitcnt_t)(-sh));
    }
    mpq_canonicalize(lo);
    mpq_canonicalize(hi);
    Expr* out;
    if (mpq_sgn(lo) <= 0) {
        out = expr_new_integer(0);                   /* the interval holds 0 */
    } else {
        simplest_rational_between(lo, hi, num, den);
        if (sign < 0) mpz_neg(num, num);
        out = expr_from_mpz_rational(num, den);
    }
    mpq_clears(lo, hi, NULL);
    mpz_clears(m, num, den, NULL);
    return out;
}
#endif

static Expr* force_rationalize_leaf(const Expr* e, long bits) {
    if (!is_inexact_leaf(e)) return expr_copy((Expr*)e);
#ifdef USE_MPFR
    /* An arbitrary-precision leaf asked for more than a double holds. */
    if (e->type == EXPR_MPFR && bits > 53) return force_rationalize_mpfr(e, bits);
#endif

    double xv;
    if (!extract_double(e, &xv)) return expr_copy((Expr*)e);

    mpz_t n, d;
    bool ok = internal_rationalize_double(xv, 0.0, RATIONALIZE_DEFAULT, n, d);
    if (!ok) {
        if (bits > 0 && bits < 52) {
            double dx = ldexp(1.0, -bits);
            ok = internal_rationalize_double(xv, dx, RATIONALIZE_TOLERANCE, n, d);
        } else {
            ok = internal_rationalize_double(xv, 0.0, RATIONALIZE_ZERO, n, d);
        }
    }
    if (!ok && isfinite(xv) && fabs(xv) >= 9007199254740992.0) {
        /* |x| >= 2^53: every such double is an integer, so it converts
         * exactly.  Returning the Real unchanged sent the round-trip
         * callers (Factor, Together, ...) back into themselves forever. */
        mpz_init(n); mpz_init_set_ui(d, 1);
        mpz_set_d(n, xv);
        ok = true;
    }
    if (!ok) return expr_copy((Expr*)e);

    Expr* out = expr_from_mpz_rational(n, d);
    mpz_clear(n); mpz_clear(d);
    return out;
}

static Expr* force_rationalize_ll_elem(const Expr* el, void* ctx) {
    return internal_force_rationalize_bits(el, *(const long*)ctx);
}

Expr* internal_force_rationalize_bits(const Expr* e, long bits) {
    if (!e) return NULL;

    /* A LinkedList: its elements, rationalised into a new LinkedList. */
    if (e->type == EXPR_LINKEDLIST) {
        Expr* r = ll_walk(e, force_rationalize_ll_elem, &bits);
        return r ? r : expr_copy((Expr*)e);
    }

    /* Inexact numeric leaves get the "lenient → bit-exact" treatment
     * (bits == 0) or the precision-respecting interval search (bits > 0). */
    if (is_inexact_leaf(e)) {
        return force_rationalize_leaf(e, bits);
    }

    /* Exact atoms pass through. Notably, named constants (Pi, E, ...) are
     * NOT rationalised — keeping them symbolic preserves the algebraic
     * power of the downstream pass and matches how a user would expect
     * Cancel[Pi/x + 1.5] to behave. */
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT
        || e->type == EXPR_SYMBOL || e->type == EXPR_STRING) {
        return expr_copy((Expr*)e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);

    int64_t rn, rd;
    if (is_rational((Expr*)e, &rn, &rd)) return expr_copy((Expr*)e);

    /* Complex[re, im] — rationalise components, normalise via make_complex. */
    Expr *re_arg, *im_arg;
    if (is_complex((Expr*)e, &re_arg, &im_arg)) {
        Expr* nre = internal_force_rationalize_bits(re_arg, bits);
        Expr* nim = internal_force_rationalize_bits(im_arg, bits);
        Expr* c = make_complex(nre, nim);
        return eval_and_free(c);
    }

    /* Hold-forms pass through unchanged. */
    if (is_hold_head_sym(e->data.function.head)) {
        return expr_copy((Expr*)e);
    }

    /* General compound: recurse into head and args, rebuild, re-evaluate
     * so Plus/Times/Power can re-canonicalise. */
    const size_t n = e->data.function.arg_count;
    Expr* new_head = internal_force_rationalize_bits(e->data.function.head, bits);
    Expr** new_args = NULL;
    if (n > 0) {
        new_args = (Expr**)malloc(sizeof(Expr*) * n);
        if (!new_args) {
            expr_free(new_head);
            return expr_copy((Expr*)e);
        }
        for (size_t i = 0; i < n; i++) {
            new_args[i] = internal_force_rationalize_bits(e->data.function.args[i], bits);
        }
    }
    Expr* rebuilt = expr_new_function(new_head, new_args, n);
    free(new_args);
    return eval_and_free(rebuilt);
}

/* SetPrecision[x, Infinity] / SetAccuracy[x, Infinity]: every approximate
 * number in e replaced by its exact value (a machine or MPFR number IS a
 * dyadic rational m 2^e, so this rounds nothing): 0.1 ->
 * 3602879701896397/36028797018963968.  Exact numbers and symbolic constants
 * (Pi stays Pi) are untouched, held forms are not entered (as SetPrecision's
 * other forms), and the rebuilt expression is re-evaluated so Plus / Times /
 * Complex re-canonicalise. */
Expr* internal_exact_value(const Expr* e) {
    if (!e) return NULL;
    if (is_inexact_leaf(e)) {
        mpq_t x;
        mpq_init(x);
        long prec, ulp_e;
        Expr* out;
        if (rz_number(e, x, &prec, &ulp_e)) out = expr_from_mpz_rational(mpq_numref(x), mpq_denref(x));
        else out = expr_copy((Expr*)e);            /* not finite: unchanged */
        mpq_clear(x);
        return out;
    }
    if (e->type != EXPR_FUNCTION || is_rational_like(e) ||
        is_hold_head_sym(e->data.function.head))
        return expr_copy((Expr*)e);
    const size_t n = e->data.function.arg_count;
    Expr* new_head = internal_exact_value(e->data.function.head);
    Expr** new_args = NULL;
    if (n > 0) {
        new_args = (Expr**)malloc(sizeof(Expr*) * n);
        if (!new_args) { expr_free(new_head); return expr_copy((Expr*)e); }
        for (size_t i = 0; i < n; i++) new_args[i] = internal_exact_value(e->data.function.args[i]);
    }
    Expr* rebuilt = expr_new_function(new_head, new_args, n);
    free(new_args);
    return eval_and_free(rebuilt);
}

Expr* internal_force_rationalize(const Expr* e) {
    return internal_force_rationalize_bits(e, 0);
}

/* ------------------------------------------------------------------------
 *  Opaque kernels in the round trip.
 *
 *  The final numericalise of the round trip must turn the *coefficients* of
 *  the exact answer back into machine numbers -- and nothing else.  A kernel
 *  the input carried verbatim, c[1] or x[-2 + g], is an indeterminate to the
 *  exact core, and numericalising it gave c[1.0] and x[-1.0]: a different
 *  symbol, so Factor[0.4 a + c[1] + d] silently changed what it was
 *  factoring.  So each such kernel K of the input is recorded with its
 *  rationalised form K' (the form the core saw and hands back); in the exact
 *  result every K' is parked behind a placeholder symbol across the
 *  numericalise, and then replaced by the original K.  This also gives back
 *  f[0.5] where the input had it, rather than the f[1/2] the core saw.
 *
 *  A kernel is a compound with a symbolic head other than the arithmetic
 *  and structural heads the walk descends through, and which is not itself a
 *  numeric quantity: Sin[2] or Sqrt[2] still numericalise to 0.909..,
 *  1.414.., as the coefficients they are.
 * ---------------------------------------------------------------------- */
typedef struct {
    Expr** orig;    /* the input's kernel, verbatim                       */
    Expr** exact;   /* its rationalised form, as the core sees it         */
    Expr** ph;      /* placeholder symbol parked in its place             */
    size_t n, cap;
} RnKernels;

/* Heads the kernel walk descends through rather than treats as kernels. */
static bool rn_is_structural_head(const char* h) {
    return h == SYM_Plus || h == SYM_Times || h == SYM_Power || h == SYM_List
        || h == SYM_Complex || h == SYM_Rational
        || h == SYM_Rule || h == SYM_RuleDelayed
        || h == SYM_Equal || h == SYM_Unequal || h == SYM_Less
        || h == SYM_LessEqual || h == SYM_Greater || h == SYM_GreaterEqual
        || h == SYM_And || h == SYM_Or || h == SYM_Not;
}

/* ------------------------------------------------------------------------
 *  Powers with an inexact exponent are opaque generators.
 *
 *  x^0.4616 is not a polynomial power: its exponent is an approximate number
 *  and it has no exact meaning.  Rationalising the exponent made it one --
 *  Together[x^0.4616] came back as x^(577/1250), an exact answer to a
 *  question nobody asked, because the numericalise step that follows leaves
 *  exponents alone.  And for a high-precision exponent (1.515000...`60) the
 *  rational has a 60-digit denominator, and the exact core worked over that
 *  radical until the caller ran out of time.  So, as the reference does, such a
 *  power is an indeterminate: the polynomial-algebra round trip
 *  (internal_rationalize_then_numericalize_algebraic) parks it behind a placeholder
 *  symbol before rationalising, the exact core treats it as a variable, and
 *  it is put back verbatim.  An integer-valued exponent (x^2.0) is still a
 *  polynomial power and is rationalised as before.
 * ---------------------------------------------------------------------- */
static bool rn_is_inexact_power(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return false;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL || h->data.symbol.name != SYM_Power) return false;
    const Expr* p = e->data.function.args[1];
    if (!internal_contains_inexact(p)) return false;
    if (p->type == EXPR_REAL)
        return !(isfinite(p->data.real) && p->data.real == floor(p->data.real)
                 && fabs(p->data.real) < 9007199254740992.0);
#ifdef USE_MPFR
    if (p->type == EXPR_MPFR) return !mpfr_integer_p(p->data.mpfr);
#endif
    return true;   /* complex, or symbolic with an inexact coefficient */
}

/* Does `e` carry an inexact number as a *coefficient* -- outside every
 * kernel?  The walk descends the same structural heads as the kernel
 * collector; a numeric quantity (Sin[2.], 1.5) is a coefficient and is
 * scanned whole, while any other compound (f[1.], x[0.5]) is an
 * indeterminate whose inner numbers the exact core never computes with.
 * A power with an inexact exponent also answers true: it is an opaque
 * generator, but only the round trip knows to park it (see above), and the
 * exact core must never see it. */
static bool rn_coefficient_inexact(const Expr* e) {
    if (!e) return false;
    if (e->type != EXPR_FUNCTION) return internal_contains_inexact(e);
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL || is_hold_head_sym(h))
        return internal_contains_inexact(e);
    if (rn_is_inexact_power(e)) return true;
    if (rn_is_structural_head(h->data.symbol.name)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (rn_coefficient_inexact(e->data.function.args[i])) return true;
        return false;
    }
    return is_numeric_quantity(e) && internal_contains_inexact(e);
}

bool internal_args_contain_inexact_coefficient(const Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < res->data.function.arg_count; i++)
        if (rn_coefficient_inexact(res->data.function.args[i])) return true;
    return false;
}

static void rn_collect_kernels(const Expr* e, RnKernels* k, long bits) {
    if (!e || e->type != EXPR_FUNCTION) return;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL || is_hold_head_sym(h)) return;
    if (rn_is_structural_head(h->data.symbol.name)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            rn_collect_kernels(e->data.function.args[i], k, bits);
        return;
    }
    if (is_numeric_quantity(e)) return;
    for (size_t i = 0; i < k->n; i++)
        if (expr_eq((Expr*)e, k->orig[i])) return;
    Expr* ex = internal_force_rationalize_bits(e, bits);
    /* Two distinct inputs that rationalise alike (f[0.5], f[1/2]) cannot
     * both be restored from one exact form: drop the ambiguous key. */
    for (size_t i = 0; i < k->n; i++) {
        if (expr_eq(ex, k->exact[i])) {
            expr_free(ex);
            expr_free(k->orig[i]); expr_free(k->exact[i]);
            k->orig[i] = k->exact[i] = NULL;
            return;
        }
    }
    if (k->n == k->cap) {
        k->cap = k->cap ? 2 * k->cap : 8;
        k->orig  = realloc(k->orig,  sizeof(Expr*) * k->cap);
        k->exact = realloc(k->exact, sizeof(Expr*) * k->cap);
        k->ph    = realloc(k->ph,    sizeof(Expr*) * k->cap);
    }
    char buf[48];
    snprintf(buf, sizeof buf, "RationalizeKernel$%zu", k->n);
    k->orig[k->n]  = expr_copy((Expr*)e);
    k->exact[k->n] = ex;
    k->ph[k->n]    = expr_new_symbol(buf);
    k->n++;
}

static void rn_kernels_free(RnKernels* k) {
    for (size_t i = 0; i < k->n; i++) {
        expr_free(k->orig[i]); expr_free(k->exact[i]); expr_free(k->ph[i]);
    }
    free(k->orig); free(k->exact); free(k->ph);
}

/* Does `e` mention one of the placeholder names?  Then parking would be
 * ambiguous, and the caller keeps the plain round trip. */
static bool rn_mentions_placeholder(const Expr* e, const RnKernels* k) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < k->n; i++)
            if (e->data.symbol.name == k->ph[i]->data.symbol.name) return true;
        return false;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (rn_mentions_placeholder(e->data.function.head, k)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rn_mentions_placeholder(e->data.function.args[i], k)) return true;
    return false;
}

/* Replace (outermost first) each `from[i]` occurring in `e` by `to[i]`.
 * Structural only; the caller evaluates. */
static Expr* rn_swap(const Expr* e, Expr** from, Expr** to, size_t n, bool* hit) {
    for (size_t i = 0; i < n; i++) {
        if (from[i] && expr_eq((Expr*)e, from[i])) { *hit = true; return expr_copy(to[i]); }
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t m = e->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * (m ? m : 1));
    for (size_t i = 0; i < m; i++)
        args[i] = rn_swap(e->data.function.args[i], from, to, n, hit);
    Expr* r = expr_new_function(rn_swap(e->data.function.head, from, to, n, hit), args, m);
    free(args);
    return r;
}

/* ------------------------------------------------------------------------
 *  Exact symbolic exponents survive the numericalise (issue #228).
 *
 *  The final numericalise turns the exact answer's coefficients back into
 *  machine numbers.  A symbolic exponent is not a coefficient: E^(-2 t) in
 *  the input came back as E^(2.0 t), and Together[0.5 E^(t/2) + ...] as
 *  E^(0.5 t), an approximate exponent the input never had.  So an exponent
 *  u of a power b^u is parked behind a placeholder symbol across the
 *  numericalise when it is exact and "rational-linear": not itself a
 *  numeric quantity, and with no numeric quantity in it other than plain
 *  exact numbers (-2 t, t/2, (1 + I) t; not Pi t or Log[2] t, which
 *  numericalise as coefficients always have).
 *
 *  Only when every exponent the core saw was exact in the input: the
 *  polynomial-algebra round trip parks its inexact exponents opaquely and
 *  restores them verbatim, so for it this always holds; the plain round
 *  trip (Simplify, Series, Limit) rationalises an inexact exponent along with
 *  everything else, and an input with one keeps the old numericalise-all.
 * ---------------------------------------------------------------------- */
static bool rn_plain_exact_number(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Rational) return e->data.function.arg_count == 2;
    if (h == SYM_Complex && e->data.function.arg_count == 2)
        return rn_plain_exact_number(e->data.function.args[0])
            && rn_plain_exact_number(e->data.function.args[1]);
    return false;
}

static bool rn_exponent_linear(const Expr* u) {
    if (rn_plain_exact_number(u)) return true;
    if (is_inexact_leaf(u)) return false;
    if (u->type == EXPR_SYMBOL) return !is_numeric_quantity(u);
    if (u->type != EXPR_FUNCTION) return true;
    if (is_numeric_quantity(u)) return false;
    if (!rn_exponent_linear(u->data.function.head)) return false;
    for (size_t i = 0; i < u->data.function.arg_count; i++)
        if (!rn_exponent_linear(u->data.function.args[i])) return false;
    return true;
}

static bool rn_exponent_keepable(const Expr* u) {
    return u && !is_numeric_quantity(u) && rn_exponent_linear(u);
}

/* Does `e` carry a power with an inexact number in its exponent? */
static bool rn_has_inexact_exponent(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2
        && internal_contains_inexact(e->data.function.args[1])) return true;
    if (rn_has_inexact_exponent(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rn_has_inexact_exponent(e->data.function.args[i])) return true;
    return false;
}

/* Does `e` mention a symbol whose name starts with `prefix`? */
static bool rn_mentions_prefix(const Expr* e, const char* prefix) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return strncmp(e->data.symbol.name, prefix, strlen(prefix)) == 0;
    if (e->type != EXPR_FUNCTION) return false;
    if (rn_mentions_prefix(e->data.function.head, prefix)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rn_mentions_prefix(e->data.function.args[i], prefix)) return true;
    return false;
}

/* Rebuild `e` with every keepable exponent (rn_exponent_keepable) parked
 * behind a "RationalizeExponent$k" placeholder, one per distinct exponent,
 * recorded in `x` (orig = the exponent, ph = its placeholder).  Structural
 * only; nothing is evaluated. */
static Expr* rn_park_exponents(const Expr* e, RnKernels* x) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (is_hold_head_sym(e->data.function.head)) return expr_copy((Expr*)e);
    size_t m = e->data.function.arg_count;
    bool pow = head_is(e, SYM_Power) && m == 2
               && rn_exponent_keepable(e->data.function.args[1]);
    Expr** args = malloc(sizeof(Expr*) * (m ? m : 1));
    for (size_t i = 0; i < m; i++) {
        const Expr* a = e->data.function.args[i];
        if (pow && i == 1) {
            size_t j = 0;
            while (j < x->n && !expr_eq((Expr*)a, x->orig[j])) j++;
            if (j == x->n) {
                if (x->n == x->cap) {
                    x->cap = x->cap ? 2 * x->cap : 8;
                    x->orig  = realloc(x->orig,  sizeof(Expr*) * x->cap);
                    x->exact = realloc(x->exact, sizeof(Expr*) * x->cap);
                    x->ph    = realloc(x->ph,    sizeof(Expr*) * x->cap);
                }
                char buf[48];
                snprintf(buf, sizeof buf, "RationalizeExponent$%zu", x->n);
                x->orig[x->n]  = expr_copy((Expr*)a);
                x->exact[x->n] = NULL;
                x->ph[x->n]    = expr_new_symbol(buf);
                x->n++;
            }
            args[i] = expr_copy(x->ph[j]);
        } else {
            args[i] = rn_park_exponents(a, x);
        }
    }
    Expr* r = expr_new_function(expr_copy(e->data.function.head), args, m);
    free(args);
    return r;
}

/* Does `e` reach a power with a keepable exponent?  (Read-only, so an
 * answer with none costs one scan and no copy.) */
static bool rn_has_keepable_exponent(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || is_hold_head_sym(e->data.function.head))
        return false;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2
        && rn_exponent_keepable(e->data.function.args[1])) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rn_has_keepable_exponent(e->data.function.args[i])) return true;
    return false;
}

/* common_numericalize_keep_exp, with the keepable exponents of `e` held
 * exact when `keep_exponents`. */
static Expr* rn_numericalize(const Expr* e, NumericSpec spec, bool keep_exponents) {
    if (!keep_exponents || !rn_has_keepable_exponent(e)
        || rn_mentions_prefix(e, "RationalizeExponent$"))
        return common_numericalize_keep_exp(e, spec);
    RnKernels x = {0};
    Expr* parked = rn_park_exponents(e, &x);
    Expr* out;
    if (x.n == 0) {
        out = common_numericalize_keep_exp(e, spec);
    } else {
        Expr* num = common_numericalize_keep_exp(parked, spec);
        bool hit = false;
        out = num ? eval_and_free(rn_swap(num, x.ph, x.orig, x.n, &hit)) : NULL;
        expr_free(num);
    }
    expr_free(parked);
    rn_kernels_free(&x);
    return out;
}

/* Numericalise an exact round-trip result, keeping the input's kernels as
 * they were written (see the block comment above).  `bits` is the round
 * trip's working precision: 0 for machine, else the MPFR precision. */
static Expr* rn_numericalize_keeping_kernels(const Expr* exact_result, const Expr* res,
                                             long bits, bool numeric, bool keep_exponents) {
    NumericSpec spec = numeric_machine_spec();
#ifdef USE_MPFR
    if (bits > 0) { spec.mode = NUMERIC_MODE_MPFR; spec.bits = bits; }
#endif
    RnKernels k = {0};
    for (size_t i = 0; i < res->data.function.arg_count; i++)
        rn_collect_kernels(res->data.function.args[i], &k, bits);

    Expr* out = NULL;
    if (!numeric) {
        /* No inexact coefficient to give back: only the kernels' own
         * inexact arguments (f[0.5] for the f[1/2] the core saw). */
        bool hit = false;
        out = k.n > 0 ? eval_and_free(rn_swap(exact_result, k.exact, k.orig, k.n, &hit))
                      : expr_copy((Expr*)exact_result);
        rn_kernels_free(&k);
        return out;
    }
    if (k.n > 0 && !rn_mentions_placeholder(exact_result, &k)) {
        bool hit = false;
        Expr* parked = rn_swap(exact_result, k.exact, k.ph, k.n, &hit);
        if (hit) {
            Expr* num = rn_numericalize(parked, spec, keep_exponents);
            bool back = false;
            out = eval_and_free(rn_swap(num, k.ph, k.orig, k.n, &back));
            expr_free(num);
        }
        expr_free(parked);
    }
    rn_kernels_free(&k);
    /* E^u keeps its base (audit DSolve#1: Simplify[E^(0.5 x) c] was
     * 2.71828^(0.5 x) c). */
    return out ? out : rn_numericalize(exact_result, spec, keep_exponents);
}

/* Park every power with an inexact exponent (rn_is_inexact_power) that `e`
 * reaches through the structural heads behind a placeholder symbol, recording
 * it in `p` (orig = the power, ph = its placeholder; one placeholder per
 * distinct power).  Structural rebuild only; the rationalisation that follows
 * evaluates. */
static Expr* rn_park_powers(const Expr* e, RnKernels* p) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL || is_hold_head_sym(h)) return expr_copy((Expr*)e);
    if (rn_is_inexact_power(e)) {
        for (size_t i = 0; i < p->n; i++)
            if (expr_eq((Expr*)e, p->orig[i])) return expr_copy(p->ph[i]);
        if (p->n == p->cap) {
            p->cap = p->cap ? 2 * p->cap : 8;
            p->orig  = realloc(p->orig,  sizeof(Expr*) * p->cap);
            p->exact = realloc(p->exact, sizeof(Expr*) * p->cap);
            p->ph    = realloc(p->ph,    sizeof(Expr*) * p->cap);
        }
        char buf[48];
        snprintf(buf, sizeof buf, "RationalizePower$%zu", p->n);
        p->orig[p->n]  = expr_copy((Expr*)e);
        p->exact[p->n] = NULL;
        p->ph[p->n]    = expr_new_symbol(buf);
        return expr_copy(p->ph[p->n++]);
    }
    if (!rn_is_structural_head(h->data.symbol.name)) return expr_copy((Expr*)e);
    size_t m = e->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * (m ? m : 1));
    for (size_t i = 0; i < m; i++) args[i] = rn_park_powers(e->data.function.args[i], p);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), args, m);
    free(args);
    return r;
}

/* Does `e` mention a "RationalizePower$k" symbol?  Then parking would be
 * ambiguous, and no power is parked. */
static bool rn_mentions_power_placeholder(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return strncmp(e->data.symbol.name, "RationalizePower$", 17) == 0;
    if (e->type != EXPR_FUNCTION) return false;
    if (rn_mentions_power_placeholder(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rn_mentions_power_placeholder(e->data.function.args[i])) return true;
    return false;
}

/* ------------------------------------------------------------------------
 *  A meaningful scale for an approximate answer (issue #228).
 *
 *  The exact core sees each inexact coefficient as the rational the
 *  rationalisation chose for it -- 2.7755575615628914*^-17 as 1/2^55,
 *  0.7769020215688299 as a 16-digit fraction -- and writes its answer over
 *  the integers: a primitive polynomial times a rational content.  For an
 *  exact input that is the canonical form; for an approximate one the size of
 *  those integers is an artefact of the rationalisation, and numericalising
 *  it verbatim gave Together[...] = 7.7*^-50 (6.5*^48 - 1.7*^48 I + ...):
 *  the right value, written as a factor near 10^-50 times coefficients near
 *  10^48, which Chop then sent to 0.  So before the numericalise the exact
 *  answer is rescaled to the reference's approximate normal form: every sum
 *  that is a factor (a numerator or denominator polynomial, to any integer
 *  power) is divided by the coefficient of its leading term -- the last term
 *  in canonical order; by its absolute value when real, so no sign moves --
 *  and those leading coefficients are gathered into the numeric content.
 *  The content then has the magnitude the coefficients really have.
 *
 *  Where the content goes depends on the head:
 *    RN_CONTENT_KEEP    Together, Cancel, Apart, PolynomialGCD/LCM: in front,
 *                       0.5/(1.5 + x), as the reference writes them, except
 *                       that a bare content times one sum is distributed
 *                       (Together[0.25 x + 0.5 y] is 0.25 x + 0.5 y);
 *    RN_CONTENT_DROP    PolynomialGCD, PolynomialLCM: dropped, as the answer
 *                       is defined up to a constant (the input's own numeric
 *                       factor stays);
 *    RN_CONTENT_ABSORB  Simplify: into the sum when the product has just
 *                       one, to the first power (a numerator) -- a numeric
 *                       content has no meaning for approximate coefficients,
 *                       and the exact core's preference for it (1/200
 *                       (100 + 27 I) is smaller than 1/2 + 27/200 I) rests on
 *                       the digit counts of the rationals; with several sums,
 *                       into the first numerator one unless that is more
 *                       complex once numericalised, so 0.5 (x - y) (x + y)
 *                       keeps its content.  Never into a denominator: that
 *                       would undo the rescale (1/(2^53 x - p) is
 *                       1.1*^-16/(x - 0.78)).
 *  A sum is reached as a factor of the top-level product, or of a term of a
 *  top-level sum (Apart's partial fractions); deeper ones are left alone.
 *  Linear in the size of the answer; no polynomial arithmetic.
 * ---------------------------------------------------------------------- */
typedef enum { RN_CONTENT_KEEP, RN_CONTENT_ABSORB, RN_CONTENT_DROP } RnContentMode;

/* The numeric coefficient of a term (borrowed), or NULL when it is 1. */
static const Expr* rn_term_coefficient(const Expr* t) {
    if (rn_plain_exact_number(t)) return t;
    if (head_is(t, SYM_Times) && t->data.function.arg_count >= 2
        && rn_plain_exact_number(t->data.function.args[0]))
        return t->data.function.args[0];
    return NULL;
}

/* Is the plain exact number `c` a negative real? */
static bool rn_exact_real_negative(const Expr* c) {
    if (c->type == EXPR_INTEGER) return c->data.integer < 0;
    if (c->type == EXPR_BIGINT) return mpz_sgn(c->data.bigint) < 0;
    if (head_is(c, SYM_Rational)) return rn_exact_real_negative(c->data.function.args[0]);
    return false;   /* Complex: divided by itself */
}

static bool rn_is_unit(const Expr* c) {
    return c && c->type == EXPR_INTEGER && (c->data.integer == 1 || c->data.integer == -1);
}

/* s * p, distributed over the terms of the sum p (evaluated). */
static Expr* rn_scale_sum(const Expr* p, const Expr* s) {
    size_t n = p->data.function.arg_count;
    Expr** t = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++)
        t[i] = expr_new_function(expr_new_symbol(SYM_Times),
                   (Expr*[]){ expr_copy((Expr*)s), expr_copy(p->data.function.args[i]) }, 2);
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), t, n));
    free(t);
    return r;
}

static Expr* rn_times2(Expr* a, Expr* b) {
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ a, b }, 2));
}

static Expr* rn_power(Expr* a, int64_t k) {
    if (k == 1) return a;
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                             (Expr*[]){ a, expr_new_integer(k) }, 2));
}

/* Simplify's default complexity (SimplifyCount) of `e` as it will be once
 * numericalised: every number a Real (2), a Complex one 5 -- not the digit
 * counts of the rationalisation's integers. */
static size_t rn_numeric_count(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return 2;
    if (e->type != EXPR_FUNCTION) return 1;
    if (head_is(e, SYM_Rational)) return 2;
    if (head_is(e, SYM_Complex)) return 5;
    size_t n = rn_numeric_count(e->data.function.head);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        n += rn_numeric_count(e->data.function.args[i]);
    return n;
}

/* The sum factor of `f` and its integer exponent: f = base^k, base a Plus. */
static const Expr* rn_sum_factor(const Expr* f, int64_t* k) {
    if (head_is(f, SYM_Plus) && f->data.function.arg_count >= 2) { *k = 1; return f; }
    if (head_is(f, SYM_Power) && f->data.function.arg_count == 2
        && f->data.function.args[1]->type == EXPR_INTEGER
        && f->data.function.args[1]->data.integer != 0
        && head_is(f->data.function.args[0], SYM_Plus)
        && f->data.function.args[0]->data.function.arg_count >= 2) {
        *k = f->data.function.args[1]->data.integer;
        return f->data.function.args[0];
    }
    return NULL;
}

/* Rescale one product (see above).  NULL when nothing changes. */
static Expr* rn_rescale_product(const Expr* e, RnContentMode mode) {
    bool is_times = head_is(e, SYM_Times);
    size_t m = is_times ? e->data.function.arg_count : 1;
    Expr* const* fs = is_times ? e->data.function.args : (Expr* const*)&e;

    /* A quick no-op test, so a product with no sum factor costs one scan. */
    size_t nsum = 0, nother = 0, isum = 0;
    int64_t ksum = 0;
    for (size_t i = 0; i < m; i++) {
        int64_t k;
        if (rn_sum_factor(fs[i], &k)) { nsum++; isum = i; ksum = k; }
        else if (!rn_plain_exact_number(fs[i])) nother++;
    }
    if (nsum == 0) return NULL;

    /* One sum, to the first power, that will take the content whatever its
     * leading coefficient: the leading coefficient cancels, so the content is
     * multiplied straight in -- one distribution, no monic form. */
    if (ksum == 1 && nsum == 1
        && (mode == RN_CONTENT_ABSORB || (mode == RN_CONTENT_KEEP && nother == 0))) {
        Expr* c = expr_new_integer(1);
        for (size_t i = 0; i < m; i++)
            if (rn_plain_exact_number(fs[i])) c = rn_times2(c, expr_copy(fs[i]));
        if (c->type == EXPR_INTEGER && c->data.integer == 1) { expr_free(c); return NULL; }
        Expr** a = malloc(sizeof(Expr*) * m);
        size_t na = 0;
        for (size_t i = 0; i < m; i++) {
            if (i == isum) a[na++] = rn_scale_sum(fs[i], c);
            else if (!rn_plain_exact_number(fs[i])) a[na++] = expr_copy(fs[i]);
        }
        expr_free(c);
        Expr* r = na == 1 ? a[0]
                : eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), a, na));
        free(a);
        return r;
    }

    Expr* content = expr_new_integer(1);
    Expr* input_content = expr_new_integer(1);
    Expr** out = malloc(sizeof(Expr*) * m);
    int64_t* kk = malloc(sizeof(int64_t) * m);   /* exponent of a sum factor, else 0 */
    size_t no = 0;
    bool changed = false;
    for (size_t i = 0; i < m; i++) {
        const Expr* f = fs[i];
        int64_t k = 0;
        const Expr* p = rn_sum_factor(f, &k);
        if (!p && rn_plain_exact_number(f)) {
            content = rn_times2(content, expr_copy((Expr*)f));
            input_content = rn_times2(input_content, expr_copy((Expr*)f));
            continue;
        }
        if (!p) { kk[no] = 0; out[no++] = expr_copy((Expr*)f); continue; }
        const Expr* lc = rn_term_coefficient(p->data.function.args[p->data.function.arg_count - 1]);
        Expr* base;
        if (lc && !rn_is_unit(lc)) {
            Expr* l = expr_copy((Expr*)lc);
            if (rn_exact_real_negative(l)) l = rn_times2(expr_new_integer(-1), l);
            Expr* inv = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                            (Expr*[]){ expr_copy(l), expr_new_integer(-1) }, 2));
            base = rn_scale_sum(p, inv);
            expr_free(inv);
            content = rn_times2(content, rn_power(l, k));
            changed = true;
        } else {
            base = expr_copy((Expr*)p);
        }
        kk[no] = k;
        out[no++] = base;   /* the exponent is put back below */
    }

    /* Where the content goes. */
    bool unit_content = content->type == EXPR_INTEGER && content->data.integer == 1;
    size_t absorb = no;
    if (!unit_content) {
        if (mode == RN_CONTENT_KEEP) {
            if (no == 1 && kk[0] == 1) absorb = 0;
        } else if (mode == RN_CONTENT_ABSORB) {
            for (size_t i = 0; i < no && absorb == no; i++) if (kk[i] == 1) absorb = i;
        }
    }
    if (mode == RN_CONTENT_DROP) {
        /* A GCD or LCM is defined up to a constant: the leading
         * coefficients are dropped, the input's own content is kept. */
        expr_free(content);
        content = expr_copy(input_content);
    }
    if ((!changed && absorb == no) || (mode == RN_CONTENT_DROP && !changed)) {
        for (size_t i = 0; i < no; i++) expr_free(out[i]);
        free(out); free(kk); expr_free(content); expr_free(input_content);
        return NULL;
    }

    /* The content-in-front form, unless the content is surely absorbed. */
    bool absorb_only = absorb < no && (mode == RN_CONTENT_KEEP || nsum == 1);
    Expr** a = malloc(sizeof(Expr*) * (no + 1));
    Expr* front = NULL;
    if (!absorb_only) {
        for (size_t i = 0; i < no; i++)
            a[i] = kk[i] ? rn_power(expr_copy(out[i]), kk[i]) : expr_copy(out[i]);
        a[no] = expr_copy(content);
        front = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), a, no + 1));
    }

    Expr* best = front;
    if (absorb < no) {
        Expr* scaled = rn_scale_sum(out[absorb], content);
        for (size_t i = 0; i < no; i++)
            a[i] = i == absorb ? rn_power(scaled, kk[i])
                 : kk[i] ? rn_power(expr_copy(out[i]), kk[i]) : expr_copy(out[i]);
        Expr* in = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), a, no));
        if (absorb_only || rn_numeric_count(in) <= rn_numeric_count(front)) {
            best = in;
            expr_free(front);
        } else {
            expr_free(in);
        }
    }
    free(a);
    for (size_t i = 0; i < no; i++) expr_free(out[i]);
    free(out); free(kk); expr_free(content); expr_free(input_content);
    return best;
}

/* Rescale an exact round-trip answer (consumes it): the product itself, or
 * each term of a sum. */
static Expr* rn_rescale(Expr* exact, RnContentMode mode) {
    if (!exact || exact->type != EXPR_FUNCTION) return exact;
    if (head_is(exact, SYM_Plus)) {
        size_t n = exact->data.function.arg_count;
        Expr** t = NULL;
        for (size_t i = 0; i < n; i++) {
            Expr* r = rn_rescale_product(exact->data.function.args[i], mode);
            if (!r) continue;
            if (!t) {
                t = malloc(sizeof(Expr*) * n);
                for (size_t j = 0; j < n; j++) t[j] = NULL;
            }
            t[i] = r;
        }
        if (!t) return exact;
        for (size_t i = 0; i < n; i++)
            if (!t[i]) t[i] = expr_copy(exact->data.function.args[i]);
        Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), t, n));
        free(t);
        expr_free(exact);
        return r;
    }
    Expr* r = rn_rescale_product(exact, mode);
    if (!r) return exact;
    expr_free(exact);
    return r;
}

Expr* internal_inexact_rescale_keep(Expr* exact) {
    return rn_rescale(exact, RN_CONTENT_KEEP);
}

Expr* internal_inexact_rescale_absorb(Expr* exact) {
    return rn_rescale(exact, RN_CONTENT_ABSORB);
}

Expr* internal_inexact_rescale_drop(Expr* exact) {
    return rn_rescale(exact, RN_CONTENT_DROP);
}

/* Smallest precision, in bits, over the inexact leaves of `e`'s arguments
 * when EVERY one is arbitrary-precision; 0 when any is a machine number
 * (or there is none).  Machine precision is the floor of the contagion, so
 * one machine leaf makes the whole round trip a machine one (issue #124:
 * Factor[N[Pi, 50] x + 1] came back at machine precision). */
static long rn_round_trip_bits(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_REAL) return -1;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return (long)mpfr_get_prec(e->data.mpfr);
#endif
    if (e->type != EXPR_FUNCTION) return 0;
    long best = rn_round_trip_bits(e->data.function.head);
    if (best < 0) return -1;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        long b = rn_round_trip_bits(e->data.function.args[i]);
        if (b < 0) return -1;
        if (b > 0 && (best == 0 || b < best)) best = b;
    }
    return best;
}

/* The round trip.  `park_powers` parks every power with an inexact exponent
 * as an opaque generator before rationalising (the polynomial-algebra heads);
 * without it such an exponent is rationalised with everything else, which is
 * what a head that differentiates or expands in the power's variable (Series,
 * Limit) needs: a parked x^0.5 would be a constant to it. */
static Expr* rn_round_trip(Expr* res, Expr* (*core)(Expr*), Expr* (*post)(Expr*),
                           bool park_powers) {
    if (!res || res->type != EXPR_FUNCTION || !core) return NULL;

    /* Working precision of the round trip: the input's own, when it is
     * entirely arbitrary-precision, else machine (bits == 0, the legacy
     * convergent-bound rationalisation). */
    long bits = 0;
    for (size_t i = 0; i < res->data.function.arg_count && bits >= 0; i++) {
        long b = rn_round_trip_bits(res->data.function.args[i]);
        if (b < 0) bits = -1;
        else if (b > 0 && (bits == 0 || b < bits)) bits = b;
    }
    if (bits <= 53) bits = 0;

    /* Build a clone of `res` with every argument force-rationalised.
     * The head is structurally copied (the symbol is the dispatch key
     * for the inner builtin call). */
    /* Powers with an inexact exponent are opaque generators: park each
     * behind a placeholder symbol first, so the exact core never sees a
     * rationalised exponent (see rn_is_inexact_power). */
    const size_t n = res->data.function.arg_count;
    RnKernels parked = {0};
    bool park = park_powers && !rn_mentions_power_placeholder(res);
    bool numeric = false;   /* an inexact coefficient outside the parked powers? */
    Expr** new_args = NULL;
    if (n > 0) {
        new_args = (Expr**)malloc(sizeof(Expr*) * n);
        if (!new_args) return NULL;
        for (size_t i = 0; i < n; i++) {
            const Expr* a = res->data.function.args[i];
            Expr* pa = park ? rn_park_powers(a, &parked) : NULL;
            if (rn_coefficient_inexact(pa ? pa : a)) numeric = true;
            new_args[i] = internal_force_rationalize_bits(pa ? pa : a, bits);
            expr_free(pa);
        }
    }
    if (parked.n == 0) numeric = true;   /* the legacy round trip */
    Expr* clone = expr_new_function(expr_copy(res->data.function.head),
                                    new_args, n);
    free(new_args);

    /* A leaf that could not be made exact would bring `core` straight back
     * here with the same input: decline instead of recursing without end. */
    if (internal_args_contain_inexact(clone)) {
        expr_free(clone);
        rn_kernels_free(&parked);
        return NULL;
    }

    /* Dispatch to the exact-arithmetic core on the rationalised clone.
     *
     * Ownership note: in this codebase the evaluator (eval.c) is the one
     * that frees a builtin's `res` after a non-NULL return — the builtin
     * itself merely produces a result. Since we are calling `core`
     * directly (bypassing the evaluator), the clone is *ours* either way:
     * we must free it after we extract or discard the result. We must
     * also leave `res` untouched so the outer evaluator can free it. */
    Expr* exact_result = core(clone);
    expr_free(clone);
    if (!exact_result) { rn_kernels_free(&parked); return NULL; }
    /* The post pass shapes an approximate answer; with every inexact number
     * parked inside an opaque power the answer is an exact one. */
    if (post && numeric) exact_result = post(exact_result);

    /* Round-trip the exact result back to numeric so callers see
     * inexact-in / inexact-out, then put the parked powers back. */
    bool keep_exponents = park || !rn_has_inexact_exponent(res);
    Expr* out = rn_numericalize_keeping_kernels(exact_result, res, bits, numeric,
                                                keep_exponents);
    expr_free(exact_result);
    if (parked.n > 0) {
        bool hit = false;
        Expr* back = rn_swap(out, parked.ph, parked.orig, parked.n, &hit);
        expr_free(out);
        out = eval_and_free(back);
    }
    rn_kernels_free(&parked);
    return out;
}

Expr* internal_rationalize_then_numericalize_post(Expr* res, Expr* (*core)(Expr*),
                                                  Expr* (*post)(Expr*)) {
    return rn_round_trip(res, core, post, false);
}

Expr* internal_rationalize_then_numericalize(Expr* res,
                                             Expr* (*core)(Expr*)) {
    return rn_round_trip(res, core, NULL, false);
}

Expr* internal_rationalize_then_numericalize_algebraic(Expr* res, Expr* (*core)(Expr*),
                                                       Expr* (*post)(Expr*)) {
    return rn_round_trip(res, core, post, true);
}

/* ------------------------------------------------------------------------
 *  Registration.
 * ---------------------------------------------------------------------- */
void rationalize_init(void) {
    symtab_add_builtin("Rationalize", builtin_rationalize);
    symtab_get_def("Rationalize")->attributes |= ATTR_PROTECTED;
}
