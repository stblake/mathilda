/* binomial.c -- Binomial[] and binomial_polynomial helper.
 * Split from numbertheory.c; see numbertheory.h and
 * numbertheory_internal.h for the subsystem layout. */

#include "numbertheory.h"
#include "numbertheory_internal.h"
#include "arithmetic.h"
#include "numeric.h"   /* numeric_promote_result_if_degenerate */
#include "special_functions/sf_machine.h"   /* sf_machine_binomial: the kernel helper */
#include "eval.h"
#include "sym_names.h"
#include "internal.h"
#include "print.h"
#include "symtab.h"
#include "attr.h"
#include "checked_int.h"  /* ci_mul_i64 */
#include "checked_alloc.h" /* mth_exact_result_bits_ok */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stdbool.h>
#include <math.h>
#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif

/* Binomial[n, k] expanded as a falling-factorial polynomial for a small
 * non-negative integer k and arbitrary n (symbolic, rational, complex,
 * real, integer, ...).  Yields
 *
 *     Binomial[n, k] = n (n - 1) (n - 2) ... (n - k + 1) / k!
 *
 * Returns a fully-evaluated expression.  Used for two cases:
 *   - concrete non-negative integer k <= 32, n anything non-integer:
 *     Binomial[n, 4]  -> n (n-1) (n-2) (n-3) / 24
 *     Binomial[1+I,5] -> -1/12 - I/12 (Times/Plus fold complex factors)
 *   - the symmetric-reduction case where Subtract[n, m] collapses to a
 *     small non-negative integer k: Binomial[9/2, 7/2] -> Binomial[9/2,1]
 *     -> 9/2; Binomial[n, n-1] -> Binomial[n, 1] -> n.
 *
 * Cap of 32 mirrors FactorialPower so a careless Binomial[n, 1000] does
 * not blow up the tree size.  Returns NULL for k outside [0, 32]. */
static Expr* binomial_polynomial(Expr* n, int64_t k) {
    if (k < 0 || k > 32) return NULL;
    if (k == 0) return expr_new_integer(1);
    if (k == 1) return expr_copy(n);

    /* numerator factors: n, n-1, ..., n-k+1, plus a trailing 1/k! coefficient. */
    Expr** factors = malloc(sizeof(Expr*) * (size_t)(k + 1));
    for (int64_t i = 0; i < k; i++) {
        if (i == 0) {
            factors[i] = expr_copy(n);
        } else {
            Expr* shift = expr_new_integer(-i);
            factors[i] = expr_new_function(expr_new_symbol(SYM_Plus),
                (Expr*[]){ expr_copy(n), shift }, 2);
        }
    }

    /* 1 / k! coefficient.  k! is computed in GMP so values for k > 20
     * (where k! overflows int64) still round-trip exactly through a
     * Rational[1, BigInt] which the evaluator's is_rational_like folders
     * recognise. */
    mpz_t fact_z;
    mpz_init(fact_z);
    mpz_fac_ui(fact_z, (unsigned long)k);
    Expr* fact_expr = expr_bigint_normalize(expr_new_bigint_from_mpz(fact_z));
    mpz_clear(fact_z);

    Expr* inv;
    if (fact_expr->type == EXPR_INTEGER) {
        inv = make_rational(1, fact_expr->data.integer);
        expr_free(fact_expr);
    } else {
        Expr* one = expr_new_integer(1);
        inv = expr_new_function(expr_new_symbol(SYM_Rational),
            (Expr*[]){ one, fact_expr }, 2);
    }
    factors[k] = inv;

    Expr* product = expr_new_function(expr_new_symbol(SYM_Times),
        factors, (size_t)(k + 1));
    free(factors);
    return eval_and_free(product);
}

/* Convert a real-numeric leaf (integer, bigint, rational, machine real, or
 * MPFR real) to a double.  Returns false for symbolic or complex operands, so
 * the machine Binomial path can decline rather than silently reading a
 * non-convertible operand (e.g. an exact Rational) as 0. */
/* Integer-valued n, m (|n|, |m| < 2^53), the conventions of the exact path
 * (1), which the Gamma quotient reaches only as a ratio of poles:
 *   m < 0:            n < 0 and m <= n -> Binomial[n, n - m] (symmetry), else 0;
 *   n >= 0, m > n:    0;
 *   n < 0, m >= 0:    (-1)^m Binomial[m - n - 1, m] (reflection).
 * Rewrites *n, *m (and *sgn) into the pole-free region 0 <= m <= n, or returns
 * false for a zero result. Off the lattice it changes nothing. */
static bool binomial_lattice_d(double* n, double* m, double* sgn) {
    double nv = *n, mv = *m;
    if (nv != floor(nv) || mv != floor(mv) || fabs(nv) >= 0x1p53 || fabs(mv) >= 0x1p53)
        return true;
    if (mv < 0) {
        if (!(nv < 0 && mv <= nv)) return false;
        mv = nv - mv;                                  /* >= 0 */
    }
    if (nv >= 0 && mv > nv) return false;
    if (nv < 0) {
        nv = mv - nv - 1.0;
        if (fmod(mv, 2.0) != 0.0) *sgn = -*sgn;
    }
    *n = nv; *m = mv;
    return true;
}

static bool binomial_to_double(const Expr* e, double* out) {
    int64_t n, d;
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer;    return true;
        case EXPR_REAL:    *out = e->data.real;               return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint);  return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        default: break;
    }
    if (is_rational(e, &n, &d)) { *out = (double)n / (double)d; return true; }
    return false;
}

#ifdef USE_MPFR
/* Set an already-init2'd mpfr from a real-numeric leaf (integer, bigint,
 * rational, machine real, MPFR).  Returns false for symbolic / complex. */
static bool binomial_set_mpfr(mpfr_t out, const Expr* e) {
    int64_t n, d;
    switch (e->type) {
        case EXPR_INTEGER: mth_mpfr_set_i64(out, e->data.integer, MPFR_RNDN); return true;
        case EXPR_BIGINT:  mpfr_set_z (out, e->data.bigint,        MPFR_RNDN); return true;
        case EXPR_REAL:    mpfr_set_d (out, e->data.real,          MPFR_RNDN); return true;
        case EXPR_MPFR:    mpfr_set   (out, e->data.mpfr,          MPFR_RNDN); return true;
        default: break;
    }
    if (is_rational(e, &n, &d)) {
        mth_mpfr_set_i64(out, n, MPFR_RNDN);
        mth_mpfr_div_i64(out, out, d, MPFR_RNDN);
        return true;
    }
    return false;
}

/* Arbitrary-precision generalised binomial via the Gamma quotient
 *
 *     Binomial[n, m] = Gamma[n+1] / (Gamma[m+1] Gamma[n-m+1]),
 *
 * evaluated in MPFR when at least one operand is an MPFR real (i.e. under
 * N[Binomial[..], prec]).  The working precision follows Mathematica's
 * contagion rule -- the minimum precision among the inexact operands, floored
 * at machine (53).  Returns NULL when an operand is not real-numeric, or when
 * the quotient overflows / is indeterminate, leaving the expression symbolic. */
static Expr* binomial_mpfr(const Expr* arg_n, const Expr* arg_m) {
    mpfr_prec_t out_prec = 0;
    if (arg_n->type == EXPR_MPFR) out_prec = mpfr_get_prec(arg_n->data.mpfr);
    if (arg_m->type == EXPR_MPFR) {
        mpfr_prec_t p = mpfr_get_prec(arg_m->data.mpfr);
        if (out_prec == 0 || p < out_prec) out_prec = p;
    }
    if (out_prec < 53) out_prec = 53;
    mpfr_prec_t wp = out_prec + 64;                 /* guard bits */

    mpfr_t nv, mv, g1, g2, g3, den;
    mpfr_inits2(wp, nv, mv, g1, g2, g3, den, (mpfr_ptr)0);
    if (!binomial_set_mpfr(nv, arg_n) || !binomial_set_mpfr(mv, arg_m)) {
        mpfr_clears(nv, mv, g1, g2, g3, den, (mpfr_ptr)0);
        return NULL;
    }
    /* The integer lattice, as in the machine path (binomial_lattice_d):
     * decided on doubles, which are exact there, then applied exactly. */
    bool reflect_neg = false;
    if (mpfr_integer_p(nv) && mpfr_integer_p(mv)
        && mpfr_cmpabs_ui(nv, 1UL << 30) < 0 && mpfr_cmpabs_ui(mv, 1UL << 30) < 0) {
        double dn = mpfr_get_d(nv, MPFR_RNDN), dm = mpfr_get_d(mv, MPFR_RNDN), sg = 1.0;
        if (!binomial_lattice_d(&dn, &dm, &sg)) {
            mpfr_clears(nv, mv, g1, g2, g3, den, (mpfr_ptr)0);
            Expr* z = expr_new_mpfr_bits(out_prec);
            mpfr_set_zero(z->data.mpfr, 1);
            return z;
        }
        mpfr_set_d(nv, dn, MPFR_RNDN);
        mpfr_set_d(mv, dm, MPFR_RNDN);
        reflect_neg = sg < 0;
    }
    mpfr_add_ui(g1, nv, 1, MPFR_RNDN);  mpfr_gamma(g1, g1, MPFR_RNDN);   /* Gamma[n+1]   */
    mpfr_add_ui(g2, mv, 1, MPFR_RNDN);  mpfr_gamma(g2, g2, MPFR_RNDN);   /* Gamma[m+1]   */
    mpfr_sub(g3, nv, mv, MPFR_RNDN);
    mpfr_add_ui(g3, g3, 1, MPFR_RNDN);  mpfr_gamma(g3, g3, MPFR_RNDN);   /* Gamma[n-m+1] */
    mpfr_mul(den, g2, g3, MPFR_RNDN);

    Expr* out = expr_new_mpfr_bits(out_prec);
    if (mpfr_inf_p(g1) || mpfr_inf_p(den)) {
        /* A Gamma factor left MPFR's range (Gamma[10^8 + 1] has ~7.6*10^8
         * digits) although the quotient may be small: Binomial[10.^8, 2.] is
         * 5.*10^15. Away from the poles, take the quotient in logarithms. The
         * log is ~|L| in size, so its absolute error is |L| 2^-wp: carry
         * log2|L| more bits so the exponential keeps out_prec. */
        mpfr_t a1, a2, a3, l1, l2, l3;
        mpfr_inits2(wp, a1, a2, a3, (mpfr_ptr)0);
        mpfr_add_ui(a1, nv, 1, MPFR_RNDN);
        mpfr_add_ui(a2, mv, 1, MPFR_RNDN);
        mpfr_sub(a3, nv, mv, MPFR_RNDN);
        mpfr_add_ui(a3, a3, 1, MPFR_RNDN);
        bool pole = false;
        mpfr_srcptr as[3] = { a1, a2, a3 };
        for (int i = 0; i < 3; i++)
            if (mpfr_integer_p(as[i]) && mpfr_sgn(as[i]) <= 0) pole = true;
        mpfr_exp_t ex = mpfr_get_exp(a1);                   /* |L| ~ a log a */
        if (mpfr_get_exp(a3) > ex) ex = mpfr_get_exp(a3);
        if (mpfr_get_exp(a2) > ex) ex = mpfr_get_exp(a2);
        /* The log route carries ex more bits.  Past 2^16384 that is an
         * lgamma at ~ex bits of precision: NSum's far-tail probe of
         * 4^k/Binomial[2k, k] at k = 2^(2^29) asked for 5*10^8 bits and never
         * returned.  Decline instead (the call stays unevaluated). */
        if (ex > ((mpfr_exp_t)1 << 14)) pole = true;
        if (!pole) {
            mpfr_prec_t wp2 = wp + (ex > 0 ? (mpfr_prec_t)ex + 8 : 8);
            mpfr_inits2(wp2, l1, l2, l3, (mpfr_ptr)0);
            int s1, s2, s3;
            mpfr_lgamma(l1, &s1, a1, MPFR_RNDN);
            mpfr_lgamma(l2, &s2, a2, MPFR_RNDN);
            mpfr_lgamma(l3, &s3, a3, MPFR_RNDN);
            mpfr_sub(l1, l1, l2, MPFR_RNDN);
            mpfr_sub(l1, l1, l3, MPFR_RNDN);
            mpfr_exp(out->data.mpfr, l1, MPFR_RNDN);
            if (s1 * s2 * s3 < 0) mpfr_neg(out->data.mpfr, out->data.mpfr, MPFR_RNDN);
            mpfr_clears(l1, l2, l3, (mpfr_ptr)0);
        } else {
            mpfr_set_nan(out->data.mpfr);                   /* declined below */
        }
        mpfr_clears(a1, a2, a3, (mpfr_ptr)0);
    } else {
        mpfr_div(out->data.mpfr, g1, den, MPFR_RNDN);
    }
    mpfr_clears(nv, mv, g1, g2, g3, den, (mpfr_ptr)0);
    if (reflect_neg) mpfr_neg(out->data.mpfr, out->data.mpfr, MPFR_RNDN);

    if (mpfr_nan_p(out->data.mpfr) || mpfr_inf_p(out->data.mpfr)) {
        expr_free(out);
        return NULL;
    }
    return out;
}
#endif /* USE_MPFR */

/* True for an inexact real leaf (machine or MPFR). */
static bool binomial_is_inexact(const Expr* e) {
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    return false;
}

/* True when e is a Complex[..] value carrying at least one inexact part --
 * i.e. a numeric complex produced by N[..], as opposed to an exact Gaussian
 * like 1 + I. */
static bool binomial_inexact_complex(Expr* e) {
    Expr *re, *im;
    if (is_complex(e, &re, &im)) {
        return binomial_is_inexact(re) || binomial_is_inexact(im);
    }
    return false;
}

/* True for any Complex[..] operand, exact (1 + I) or inexact (2. + I). */
static bool binomial_is_complex(Expr* e) {
    Expr *re, *im;
    return is_complex(e, &re, &im);
}

/* True for an operand that makes the whole Binomial a numeric computation: an
 * inexact real (machine or MPFR) or a Complex[..] carrying an inexact part.
 * When either operand forces numeric AND a complex operand is present, the
 * generalised binomial is evaluated through the Gamma quotient (path 6) -- an
 * exact Gaussian sibling (1 + I) is then carried along by the Times/Plus
 * numeric contagion, so Binomial[1 + I, 5.] evaluates rather than falling
 * through to symbolic. */
static bool binomial_forces_numeric(Expr* e) {
    return binomial_is_inexact(e) || binomial_inexact_complex(e);
}

/* Build and evaluate  Gamma[n+1] / (Gamma[m+1] Gamma[n-m+1])  as an
 * expression.  This reuses Gamma's complex kernels (machine Lanczos and, under
 * USE_MPFR, the arbitrary-precision Spouge path) and the complex-arithmetic
 * folders rather than reimplementing complex Gamma here.  Returns the
 * evaluated expression; the caller checks it is actually numeric before
 * accepting it (a pole or a still-symbolic operand leaves an unevaluated
 * Gamma, which is rejected). */
static Expr* binomial_gamma_quotient(Expr* n, Expr* m) {
    Expr* np1 = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ expr_copy(n), expr_new_integer(1) }, 2);
    Expr* mp1 = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ expr_copy(m), expr_new_integer(1) }, 2);
    Expr* negm = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ expr_new_integer(-1), expr_copy(m) }, 2);
    Expr* nmm1 = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ expr_copy(n), negm, expr_new_integer(1) }, 3);

    Expr* gn  = expr_new_function(expr_new_symbol(SYM_Gamma), &np1,  1);
    Expr* gm  = expr_new_function(expr_new_symbol(SYM_Gamma), &mp1,  1);
    Expr* gnm = expr_new_function(expr_new_symbol(SYM_Gamma), &nmm1, 1);

    Expr* inv_gm  = expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ gm,  expr_new_integer(-1) }, 2);
    Expr* inv_gnm = expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ gnm, expr_new_integer(-1) }, 2);

    Expr* quotient = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ gn, inv_gm, inv_gnm }, 3);
    return eval_and_free(quotient);
}

/* An exact Integer, BigInt or Rational as an mpq (initialised here only on
 * success). */
static bool binomial_to_mpq(const Expr* e, mpq_t out) {
    if (expr_is_integer_like(e)) {
        mpz_t z;
        expr_to_mpz(e, z);
        mpq_init(out);
        mpq_set_z(out, z);
        mpz_clear(z);
        return true;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Rational &&
        expr_is_integer_like(e->data.function.args[0]) &&
        expr_is_integer_like(e->data.function.args[1])) {
        mpz_t a, b;
        expr_to_mpz(e->data.function.args[0], a);
        expr_to_mpz(e->data.function.args[1], b);
        mpq_init(out);
        mpq_set_num(out, a);
        mpq_set_den(out, b);
        mpq_canonicalize(out);
        mpz_clears(a, b, NULL);
        return true;
    }
    return false;
}

/* True when a Gamma survived the quotient's evaluation (it did not close). */
static bool binomial_has_gamma(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Gamma) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (binomial_has_gamma(e->data.function.args[i])) return true;
    return false;
}

static bool mpq_is_negative_integer(const mpq_t q) {
    return mpz_cmp_ui(mpq_denref(q), 1) == 0 && mpq_sgn(q) < 0;
}

/* Binomial[n, m] for exact rationals n, m, not both integers -- the reference's
 * closed forms of Gamma[n+1] / (Gamma[m+1] Gamma[n-m+1]):
 *   - a denominator pole (m or n - m a negative integer) with a finite
 *     numerator (n not a negative integer) gives 0: Binomial[1/3, 4/3] = 0;
 *   - n, m and n - m all multiples of 1/2: every Gamma is a rational multiple
 *     of a power of Sqrt[Pi], so the quotient is closed -- ComplexInfinity when
 *     n is a negative integer (Binomial[-2, 1/2]), else e.g.
 *     Binomial[0, 1/2] = 2/Pi.
 * Anything else (Binomial[1/3, 1/2]) returns NULL and stays symbolic. */
static Expr* binomial_exact_rational(Expr* arg_n, Expr* arg_m) {
    mpq_t n, m, d;
    if (!binomial_to_mpq(arg_n, n)) return NULL;
    if (!binomial_to_mpq(arg_m, m)) { mpq_clear(n); return NULL; }
    mpq_init(d);
    mpq_sub(d, n, m);
    Expr* out = NULL;
    bool n_pole = mpq_is_negative_integer(n);
    if (!n_pole && (mpq_is_negative_integer(m) || mpq_is_negative_integer(d))) {
        out = expr_new_integer(0);
    } else if (mpz_cmp_ui(mpq_denref(n), 2) <= 0 && mpz_cmp_ui(mpq_denref(m), 2) <= 0 &&
               mpz_cmp_ui(mpq_denref(d), 2) <= 0) {
        if (n_pole) {
            out = expr_new_symbol(SYM_ComplexInfinity);
        } else {
            Expr* val = binomial_gamma_quotient(arg_n, arg_m);
            if (val && !binomial_has_gamma(val)) out = val;
            else expr_free(val);
        }
    }
    mpq_clears(n, m, d, NULL);
    return out;
}

/* The largest k for which Binomial[n, k] (or Binomial[n, n - k]) is expanded
 * as the falling factorial: the reference expands a symbolic n only up to
 * k = 5 (Binomial[a + 5, 5] is a product, Binomial[a + 6, 6] stays), and an
 * explicit number n -- 28/3, 1 + I -- as far as the polynomial helper goes. */
static int64_t binomial_expand_cap(const Expr* n) {
    Expr *re, *im;
    if (expr_is_numeric_like(n) || is_complex((Expr*)n, &re, &im)) return 32;
    return 5;
}

/* Binomial[n, m] -- generalised binomial coefficient
 *
 *     Binomial[n, m] = Gamma[n+1] / (Gamma[m+1] * Gamma[n - m + 1])
 *
 * Evaluation strategy (first matching rule wins):
 *   1. Both args concrete integer-like: exact GMP via mpz_bin_ui, with
 *      Mathematica's Pascal extension Binomial[n, m] = (-1)^m Binomial[
 *      m - n - 1, m] for n < 0, m >= 0.
 *   2. Either arg machine-precision real: tgamma path -> EXPR_REAL.
 *   3. Symmetric identity: if Subtract[n, m] simplifies to a non-negative
 *      integer k <= 32 (k <= 5 for a symbolic n), expand Binomial[n, k] as a falling-factorial
 *      polynomial.  This catches Binomial[n, n-1] -> n,
 *      Binomial[9/2, 7/2] -> 9/2, Binomial[n+1, n-1] -> n (n+1) / 2, ...
 *   4. Concrete non-negative integer m <= 32 (5 for a symbolic n): expand
 *      Binomial[n, m] as a falling-factorial polynomial.  Handles
 *      Binomial[n, 4] -> n(n-1)(n-2)(n-3)/24 and lets the Times/Plus
 *      folders simplify complex / rational n (Binomial[1+I, 5]
 *      -> -1/12 - I/12).
 *   5. Arbitrary-precision real (MPFR) operand: the Gamma quotient in MPFR,
 *      so N[Binomial[7/3, 1/5], p] evaluates while the exact form stays
 *      symbolic.
 *   6. Complex numeric operand (a Complex[..] with an inexact part): the
 *      Gamma quotient evaluated as an expression, reusing Gamma's complex
 *      kernels -- N[Binomial[1/2 + I/3, 1/4]]. */
/* Whether Binomial[N, k] (0 <= k <= N) fits the exact-result cap: it is
 * below (e N / j)^j with j = min(k, N - k).  The bound overestimates by at
 * most ~22% (at j = N/2), so only answers near the cap are affected. */
static bool binomial_size_ok(double N, double k) {
    double j = (N - k < k) ? N - k : k;
    if (!(j > 0.0)) return true;
    return mth_exact_result_bits_ok(j * log2(2.718281828459045 * N / j));
}

/* r = Binomial[n, k] for n >= 0.  With n a machine word, mpz_bin_uiui:
 * GMP's dedicated algorithm (a table / limb-product / prime-sieve split by
 * size), ~1 us for Binomial[355, 150] against ~7 us for the general
 * mpz_bin_ui (a rising-factorial product) -- which made the 3 n^2 binomials
 * of an exact 256 x 256 inverse Hilbert matrix cost 1.9 s.  r may alias n. */
static void binomial_mpz_ui(mpz_t r, const mpz_t n, unsigned long k) {
    if (mpz_fits_ulong_p(n)) mpz_bin_uiui(r, mpz_get_ui(n), k);
    else                     mpz_bin_ui(r, n, k);
}

Expr* builtin_binomial(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* arg_n = res->data.function.args[0];
    Expr* arg_m = res->data.function.args[1];

    /* --- (0) machine integers, 0 <= m <= n: C(n, k), k = min(m, n - m), by
     * C(n - k + i, i) = C(n - k + i - 1, i - 1) (n - k + i) / i, each division
     * exact; an overflowing product falls through to GMP.  A table of
     * binomials (an inverse Hilbert matrix: three per entry) paid two mpz
     * conversions and an mpz binomial per call for word-sized answers. --- */
    if (arg_n->type == EXPR_INTEGER && arg_m->type == EXPR_INTEGER) {
        int64_t n = arg_n->data.integer, m = arg_m->data.integer;
        if (n >= 0 && m >= 0 && m <= n) {
            int64_t k = (n - m < m) ? n - m : m;
            int64_t r = 1, t;
            bool ovf = false;
            for (int64_t i = 1; i <= k && !ovf; i++) {
                ovf = ci_mul_i64(r, n - k + i, &t);
                r = t / i;
            }
            if (!ovf) return expr_new_integer(r);
        }
    }

    /* --- (1) exact integer / integer path. --- */
    if (expr_is_integer_like(arg_n) && expr_is_integer_like(arg_m)) {
        mpz_t n, m;
        expr_to_mpz(arg_n, n);
        expr_to_mpz(arg_m, m);

        if (mpz_sgn(m) < 0) {
            /* Both negative with m <= n: the Gamma quotient's poles cancel,
             * Binomial[n, m] = (-1)^(n-m) Binomial[-m-1, n-m] (Binomial[-1, -1]
             * is 1, Binomial[-2, -5] is -4).  Every other negative m is 0. */
            if (mpz_sgn(n) < 0 && mpz_cmp(m, n) <= 0) {
                mpz_t top, k;
                mpz_inits(top, k, NULL);
                mpz_neg(top, m);
                mpz_sub_ui(top, top, 1);             /* -m - 1 */
                mpz_sub(k, n, m);                    /* n - m >= 0 */
                Expr* out = NULL;
                if (mpz_fits_ulong_p(k) && binomial_size_ok(mpz_get_d(top), mpz_get_d(k))) {
                    unsigned long kk = mpz_get_ui(k);
                    binomial_mpz_ui(top, top, kk);
                    if (kk & 1UL) mpz_neg(top, top);
                    out = expr_bigint_normalize(expr_new_bigint_from_mpz(top));
                }
                mpz_clears(n, m, top, k, NULL);
                return out;
            }
            mpz_clears(n, m, NULL);
            return expr_new_integer(0);
        }
        if (mpz_sgn(n) >= 0 && mpz_cmp(m, n) > 0) {
            mpz_clears(n, m, NULL);
            return expr_new_integer(0);
        }
        /* Binomial[n, m] = Binomial[n, n - m] for 0 <= m <= n: take the
         * smaller index, so Binomial[2^70 + 1, 2^70] is 2^70 + 1. */
        if (mpz_sgn(n) >= 0) {
            mpz_t rest;
            mpz_init(rest);
            mpz_sub(rest, n, m);
            if (mpz_cmp(rest, m) < 0) mpz_set(m, rest);
            mpz_clear(rest);
        }
        /* mpz_bin_ui needs m to fit in unsigned long; pathologically
         * large m has no finite expansion we'd want anyway. */
        if (!mpz_fits_ulong_p(m)) {
            mpz_clears(n, m, NULL);
            return NULL;
        }
        unsigned long mk = mpz_get_ui(m);
        /* Binomial[N, k] < (e N / k)^k, N = n (or -n + k - 1 for negative n):
         * past the exact-result cap the call stays symbolic, as Factorial
         * does.  Binomial[2^63 - 1, 2^62] (~2^63 bits) aborted the process
         * inside GMP. */
        {
            double N = mpz_get_d(n), k = (double)mk;
            if (N < 0) N = -N + k - 1.0;
            if (!binomial_size_ok(N, k)) {
                mpz_clears(n, m, NULL);
                return NULL;
            }
        }
        mpz_t r;
        mpz_init(r);
        if (mpz_sgn(n) < 0) {
            /* Pascal extension for negative n. */
            mpz_t shifted;
            mpz_init(shifted);
            mpz_neg(shifted, n);
            mpz_add(shifted, shifted, m);
            mpz_sub_ui(shifted, shifted, 1);
            binomial_mpz_ui(r, shifted, mk);
            if (mk & 1UL) mpz_neg(r, r);
            mpz_clear(shifted);
        } else {
            binomial_mpz_ui(r, n, mk);
        }
        Expr* out = expr_bigint_normalize(expr_new_bigint_from_mpz(r));
        mpz_clears(n, m, r, NULL);
        return out;
    }

    /* --- (2) machine real path via tgamma.  Fires when either operand is a
     * machine real; the other may be any real-numeric leaf (integer, bigint,
     * rational, MPFR).  If an operand is symbolic/complex the path declines --
     * so Binomial[2.5, 1/5] evaluates numerically but Binomial[2.5, x] is left
     * symbolic, rather than both reading the sibling as 0. --- */
    if (arg_n->type == EXPR_REAL || arg_m->type == EXPR_REAL) {
        double nv, mv;
        if (binomial_to_double(arg_n, &nv) && binomial_to_double(arg_m, &mv)) {
            /* On the integer lattice the Gamma quotient has poles whose ratio
             * is finite; follow the exact path's conventions instead. */
            double sgn = 1.0;
            if (!binomial_lattice_d(&nv, &mv, &sgn)) return expr_new_real(0.0);
            /* sf_machine_binomial is the packed / NDArray / Compile kernel's
             * own helper, so the surfaces agree bit for bit (it was a tgamma
             * ratio here, lgamma sums there). It also answers 0. for an
             * integer-valued negative lower index of any size, where the
             * lattice step above stops at 2^53 and tgamma(-1.*^308 + 1) hit
             * its pole: Binomial[2., -1.*^308] was Indeterminate
             * (numeric-tower review G8). It declines only for a negative
             * integer n off the lattice, where the Gamma quotient below
             * keeps the old answer. Either way a degenerate value (the
             * quotient overflows well before the coefficient does) is
             * promoted to MPFR. */
            double v;
            if (sf_machine_binomial(nv, mv, &v))
                return numeric_promote_result_if_degenerate(expr_new_real(sgn * v), res);
            return numeric_promote_result_if_degenerate(
                expr_new_real(sgn * (tgamma(nv + 1.0) / (tgamma(mv + 1.0) * tgamma(nv - mv + 1.0)))), res);
        }
    }

    /* --- (3) symmetric identity: reduce when n - m is a small non-neg int.
     *
     * Warnings are muted around the Subtract evaluation: when n / m happen
     * to involve a 1/0 partial that lives only inside this exploratory
     * difference, the user is not subtracting -- we are -- so the
     * Power::infy diagnostic would be spurious. --- */
    {
        arith_warnings_mute_push();
        Expr* diff = expr_new_function(expr_new_symbol(SYM_Subtract),
            (Expr*[]){ expr_copy(arg_n), expr_copy(arg_m) }, 2);
        Expr* diff_eval = eval_and_free(diff);
        arith_warnings_mute_pop();

        int64_t k = -1;
        if (diff_eval && diff_eval->type == EXPR_INTEGER &&
            diff_eval->data.integer >= 0 && diff_eval->data.integer <= 32) {
            k = diff_eval->data.integer;
        }
        expr_free(diff_eval);

        if (k >= 0 && k <= binomial_expand_cap(arg_n)) {
            Expr* poly = binomial_polynomial(arg_n, k);
            if (poly) return poly;
        }
    }

    /* --- (4) concrete non-negative integer m: falling-factorial expand. --- */
    if (arg_m->type == EXPR_INTEGER && arg_m->data.integer >= 0 &&
        arg_m->data.integer <= binomial_expand_cap(arg_n)) {
        return binomial_polynomial(arg_n, arg_m->data.integer);
    }

    /* --- (4b) exact rationals off the integer lattice. --- */
    {
        Expr* out = binomial_exact_rational(arg_n, arg_m);
        if (out) return out;
    }

#ifdef USE_MPFR
    /* --- (5) arbitrary-precision real path via the Gamma quotient.  Placed
     * after (3)/(4) so an integer m keeps the exact falling-factorial form;
     * fires for N[Binomial[7/3, 1/5], prec] where both operands are MPFR. --- */
    if (arg_n->type == EXPR_MPFR || arg_m->type == EXPR_MPFR) {
        Expr* out = binomial_mpfr(arg_n, arg_m);
        if (out) return out;
    }
#endif

    /* --- (6) complex numeric path.  Fires when the computation is numeric --
     * an inexact operand is present (machine real 5., MPFR, or a Complex with
     * an inexact part) -- AND a complex operand is present, so the real-only
     * machine path (2) has already declined.  Evaluates the Gamma quotient,
     * reusing Gamma's machine-Lanczos / MPFR-Spouge complex kernels; any exact
     * complex operand (1 + I, 7 - 3 I) is numericalised by the Times/Plus
     * numeric contagion as the quotient folds.  So Binomial[1 + I, 5.] and
     * Binomial[2. + I, 7 - 3 I] both evaluate, while an exact Gaussian pair
     * (Binomial[1 + I, 2 + I]) has no inexact operand and stays symbolic.
     * Accepts the result only if it is numeric, so a pole or a symbolic
     * operand leaves Binomial symbolic. --- */
    if ((binomial_forces_numeric(arg_n) || binomial_forces_numeric(arg_m)) &&
        (binomial_is_complex(arg_n) || binomial_is_complex(arg_m))) {
        Expr* val = binomial_gamma_quotient(arg_n, arg_m);
        if (val && expr_is_numeric_like(val)) return val;
        expr_free(val);
    }

    return NULL;
}
