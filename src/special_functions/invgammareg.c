/* Mathilda -- InverseGammaRegularized[a, s].
 *
 *   InverseGammaRegularized[a, s]   the x >= 0 solving GammaRegularized[a, x] == s,
 *                                   i.e. the inverse of the UPPER regularized
 *                                   incomplete gamma function Q(a, x) in x.
 *
 * Convention (checked against the issue's reference value):
 *   GammaRegularized[2., 2.4392164832802052] == 0.3, so
 *   InverseGammaRegularized[2, 0.3] == 2.4392164832802052.
 *
 * Evaluation:
 *   exact special values   s == 0 -> Infinity,  s == 1 -> 0   (any a)
 *   numeric a > 0, real s in (0, 1), at least one inexact argument
 *       seed  : Numerical-Recipes / DiDonato-Morris style closed form, held as
 *               ln x so a tiny root (a < 1, s near 1) never underflows;
 *       solve : Halley iteration on r(x) = ln(Q(a, x)/s), Q' = -x^(a-1) e^-x/Gamma(a),
 *               safeguarded by a bracket [lo, hi] (Q is strictly decreasing in x),
 *               run in MPFR (mpfr_gamma_inc) at a working precision raised by the
 *               bits lost to the conditioning of s near 1.
 *       machine arguments use 53-bit output, MPFR arguments the lowest MPFR
 *       precision among the arguments.
 *   everything else (symbolic, exact s, a <= 0, s outside [0, 1], complex)
 *       stays unevaluated.
 * Without MPFR support the numeric branch declines.
 *
 * Attributes: Listable, NumericFunction, Protected.
 */
#include "invgammareg.h"
#include "ndarray.h"   /* NDBinaryKernel: machine-precision Compile[] / packed-array path */
#include "sym_names.h"

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>

#include "arithmetic.h"
#include "attr.h"
#include "expr.h"
#include "symtab.h"

#ifdef USE_MPFR
#include <mpfr.h>
#endif

#ifdef USE_MPFR

#define IGR_MAX_ITER 200

/* Load a real numeric Expr (Integer, int64 Rational, Real, MPFR) into `out`. */
static bool igr_load(const Expr* e, mpfr_t out) {
    int64_t n, d;
    if (e->type == EXPR_INTEGER) { mpfr_set_si(out, (long)e->data.integer, MPFR_RNDN); return true; }
    if (e->type == EXPR_REAL) { mpfr_set_d(out, e->data.real, MPFR_RNDN); return true; }
    if (e->type == EXPR_MPFR) { mpfr_set(out, e->data.mpfr, MPFR_RNDN); return true; }
    if (is_rational(e, &n, &d) && d != 0) {
        mpfr_set_si(out, (long)n, MPFR_RNDN);
        mpfr_div_si(out, out, (long)d, MPFR_RNDN);
        return true;
    }
    return false;
}

/* Seed ln x. lq = ln s, lp = ln(1 - s) (both doubles, finite). */
static double igr_seed_lnx(double a, double s_d, double lq, double lp) {
    if (a > 1.0) {
        double pp_ln = (s_d < 0.5) ? lq : lp;           /* ln min(P, Q) */
        double t = sqrt(-2.0 * pp_ln);
        double z = (2.30753 + t * 0.27061) / (1.0 + t * (0.99229 + t * 0.04481)) - t;
        if (s_d > 0.5) z = -z;                          /* P < 0.5 */
        double base = 1.0 - 1.0 / (9.0 * a) - z / (3.0 * sqrt(a));
        double x = a * base * base * base;
        if (!(x > 1e-3)) x = 1e-3;
        /* Tiny s: the leading asymptotics x = L + (a-1) ln L - lgamma(a). */
        if (lq < -20.0) {
            double L = -lq;
            double xa = L + (a - 1.0) * log(L) - lgamma(a);
            if (xa > x) x = xa;
        }
        return log(x);
    }
    {   /* a <= 1: P(a, x) ~ x^a / Gamma(a+1) for small x */
        double t = 1.0 - a * (0.253 + a * 0.12);
        if (lp < log(t)) return (lp - log(t)) / a;      /* P < t */
        return log(1.0 - (lq - log(1.0 - t)));
    }
}

/* Solve Q(a, x) = s for 0 < s < 1, a > 0 into `out` (prec `prec`). */
static bool igr_solve(mpfr_t out, const mpfr_t a, const mpfr_t s, mpfr_prec_t prec) {
    mpfr_prec_t wp = prec + 40;
    {   /* conditioning when s is near 1: P = 1 - s has few significant bits */
        mpfr_t p; mpfr_init2(p, wp + 64);
        mpfr_ui_sub(p, 1, s, MPFR_RNDN);
        if (mpfr_zero_p(p) || mpfr_sgn(p) <= 0) { mpfr_clear(p); return false; }
        long e = (long)mpfr_get_exp(p);
        if (e < 0) wp += (mpfr_prec_t)(-e);
        mpfr_clear(p);
    }
    mpfr_t A, S, x, lo, hi, q, ga, lga, f, d, u, h, xn, t;
    mpfr_inits2(wp, A, S, x, lo, hi, q, ga, lga, f, d, u, h, xn, t, (mpfr_ptr)0);
    bool hi_set = false, ok = false;
    mpfr_set(A, a, MPFR_RNDN);
    mpfr_set(S, s, MPFR_RNDN);
    mpfr_set_zero(lo, 1);
    mpfr_gamma(ga, A, MPFR_RNDN);
    mpfr_lngamma(lga, A, MPFR_RNDN);  /* a > 0: no sign issue */

    {   /* seed */
        double a_d = mpfr_get_d(A, MPFR_RNDN), s_d = mpfr_get_d(S, MPFR_RNDN);
        mpfr_log(t, S, MPFR_RNDN);
        double lq = mpfr_get_d(t, MPFR_RNDN);
        mpfr_ui_sub(t, 1, S, MPFR_RNDN);
        mpfr_log(t, t, MPFR_RNDN);
        double lp = mpfr_get_d(t, MPFR_RNDN);
        double lx = igr_seed_lnx(a_d, s_d, lq, lp);
        if (!isfinite(lx)) lx = 0.0;
        mpfr_set_d(x, lx, MPFR_RNDN);
        mpfr_exp(x, x, MPFR_RNDN);
    }

    for (int it = 0; it < IGR_MAX_ITER; it++) {
        mpfr_gamma_inc(q, A, x, MPFR_RNDN);
        mpfr_div(q, q, ga, MPFR_RNDN);                  /* Q(a, x) */
        mpfr_sub(f, q, S, MPFR_RNDN);                   /* f = Q - s */
        if (mpfr_zero_p(f)) { ok = true; break; }
        if (mpfr_sgn(f) > 0) { mpfr_set(lo, x, MPFR_RNDN); }   /* x too small */
        else { mpfr_set(hi, x, MPFR_RNDN); hi_set = true; }
        /* d = x^(a-1) e^-x / Gamma(a) = -f' */
        mpfr_log(t, x, MPFR_RNDN);
        mpfr_sub_ui(u, A, 1, MPFR_RNDN);
        mpfr_mul(t, t, u, MPFR_RNDN);
        mpfr_sub(t, t, x, MPFR_RNDN);
        mpfr_sub(t, t, lga, MPFR_RNDN);
        mpfr_exp(d, t, MPFR_RNDN);
        /* Halley on r(x) = ln(Q(x)/s) rather than on Q - s: r is nearly linear
         * in x where Q is exponentially small (a tiny s), where the plain
         * residual makes Newton crawl one unit per step.
         *   r'  = -d/Q,   r''/r' = f''/f' + d/Q = (a-1)/x - 1 + d/Q. */
        bool have = !mpfr_zero_p(d) && mpfr_number_p(d) && !mpfr_zero_p(q);
        if (have) {
            mpfr_div(u, f, S, MPFR_RNDN);
            mpfr_log1p(u, u, MPFR_RNDN);                /* r = ln(Q/s) */
            mpfr_mul(u, u, q, MPFR_RNDN);
            mpfr_div(u, u, d, MPFR_RNDN);
            mpfr_neg(u, u, MPFR_RNDN);                  /* u = r/r' */
            mpfr_sub_ui(h, A, 1, MPFR_RNDN);
            mpfr_div(h, h, x, MPFR_RNDN);
            mpfr_sub_ui(h, h, 1, MPFR_RNDN);
            mpfr_div(t, d, q, MPFR_RNDN);
            mpfr_add(h, h, t, MPFR_RNDN);               /* r''/r' */
            mpfr_mul(h, h, u, MPFR_RNDN);
            mpfr_div_2ui(h, h, 1, MPFR_RNDN);
            mpfr_ui_sub(h, 1, h, MPFR_RNDN);            /* 1 - u r''/(2 r') */
            if (mpfr_zero_p(h) || !mpfr_number_p(h)) have = false;
            else { mpfr_div(h, u, h, MPFR_RNDN); mpfr_sub(xn, x, h, MPFR_RNDN); }
        }
        if (have && mpfr_number_p(xn) && mpfr_sgn(xn) > 0) {
            /* Converged: the Halley step is below the target precision.  Checked
             * before the bracket test, which a step of ~0 would otherwise trip. */
            mpfr_sub(t, xn, x, MPFR_RNDN);
            if (mpfr_zero_p(t) ||
                mpfr_get_exp(t) < mpfr_get_exp(xn) - (mpfr_exp_t)(prec + 10)) {
                mpfr_set(x, xn, MPFR_RNDN);
                ok = true;
                break;
            }
        }
        bool bad = !have || !mpfr_number_p(xn) || mpfr_sgn(xn) <= 0 ||
                   mpfr_cmp(xn, lo) <= 0 || (hi_set && mpfr_cmp(xn, hi) >= 0);
        if (bad) {
            if (hi_set) {
                mpfr_add(xn, lo, hi, MPFR_RNDN);
                mpfr_div_2ui(xn, xn, 1, MPFR_RNDN);
            } else {
                mpfr_mul_2ui(xn, x, 1, MPFR_RNDN);
            }
        }
        mpfr_set(x, xn, MPFR_RNDN);
    }
    if (ok) mpfr_set(out, x, MPFR_RNDN);
    mpfr_clears(A, S, x, lo, hi, q, ga, lga, f, d, u, h, xn, t, (mpfr_ptr)0);
    return ok && mpfr_number_p(out);
}
#endif /* USE_MPFR */

static bool igr_is_zero_int(const Expr* e) { return e->type == EXPR_INTEGER && e->data.integer == 0; }
static bool igr_is_one_int(const Expr* e)  { return e->type == EXPR_INTEGER && e->data.integer == 1; }

Expr* builtin_inversegammaregularized(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* a = res->data.function.args[0];
    Expr* s = res->data.function.args[1];

    /* Exact special values, valid for any a. */
    if (igr_is_zero_int(s)) return expr_new_symbol(SYM_Infinity);
    if (igr_is_one_int(s))  return expr_new_integer(0);

#ifdef USE_MPFR
    bool a_mach = a->type == EXPR_REAL, s_mach = s->type == EXPR_REAL;
    bool a_mp = a->type == EXPR_MPFR,   s_mp = s->type == EXPR_MPFR;
    if (!(a_mach || s_mach || a_mp || s_mp)) return NULL;       /* both exact */
    bool machine = a_mach || s_mach;
    mpfr_prec_t prec = 53;
    if (!machine) {
        prec = 0;
        if (a_mp) prec = mpfr_get_prec(a->data.mpfr);
        if (s_mp && (prec == 0 || mpfr_get_prec(s->data.mpfr) < prec)) prec = mpfr_get_prec(s->data.mpfr);
    }
    mpfr_t A, S, R;
    mpfr_init2(A, prec + 64);
    mpfr_init2(S, (s_mp ? mpfr_get_prec(s->data.mpfr) : 64) + 64);
    mpfr_init2(R, prec);
    Expr* out = NULL;
    if (igr_load(a, A) && igr_load(s, S) && mpfr_number_p(A) && mpfr_number_p(S) &&
        mpfr_sgn(A) > 0) {
        int c0 = mpfr_sgn(S), c1 = mpfr_cmp_ui(S, 1);
        if (c0 == 0) out = expr_new_symbol(SYM_Infinity);
        else if (c1 == 0) out = machine ? expr_new_real(0.0) : expr_new_mpfr_from_si(0, prec);
        else if (c0 > 0 && c1 < 0 && igr_solve(R, A, S, prec)) {
            if (machine) out = expr_new_real(mpfr_get_d(R, MPFR_RNDN));
            else out = expr_new_mpfr_copy(R);
        }
    }
    mpfr_clears(A, S, R, (mpfr_ptr)0);
    return out;
#else
    (void)a;
    return NULL;
#endif
}

#ifdef USE_MPFR
/* Machine-precision element kernel for Compile[] and packed arrays: a real
 * a > 0 and real s in (0, 1).  s == 0, s == 1 and everything else decline, so
 * the scalar builtin (exact Infinity / 0, or unevaluated) answers them. */
static bool igr_kernel_c(double ar, double ai, double sr, double si,
                         double* orr, double* oi) {
    if (ai != 0.0 || si != 0.0) return false;
    if (!(isfinite(ar) && ar > 0.0 && isfinite(sr) && sr > 0.0 && sr < 1.0)) return false;
    mpfr_t A, S, R;
    mpfr_init2(A, 53 + 64);
    mpfr_init2(S, 53 + 64);
    mpfr_init2(R, 53);
    mpfr_set_d(A, ar, MPFR_RNDN);
    mpfr_set_d(S, sr, MPFR_RNDN);
    bool ok = igr_solve(R, A, S, 53);
    if (ok) { *orr = mpfr_get_d(R, MPFR_RNDN); *oi = 0.0; ok = isfinite(*orr); }
    mpfr_clears(A, S, R, (mpfr_ptr)0);
    return ok;
}
static const NDBinaryKernel NDKB_InverseGammaRegularized =
    { igr_kernel_c, true, NULL, NULL, false, NULL, NULL, false };
#endif

void invgammareg_init(void) {
    symtab_add_builtin("InverseGammaRegularized", builtin_inversegammaregularized);
    symtab_set_docstring("InverseGammaRegularized",
        "InverseGammaRegularized[a, s]\n"
        "\tgives the x solving GammaRegularized[a, x] == s (inverse of the upper\n"
        "\tregularized incomplete gamma function in its second argument), for\n"
        "\ta > 0 and 0 <= s <= 1. InverseGammaRegularized[a, 0] = Infinity,\n"
        "\tInverseGammaRegularized[a, 1] = 0. Numeric at machine and arbitrary precision.");
    symtab_get_def("InverseGammaRegularized")->attributes |=
        (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED);
#ifdef USE_MPFR
    symtab_set_ndarray_binary_kernel("InverseGammaRegularized", &NDKB_InverseGammaRegularized);
#endif
}
