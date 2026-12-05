/*
 * nint_result.c -- NIntegrate: diagnostics and result construction (goal warnings, MPFR result, precision caps).
 *
 * Part of the NIntegrate implementation (see nint.c and nint_internal.h).
 */

#include "nint_internal.h"

/* ------------------------------------------------------------------ *
 *  Diagnostics                                                        *
 * ------------------------------------------------------------------ */

void ni_warn(const char* tag, const char* fmt, ...) {
    /* Suppressed while an enclosing numeric probe holds the arithmetic-warning
     * mute (see arith_warnings_mute_push).  In particular, iterated
     * multidimensional NIntegrate evaluates each outer sample by running an
     * *inner* NIntegrate over the remaining variables; the inner integral's
     * convergence diagnostics are sampling noise — only the outer integral's
     * verdict should reach the user. */
    va_list ap;
    va_start(ap, fmt);
    mth_message_v(g_arith_warnings_muted, "NIntegrate", tag, fmt, ap);
    va_end(ap);
}
Expr* ni_from_complex_d(double _Complex c) {
    double r = creal(c), i = cimag(c);
    double ar = fabs(r), ai = fabs(i);
    /* Chop a component that is pure numerical noise relative to the other — in
     * particular the ~machine-epsilon imaginary part that Power[-x, n] leaves
     * behind when a real integrand is sampled at negative abscissae.  Genuine
     * complex (contour) results have components of comparable magnitude and are
     * untouched. */
    if (ai <= 1e-12 * ar) i = 0.0;
    else if (ar <= 1e-12 * ai) r = 0.0;
    if (i == 0.0) return expr_new_real(r);
    return make_complex(expr_new_real(r), expr_new_real(i));
}

#ifdef USE_MPFR
/* `out` (consumed) with its precision lowered to what an absolute error of
 * 2^noise_l2 leaves, when that is below target_bits: a real or complex MPFR
 * number is rounded to those bits and NIntegrate::precw reports it.  Any
 * other result is returned as it is. */
Expr* ni_cap_precision(Expr* out, double noise_l2, long target_bits,
                               bool endpoint) {
    Expr *re = NULL, *im = NULL;
    bool cpx = is_complex(out, &re, &im);
    if (!cpx) re = out;
    if (re->type != EXPR_MPFR || (cpx && im->type != EXPR_MPFR)) return out;
    double mag = de_mpfr_log2_l1(re->data.mpfr, cpx ? im->data.mpfr : re->data.mpfr);
    if (!cpx) mag = de_mpfr_log2_abs(re->data.mpfr);
    if (!isfinite(mag)) return out;
    double acc = mag - noise_l2;
    if (!(acc < (double)target_bits)) return out;
    long nb = acc > 2.0 ? (long)floor(acc) : 2;
    if (endpoint)
        ni_warn("precw", "an endpoint of the integration range could not be "
                "evaluated to the WorkingPrecision; the result has about %.3g "
                "digits.", numeric_bits_to_digits(nb));
    else
        ni_warn("precw", "an endpoint cancellation in the integrand could not be "
                "resolved past the precision of its inexact constants; the result "
                "has about %.3g digits.", numeric_bits_to_digits(nb));
    mpfr_t r, i;
    mpfr_init2(r, (mpfr_prec_t)nb);
    mpfr_set(r, re->data.mpfr, MPFR_RNDN);
    Expr* nout;
    if (cpx) {
        mpfr_init2(i, (mpfr_prec_t)nb);
        mpfr_set(i, im->data.mpfr, MPFR_RNDN);
        nout = make_complex(expr_new_mpfr_move(r), expr_new_mpfr_move(i));
    } else {
        nout = expr_new_mpfr_move(r);
    }
    expr_free(out);
    return nout;
}

/* Build a result from a guarded-precision (re,im) pair: round to target_bits,
 * chop a noise-level imaginary part, return real or Complex. */
Expr* ni_mpfr_build(const mpfr_t re, const mpfr_t im, long target_bits) {
    mpfr_t r, i;
    mpfr_init2(r, (mpfr_prec_t)target_bits);
    mpfr_init2(i, (mpfr_prec_t)target_bits);
    mpfr_set(r, re, MPFR_RNDN);
    mpfr_set(i, im, MPFR_RNDN);
    /* Noise-level test in log2 (1e-12 = 2^-39.86), so a result beyond the
     * double range keeps a genuine imaginary part (Inf <= 1e-12 Inf was true). */
    double ar = de_mpfr_log2_abs(r);
    double ai = de_mpfr_log2_abs(i);
    const double L_CHOP = -39.863137138648348;   /* log2(1e-12) */
    Expr* out;
    if (mpfr_zero_p(i) || ai <= L_CHOP + ar) {
        out = expr_new_mpfr_copy(r);
    } else if (ar <= L_CHOP + ai) {
        mpfr_set_zero(r, 1);
        out = make_complex(expr_new_mpfr_copy(r), expr_new_mpfr_copy(i));
    } else {
        out = make_complex(expr_new_mpfr_copy(r), expr_new_mpfr_copy(i));
    }
    mpfr_clear(r);
    mpfr_clear(i);
    return out;
}
#endif /* USE_MPFR */
/* Standard AccuracyGoal/PrecisionGoal shortfall warning (nc_accuracy.h).  Warns
 * only when the achieved error estimate actually exceeds the combined tolerance
 * 10^-a + |result| 10^-p, and stays silent under an enclosing numeric probe's
 * warning mute (as ni_warn does), so an inner iterated integral's convergence
 * noise never reaches the user.  The caller keeps returning its best estimate. */
void ni_warn_goal(const NiOpts* o, double achieved_err, double result_mag) {
    if (g_arith_warnings_muted) return;
    /* a machine pass that left the double range is re-run in MPFR, which
     * gives its own verdict; an MPFR pass (any sample of a machine-precision
     * geometry probe may have set the flag) is the final one and warns */
    if (!o->prec_mpfr && g_ni_beyond && !g_ni_escalated) return;
    double a_dig, p_dig;
    ni_effective_goals(o, &a_dig, &p_dig);
    double tol = nc_combined_tol(a_dig, p_dig, result_mag, ni_wp_digits(o));
    if (achieved_err > tol) nc_warn_goal("NIntegrate", achieved_err, tol);
}

#ifdef USE_MPFR
/* The goal warning for an MPFR run that did not converge.  A result (or level
 * difference) beyond the double range cannot be compared through doubles, so
 * the shortfall is stated without the numbers; the driver's own convergence
 * test, which is scale-free, has already said the goal was missed. */
void ni_warn_goal_mpfr(const NiOpts* o, bool in_range,
                              double achieved_err, double result_mag) {
    if (in_range) { ni_warn_goal(o, achieved_err, result_mag); return; }
    if (g_arith_warnings_muted) return;
    mth_message("NIntegrate", "accgl",
                "requested accuracy goal not met; returning the best "
                "approximation obtained.");
}
#endif
