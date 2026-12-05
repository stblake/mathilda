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
    return ni_round_result(out, nb);
}

/* `out` (consumed) rounded to `bits` when it is a real or complex MPFR
 * number; anything else is returned as it is. */
Expr* ni_round_result(Expr* out, long bits) {
    Expr *re = NULL, *im = NULL;
    bool cpx = is_complex(out, &re, &im);
    if (!cpx) re = out;
    if (re->type != EXPR_MPFR || (cpx && im->type != EXPR_MPFR)) return out;
    long nb = bits < 2 ? 2 : bits;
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

/* `out` (consumed) labelled with `acc_bits` of precision -- the bits its
 * relative error estimate leaves -- when that is below target_bits; at least
 * NI_LABEL_MIN_BITS, so a run that met nothing still prints a leading digit. */
#define NI_LABEL_MIN_BITS 4
Expr* ni_label_precision(Expr* out, double acc_bits, long target_bits) {
    if (!(acc_bits < (double)target_bits)) return out;
    long nb = acc_bits > NI_LABEL_MIN_BITS ? (long)floor(acc_bits) : NI_LABEL_MIN_BITS;
    return ni_round_result(out, nb);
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
    if (!o->prec_mpfr && o->cx->beyond && !o->cx->escalated) return;
    double a_dig, p_dig;
    ni_effective_goals(o, &a_dig, &p_dig);
    double tol = nc_combined_tol(a_dig, p_dig, result_mag, ni_wp_digits(o));
    if (!(achieved_err > tol)) return;
    /* The specific message for why the rules stopped (NiContext.fail_kind);
     * the generic accgl only where none applies. */
    const NiContext* cx = o->cx;
    int kind = cx->fail_kind;
    /* a one-dimensional rule that stopped short without reaching any cap */
    if (kind == NI_FAIL_NONE && cx->ndim == 1) kind = NI_FAIL_SLOW;
    switch (kind) {
    case NI_FAIL_MAXP:
        ni_warn("maxp", "The integral failed to converge after %ld integrand "
                "evaluations. NIntegrate obtained an integral estimate of "
                "magnitude %.6g with error estimate %.3g.",
                cx->fail_count, result_mag, achieved_err);
        return;
    case NI_FAIL_NCVB:
        if (cx->fail_var && isfinite(cx->fail_near))
            ni_warn("ncvb", "NIntegrate failed to converge to prescribed "
                    "accuracy after %ld recursive bisections in %s near {%s} = "
                    "{%.6g}. NIntegrate obtained an integral estimate of "
                    "magnitude %.6g with error estimate %.3g.",
                    cx->fail_count, cx->fail_var, cx->fail_var, cx->fail_near,
                    result_mag, achieved_err);
        else
            ni_warn("ncvb", "NIntegrate failed to converge to prescribed "
                    "accuracy after %ld recursive bisections. NIntegrate "
                    "obtained an integral estimate of magnitude %.6g with "
                    "error estimate %.3g.",
                    cx->fail_count, result_mag, achieved_err);
        return;
    case NI_FAIL_EINCR:
        ni_warn("eincr", "The global error of the strategy GlobalAdaptive has "
                "increased more than %ld times. The global error is expected to "
                "decrease monotonically after a number of integrand evaluations. "
                "Suspect one of the following: the working precision is "
                "insufficient for the specified precision goal; the integrand is "
                "highly oscillatory or it is not a (piecewise) smooth function; "
                "or the true value of the integral is 0. NIntegrate obtained an "
                "integral estimate of magnitude %.6g with error estimate %.3g.",
                cx->fail_count, result_mag, achieved_err);
        return;
    case NI_FAIL_SLOW:
        ni_warn("slwcon", "Numerical integration converging too slowly; suspect "
                "one of the following: singularity, value of the integration is "
                "0, highly oscillatory integrand, or WorkingPrecision too small. "
                "NIntegrate obtained an integral estimate of magnitude %.6g with "
                "error estimate %.3g.", result_mag, achieved_err);
        return;
    default:
        nc_warn_goal("NIntegrate", achieved_err, tol);
        return;
    }
}

void ni_note_fail(NiContext* cx, int kind, long count, double near,
                  const char* var) {
    if (!cx || kind <= cx->fail_kind) return;
    cx->fail_kind = kind;
    cx->fail_count = count;
    cx->fail_near = near;
    cx->fail_var = var;
}

void ni_note_gk(const NiOpts* o, const GkResult* R, int max_subdiv,
                long max_eval, const char* var, double x_scale,
                double x_shift) {
    if (R->status != GK_NOCONV) return;
    NiContext* cx = o->cx;
    double near = x_scale * 0.5 * (R->worst_a + R->worst_b) + x_shift;
    /* the loop stops when one more bisection (30 samples) would pass the
     * evaluation cap; the cap is the user's only under an explicit MaxPoints */
    long cap = max_eval > 0 ? max_eval : (long)(max_subdiv + 1) * 15L + 30L;  /* gkadapt's own default */
    bool evals_out = R->n_eval + 30 > cap;
    if (o->max_points > 0 && evals_out) {
        ni_note_fail(cx, NI_FAIL_MAXP, R->n_eval, near, var);
        cx->budget_spent = true;
    } else if (R->n_subdiv >= max_subdiv || evals_out) {
        long lim = (long)(NI_GK_EINCR_FRACTION * R->n_subdiv);
        bool eincr = R->n_subdiv >= NI_GK_EINCR_MIN && R->n_err_incr > lim;
        ni_note_fail(cx, eincr ? NI_FAIL_EINCR : NI_FAIL_NCVB,
                     eincr ? (long)R->n_err_incr : (long)R->n_subdiv, near, var);
        if (o->max_recursion >= 0) cx->budget_spent = true;
    } else {
        ni_note_fail(cx, NI_FAIL_SLOW, 0, near, var);
    }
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

/* A WorkingPrecision run whose integrand values carried fewer bits than the
 * working precision (NiContext.sample_bits). */
bool ni_samples_short(const NiOpts* o) {
    return o->prec_mpfr && o->cx->sample_bits > 0
        && o->cx->sample_bits < o->target_bits;
}

/* The precision bookkeeping of a finished WorkingPrecision run (o the
 * caller's options, o->cx the call's context).  Consumes and returns `out`. */
Expr* ni_finish_precision(Expr* out, const NiOpts* o) {
    const NiContext* cx = o->cx;
    /* WorkingPrecision asked of an integrand whose values carry fewer digits:
     * the rules stop at the noise floor of those values (they no longer spin
     * through every level), and the shortfall is reported. */
    if (out && ni_samples_short(o)) {
        if (!g_arith_warnings_muted)
            ni_warn("precw", "the precision of the integrand values (%.3g digits) is "
                    "less than the WorkingPrecision (%.3g digits).",
                    numeric_bits_to_digits(cx->sample_bits),
                    numeric_bits_to_digits(o->target_bits));
#ifdef USE_MPFR
        /* and the result carries at most the values' precision (the noise
         * floor the rules stopped at), not the WorkingPrecision */
        if (!cx->escalated) out = ni_round_result(out, cx->sample_bits);
#endif
    }
#ifdef USE_MPFR
    /* An endpoint cancellation the guard could not resolve (see
     * NiContext.guard_noise_l2): the result carries only the digits that
     * error leaves, never the WorkingPrecision it did not reach. */
    if (out && o->prec_mpfr && isfinite(cx->guard_noise_l2))
        out = ni_cap_precision(out, cx->guard_noise_l2, o->target_bits, false);
    /* An exact endpoint that numericalised short of the working precision:
     * the result carries the endpoint's relative precision at most. */
    if (out && o->prec_mpfr && cx->endpoint_bits > 0
        && cx->endpoint_bits < o->target_bits) {
        Expr *cre = NULL, *cim = NULL;
        Expr* mag = is_complex(out, &cre, &cim) ? cre : out;
        if (mag->type == EXPR_MPFR && mpfr_number_p(mag->data.mpfr)
            && !mpfr_zero_p(mag->data.mpfr))
            out = ni_cap_precision(out,
                                   de_mpfr_log2_abs(mag->data.mpfr)
                                       - (double)cx->endpoint_bits,
                                   o->target_bits, true);
    }
#endif
    return out;
}

#ifdef USE_MPFR
/* The result of a one-dimensional MPFR run: (re, im) times `sign` (+-1, the
 * orientation; re and im are negated in place), rounded to the requested
 * precision, with the goal warning when the rule did not converge (`conv`,
 * its error estimate `abserr`).  NULL when a component is not a number. */
Expr* ni_mpfr_result(mpfr_t re, mpfr_t im, double sign, bool conv,
                     double abserr, const NiOpts* o) {
    if (sign < 0) { mpfr_neg(re, re, MPFR_RNDN); mpfr_neg(im, im, MPFR_RNDN); }
    double rmag = hypot(mpfr_get_d(re, MPFR_RNDN), mpfr_get_d(im, MPFR_RNDN));
    bool in_range = isfinite(rmag) && isfinite(abserr);
    Expr* out = (mpfr_number_p(re) && mpfr_number_p(im))
              ? ni_mpfr_build(re, im, o->target_bits) : NULL;
    if (out && !conv) ni_warn_goal_mpfr(o, in_range, abserr, rmag);
    /* A run that stopped short of its goal is labelled with the digits its
     * error estimate leaves, never the WorkingPrecision it did not reach.  A
     * converged run met a PrecisionGoal of WorkingPrecision - 2 under
     * Automatic (NI_MPFR_GOAL_MARGIN), or the goal the user set, and keeps the
     * requested precision: the estimates of a converged rule are no guide to
     * its digits (a tanh-sinh level difference bounds the PREVIOUS level's
     * error -- 1/Sqrt[x] at WorkingPrecision 20 is exact with an estimate
     * that would leave 10 digits).  A result within its own error of 0 has no
     * relative precision to state.  The machine-equivalent re-run of a machine
     * pass keeps its 53 bits, as machine results print; a run on
     * machine-precision samples is capped by ni_finish_precision. */
    if (out && !conv && in_range && abserr > 0.0 && abserr < rmag
        && !o->cx->escalated && !ni_samples_short(o))
        out = ni_label_precision(out, log2(rmag) - log2(abserr), o->target_bits);
    return out;
}
#endif
