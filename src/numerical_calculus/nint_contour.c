/*
 * nint_contour.c -- NIntegrate: complex contours, rays and Cauchy principal values.
 *
 * Part of the NIntegrate implementation (see nint.c and nint_internal.h).
 */

#include "nint_internal.h"

/* Integral along a piecewise-linear contour through `nodes[0..nnodes-1]` in the
 * complex plane.  Each segment z(t) = z0 + t(z1-z0), t in [0,1], contributes
 * (z1-z0) * ∫_0^1 f(z(t)) dt via the affine abscissa map in NiCtx.  Real nodes
 * are the degenerate case: the contour collapses to the real axis and the
 * intermediate nodes simply split the integral (handling interior singularities
 * at those points through the tanh-sinh rule). */
Expr* ni_run_contour(Expr* body, const char* var,
                            const double _Complex* nodes, int nnodes,
                            const NiOpts* o) {
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    NiCtx ctx;
    ni_ctx_init(&ctx, body, &bind, numeric_machine_spec(), o->cx);

#ifdef USE_MPFR
    /* Real nodes at WorkingPrecision: the segments are real intervals, so each
     * runs on the MPFR finite-interval path (the machine segment rules below
     * would silently compute a high-precision request in doubles). */
    bool real_nodes = true;
    for (int i = 0; i < nnodes; i++)
        if (cimag(nodes[i]) != 0.0) real_nodes = false;
    if (o->prec_mpfr && real_nodes) {
        ctx.spec.mode = NUMERIC_MODE_MPFR;
        ctx.spec.bits = o->bits;
        ctx.ac_enabled = true;
        long bits = o->bits;
        mpfr_t tr, ti, re, im;
        mpfr_inits2(bits, tr, ti, re, im, (mpfr_ptr)0);
        mpfr_set_zero(tr, 1); mpfr_set_zero(ti, 1);
        bool conv = true, ok = true;
        double err_sum = 0.0;
        for (int i = 0; i < nnodes - 1 && ok; i++) {
            double a = creal(nodes[i]), b = creal(nodes[i + 1]);
            if (a == b) continue;
            bool rev = a > b;
            double abserr;
            if (!ni_mpfr_finite(&ctx, rev ? b : a, rev ? a : b, o, re, im, &abserr))
                conv = false;
            if (!mpfr_number_p(re) || !mpfr_number_p(im)) { ok = false; break; }
            if (rev) { mpfr_neg(re, re, MPFR_RNDN); mpfr_neg(im, im, MPFR_RNDN); }
            mpfr_add(tr, tr, re, MPFR_RNDN);
            mpfr_add(ti, ti, im, MPFR_RNDN);
            err_sum += abserr;
        }
        ni_bind_restore(&bind);
        Expr* out = ok ? ni_mpfr_result(tr, ti, 1.0, conv, err_sum, o) : NULL;
        mpfr_clears(tr, ti, re, im, (mpfr_ptr)0);
        autocompiled_free(ctx.ac);
        autocompiled_free(ctx.ac_prec);
        return out;
    }
#endif

    double _Complex total = 0.0;
    double total_err = 0.0;
    bool all_conv = true, any_fail = false;
    for (int i = 0; i < nnodes - 1; i++) {
        double _Complex z0 = nodes[i], z1 = nodes[i + 1];
        if (z1 == z0) continue;                 /* zero-length segment */
        if (cimag(z0) == 0.0 && cimag(z1) == 0.0) {
            /* A real segment is integrated in x itself, not through the affine
             * t-map: the cascade's oscillatory-endpoint rule applies only on
             * the plain real axis, so with the map NIntegrate[x^a Sin[a/(2 - x)],
             * {x, 0, 1, 2}] lost it on [1, 2] and settled on a Gauss-Kronrod
             * value 6e-5 off (a = 0.138) that {x, 0, 2} got right. */
            double ra = creal(z0), rb = creal(z1), sg = 1.0;
            if (ra > rb) { double t = ra; ra = rb; rb = t; sg = -1.0; }
            ctx.x_scale = 1.0;
            ctx.x_shift = 0.0;
            ctx.ep_lo = ra; ctx.ep_hi = rb;
            NiAtt a = ni_core_finite(&ctx, ra, rb, o);
            if (!a.have) { any_fail = true; break; }
            total += sg * a.val;
            total_err += a.err;
            if (!a.conv) all_conv = false;
            continue;
        }
        ctx.x_scale = z1 - z0;
        ctx.x_shift = z0;
        ctx.ep_lo = 0.0; ctx.ep_hi = 1.0;
        NiAtt a = ni_core_finite(&ctx, 0.0, 1.0, o);
        if (!a.have) { any_fail = true; break; }
        total += (z1 - z0) * a.val;
        total_err += cabs(z1 - z0) * a.err;     /* segment error scaled like its value */
        if (!a.conv) all_conv = false;
    }
    ni_bind_restore(&bind);

    if (any_fail) return NULL;
    if (!all_conv) ni_warn_goal(o, total_err, cabs(total));
    return ni_from_complex_d(total);
}

/* Integral along the complex ray  z(s) = z0 + dir·s,  s in [0, ∞), via exp-sinh
 * (dz = dir ds).  The overall result is multiplied by `sign` (for a reversed
 * orientation).  The real semi-infinite cases keep their dedicated path. */
Expr* ni_run_ray(Expr* body, const char* var, double _Complex z0,
                        double _Complex dir, double sign, const NiOpts* o) {
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    NiCtx ctx;
    ni_ctx_init(&ctx, body, &bind, numeric_machine_spec(), o->cx);
    ctx.x_scale = dir;
    ctx.x_shift = z0;

    double reltol, abstol;
    ni_machine_tols(o, &reltol, &abstol);
    double _Complex val; double abserr;
    bool conv = dequad_halfline_machine(ni_sample_machine, &ctx, 0.0, reltol,
                                        ni_de_levels(o), &val, &abserr);
    ni_bind_restore(&bind);

    val *= dir * sign;
    if (!isfinite(creal(val)) || !isfinite(cimag(val))) return NULL;
    if (!conv) ni_warn_goal(o, abserr, cabs(val));
    return ni_from_complex_d(val);
}

/* Evaluate the (complex) integrand at a real abscissa with the variable bound. */
static bool ni_eval_complex_at(Expr* body, NiBind* bind, NumericSpec spec,
                               double x, double _Complex* out) {
    Expr* xe = expr_new_real(x);
    ni_bind_set(bind, xe);
    expr_free(xe);
    eval_clock_bump();
    Expr* raw = ni_sample_eval(body);
    if (!raw) return false;
    Expr* num = numericalize(raw, spec);
    expr_free(raw);
    if (!num) return false;
    bool ok = ni_to_complex(num, out);
    expr_free(num);
    return ok && isfinite(creal(*out)) && isfinite(cimag(*out));
}

typedef struct { Expr* body; NiBind* bind; NumericSpec spec; double c; } NiPvCtx;

/* Symmetric sample F(t) = f(c+t) + f(c-t): the simple-pole singularity of a
 * Cauchy principal value cancels between the mirrored points, leaving a finite
 * integrand whose integral over (0,d] equals the PV over [c-d, c+d]. */
static bool ni_pv_sym(void* vctx, double t, double _Complex* out) {
    NiPvCtx* p = (NiPvCtx*)vctx;
    double _Complex v1, v2;
    if (!ni_eval_complex_at(p->body, p->bind, p->spec, p->c + t, &v1)) return false;
    if (!ni_eval_complex_at(p->body, p->bind, p->spec, p->c - t, &v2)) return false;
    *out = v1 + v2;
    return true;
}

static bool ni_pv_plain(void* vctx, double x, double _Complex* out) {
    NiPvCtx* p = (NiPvCtx*)vctx;
    return ni_eval_complex_at(p->body, p->bind, p->spec, x, out);
}

/* Cauchy principal value of ∫_a^b f dx with simple poles at the sorted points
 * pts[0..npts-1] in (a,b).  Each pole's subinterval uses the symmetric mirror
 * rule; the remainder is ordinary adaptive quadrature. */
Expr* ni_run_pv(Expr* body, const char* var, double a, double b,
                       double* pts, int npts, const NiOpts* o) {
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    NiPvCtx ctx;
    ctx.body = body; ctx.bind = &bind; ctx.spec = numeric_machine_spec();

    double reltol, abstol;
    ni_machine_tols(o, &reltol, &abstol);
    int max_subdiv; long max_eval;
    ni_gk_budget(o, &max_subdiv, &max_eval);

    /* Subinterval boundaries: a, midpoints between consecutive poles, b.
     * Every piece's status, error and budget verdict (ni_note_gk) is kept,
     * and a piece that stopped short gives the call its goal message. */
    double _Complex total = 0.0;
    double total_err = 0.0;
    bool ok = true, conv = true;
    for (int i = 0; i < npts; i++) {
        double L = (i == 0) ? a : 0.5 * (pts[i - 1] + pts[i]);
        double R = (i == npts - 1) ? b : 0.5 * (pts[i] + pts[i + 1]);
        double c = pts[i];
        double d = fmin(c - L, R - c);
        ctx.c = c;
        GkResult Rs = gk_integrate_machine(ni_pv_sym, &ctx, 0.0, d,
                                           abstol, reltol, max_subdiv, max_eval, true);
        if (Rs.status == GK_NONNUMERIC) { ok = false; break; }
        /* the symmetric rule's abscissa t is the distance from the pole */
        ni_note_gk(o, &Rs, max_subdiv, max_eval, var, 1.0, c);
        total += Rs.value;
        total_err += Rs.abs_err;
        if (Rs.status != GK_OK) conv = false;
        if (c - d > L) {
            GkResult Rl = gk_integrate_machine(ni_pv_plain, &ctx, L, c - d,
                                               abstol, reltol, max_subdiv, max_eval, true);
            if (Rl.status == GK_NONNUMERIC) { ok = false; break; }
            ni_note_gk(o, &Rl, max_subdiv, max_eval, var, 1.0, 0.0);
            total += Rl.value;
            total_err += Rl.abs_err;
            if (Rl.status != GK_OK) conv = false;
        }
        if (c + d < R) {
            GkResult Rr = gk_integrate_machine(ni_pv_plain, &ctx, c + d, R,
                                               abstol, reltol, max_subdiv, max_eval, true);
            if (Rr.status == GK_NONNUMERIC) { ok = false; break; }
            ni_note_gk(o, &Rr, max_subdiv, max_eval, var, 1.0, 0.0);
            total += Rr.value;
            total_err += Rr.abs_err;
            if (Rr.status != GK_OK) conv = false;
        }
    }
    ni_bind_restore(&bind);
    if (!ok) return NULL;
    if (!conv) ni_warn_goal(o, total_err, cabs(total));
    return ni_from_complex_d(total);
}
