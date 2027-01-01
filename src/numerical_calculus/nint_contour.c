/*
 * nint_contour.c -- NIntegrate: complex contours, rays and Cauchy principal values.
 *
 * Part of the NIntegrate implementation (see nint.c and nint_internal.h).
 */

#include "nint_internal.h"

#ifdef USE_MPFR
/* ------------------------------------------------------------------ *
 *  WorkingPrecision on complex lines                                  *
 * ------------------------------------------------------------------ *
 *
 * A complex segment z0 -> z1 is the affine image z = z0 + t (z1 - z0) of the
 * real parameter interval [0, 1], and a complex ray z0 + dir s, s >= 0, the
 * image of the half line; dz = (z1 - z0) dt (resp. dir ds).  So the MPFR
 * real-line rules integrate them unchanged, given a sampler that forms the
 * complex abscissa at the working precision and evaluates the integrand
 * there.  The machine sampler's affine map (NiCtx.x_scale / x_shift) holds the
 * map in doubles, which is exactly what must not happen at WorkingPrecision:
 * a node such as Exp[I Pi/3] carries 53 bits as a double.  The map's
 * coefficients are therefore taken from the iterator's own nodes,
 * numericalised at the working precision (ni_node_mpfr). */

/* The sampler state of one complex line at the working precision. */
typedef struct {
    NiCtx*        c;        /* body, binding, MPFR spec, the call's context */
    mpfr_t        z0r, z0i; /* the line's origin                            */
    mpfr_t        dr, di;   /* its direction (segment: z1 - z0)              */
    AutoCompiled* acz;      /* the body compiled for complex MPFR inputs     */
    bool          tried;    /* compilation attempted                         */
} NiMpLine;

/* f at the numeric abscissa `v` (consumed), into (re, im) at the working
 * precision: the compiled complex program when there is one, else the
 * interpreter (whose delivered precision is recorded for precw, as the real
 * MPFR sampler records it). */
static bool ni_mp_eval_at(NiMpLine* L, Expr* v, mpfr_t re, mpfr_t im) {
    NiCtx* c = L->c;
    if (!L->tried) {
        L->tried = true;
        Expr* vsym = expr_new_symbol(c->bind->name);
        const Expr* vs[1] = { vsym };
        L->acz = autocompile_new_prec_z(c->body, vs, 1, (long)c->spec.bits);
        expr_free(vsym);
    }
    Expr* num = NULL;
    if (L->acz) num = autocompiled_eval_mpfr(L->acz, (const Expr* const*)&v);
    if (!num) {
        ni_bind_set(c->bind, v);
        eval_clock_bump();
        Expr* raw = ni_sample_eval(c->body);
        if (!raw) { expr_free(v); return false; }
        long nb = 0;
        Expr *nre, *nim;
        const Expr* parts[2] = { raw, NULL };
        if (is_complex(raw, &nre, &nim)) { parts[0] = nre; parts[1] = nim; }
        for (int i = 0; i < 2 && parts[i]; i++) {
            long pb = parts[i]->type == EXPR_REAL ? 53
                    : parts[i]->type == EXPR_MPFR ? (long)mpfr_get_prec(parts[i]->data.mpfr) : 0;
            if (pb && (!nb || pb < nb)) nb = pb;
        }
        if (nb && (!c->cx->sample_bits || nb < c->cx->sample_bits)) c->cx->sample_bits = nb;
        num = numericalize(raw, c->spec);
        expr_free(raw);
    }
    expr_free(v);
    if (!num) return false;
    bool inexact;
    bool ok = get_approx_mpfr(num, re, im, &inexact);
    if (ok && (!mpfr_number_p(re) || !mpfr_number_p(im))) ok = false;
    expr_free(num);
    return ok;
}

#define NI_RAY_QUIET_EXP 10

/* DeQuadSampleMPFR on the line: f(z0 + t d). */
static bool ni_mpline_sample(void* vp, const mpfr_t t, mpfr_t out_re, mpfr_t out_im) {
    NiMpLine* L = (NiMpLine*)vp;
    mpfr_prec_t p = (mpfr_prec_t)L->c->spec.bits;
    if (mpfr_get_prec(t) > p) p = mpfr_get_prec(t);
    mpfr_t wr, wi;
    mpfr_inits2(p, wr, wi, (mpfr_ptr)0);
    mpfr_mul(wr, t, L->dr, MPFR_RNDN);
    mpfr_add(wr, wr, L->z0r, MPFR_RNDN);
    mpfr_mul(wi, t, L->di, MPFR_RNDN);
    mpfr_add(wi, wi, L->z0i, MPFR_RNDN);
    Expr* v = mpfr_zero_p(wi) ? expr_new_mpfr_copy(wr)
            : make_complex(expr_new_mpfr_copy(wr), expr_new_mpfr_copy(wi));
    mpfr_clears(wr, wi, (mpfr_ptr)0);
    /* The far tail of a ray (|t| > 2^NI_RAY_QUIET_EXP): exp-sinh samples
     * parameters up to e^(e^t), where an exponentially decaying integrand
     * underflows even MPFR's exponent range (General::unfl, Underflow[]).
     * Such a sample is negligible by construction and ends the tail; its
     * diagnostics are not the user's. */
    if (mpfr_get_exp(t) > NI_RAY_QUIET_EXP) {
        unsigned long fired0 = mth_msg_fired_count();
        mth_msg_suppress_push();
        bool ok = ni_mp_eval_at(L, v, out_re, out_im);
        mth_msg_suppress_pop();
        mth_msg_fired_restore(fired0);
        return ok;
    }
    return ni_mp_eval_at(L, v, out_re, out_im);
}

static void ni_mpline_init(NiMpLine* L, NiCtx* c, long bits) {
    L->c = c;
    mpfr_inits2(bits, L->z0r, L->z0i, L->dr, L->di, (mpfr_ptr)0);
    L->acz = NULL;
    L->tried = false;
}

static void ni_mpline_clear(NiMpLine* L) {
    mpfr_clears(L->z0r, L->z0i, L->dr, L->di, (mpfr_ptr)0);
    autocompiled_free(L->acz);
    L->acz = NULL;
}

/* The working-precision value of the contour node whose machine value is `z`:
 * the iterator node (o->spec_nodes) that numericalises to z, at o->bits, else
 * z itself.  An exact node that came back short of the working precision
 * lowers the result's precision (NiContext.endpoint_bits, as for a real
 * endpoint). */
static void ni_node_mpfr(const NiOpts* o, double _Complex z, mpfr_t re, mpfr_t im) {
    mpfr_set_d(re, creal(z), MPFR_RNDN);
    mpfr_set_d(im, cimag(z), MPFR_RNDN);
    if (!o->spec_nodes) return;
    NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = o->bits;
    mpfr_t r, i;
    mpfr_inits2(o->bits, r, i, (mpfr_ptr)0);
    for (size_t k = 0; k < o->spec_nnodes; k++) {
        Expr* ev = eval_and_free(expr_copy(o->spec_nodes[k]));
        Expr* num = ev ? numericalize(ev, sp) : NULL;
        bool inexact, hit = false;
        if (num && get_approx_mpfr(num, r, i, &inexact)
            && mpfr_number_p(r) && mpfr_number_p(i)) {
            double _Complex md = NAN;
            Expr* mn = numericalize(ev, numeric_machine_spec());
            if (!mn || !ni_to_complex(mn, &md)) md = NAN;
            expr_free(mn);
            double _Complex cr = mpfr_get_d(r, MPFR_RNDN) + I * mpfr_get_d(i, MPFR_RNDN);
            if (cr == z || md == z) {
                mpfr_set(re, r, MPFR_RNDN);
                mpfr_set(im, i, MPFR_RNDN);
                hit = true;
                if (!internal_contains_inexact(ev)) {
                    long nb = numeric_min_inexact_bits(num);
                    if (nb > 0 && nb < o->target_bits
                        && (o->cx->endpoint_bits == 0 || nb < o->cx->endpoint_bits))
                        o->cx->endpoint_bits = nb;
                }
            }
        }
        expr_free(num);
        expr_free(ev);
        if (hit) break;
    }
    mpfr_clears(r, i, (mpfr_ptr)0);
}

/* ∫_0^1 of the line sampler L (Clenshaw-Curtis for an integrand analytic on
 * the segment, which a contour usually is, else tanh-sinh), into (re, im);
 * returns convergence, with the level difference in *abserr. */
static bool ni_mpline_unit(NiMpLine* L, const NiOpts* o, mpfr_t re, mpfr_t im,
                           double* abserr) {
    long bits = o->bits;
    mpfr_t a0, a1;
    mpfr_inits2(bits, a0, a1, (mpfr_ptr)0);
    mpfr_set_ui(a0, 0, MPFR_RNDN);
    mpfr_set_ui(a1, 1, MPFR_RNDN);
    bool conv = false;
    CcCache* cc = ccquad_cache_new(bits);
    long tb = o->target_bits > 0 ? o->target_bits : bits;
    double prt = pow(2.0, -(double)tb);
    if (prt > ni_mpfr_reltol(o) || !(prt > 0.0)) prt = ni_mpfr_reltol(o);
    double cerr;
    if (ccquad_mpfr_upto(ni_mpline_sample, L, a0, a1, bits, prt, NULL, cc, 4,
                         re, im, &cerr)) {
        conv = true;
        *abserr = cerr;
    }
    ccquad_cache_free(cc);
    if (!conv)
        conv = denint_tanhsinh_mpfr(ni_mpline_sample, L, a0, a1, bits,
                                    ni_mpfr_reltol(o), ni_mpfr_levels(o),
                                    re, im, abserr);
    mpfr_clears(a0, a1, (mpfr_ptr)0);
    return conv;
}

/* (re, im) += (xr + i xi)(yr + i yi), at the precision of re. */
static void ni_mp_addmul(mpfr_t re, mpfr_t im, const mpfr_t xr, const mpfr_t xi,
                         const mpfr_t yr, const mpfr_t yi) {
    mpfr_t p, q;
    mpfr_inits2(mpfr_get_prec(re), p, q, (mpfr_ptr)0);
    mpfr_mul(p, xr, yr, MPFR_RNDN);
    mpfr_mul(q, xi, yi, MPFR_RNDN);
    mpfr_sub(p, p, q, MPFR_RNDN);
    mpfr_add(re, re, p, MPFR_RNDN);
    mpfr_mul(p, xr, yi, MPFR_RNDN);
    mpfr_mul(q, xi, yr, MPFR_RNDN);
    mpfr_add(p, p, q, MPFR_RNDN);
    mpfr_add(im, im, p, MPFR_RNDN);
    mpfr_clears(p, q, (mpfr_ptr)0);
}

/* A piecewise-linear contour through nodes[] at the working precision: real
 * segments on the MPFR real-interval engine (its endpoint and singularity
 * handling included), complex ones through the line sampler.  NULL when a
 * segment has no numeric value. */
static Expr* ni_run_contour_mpfr(NiCtx* ctx, NiBind* bind,
                                 const double _Complex* nodes, int nnodes,
                                 const NiOpts* o) {
    long bits = o->bits;
    ctx->spec.mode = NUMERIC_MODE_MPFR;
    ctx->spec.bits = bits;
    ctx->ac_enabled = true;
    mpfr_t tr, ti, re, im, ar, ai, br, bi;
    mpfr_inits2(bits, tr, ti, re, im, ar, ai, br, bi, (mpfr_ptr)0);
    mpfr_set_zero(tr, 1); mpfr_set_zero(ti, 1);
    bool conv = true, ok = true;
    double err_sum = 0.0;
    /* The pieces of a real range split at its jumps and kinks are parts of
     * one integral: each is run to the goal on the whole -- an absolute
     * floor of the relative goal times the largest piece integrated so far
     * (NiOpts.mp_abs_floor) -- not to relative digits of itself.  A piece
     * next to a jump whose location is known only to the working precision
     * holds a sliver of the other side's value (If[x + y > 2, 0, 1] with an
     * MPFR y: x + y rounds to 2 just past the split), and run to its own
     * relative goal it chased 1e-18 for 5 s per outer node of an iterated
     * integral.  The widest piece goes first, to set the scale; a piece whose
     * error exceeds both the floor and its own relative goal (the magnitude
     * probe missed a peak) is run again at its own goal. */
    int order[NI_SING_MAX + NI_MAX_EXCLUSIONS + 2];
    int nord = 0;
    bool reorder = nnodes - 1 <= (int)(sizeof order / sizeof order[0]);
    for (int i = 0; i < nnodes - 1; i++) {
        if (!reorder) break;
        order[nord++] = i;
    }
    if (reorder) {
        for (int i = 1; i < nord; i++)                    /* widest first */
            for (int k = i; k > 0 && cabs(nodes[order[k] + 1] - nodes[order[k]])
                                      > cabs(nodes[order[k - 1] + 1] - nodes[order[k - 1]]); k--) {
                int t = order[k]; order[k] = order[k - 1]; order[k - 1] = t;
            }
    }
    double rel_goal = ni_mpfr_reltol(o), piece_max = 0.0;
    /* The scale of the whole, before any piece runs: the machine L1
     * estimates of every real piece.  The widest piece alone could not set
     * it when it is worth nothing (the inner integral of an iterated one at
     * x = 2 - 10^-10, If[x + y > 2, 0, 1] on y in [0, 1]: the wide piece past
     * the jump is 0, the narrow one before it 10^-20), and then the zero
     * piece, holding a rounding sliver of the other side's value at its end,
     * ran to relative digits of that junk: 9 s an inner integral under the
     * DoubleExponential rule. */
    if (reorder) {
        for (int i = 0; i < nnodes - 1; i++) {
            double _Complex z0 = nodes[i], z1 = nodes[i + 1];
            if (z0 == z1 || cimag(z0) != 0.0 || cimag(z1) != 0.0) continue;
            double a = creal(z0) < creal(z1) ? creal(z0) : creal(z1);
            double b = creal(z0) < creal(z1) ? creal(z1) : creal(z0);
            ctx->x_scale = 1.0; ctx->x_shift = 0.0;
            ctx->ep_lo = a; ctx->ep_hi = b;
            double m = ni_mpfr_l1_probe(ctx, a, b);
            if (isfinite(m)) piece_max += m;
        }
    }
    for (int ii = 0; ii < nnodes - 1 && ok; ii++) {
        int i = reorder ? order[ii] : ii;
        double _Complex z0 = nodes[i], z1 = nodes[i + 1];
        if (z0 == z1) continue;
        double abserr = 0.0;
        if (cimag(z0) == 0.0 && cimag(z1) == 0.0) {
            double a = creal(z0), b = creal(z1);
            bool rev = a > b;
            ctx->x_scale = 1.0; ctx->x_shift = 0.0;
            ctx->ep_lo = rev ? b : a; ctx->ep_hi = rev ? a : b;
            NiOpts op = *o;
            /* never below the floor the whole run was handed (the inner
             * integral of an iterated one, issue #315) */
            op.mp_abs_floor = fmax(o->mp_abs_floor,
                                   (reorder && piece_max > 0.0) ? rel_goal * piece_max : 0.0);
            bool pconv = ni_mpfr_finite(ctx, rev ? b : a, rev ? a : b, &op, re, im, &abserr);
            if (op.mp_abs_floor > 0.0 && mpfr_number_p(re) && mpfr_number_p(im)) {
                double mag = hypot(mpfr_get_d(re, MPFR_RNDN), mpfr_get_d(im, MPFR_RNDN));
                if (abserr > op.mp_abs_floor && abserr > rel_goal * mag) {
                    ctx->ep_lo = rev ? b : a; ctx->ep_hi = rev ? a : b;
                    pconv = ni_mpfr_finite(ctx, rev ? b : a, rev ? a : b, o, re, im, &abserr);
                }
            }
            if (!pconv) conv = false;
            if (!mpfr_number_p(re) || !mpfr_number_p(im)) { ok = false; break; }
            {
                double mag = hypot(mpfr_get_d(re, MPFR_RNDN), mpfr_get_d(im, MPFR_RNDN));
                if (isfinite(mag) && mag > piece_max) piece_max = mag;
            }
            if (rev) { mpfr_neg(re, re, MPFR_RNDN); mpfr_neg(im, im, MPFR_RNDN); }
            mpfr_add(tr, tr, re, MPFR_RNDN);
            mpfr_add(ti, ti, im, MPFR_RNDN);
            err_sum += abserr;
            continue;
        }
        NiMpLine L;
        ni_mpline_init(&L, ctx, bits);
        ni_node_mpfr(o, z0, ar, ai);
        ni_node_mpfr(o, z1, br, bi);
        mpfr_set(L.z0r, ar, MPFR_RNDN);
        mpfr_set(L.z0i, ai, MPFR_RNDN);
        mpfr_sub(L.dr, br, ar, MPFR_RNDN);
        mpfr_sub(L.di, bi, ai, MPFR_RNDN);
        if (!ni_mpline_unit(&L, o, re, im, &abserr)) conv = false;
        if (!mpfr_number_p(re) || !mpfr_number_p(im)) ok = false;
        else {
            ni_mp_addmul(tr, ti, L.dr, L.di, re, im);
            err_sum += cabs(z1 - z0) * abserr;
        }
        ni_mpline_clear(&L);
    }
    ni_bind_restore(bind);
    Expr* out = ok ? ni_mpfr_result(tr, ti, 1.0, conv, err_sum, o) : NULL;
    mpfr_clears(tr, ti, re, im, ar, ai, br, bi, (mpfr_ptr)0);
    return out;
}

/* The direction of a complex ray at the working precision, from the
 * iterator's infinite node (DirectedInfinity[d] after evaluation; any
 * positive multiple of d is as good, since the integral along the ray does
 * not depend on its parametrisation's speed), else the machine direction. */
static void ni_ray_dir_mpfr(const NiOpts* o, double _Complex dir, mpfr_t dr, mpfr_t di) {
    mpfr_set_d(dr, creal(dir), MPFR_RNDN);
    mpfr_set_d(di, cimag(dir), MPFR_RNDN);
    if (!o->spec_nodes) return;
    NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = o->bits;
    for (size_t k = 0; k < o->spec_nnodes; k++) {
        Expr* ev = eval_and_free(expr_copy(o->spec_nodes[k]));
        double _Complex md;
        bool hit = false;
        if (ev && ev->type == EXPR_FUNCTION && ev->data.function.arg_count == 1
            && ev->data.function.head->type == EXPR_SYMBOL
            && ev->data.function.head->data.symbol.name == SYM_DirectedInfinity
            && ni_infinity_dir(ev, &md) && cabs(md) > 0.0
            && cabs(md / cabs(md) - dir / cabs(dir)) < 1e-12) {
            Expr* num = numericalize(ev->data.function.args[0], sp);
            mpfr_t r, i;
            mpfr_inits2(o->bits, r, i, (mpfr_ptr)0);
            bool inexact;
            if (num && get_approx_mpfr(num, r, i, &inexact)
                && mpfr_number_p(r) && mpfr_number_p(i)
                && !(mpfr_zero_p(r) && mpfr_zero_p(i))) {
                mpfr_set(dr, r, MPFR_RNDN);
                mpfr_set(di, i, MPFR_RNDN);
                hit = true;
            }
            mpfr_clears(r, i, (mpfr_ptr)0);
            expr_free(num);
        }
        expr_free(ev);
        if (hit) return;
    }
}
#endif /* USE_MPFR */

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
    /* At WorkingPrecision every segment is integrated in MPFR: a real one on
     * the real-interval engine, a complex one through the working-precision
     * line map (the machine segment rules below would silently compute a
     * high-precision request in doubles). */
    if (o->prec_mpfr) {
        Expr* out = ni_run_contour_mpfr(&ctx, &bind, nodes, nnodes, o);
        autocompiled_free(ctx.ac);
        autocompiled_free(ctx.ac_prec);
        return out;
    }
#endif

    /* the compiled sampler (real abscissae; a complex segment's samples
     * fall through to the interpreter): the pieces of a real range split at
     * its kinks and singular points (1/Sqrt[Abs[x - 0.3]], 1.2 ms, every
     * sample interpreted) compile like the range itself */
    ctx.ac_enabled = true;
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
    autocompiled_free(ctx.ac);
    autocompiled_free(ctx.ac_prec);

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

#ifdef USE_MPFR
    /* At WorkingPrecision: exp-sinh in MPFR along the ray, its origin and
     * direction taken at the working precision. */
    if (o->prec_mpfr) {
        long bits = o->bits;
        ctx.spec.mode = NUMERIC_MODE_MPFR;
        ctx.spec.bits = bits;
        NiMpLine L;
        ni_mpline_init(&L, &ctx, bits);
        ni_node_mpfr(o, z0, L.z0r, L.z0i);
        ni_ray_dir_mpfr(o, dir, L.dr, L.di);
        mpfr_t s0, re, im, tr, ti;
        mpfr_inits2(bits, s0, re, im, tr, ti, (mpfr_ptr)0);
        mpfr_set_zero(s0, 1);
        double abserr = 0.0;
        bool conv = dequad_halfline_mpfr(ni_mpline_sample, &L, s0, bits,
                                         ni_mpfr_reltol(o), ni_mpfr_levels(o),
                                         re, im, &abserr);
        ni_bind_restore(&bind);
        mpfr_set_zero(tr, 1); mpfr_set_zero(ti, 1);
        ni_mp_addmul(tr, ti, L.dr, L.di, re, im);
        double dmag = hypot(mpfr_get_d(L.dr, MPFR_RNDN), mpfr_get_d(L.di, MPFR_RNDN));
        Expr* out = ni_mpfr_result(tr, ti, sign, conv, abserr * dmag, o);
        mpfr_clears(s0, re, im, tr, ti, (mpfr_ptr)0);
        ni_mpline_clear(&L);
        autocompiled_free(ctx.ac);
        autocompiled_free(ctx.ac_prec);
        return out;
    }
#endif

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

#ifdef USE_MPFR
/* The principal value at WorkingPrecision.  The symmetric sample
 * F(t) = f(c+t) + f(c-t) is only finite in the limit if both abscissae are
 * exactly c +- t from the integrand's own pole: rounded to the working
 * precision, c + t and c - t sit at distances t(1 + e1), t(1 + e2) from it,
 * and the 1/t parts no longer cancel -- an error ~ eps/t^2 per sample, which a
 * tanh-sinh node at t = 2^-200 turns into an O(1) error.  So the two
 * abscissae are formed with enough bits to hold c +- t exactly (capped at
 * NI_GD_MAX_EXTRA extra bits), from a pole that is itself carried to that
 * precision: an exact pole (1/3 in 1/(x - 1/3)) is numericalised again at the
 * precision a deeper node needs -- at the working precision alone it would
 * stand 2^-bits off the pole the interpreter evaluates, and the principal
 * value of 1/(x - 1/3) on [0, 1] came out -2.3 for Log[2].  Such a sample is
 * evaluated by the interpreter at that precision. */
typedef struct {
    NiCtx*  c;
    mpfr_ptr cm;      /* the pole at (at least) the working precision     */
    Expr*   pole;     /* its exact value (borrowed), or NULL: cm is exact */
} NiPvMp;

/* The exact value of the pole whose machine value is c: an iterator node or
 * an Exclusions point that numericalises to c and is not itself inexact
 * (evaluated; caller frees), else NULL. */
static Expr* ni_pv_pole_expr(const NiOpts* o, double c) {
    Expr* const* cand[2] = { o->spec_nodes, NULL };
    size_t ncand[2] = { o->spec_nodes ? o->spec_nnodes : 0, 0 };
    Expr* ex = o->exclusions;
    Expr* one[1];
    if (ex) {
        if (ex->type == EXPR_FUNCTION && ex->data.function.head->type == EXPR_SYMBOL
            && ex->data.function.head->data.symbol.name == SYM_List) {
            cand[1] = ex->data.function.args; ncand[1] = ex->data.function.arg_count;
        } else { one[0] = ex; cand[1] = one; ncand[1] = 1; }
    }
    for (int s = 0; s < 2; s++)
        for (size_t k = 0; k < ncand[s]; k++) {
            Expr* ev = eval_and_free(expr_copy(cand[s][k]));
            if (!ev) continue;
            double md;
            Expr* mn = internal_contains_inexact(ev) ? NULL
                     : numericalize(ev, numeric_machine_spec());
            bool hit = mn && ni_to_double_real(mn, &md) && md == c;
            expr_free(mn);
            if (hit) return ev;
            expr_free(ev);
        }
    return NULL;
}

static bool ni_pv_sym_mpfr(void* vp, const mpfr_t t, mpfr_t out_re, mpfr_t out_im) {
    NiPvMp* p = (NiPvMp*)vp;
    long bits = (long)p->c->spec.bits;
    long need = bits;
    if (!mpfr_zero_p(p->cm) && !mpfr_zero_p(t)) {
        long gap = (long)mpfr_get_exp(p->cm) - (long)mpfr_get_exp(t);
        if (gap > 0) need += gap;
        need += (long)mpfr_get_prec(t) > bits ? (long)mpfr_get_prec(t) - bits + 2 : 2;
    }
    if (need > bits + NI_GD_MAX_EXTRA) need = bits + NI_GD_MAX_EXTRA;
    if (p->pole && need > (long)mpfr_get_prec(p->cm)) {
        NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = need + 64;
        Expr* num = numericalize(p->pole, sp);
        mpfr_t r, i;
        mpfr_inits2((mpfr_prec_t)(need + 64), r, i, (mpfr_ptr)0);
        bool inexact;
        if (num && get_approx_mpfr(num, r, i, &inexact) && mpfr_number_p(r)) {
            mpfr_set_prec(p->cm, (mpfr_prec_t)(need + 64));
            mpfr_set(p->cm, r, MPFR_RNDN);
        }
        mpfr_clears(r, i, (mpfr_ptr)0);
        expr_free(num);
    }
    mpfr_t x, vr, vi;
    mpfr_init2(x, (mpfr_prec_t)need);
    mpfr_inits2((mpfr_prec_t)bits, vr, vi, (mpfr_ptr)0);
    mpfr_add(x, p->cm, t, MPFR_RNDN);
    bool ok = ni_sample_mpfr(p->c, x, out_re, out_im);
    if (ok) {
        mpfr_sub(x, p->cm, t, MPFR_RNDN);
        ok = ni_sample_mpfr(p->c, x, vr, vi);
    }
    if (ok) {
        mpfr_add(out_re, out_re, vr, MPFR_RNDN);
        mpfr_add(out_im, out_im, vi, MPFR_RNDN);
    }
    mpfr_clears(x, vr, vi, (mpfr_ptr)0);
    return ok;
}

/* ∫_lo^hi f at the working precision on a piece free of poles (its ends may
 * be singular: the range's own endpoints), into (re, im). */
static bool ni_pv_plain_mpfr(NiCtx* ctx, mpfr_srcptr lo, mpfr_srcptr hi, const NiOpts* o,
                             mpfr_t re, mpfr_t im, double* abserr) {
    long bits = o->bits;
    CcCache* cc = ccquad_cache_new(bits);
    long tb = o->target_bits > 0 ? o->target_bits : bits;
    double prt = pow(2.0, -(double)tb);
    if (prt > ni_mpfr_reltol(o) || !(prt > 0.0)) prt = ni_mpfr_reltol(o);
    bool conv = ccquad_mpfr_upto(ni_sample_mpfr, ctx, lo, hi, bits, prt, NULL, cc, 4,
                                 re, im, abserr);
    ccquad_cache_free(cc);
    if (!conv)
        conv = denint_tanhsinh_mpfr(ni_sample_mpfr, ctx, lo, hi, bits, ni_mpfr_reltol(o),
                                    ni_mpfr_levels(o), re, im, abserr);
    return conv;
}

static Expr* ni_run_pv_mpfr(Expr* body, NiBind* bind, double a, double b,
                            const double* pts, int npts, double sign, const NiOpts* o) {
    long bits = o->bits;
    NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = bits;
    NiCtx ctx;
    ni_ctx_init(&ctx, body, bind, sp, o->cx);
    ctx.ac_enabled = true;
    ctx.ep_lo = a; ctx.ep_hi = b;
    mpfr_t* cm = malloc(sizeof(mpfr_t) * (size_t)npts);
    /* each pole at the working precision: its exact value (an iterator node
     * or an Exclusions point) numericalised, else the iterator's double */
    NumericSpec psp; psp.mode = NUMERIC_MODE_MPFR; psp.bits = bits;
    for (int i = 0; i < npts; i++) {
        mpfr_init2(cm[i], bits);
        ni_endpoint_mpfr(o, pts[i], cm[i]);
        Expr* pe = ni_pv_pole_expr(o, pts[i]);
        Expr* num = pe ? numericalize(pe, psp) : NULL;
        mpfr_t r, im0;
        mpfr_inits2(bits, r, im0, (mpfr_ptr)0);
        bool inexact;
        if (num && get_approx_mpfr(num, r, im0, &inexact) && mpfr_number_p(r))
            mpfr_set(cm[i], r, MPFR_RNDN);
        mpfr_clears(r, im0, (mpfr_ptr)0);
        expr_free(num);
        expr_free(pe);
    }
    mpfr_t am, bm, L, R, d, t0, lo, hi, re, im, tr, ti;
    mpfr_inits2(bits, am, bm, L, R, d, t0, lo, hi, re, im, tr, ti, (mpfr_ptr)0);
    ni_endpoint_mpfr(o, a, am);
    ni_endpoint_mpfr(o, b, bm);
    mpfr_set_zero(tr, 1); mpfr_set_zero(ti, 1);
    mpfr_set_zero(t0, 1);
    bool conv = true, ok = true;
    double err = 0.0;
    for (int i = 0; i < npts && ok; i++) {
        if (i == 0) mpfr_set(L, am, MPFR_RNDN);
        else { mpfr_add(L, cm[i - 1], cm[i], MPFR_RNDN); mpfr_div_2ui(L, L, 1, MPFR_RNDN); }
        if (i == npts - 1) mpfr_set(R, bm, MPFR_RNDN);
        else { mpfr_add(R, cm[i], cm[i + 1], MPFR_RNDN); mpfr_div_2ui(R, R, 1, MPFR_RNDN); }
        mpfr_sub(lo, cm[i], L, MPFR_RNDN);
        mpfr_sub(hi, R, cm[i], MPFR_RNDN);
        mpfr_min(d, lo, hi, MPFR_RNDN);
        if (mpfr_sgn(d) <= 0) { ok = false; break; }
        /* The pieces clear of the pole first: with the samples at c +- d they
         * set the scale of the symmetric piece's absolute tolerance. */
        for (int side = 0; side < 2 && ok; side++) {
            if (side == 0) { mpfr_set(lo, L, MPFR_RNDN); mpfr_sub(hi, cm[i], d, MPFR_RNDN); }
            else           { mpfr_add(lo, cm[i], d, MPFR_RNDN); mpfr_set(hi, R, MPFR_RNDN); }
            if (mpfr_cmp(lo, hi) >= 0) continue;
            double e2 = 0.0;
            if (!ni_pv_plain_mpfr(&ctx, lo, hi, o, re, im, &e2)) conv = false;
            if (!mpfr_number_p(re) || !mpfr_number_p(im)) { ok = false; break; }
            mpfr_add(tr, tr, re, MPFR_RNDN); mpfr_add(ti, ti, im, MPFR_RNDN);
            err += e2;
        }
        if (!ok) break;
        /* The symmetric piece of an odd integrand about its pole (1/(x - c))
         * is zero, which a relative test never certifies: the levels would
         * descend to their last one, every deep node interpreted at many
         * extra bits.  Its absolute tolerance is reltol times the scale of the
         * pieces around it: the running total and d |f| at the window edges. */
        double scale = de_mpfr_l1_d(tr, ti);
        for (int side = 0; side < 2; side++) {
            if (side == 0) mpfr_add(lo, cm[i], d, MPFR_RNDN);
            else           mpfr_sub(lo, cm[i], d, MPFR_RNDN);
            if (ni_sample_mpfr(&ctx, lo, re, im)) {
                double m = de_mpfr_l1_d(re, im) * mpfr_get_d(d, MPFR_RNDN);
                if (isfinite(m) && m > scale) scale = m;
            }
        }
        mpfr_t at;
        mpfr_init2(at, 64);
        mpfr_set_d(at, scale > 0.0 ? scale * ni_mpfr_reltol(o) : 0.0, MPFR_RNDN);
        NiPvMp P; P.c = &ctx; P.cm = cm[i];
        P.pole = ni_pv_pole_expr(o, pts[i]);
        double e1 = 0.0;
        if (!denint_tanhsinh_mpfr_abs(ni_pv_sym_mpfr, &P, t0, d, bits, ni_mpfr_reltol(o),
                                      scale > 0.0 ? at : NULL, ni_mpfr_levels(o),
                                      re, im, &e1))
            conv = false;
        mpfr_clear(at);
        expr_free(P.pole);
        if (!mpfr_number_p(re) || !mpfr_number_p(im)) { ok = false; break; }
        mpfr_add(tr, tr, re, MPFR_RNDN); mpfr_add(ti, ti, im, MPFR_RNDN);
        err += e1;
    }
    Expr* out = ok ? ni_mpfr_result(tr, ti, sign, conv, err, o) : NULL;
    mpfr_clears(am, bm, L, R, d, t0, lo, hi, re, im, tr, ti, (mpfr_ptr)0);
    for (int i = 0; i < npts; i++) mpfr_clear(cm[i]);
    free(cm);
    autocompiled_free(ctx.ac);
    autocompiled_free(ctx.ac_prec);
    return out;
}
#endif /* USE_MPFR */

/* Cauchy principal value of ∫_a^b f dx with simple poles at the sorted points
 * pts[0..npts-1] strictly between a and b.  Each pole's subinterval uses the
 * symmetric mirror rule; the remainder is ordinary adaptive quadrature.  A
 * reversed range (a > b) is integrated over [b, a] and negated.  The goal
 * warning reports a piece that did not converge. */
Expr* ni_run_pv(Expr* body, const char* var, double a, double b,
                       double* pts, int npts, const NiOpts* o) {
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    double sign = 1.0;
    if (a > b) { double t = a; a = b; b = t; sign = -1.0; }
#ifdef USE_MPFR
    if (o->prec_mpfr) {
        Expr* out = ni_run_pv_mpfr(body, &bind, a, b, pts, npts, sign, o);
        ni_bind_restore(&bind);
        return out;
    }
#endif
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
    double err = 0.0;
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
        err += Rs.abs_err;
        if (Rs.status != GK_OK) conv = false;
        if (c - d > L) {
            GkResult Rl = gk_integrate_machine(ni_pv_plain, &ctx, L, c - d,
                                               abstol, reltol, max_subdiv, max_eval, true);
            if (Rl.status == GK_NONNUMERIC) { ok = false; break; }
            ni_note_gk(o, &Rl, max_subdiv, max_eval, var, 1.0, 0.0);
            total += Rl.value;
            err += Rl.abs_err;
            if (Rl.status != GK_OK) conv = false;
        }
        if (c + d < R) {
            GkResult Rr = gk_integrate_machine(ni_pv_plain, &ctx, c + d, R,
                                               abstol, reltol, max_subdiv, max_eval, true);
            if (Rr.status == GK_NONNUMERIC) { ok = false; break; }
            ni_note_gk(o, &Rr, max_subdiv, max_eval, var, 1.0, 0.0);
            total += Rr.value;
            err += Rr.abs_err;
            if (Rr.status != GK_OK) conv = false;
        }
    }
    ni_bind_restore(&bind);
    if (!ok) return NULL;
    if (!conv) ni_warn_goal(o, err, cabs(total));
    return ni_from_complex_d(total * sign);
}
