/*
 * nint.c — NIntegrate[f, {x, xmin, xmax}, opts]   (see nint.h)
 *
 * Phase 1: one-dimensional integrals over a finite real interval at machine
 * precision, via globally-adaptive Gauss-Kronrod (gkadapt).  HoldAll: the
 * integrand and bounds are held, the bounds are evaluated to numbers, then the
 * integration variable is Block-localised and the integrand is evaluated /
 * numericalised at each sample point.  Subsequent phases layer endpoint
 * singularities, infinite ranges, complex contours, arbitrary precision,
 * multidimensional iteration, oscillatory and Monte-Carlo methods, Exclusions
 * and principal values on top of this same sampling machinery.
 *
 * Memory contract: never frees `res`; returns a fresh Expr* or NULL; restores
 * the variable binding on every return path.
 *
 * This file holds the entry point and the top-level dispatch; the engines
 * live in nint_*.c (file map in nint_internal.h).
 */

#include "nint_internal.h"
#include "integrate_converge.h"   /* integrate_conv_certify: a divergence proved */
#include "message.h"
#include "print.h"
#include "ndarray.h"     /* NDT_INT64: an exact buffer among the inputs */
#include <limits.h>

static Expr* ni_dispatch_1d_impl(Expr* body, const char* var,
                                 Expr* amin, Expr* amax, const NiOpts* o);

static Expr* ni_dispatch_1d(Expr* body, const char* var,
                            Expr* amin, Expr* amax, const NiOpts* o) {
#ifdef USE_MPFR
    if (o->prec_mpfr && o->bits > 0) {
        NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = o->bits;
        Expr* pb = ni_prenumericalize(body, var, sp);
        NiOpts po = *o;
        if (pb != body) { po.pre_body = pb; po.exact_body = body; }
        Expr* r = ni_dispatch_1d_impl(pb, var, amin, amax, &po);
        expr_free(pb);
        return r;
    }
#endif
    return ni_dispatch_1d_impl(body, var, amin, amax, o);
}

static Expr* ni_dispatch_1d_impl(Expr* body, const char* var,
                                 Expr* amin, Expr* amax, const NiOpts* o) {
    NiBound lo, hi;
    ni_classify(amin, &lo);
    ni_classify(amax, &hi);
    NiBoundKind ka = lo.kind, kb = hi.kind;

    if (ka == NI_B_BAD || kb == NI_B_BAD) return NULL;

    /* The named oscillatory methods (nint_rules.c); where they do not apply
     * or do not converge, the Automatic rules. */
    if (o->method == NI_DEOSC || o->method == NI_EXTRAPOSC) {
        bool handled = false;
        Expr* r = ni_rules_dispatch_1d(body, var, &lo, &hi, o, &handled);
        if (handled) return r;
        NiOpts oa = *o;
        oa.method = NI_AUTO;
        oa.method_name = NULL;
        return ni_dispatch_1d_impl(body, var, amin, amax, &oa);
    }

    bool lo_fin = (ka == NI_B_FIN || ka == NI_B_CPLX);
    bool hi_fin = (kb == NI_B_FIN || kb == NI_B_CPLX);

    /* Both endpoints finite. */
    if (lo_fin && hi_fin) {
        if (ka == NI_B_FIN && kb == NI_B_FIN)
            return ni_run_1d_finite_real(body, var, creal(lo.z), creal(hi.z), o);
        /* at least one complex endpoint: straight-line contour segment */
        double _Complex nodes[2] = { lo.z, hi.z };
        return ni_run_contour(body, var, nodes, 2, o);
    }

    /* A named rule or strategy on an infinite real range: mapped onto a
     * finite one (nint_rules.c). */
    if (ni_rules_engaged(o)) {
        bool handled = false;
        Expr* r = ni_rules_dispatch_1d(body, var, &lo, &hi, o, &handled);
        if (handled) return r;
    }

    /* Complex infinite ray from a finite endpoint. */
    if (lo_fin && kb == NI_B_CRAY) return ni_run_ray(body, var, lo.z, hi.dir, 1.0, o);
    if (ka == NI_B_CRAY && hi_fin) return ni_run_ray(body, var, hi.z, lo.dir, -1.0, o);

    /* Real semi-infinite / doubly-infinite ranges. */
    if (lo_fin && kb == NI_B_PINF) return ni_run_1d_halfline(body, var, creal(lo.z), false, 1.0, o);
    if (ka == NI_B_NINF && hi_fin) return ni_run_1d_halfline(body, var, -creal(hi.z), true, 1.0, o);
    if (ka == NI_B_NINF && kb == NI_B_PINF) return ni_run_1d_wholeline(body, var, 1.0, o);
    /* reversed orientations negate the result */
    if (ka == NI_B_PINF && hi_fin) return ni_run_1d_halfline(body, var, creal(hi.z), false, -1.0, o);
    if (lo_fin && kb == NI_B_NINF) return ni_run_1d_halfline(body, var, -creal(lo.z), true, -1.0, o);
    if (ka == NI_B_PINF && kb == NI_B_NINF) return ni_run_1d_wholeline(body, var, -1.0, o);
    return NULL;   /* (+∞,+∞), (-∞,-∞), ray/ray, ray/real-∞: degenerate */
}

/* ------------------------------------------------------------------ *
 *  Entry point                                                        *
 * ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ *
 *  Exclusions and Cauchy principal value                              *
 * ------------------------------------------------------------------ */

static Expr* ni_integrate_axis(Expr* res, size_t argc, size_t pos_end,
                               NiOpts* op, Expr* eff_body);

/* ------------------------------------------------------------------ *
 *  Absolute error floors of an iterated integral's inner integrals    *
 * ------------------------------------------------------------------ */

/* The iterated path samples its outer integrand, an inner NIntegrate, at
 * every node of the outer rule.  Run to its own relative PrecisionGoal, an
 * inner integral that is worth nothing next to the outer total chases digits
 * no one sees: at an outer tanh-sinh node x within 10^-20 of 1, the inner
 * integral of If[x^2 + y^2 <= 1, 1, 0] over y is ~10^-10, its jump at
 * y = Sqrt[1 - x^2] is known only to the digits the cancellation in 1 - x^2
 * left, and the run to 18 relative digits took 17 s -- five minutes for the
 * whole integral (issue #315).  So each level of an iterated integral hands
 * its inner NIntegrate an ABSOLUTE error floor (NiOpts.mp_abs_floor), the
 * share of its own goal one outer sample may spend:
 *
 *     floor = NI_ITER_HEADROOM * max(rel * L1, F) / |b - a|,
 *
 * with rel the level's relative tolerance (ni_mpfr_reltol), L1 a machine
 * estimate of the integral of |inner| over the outer range [a, b]
 * (ni_mpfr_l1_probe: >= |I|, the magnitude the AccuracyGoal contract also
 * uses), and F the floor the level itself was handed by an enclosing one.
 * The outer rule's weights sum to |b - a|, so inner errors within the floor
 * add at most NI_ITER_HEADROOM * max(rel L1, F) to the outer sum, whatever
 * the inner integral does along the range: one that decays by orders of
 * magnitude (Exp[-100 x] inside) is resolved to the scale of the whole, not
 * of its largest value.  Infinite or complex outer ranges hand no floor.
 *
 * The floor is a stack of frames, one per active iterated level, each
 * claimed only by an NIntegrate entered at that level's call depth
 * (g_ni_core_depth): the inner call itself, not an NIntegrate an inner
 * integrand evaluates, nor one an outer-probe machine evaluation starts
 * (those run at machine precision, where the floor is not used).  Both
 * counters are TimeConstrained unwind counters. */
#define NI_ITER_MAX_FRAMES 64
#define NI_ITER_HEADROOM   0.1
static double g_ni_iter_floor[NI_ITER_MAX_FRAMES];
static int    g_ni_iter_level[NI_ITER_MAX_FRAMES];
static int    g_ni_iter_top = 0;
static int    g_ni_core_depth = 0;

/* Push a floor for NIntegrate calls entered at the current call depth;
 * returns whether a frame was pushed (pop it with ni_iter_pop). */
static bool ni_iter_push(double floor) {
    if (!(floor > 0.0) || !isfinite(floor) || g_ni_iter_top >= NI_ITER_MAX_FRAMES)
        return false;
    g_ni_iter_floor[g_ni_iter_top] = floor;
    g_ni_iter_level[g_ni_iter_top] = g_ni_core_depth;
    g_ni_iter_top++;
    return true;
}

static void ni_iter_pop(bool pushed) {
    if (pushed && g_ni_iter_top > 0) g_ni_iter_top--;
}

/* The floor an NIntegrate entered now inherits (0: none). */
static double ni_iter_claim(void) {
    if (g_ni_iter_top > 0 && g_ni_iter_level[g_ni_iter_top - 1] == g_ni_core_depth)
        return g_ni_iter_floor[g_ni_iter_top - 1];
    return 0.0;
}

#ifdef USE_MPFR
/* The floor the outer axis of an iterated WorkingPrecision integral hands
 * its inner integral `inner` (see above); 0 when the range is not a finite
 * real one or the magnitude probe sees nothing. */
static double ni_iter_inner_floor(Expr* res, Expr* inner, const NiOpts* o) {
    Expr* spec0 = res->data.function.args[1];
    size_t nn = spec0->data.function.arg_count;
    if (nn < 3) return 0.0;
    double lo = INFINITY, hi = -INFINITY;
    for (size_t i = 1; i < nn; i++) {
        Expr* nv = ni_num_endpoint(spec0->data.function.args[i]);
        double v;
        bool ok = ni_to_double_real(nv, &v) && isfinite(v);
        expr_free(nv);
        if (!ok) return 0.0;
        if (v < lo) lo = v;
        if (v > hi) hi = v;
    }
    if (!(hi > lo)) return 0.0;
    const char* var = spec0->data.function.args[0]->data.symbol.name;
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    NiCtx ctx;
    ni_ctx_init(&ctx, inner, &bind, numeric_machine_spec(), o->cx);
    ctx.x_scale = 1.0; ctx.x_shift = 0.0;
    ctx.ep_lo = lo; ctx.ep_hi = hi;
    double l1 = ni_mpfr_l1_probe(&ctx, lo, hi);
    ni_bind_restore(&bind);
    autocompiled_free(ctx.ac);
    autocompiled_free(ctx.ac_prec);
    double scale = fmax(isfinite(l1) ? ni_mpfr_reltol(o) * l1 : 0.0, o->mp_abs_floor);
    return NI_ITER_HEADROOM * scale / (hi - lo);
}
#endif

/* Integrate res = NIntegrate[f, specs..., opts...] with the parsed options:
 * the dispatch onto Monte-Carlo, cubature, iterated, contour and 1-D paths. */
static Expr* ni_integrate(Expr* res, size_t argc, size_t pos_end, const NiOpts* op) {
    NiOpts o = *op;
    Expr* body = res->data.function.args[0];

    size_t nspecs = pos_end - 1;

    /* Vector/tensor integrand: thread NIntegrate over the List components, each
     * keeping the full spec/option list (handles {f1, f2, ...} and matrices). */
    if (body->type == EXPR_FUNCTION
        && body->data.function.head->type == EXPR_SYMBOL
        && body->data.function.head->data.symbol.name == SYM_List) {
        size_t nc = body->data.function.arg_count;
        Expr** comps = malloc(nc * sizeof(Expr*));
        for (size_t c = 0; c < nc; c++) {
            Expr** v = malloc(argc * sizeof(Expr*));   /* component + specs + opts */
            size_t w = 0;
            v[w++] = expr_copy(body->data.function.args[c]);
            for (size_t i = 1; i < argc; i++) v[w++] = expr_copy(res->data.function.args[i]);
            comps[c] = expr_new_function(expr_new_symbol(SYM_NIntegrate), v, w);
            free(v);
        }
        Expr* listr = expr_new_function(expr_new_symbol(SYM_List), comps, nc);
        free(comps);
        return listr;
    }

    /* The multidimensional rules (Monte Carlo and its relatives, cubature,
     * the nested rule in C, Duffy, Levin) and the region integrands:
     * nint_multi.c.  What they decline goes on to the iterated path below. */
    bool md_done = false;
    Expr* md = ni_multidim(res, argc, pos_end, &o, &md_done);
    if (md_done) return md;

    /* Multidimensional: iterated 1D quadrature.  The integrand of the outer
     * variable is an inner NIntegrate over the remaining specs (HoldAll plus
     * variable localisation lets a dependent inner bound, e.g.
     * {y, -Sqrt[1-x^2], Sqrt[1-x^2]}, see the bound outer index). */
    Expr* eff_body = body;
    Expr* inner = NULL;
    if (nspecs >= 2) {
        size_t ninner = 1 + (nspecs - 1) + (argc - pos_end);
        Expr** v = malloc(ninner * sizeof(Expr*));
        size_t w = 0;
        v[w++] = expr_copy(body);
        for (size_t i = 2; i < pos_end; i++) v[w++] = expr_copy(res->data.function.args[i]);
        for (size_t i = pos_end; i < argc; i++) v[w++] = expr_copy(res->data.function.args[i]);
        inner = expr_new_function(expr_new_symbol(SYM_NIntegrate), v, w);
        free(v);
        eff_body = inner;
    }
    /* The outer axis of an iterated integral samples the inner NIntegrate,
     * which carries the call's options and so installs the monitor again with
     * every variable bound: the outer samples themselves are not reported. */
    int shadow = (inner && ni_monitor_active()) ? ni_monitor_push(NULL) : -1;
    /* the inner integrals' absolute error floor (issue #315) */
    bool floored = false;
#ifdef USE_MPFR
    if (inner && o.prec_mpfr && !o.cx->probe)
        floored = ni_iter_push(ni_iter_inner_floor(res, inner, &o));
#endif
    Expr* out = ni_integrate_axis(res, argc, pos_end, &o, eff_body);
    ni_iter_pop(floored);
    ni_monitor_pop(shadow);
    expr_free(inner);
    return out;
}

static Expr* ni_integrate_axis_run(Expr* res, size_t argc, size_t pos_end,
                                   NiOpts* op, Expr* eff_body);

/* The divergence screen of a one-dimensional oscillatory integrand on an
 * infinite real range (osc_tail_divergent_machine): every end at infinity
 * is screened.  True, with the magnitude of the last measured half-period
 * integral, when one of them does not decay. */
static bool ni_axis_osc_divergent(Expr* body, const char* var, Expr* lo_e,
                                  Expr* hi_e, const NiOpts* o, double* lobe) {
    *lobe = NAN;
    if (!nc_has_phase(body, var)) return false;
    Expr* amin = ni_num_endpoint(lo_e);
    Expr* amax = ni_num_endpoint(hi_e);
    NiBound lo, hi;
    ni_classify(amin, &lo);
    ni_classify(amax, &hi);
    expr_free(amin);
    expr_free(amax);
    /* the ends at +oo and -oo, ordered or reversed */
    bool pinf = lo.kind == NI_B_PINF || hi.kind == NI_B_PINF;
    bool ninf = lo.kind == NI_B_NINF || hi.kind == NI_B_NINF;
    bool lfin = lo.kind == NI_B_FIN, hfin = hi.kind == NI_B_FIN;
    if (!pinf && !ninf) return false;
    if (!(pinf && ninf) && !lfin && !hfin) return false;   /* a half line needs a finite end */
    double c = lfin ? creal(lo.z) : hfin ? creal(hi.z) : 0.0;
    if (pinf && ni_osc_divergent(body, var, (pinf && ninf) ? 0.0 : c, false, o, lobe))
        return true;
    if (ninf && ni_osc_divergent(body, var, (pinf && ninf) ? 0.0 : -c, true, o, lobe))
        return true;
    return false;
}

/* The one-dimensional (or outer-axis) part of ni_integrate: the first spec's
 * range, integrating `eff_body` (the integrand, or the inner NIntegrate of an
 * iterated integral).
 *
 * An oscillatory integrand on an infinite range is screened for divergence
 * first.  The oscillatory rules (the lobe sums under Wynn's epsilon, the
 * Ooura-Mori rule, the contour rotation, the phase substitution) all return
 * the regularised value of an integral whose half-period integrals do not
 * decay -- x^p Sin[x] (p >= 0), e^(x/10) Cos[x], x Cos[x^2] -- with no sign
 * that it diverges: Sqrt[x] Sin[x] on [0, oo) was a silent 0.6267, Sin[x]
 * a silent 1.  The rules still run (their messages muted), and their value
 * is returned with NIntegrate::slwcon stating that the integral appears to
 * diverge; a value that is not a finite number leaves the call unevaluated
 * with the same message. */
static Expr* ni_integrate_axis(Expr* res, size_t argc, size_t pos_end,
                               NiOpts* op, Expr* eff_body) {
    Expr* spec0 = res->data.function.args[1];
    double lobe = NAN;
    if (pos_end == 2 && spec0->data.function.arg_count == 3 && !op->monitor
        && ni_axis_osc_divergent(eff_body, spec0->data.function.args[0]->data.symbol.name,
                                 spec0->data.function.args[1],
                                 spec0->data.function.args[2], op, &lobe)) {
        op->cx->osc_divergent = true;
        /* the estimate is not a value of the integral: at machine precision
         * whatever the WorkingPrecision (the arbitrary-precision rules ground
         * 10-60 s through the lobes of a divergent integrand, for nothing) */
        NiOpts mo = *op;
        if (mo.prec_mpfr) {
            mo.prec_mpfr = false;
            mo.bits = mo.target_bits = 0;
            mo.prec_goal = -1.0;
            mo.pre_body = NULL;
            mo.exact_body = NULL;
        }
        unsigned long fired = mth_msg_fired_count();
        mth_msg_suppress_push();
        Expr* out = ni_integrate_axis_run(res, argc, pos_end, &mo, eff_body);
        mth_msg_suppress_pop();
        mth_msg_fired_restore(fired);
        double _Complex v;
        bool num = out && ni_to_complex(out, &v) && isfinite(creal(v)) && isfinite(cimag(v));
        if (!num) { expr_free(out); out = NULL; }
        if (num)
            ni_warn("slwcon", "Numerical integration converging too slowly; the "
                    "integrals over successive half-periods of the oscillatory "
                    "integrand do not decrease toward infinity (the last measured "
                    "has magnitude %.3g), so the integral appears to be divergent. "
                    "NIntegrate obtained an integral estimate of magnitude %.6g, "
                    "which is not a value of the integral.", lobe, cabs(v));
        else
            ni_warn("slwcon", "Numerical integration converging too slowly; the "
                    "integrals over successive half-periods of the oscillatory "
                    "integrand do not decrease toward infinity (the last measured "
                    "has magnitude %.3g), so the integral appears to be divergent.",
                    lobe);
        return out;
    }
    return ni_integrate_axis_run(res, argc, pos_end, op, eff_body);
}

/* An infinite real range with interior jumps or kinks: the sum of the
 * integrals over the pieces between them.  The finite-range rules split at
 * the jumps of the piecewise heads (and at Exclusions) themselves, but the
 * half-line and whole-line rules map the range onto a finite one and know of
 * no interior point: Exp[-x] Boole[x < 2] on [0, oo) came back with 5 digits
 * and NIntegrate::slwcon.  The points are the real roots of the polynomial
 * boundaries of the piecewise heads (exact, ni_interior_singular_points) and
 * the Exclusions points; each piece is a NIntegrate of its own (with the
 * call's options), so a finite piece gets the finite-range splitting and the
 * outer ones have no interior jump left.  NULL: no such point, or a piece
 * did not come back a number (the caller's rules then run unchanged). */
static Expr* ni_infinite_piecewise_split(Expr* res, size_t argc, const NiOpts* o,
                                         const Expr* lo_e, const Expr* hi_e,
                                         double lo, double hi) {
    Expr* body = res->data.function.args[0];
    const char* var = res->data.function.args[1]->data.function.args[0]->data.symbol.name;
    Expr* roots[NI_MAX_EXCLUSIONS];
    double vals[NI_MAX_EXCLUSIONS];
    /* a finite window wide enough for every double root: the routine keeps
     * roots strictly inside it; the range's own ends are applied below */
    int nr = ni_interior_singular_points(body, var, -1e300, 1e300, roots, vals,
                                         NI_MAX_EXCLUSIONS, NI_SING_PIECEWISE);
    double ex[NI_MAX_EXCLUSIONS];
    int ne = 0;
    if (o->exclusions) ni_extract_points(o->exclusions, var, lo, hi, ex, &ne, NI_MAX_EXCLUSIONS);
    /* the cut points inside (lo, hi): exact roots, then Exclusions points */
    Expr* cut[2 * NI_MAX_EXCLUSIONS];
    double cv[2 * NI_MAX_EXCLUSIONS];
    int nc = 0;
    for (int i = 0; i < nr; i++) {
        if (vals[i] > lo && vals[i] < hi) { cut[nc] = roots[i]; cv[nc++] = vals[i]; }
        else expr_free(roots[i]);
    }
    for (int i = 0; i < ne; i++) {
        bool dup = false;
        for (int k = 0; k < nc && !dup; k++) dup = fabs(cv[k] - ex[i]) <= 1e-14 * (1.0 + fabs(ex[i]));
        if (!dup) { cut[nc] = expr_new_real(ex[i]); cv[nc++] = ex[i]; }
    }
    if (nc == 0) return NULL;
    for (int i = 1; i < nc; i++)                       /* insertion sort */
        for (int k = i; k > 0 && cv[k - 1] > cv[k]; k--) {
            double t = cv[k]; cv[k] = cv[k - 1]; cv[k - 1] = t;
            Expr* e = cut[k]; cut[k] = cut[k - 1]; cut[k - 1] = e;
        }
    Expr* sum = NULL;
    bool ok = true, any_izero = false;
    for (int i = 0; i <= nc && ok; i++) {
        const Expr* a = (i == 0) ? lo_e : cut[i - 1];
        const Expr* b = (i == nc) ? hi_e : cut[i];
        Expr** v = malloc(argc * sizeof(Expr*));
        v[0] = expr_copy(body);
        v[1] = expr_new_function(expr_new_symbol(SYM_List),
                   (Expr*[]){ expr_new_symbol(var), expr_copy((Expr*)a), expr_copy((Expr*)b) }, 3);
        for (size_t k = 2; k < argc; k++) v[k] = expr_copy(res->data.function.args[k]);
        Expr* call = expr_new_function(expr_new_symbol(SYM_NIntegrate), v, argc);
        free(v);
        /* A piece's messages are its own business only when it matters: a
         * piece on which the integrand vanishes (the tail of Exp[-x]
         * Boole[x < 2]) says NIntegrate::izero, which is not true of the
         * integral.  Each piece runs muted; one that fired a message and is
         * not an exact 0 is re-run aloud, so a goal it missed is reported. */
        unsigned long fired = mth_msg_fired_count();
        mth_msg_suppress_push();
        Expr* r = evaluate(call);
        mth_msg_suppress_pop();
        bool spoke = mth_msg_fired_count() != fired;
        mth_msg_fired_restore(fired);
        double _Complex z;
        bool num = r && ni_to_complex(r, &z) && isfinite(creal(z)) && isfinite(cimag(z));
        if (spoke && !(num && z == 0.0)) {
            expr_free(r);
            r = evaluate(call);
            num = r && ni_to_complex(r, &z) && isfinite(creal(z)) && isfinite(cimag(z));
        }
        if (num && z == 0.0 && spoke) any_izero = true;
        expr_free(call);
        if (!num) {
            ok = false;
            expr_free(r);
            break;
        }
        sum = sum ? eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                                                    (Expr*[]){ sum, r }, 2)) : r;
    }
    for (int i = 0; i < nc; i++) expr_free(cut[i]);
    if (!ok) { expr_free(sum); return NULL; }
    double _Complex zs;
    if (any_izero && ni_to_complex(sum, &zs) && zs == 0.0) ni_warn_izero(o);
    return sum;
}

static Expr* ni_integrate_axis_run(Expr* res, size_t argc, size_t pos_end,
                                   NiOpts* op, Expr* eff_body) {
    NiOpts o = *op;
    size_t nspecs = pos_end - 1;
    Expr* spec0 = res->data.function.args[1];
    size_t nnodes = spec0->data.function.arg_count - 1;   /* {var, n0, n1, ...} */
    o.spec_nodes = &spec0->data.function.args[1];
    o.spec_nnodes = nnodes;
    const char* var = spec0->data.function.args[0]->data.symbol.name;

    Expr* out = NULL;
    if (nnodes == 2) {
        /* {x, xmin, xmax}: real finite / infinite / complex segment / ray. */
        Expr* amin = ni_num_endpoint(spec0->data.function.args[1]);
        Expr* amax = ni_num_endpoint(spec0->data.function.args[2]);
        double a, b;
        bool real_finite = ni_to_double_real(amin, &a) && ni_to_double_real(amax, &b);
        double pts[NI_MAX_EXCLUSIONS]; int npts = 0;
        /* An integrand with no numeric value at interior points has no
         * integral to approximate: unevaluated with NIntegrate::inumr (the
         * machine cascade's last rules used to sum nothing and report 0.). */
        if (real_finite && a != b && !ni_check_numeric(eff_body, var, a, b, o.cx)) {
            expr_free(amin);
            expr_free(amax);
            return NULL;
        }
        /* a power-law phase: integrate in the phase variable (not under an
         * EvaluationMonitor, which would then see the phase variable bound
         * instead of the user's) */
        if (NI_AUTO_OSC(&o) && nspecs == 1 && !o.exclusions && !o.monitor
            && !o.cx->osc_divergent) {
            Expr* ps = ni_try_phase_substitution(eff_body, var, spec0->data.function.args[1],
                                                 spec0->data.function.args[2],
                                                 &res->data.function.args[pos_end],
                                                 argc - pos_end);
            if (ps) {
                expr_free(amin);
                expr_free(amax);
                return ps;
            }
        }
        /* The outer axis of an iterated integral of a piecewise integrand:
         * split where the inner integral kinks -- the projection of the
         * integrand's jump manifolds onto this variable
         * (ni_piecewise_outer_points, nint_multi.c).  The inner integrals
         * split at their own jumps; the recursion repeats this at every
         * level of a higher-dimensional integral.  Issue #307. */
        if (real_finite && nspecs >= 2 && (o.prec_mpfr ? NI_RULE_PW(&o) : NI_AUTO_PW(&o))
            && !o.exclusions && a != b
            && ni_body_piecewise(res->data.function.args[0], &res->data.function.args[1],
                                 nspecs)) {
            Expr* roots[NI_SING_MAX];
            double vals[NI_SING_MAX];
            double lo = a < b ? a : b, hi = a < b ? b : a;
            int nr = ni_piecewise_outer_points(res->data.function.args[0],
                                               &res->data.function.args[1], nspecs,
                                               lo, hi, roots, vals, NI_SING_MAX);
            if (nr > 0) {
                double _Complex nodes[NI_SING_MAX + 2];
                Expr* enodes[NI_SING_MAX + 2];
                int nn = 0;
                bool rev = a > b;
                nodes[nn] = a; enodes[nn++] = spec0->data.function.args[1];
                for (int i = 0; i < nr; i++) {
                    int k = rev ? nr - 1 - i : i;
                    nodes[nn] = vals[k]; enodes[nn++] = roots[k];
                }
                nodes[nn] = b; enodes[nn++] = spec0->data.function.args[2];
                NiOpts os = o;
                os.spec_nodes = enodes;
                os.spec_nnodes = (size_t)nn;
                out = ni_run_contour(eff_body, var, nodes, nn, &os);
                for (int i = 0; i < nr; i++) expr_free(roots[i]);
                expr_free(amin);
                expr_free(amax);
                return out;
            }
        }
#ifdef USE_MPFR
        /* interior points of non-analyticity, split exactly at WorkingPrecision */
        if (real_finite && o.prec_mpfr && NI_RULE_PW(&o) && nspecs == 1
            && !o.exclusions && a != b) {
            Expr* roots[NI_SING_MAX];
            double vals[NI_SING_MAX];
            double lo = a < b ? a : b, hi = a < b ? b : a;
            int nr = ni_interior_singular_points(eff_body, var, lo, hi, roots, vals,
                                                 NI_SING_MAX,
                                                 NI_SING_ANALYTIC | NI_SING_PIECEWISE | NI_SING_LATTICE);
            if (nr > 0) {
                double _Complex nodes[NI_SING_MAX + 2];
                Expr* enodes[NI_SING_MAX + 2];
                int nn = 0;
                bool rev = a > b;
                nodes[nn] = a; enodes[nn++] = spec0->data.function.args[1];
                for (int i = 0; i < nr; i++) {
                    int k = rev ? nr - 1 - i : i;
                    nodes[nn] = vals[k]; enodes[nn++] = roots[k];
                }
                nodes[nn] = b; enodes[nn++] = spec0->data.function.args[2];
                NiOpts os = o;
                os.spec_nodes = enodes;
                os.spec_nnodes = (size_t)nn;
                out = ni_run_contour(eff_body, var, nodes, nn, &os);
                for (int i = 0; i < nr; i++) expr_free(roots[i]);
                expr_free(amin);
                expr_free(amax);
                return out;
            }
        }
#endif
        /* kinks and jumps of the piecewise heads (UnitStep, HeavisideTheta,
         * UnitBox, UnitTriangle, Clip, Ramp, Abs, Max, Boole, If, Piecewise,
         * ...) and of the lattice heads (Floor, Ceiling, Round, IntegerPart,
         * FractionalPart, Mod, Quotient), split exactly at machine precision
         * too: the adaptive rule would only bisect towards each one
         * (ni_machine_breakpoints, nint_preproc.c; every build). */
        if (real_finite && !o.prec_mpfr && NI_AUTO_PW(&o) && nspecs == 1
            && !o.exclusions && a != b) {
            double lo = a < b ? a : b, hi = a < b ? b : a;
            int nr;
            double* vals = ni_machine_breakpoints(eff_body, var, lo, hi, &nr);
            if (vals) {
                double _Complex* nodes = malloc(sizeof(double _Complex) * (size_t)(nr + 2));
                int nn = 0;
                bool rev = a > b;
                nodes[nn++] = a;
                for (int i = 0; i < nr; i++) nodes[nn++] = vals[rev ? nr - 1 - i : i];
                nodes[nn++] = b;
                free(vals);
                out = ni_run_contour(eff_body, var, nodes, nn, &o);
                free(nodes);
                expr_free(amin);
                expr_free(amax);
                return out;
            }
        }
        /* kinks of a piecewise-linear interpolant, split exactly */
        if (real_finite && !o.prec_mpfr && NI_AUTO_PW(&o) && nspecs == 1
            && !o.exclusions && a != b) {
            int nk;
            double* kinks = ni_piecewise_breakpoints(eff_body, var, a < b ? a : b,
                                                     a < b ? b : a, &nk);
            if (kinks) {
                double _Complex* nodes = malloc(sizeof(double _Complex) * (size_t)(nk + 2));
                bool rev = a > b;
                int nn = 0;
                nodes[nn++] = a;
                for (int i = 0; i < nk; i++) nodes[nn++] = kinks[rev ? nk - 1 - i : i];
                nodes[nn++] = b;
                free(kinks);
                out = ni_run_contour(eff_body, var, nodes, nn, &o);
                free(nodes);
                expr_free(amin);
                expr_free(amax);
                return out;
            }
        }
        if (real_finite && (o.method == NI_PV || o.exclusions)) {
            double lo = a < b ? a : b, hi = a < b ? b : a;
            ni_extract_points(o.exclusions, var, lo, hi, pts, &npts, NI_MAX_EXCLUSIONS);
            qsort(pts, npts, sizeof(double), ni_dbl_cmp);
        }
        if (real_finite && o.method == NI_PV) {
            /* Cauchy principal value about the Exclusions poles. */
            out = (npts > 0) ? ni_run_pv(eff_body, var, a, b, pts, npts, &o)
                             : ni_run_1d_finite_real(eff_body, var, a, b, &o);
        } else if (real_finite && (npts > 0 || (o.exclusions && !o.prec_mpfr
                                                && o.method == NI_AUTO && nspecs == 1))) {
            /* Split the real interval at the excluded points (singularities are
             * then handled at the panel endpoints by the tanh-sinh rule), and,
             * at machine precision, at the jumps the piecewise and lattice
             * heads of the integrand have besides (ni_machine_breakpoints: the
             * Exclusions a region integrand is given are only the roots Solve
             * finds, none for UnitStep[Sin[x]]). */
            int nm = 0;
            double* mb = (!o.prec_mpfr && NI_AUTO_PW(&o) && nspecs == 1)
                       ? ni_machine_breakpoints(eff_body, var, a < b ? a : b,
                                                a < b ? b : a, &nm) : NULL;
            double* all = malloc(sizeof(double) * (size_t)(npts + nm));
            int na = 0;
            for (int i = 0; i < npts; i++) all[na++] = pts[i];
            for (int i = 0; i < nm; i++) all[na++] = mb[i];
            free(mb);
            qsort(all, (size_t)na, sizeof(double), ni_dbl_cmp);
            double _Complex* nodes = malloc(sizeof(double _Complex) * (size_t)(na + 2));
            int nn = 0;
            bool rev = a > b;
            nodes[nn++] = a;
            for (int i = 0; i < na; i++) {
                double v = all[rev ? na - 1 - i : i];
                if (nn > 1 && v == creal(nodes[nn - 1])) continue;
                nodes[nn++] = v;
            }
            nodes[nn++] = b;
            free(all);
            out = (nn > 2) ? ni_run_contour(eff_body, var, nodes, nn, &o)
                           : ni_dispatch_1d(eff_body, var, amin, amax, &o);
            free(nodes);
        } else {
            NiBound blo, bhi;
            ni_classify(amin, &blo);
            ni_classify(amax, &bhi);
            bool real_inf = !real_finite && nspecs == 1 && eff_body == res->data.function.args[0]
                && NI_AUTO_PW(&o) && !o.monitor
                && (blo.kind == NI_B_FIN || blo.kind == NI_B_NINF)
                && (bhi.kind == NI_B_FIN || bhi.kind == NI_B_PINF)
                && (blo.kind != NI_B_FIN || cimag(blo.z) == 0.0)
                && (bhi.kind != NI_B_FIN || cimag(bhi.z) == 0.0);
            if (real_inf) {
                double lo = blo.kind == NI_B_NINF ? -INFINITY : creal(blo.z);
                double hi = bhi.kind == NI_B_PINF ? INFINITY : creal(bhi.z);
                out = ni_infinite_piecewise_split(res, argc, &o, spec0->data.function.args[1],
                                                  spec0->data.function.args[2], lo, hi);
            }
            if (!out) out = ni_dispatch_1d(eff_body, var, amin, amax, &o);
        }
        expr_free(amin);
        expr_free(amax);
    } else {
        /* {x, x0, x1, ..., xk}: piecewise-linear contour / singularity split.
         * Every node must be a finite (real or complex) number. */
        double _Complex* nodes = malloc(nnodes * sizeof(double _Complex));
        bool ok = true;
        for (size_t i = 0; i < nnodes && ok; i++) {
            Expr* nv = ni_num_endpoint(spec0->data.function.args[i + 1]);
            NiBound b;
            ni_classify(nv, &b);
            if (b.kind == NI_B_FIN || b.kind == NI_B_CPLX) nodes[i] = b.z;
            else ok = false;
            expr_free(nv);
        }
        /* NIntegrate#1: Method -> "PrincipalValue" takes its singular points
         * as the interior nodes of a real range {x, a, s1, ..., b} (as well as
         * from Exclusions); the contour split integrated straight through
         * them.  Interior nodes are the PV poles, merged with Exclusions. */
        bool all_real = ok;
        for (size_t i = 0; i < nnodes && all_real; i++)
            if (cimag(nodes[i]) != 0.0) all_real = false;
        if (ok && all_real && o.method == NI_PV && nnodes >= 3) {
            double a = creal(nodes[0]), b = creal(nodes[nnodes - 1]);
            double lo = a < b ? a : b, hi = a < b ? b : a;
            double ppts[2 * NI_MAX_EXCLUSIONS];
            int np = 0;
            for (size_t i = 1; i + 1 < nnodes && np < NI_MAX_EXCLUSIONS; i++) {
                double s = creal(nodes[i]);
                if (s > lo && s < hi) ppts[np++] = s;
            }
            if (o.exclusions) {
                int ne = 0;
                ni_extract_points(o.exclusions, var, lo, hi, ppts + np, &ne, NI_MAX_EXCLUSIONS);
                np += ne;
            }
            qsort(ppts, (size_t)np, sizeof(double), ni_dbl_cmp);
            int w = 0;                                  /* drop duplicates */
            for (int i = 0; i < np; i++)
                if (w == 0 || ppts[i] != ppts[w - 1]) ppts[w++] = ppts[i];
            np = w;
            out = (np > 0) ? ni_run_pv(eff_body, var, a, b, ppts, np, &o)
                           : ni_run_1d_finite_real(eff_body, var, a, b, &o);
        } else if (ok) out = ni_run_contour(eff_body, var, nodes, (int)nnodes, &o);
        free(nodes);
    }
    return out;
}

static Expr* nintegrate_core(Expr* res, double inherited_floor);

/* Nonzero while a call that has said NIntegrate::precw for its inputs runs:
 * the NIntegrate calls it makes itself (a region integrand re-dispatched as
 * a Piecewise, the pieces of a split range, the factors of a separable
 * integrand) carry the same inputs and the same WorkingPrecision, and lower
 * the same way, in silence.  Registered with tc_register_unwind_counter. */
static int g_ni_precw_said = 0;

#ifdef USE_MPFR
/* The lowest precision, in bits, of the inexact numbers of `e` (53 for a
 * machine number, the MPFR width otherwise; LONG_MAX when there is none),
 * lowered into *lo.  The options of an NIntegrate written in the integrand
 * (WorkingPrecision -> 20.) are settings, not inputs of the integral, and are
 * passed over. */
static void ni_input_bits_walk(const Expr* e, long* lo) {
    if (!e) return;
    switch (e->type) {
    case EXPR_REAL:
        if (*lo > 53) *lo = 53;
        return;
    case EXPR_MPFR: {
        long b = (long)mpfr_get_prec(e->data.mpfr);
        if (b < *lo) *lo = b;
        return;
    }
    case EXPR_NDARRAY:
        if (e->data.ndarray.dtype != NDT_INT64 && *lo > 53) *lo = 53;
        return;
    case EXPR_FUNCTION:
        if (ni_is_option_arg((Expr*)e)) return;
        ni_input_bits_walk(e->data.function.head, lo);
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            ni_input_bits_walk(e->data.function.args[i], lo);
        return;
    default:
        return;
    }
}

/* The precision of the integrand of res = NIntegrate[f, specs..., opts...]:
 * the lowest precision among the numbers of the evaluated integrand, LONG_MAX
 * when they are all exact.  The limits of integration are not counted: an
 * inexact limit (1.1) is taken as its binary value, as N takes it (see
 * NiContext.endpoint_bits). */
static long ni_input_bits(const Expr* res) {
    long lo = LONG_MAX;
    ni_input_bits_walk(res->data.function.args[0], &lo);
    return lo;
}

/* A WorkingPrecision above the precision of the integrand's own numbers: a
 * machine-precision number in it (Exp[0.3 x]), or one bound to a parameter of
 * it (y = 2.^-34 in If[x + y > 2, 0, 1]), or an arbitrary-precision number of
 * fewer digits than the WorkingPrecision.  The integral is known no better than its
 * least precise input, so it is computed at that precision -- the machine
 * rules, compiled, for a machine number -- and NIntegrate::precw says so.
 * Running the arbitrary-precision rules on such an integrand spends their
 * effort on digits the inputs do not have, and worse: a jump the splitter
 * places with exact arithmetic (Solve) is not where the sampled integrand,
 * rounded to its inputs' precision, flips (If[x + y > 2, 0, 1] with a machine
 * y flips where the machine sum x + y passes 2).  The piece next to it then
 * holds a sliver of the other side's value whose width is the inputs' rounding
 * unit, far above the WorkingPrecision floor, and the rules refined it for
 * seconds and still returned 2.9*10^-14 for a claimed 16 digits (issue #316).
 * At the inputs' own precision the sliver is at the noise floor of the run.
 * The precision goal follows the precision; *round_bits is set when the
 * inputs carry fewer bits than a machine number (the machine result is then
 * rounded to them).  Called before the guard bits are added. */
static bool ni_lower_to_input_precision(const Expr* res, NiOpts* o, long* round_bits) {
    *round_bits = 0;
    if (!o->prec_mpfr || o->bits <= 0) return false;
    long in = ni_input_bits(res);
    if (in >= o->bits) return false;
    const long machine_bits = 53;
    double wp = numeric_bits_to_digits(o->bits);
    double ind = in <= machine_bits ? NUMERIC_MACHINE_PRECISION_DIGITS
                                    : numeric_bits_to_digits(in);
    if (!g_arith_warnings_muted && g_ni_precw_said == 0) {
        char* s = expr_to_string(res->data.function.args[0]);
        if (strlen(s) > 160) { s[157] = '.'; s[158] = '.'; s[159] = '.'; s[160] = '\0'; }
        if (in <= machine_bits)
            ni_warn("precw", "The precision of the argument function (%s) is less than "
                    "WorkingPrecision (%.4g); the integral is computed at machine precision.",
                    s, wp);
        else
            ni_warn("precw", "The precision of the argument function (%s) (%.4g digits) is "
                    "less than WorkingPrecision (%.4g); the integral is computed at %.4g "
                    "digits.", s, ind, wp, ind);
        free(s);
    }
    double cap;
    if (in <= machine_bits) {
        o->prec_mpfr = false;
        o->bits = o->target_bits = 0;
        o->pre_body = NULL;
        o->exact_body = NULL;
        cap = -log10(NI_MACHINE_MIN_RELTOL);
        if (in < machine_bits) *round_bits = in;
    } else {
        o->bits = in;
        cap = ind;
    }
    /* The goal: as many digits as the inputs carry.  WorkingPrecision asked
     * for more than machine precision, so an Automatic goal at machine
     * precision is 12 digits, as for the escalated pass (NI_ESCALATED_PREC_GOAL:
     * nearly free under the nested rules), not the machine default of about
     * half the digits, which drops the 6*10^-11 piece of
     * If[x + 2.^-34 > 2, 0, 1] on [0, 2] that a WorkingPrecision run resolves.
     * (The full 14 of NI_MACHINE_MIN_RELTOL makes the error estimates of a
     * piecewise integrand chase rounding noise for seconds.) */
    if (o->prec_goal > cap && isfinite(o->prec_goal)) o->prec_goal = -1.0;
    if (in <= machine_bits && !(o->prec_goal > 0.0)) o->prec_goal = NI_ESCALATED_PREC_GOAL;
    return true;
}
#endif

/* A WorkingPrecision below machine precision (WorkingPrecision -> 10): the
 * integral is computed at machine precision -- at least as accurate -- and the
 * result carries the precision asked for, as the reference's does (audit
 * NIntegrate#4: it came back a MachinePrecision number). 0 when the option is
 * absent or not below machine precision. */
static double ni_sub_machine_wp(const Expr* res) {
    size_t argc = res->data.function.arg_count;
    for (size_t i = argc; i-- > 1;) {
        const Expr* o = res->data.function.args[i];
        if (!ni_is_option_arg((Expr*)o)) break;
        if (o->type != EXPR_FUNCTION || o->data.function.arg_count != 2) continue;
        const Expr* k = o->data.function.args[0];
        if (k->type != EXPR_SYMBOL || k->data.symbol.name != SYM_WorkingPrecision) continue;
        double d;
        if (!ni_to_double_real((Expr*)o->data.function.args[1], &d)) return 0.0;
        return (d > 0.0 && d < NUMERIC_MACHINE_PRECISION_DIGITS) ? d : 0.0;
    }
    return 0.0;
}

/* Whether the iterator specs res[1 .. pos_end) are well formed, with a
 * message when one is not (the call then stays unevaluated):
 *   itraw  a raw object (a number, a string) in the variable's place;
 *   itform any other argument that is not {x, x0, x1, ...};
 *   dupv   a variable that is integrated over twice;
 *   nlim   a limit that is not a number or an infinity, once evaluated -- a
 *          symbolic parameter, or the spec's own variable.  A limit that
 *          mentions ANOTHER integration variable is a dependent bound of an
 *          iterated integral and is checked when that integral runs.
 * A region spec ({x, y} \[Element] reg) is passed over silently: it is not
 * an iterator, and the region paths decide on it. */
static bool ni_check_specs(Expr* res, size_t pos_end) {
    for (size_t i = 1; i < pos_end; i++) {
        Expr* sp = res->data.function.args[i];
        if (sp->type == EXPR_FUNCTION && sp->data.function.head->type == EXPR_SYMBOL
            && sp->data.function.head->data.symbol.name == SYM_Element)
            return false;
        if (ni_is_spec(sp)) continue;
        bool is_list = sp->type == EXPR_FUNCTION
            && sp->data.function.head->type == EXPR_SYMBOL
            && sp->data.function.head->data.symbol.name == SYM_List;
        Expr* v0 = is_list && sp->data.function.arg_count >= 1 ? sp->data.function.args[0] : NULL;
        if (v0 && (v0->type == EXPR_INTEGER || v0->type == EXPR_REAL
                   || v0->type == EXPR_BIGINT || v0->type == EXPR_STRING
                   || numeric_expr_is_mpfr(v0))) {
            char* vs = expr_to_string(v0);
            ni_warn("itraw", "Raw object %s cannot be used as an iterator.", vs ? vs : "?");
            free(vs);
        } else {
            char* ss = expr_to_string(sp);
            ni_warn("itform", "Argument %s at position %zu does not have the "
                    "correct form for an iterator.", ss ? ss : "?", i + 1);
            free(ss);
        }
        return false;
    }
    for (size_t i = 1; i < pos_end; i++) {
        Expr* sp = res->data.function.args[i];
        const char* var = sp->data.function.args[0]->data.symbol.name;
        for (size_t j = 1; j < i; j++)
            if (res->data.function.args[j]->data.function.args[0]->data.symbol.name == var) {
                char* cs = expr_to_string(res);
                ni_warn("dupv", "Duplicate variable %s found in %s.", var, cs ? cs : "?");
                free(cs);
                return false;
            }
    }
    for (size_t i = 1; i < pos_end; i++) {
        Expr* sp = res->data.function.args[i];
        const char* var = sp->data.function.args[0]->data.symbol.name;
        for (size_t k = 1; k < sp->data.function.arg_count; k++) {
            Expr* lim = sp->data.function.args[k];
            bool own = ni_mentions(lim, var);
            bool other = false;
            for (size_t j = 1; j < pos_end && !own && !other; j++)
                if (j != i && ni_mentions(lim, res->data.function.args[j]->data.function.args[0]->data.symbol.name))
                    other = true;
            if (other) continue;
            Expr* nv = own ? NULL : ni_num_endpoint(lim);
            NiBound b;
            b.kind = NI_B_BAD;
            if (nv) ni_classify(nv, &b);
            if (b.kind == NI_B_BAD) {
                char* ls = expr_to_string(nv ? nv : lim);
                ni_warn("nlim", "%s = %s is not a valid limit of integration.",
                        var, ls ? ls : "?");
                free(ls);
                expr_free(nv);
                return false;
            }
            expr_free(nv);
        }
    }
    return true;
}

/* True when e is built from x, exact rational numbers, Plus, Times and Power
 * with rational exponents alone: an algebraic function of x whose singular
 * orders the convergence certificate reads exactly. */
static bool ni_exact_algebraic_in(const Expr* e, const char* x) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == x;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Rational) return true;
    if (h != SYM_Plus && h != SYM_Times && h != SYM_Power) return false;
    if (h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* p = e->data.function.args[1];
        if (!(p->type == EXPR_INTEGER || head_is(p, SYM_Rational))) return false;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!ni_exact_algebraic_in(e->data.function.args[i], x)) return false;
    return true;
}

/* NIntegrate[f, {x, a, b}] of an exact algebraic f over a finite exact real
 * range that the convergence certificate proves DIVERGENT (a non-integrable
 * interior pole or endpoint): the quadrature has no value to approach, and
 * the adaptive rule's extrapolation settled on a finite number with no
 * message -- 0.46116 for x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4) on [1, 2], which has
 * a simple pole at (4/3)^(1/4) (TRAGER_ADVERSARIAL_R3 D12).  NIntegrate::idiv
 * is emitted; the estimate is still returned, as for NIntegrate::slwcon (a
 * divergent NIntegrate warns and gives its estimate).  N[Integrate[..]] of
 * such an integral is refused before NIntegrate is called (numeric.c,
 * n_definite_fallback). */
static bool ni_proved_divergent(Expr* res) {
    if (res->data.function.arg_count != 2) return false;
    Expr* f = res->data.function.args[0];
    Expr* sp = res->data.function.args[1];
    if (!head_is(sp, SYM_List) || sp->data.function.arg_count != 3) return false;
    Expr* x = sp->data.function.args[0];
    Expr* a = sp->data.function.args[1];
    Expr* b = sp->data.function.args[2];
    if (x->type != EXPR_SYMBOL || !ni_exact_algebraic_in(f, x->data.symbol.name)) return false;
    const Expr* ends[2] = { a, b };
    for (int k = 0; k < 2; k++) {
        const Expr* e = ends[k];
        if (!(e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || head_is(e, SYM_Rational))) return false;
    }
    if (expr_compare(a, b) >= 0) return false;
    if (integrate_conv_certify(f, x, a, b, NULL, NULL) != ICONV_DIVERGES) return false;
    Expr* fe = eval_and_free(expr_copy(f));
    char* fs = expr_to_string(fe ? fe : f);
    if (fe) expr_free(fe);
    char* as = expr_to_string(a);
    char* bs = expr_to_string(b);
    mth_message("NIntegrate", "idiv", "Integral of %s does not converge on {%s, %s}.",
                fs ? fs : "?", as ? as : "?", bs ? bs : "?");
    free(fs); free(as); free(bs);
    return true;
}

Expr* builtin_nintegrate(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    (void)ni_proved_divergent(res);   /* a warning: the estimate follows */
    double floor = ni_iter_claim();
    g_ni_core_depth++;
    Expr* r = nintegrate_core(res, floor);
    g_ni_core_depth--;
    double d = r ? ni_sub_machine_wp(res) : 0.0;
    if (d > 0.0 && expr_is_numeric_quantity(r)) {
        Expr* sp = expr_new_function(expr_new_symbol(SYM_SetPrecision),
                                     (Expr*[]){ r, expr_new_real(d) }, 2);
        return eval_and_free(sp);
    }
    return r;
}

/* ------------------------------------------------------------------ *
 *  Method -> "UnitCubeRescaling"                                      *
 * ------------------------------------------------------------------ */

static Expr* ni_f2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}
static Expr* ni_f3(const char* h, Expr* a, Expr* b, Expr* c) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b, c }, 3);
}
static Expr* ni_int(int64_t v) { return expr_new_integer(v); }
static Expr* ni_neg(Expr* e) { return ni_f2(SYM_Times, ni_int(-1), e); }
static Expr* ni_inv(Expr* e) { return ni_f2(SYM_Power, e, ni_int(-1)); }

/* Every range of res = NIntegrate[f, {x1, a1, b1}, ..., opts] mapped onto
 * [0, 1], and the inner Method (o->ucr_method; Automatic when NULL) run on
 * the result:
 *   [a, b]      x = a + (b - a) t                  dx = (b - a) dt
 *   [a, oo)     x = a + t/(1 - t)                  dx = dt/(1 - t)^2
 *   (-oo, b]    x = b - (1 - t)/t                  dx = dt/t^2
 *   (-oo, oo)   x = (2t - 1)/(t (1 - t))           dx = (2t^2 - 2t + 1)/(t^2 (1 - t)^2) dt
 * (an orientation from +oo or toward -oo negates the Jacobian).  A bound
 * that depends on an outer variable is rescaled with it under
 * "FunctionalRangeChange" -> True (the default) and kept as it is (in the
 * rescaled outer variables) otherwise.  A region or contour specification
 * is integrated as given.  NULL when the inner integral stays unevaluated. */
static Expr* ni_unit_cube_rescale(Expr* res, size_t argc, size_t pos_end, const NiOpts* o) {
    size_t nspecs = pos_end - 1;
    Expr* rules[NI_MAX_VARS];
    Expr* vars[NI_MAX_VARS];
    Expr* nspec[NI_MAX_VARS];
    size_t nr = 0;
    if (nspecs > NI_MAX_VARS) return NULL;
    Expr* jac = ni_int(1);
    bool ok = true;
    for (size_t i = 0; i < nspecs; i++) vars[i] = res->data.function.args[1 + i]->data.function.args[0];
    void* frame = mth_block_enter(vars, nspecs);
    size_t i;
    for (i = 0; i < nspecs && ok; i++) {
        Expr* sp = res->data.function.args[1 + i];
        Expr* x = sp->data.function.args[0];
        if (sp->data.function.arg_count != 3) {          /* a contour: as given */
            nspec[i] = expr_copy(sp);
            continue;
        }
        Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rules, 0);
        for (size_t k = 0; k < nr; k++) {
            Expr* c = expr_copy(rules[k]);
            Expr* nl = expr_new_function(expr_new_symbol(SYM_Append), (Expr*[]){ rl, c }, 2);
            rl = nl;
        }
        rl = eval_and_free(rl);
        Expr* lo = eval_and_free(ni_f2(SYM_ReplaceAll, expr_copy(sp->data.function.args[1]), expr_copy(rl)));
        Expr* hi = eval_and_free(ni_f2(SYM_ReplaceAll, expr_copy(sp->data.function.args[2]), expr_copy(rl)));
        expr_free(rl);
        if (!lo || !hi) { expr_free(lo); expr_free(hi); ok = false; break; }
        NiBound bl, bh;
        Expr* nlo = ni_num_endpoint(lo);
        Expr* nhi = ni_num_endpoint(hi);
        ni_classify(nlo, &bl);
        ni_classify(nhi, &bh);
        expr_free(nlo); expr_free(nhi);
        bool lfin = bl.kind == NI_B_FIN, hfin = bh.kind == NI_B_FIN;
        bool lsym = bl.kind == NI_B_BAD, hsym = bh.kind == NI_B_BAD;
        Expr *map = NULL, *J = NULL;
        Expr* t = x;
        #define T() expr_copy(t)
        #define ONE_MINUS_T() ni_f2(SYM_Plus, ni_int(1), ni_neg(T()))
        if ((lfin || lsym) && (hfin || hsym) && (!(lsym || hsym) || o->ucr_frc)) {
            Expr* span = ni_f2(SYM_Plus, expr_copy(hi), ni_neg(expr_copy(lo)));
            map = ni_f2(SYM_Plus, expr_copy(lo), ni_f2(SYM_Times, expr_copy(span), T()));
            J = span;
        } else if (lfin && bh.kind == NI_B_PINF) {
            map = ni_f2(SYM_Plus, expr_copy(lo), ni_f2(SYM_Times, T(), ni_inv(ONE_MINUS_T())));
            J = ni_f2(SYM_Power, ONE_MINUS_T(), ni_int(-2));
        } else if (lfin && bh.kind == NI_B_NINF) {
            map = ni_f2(SYM_Plus, expr_copy(lo), ni_neg(ni_f2(SYM_Times, T(), ni_inv(ONE_MINUS_T()))));
            J = ni_neg(ni_f2(SYM_Power, ONE_MINUS_T(), ni_int(-2)));
        } else if (bl.kind == NI_B_NINF && hfin) {
            map = ni_f2(SYM_Plus, expr_copy(hi), ni_neg(ni_f2(SYM_Times, ONE_MINUS_T(), ni_inv(T()))));
            J = ni_f2(SYM_Power, T(), ni_int(-2));
        } else if (bl.kind == NI_B_PINF && hfin) {
            map = ni_f2(SYM_Plus, expr_copy(hi), ni_f2(SYM_Times, ONE_MINUS_T(), ni_inv(T())));
            J = ni_neg(ni_f2(SYM_Power, T(), ni_int(-2)));
        } else if ((bl.kind == NI_B_NINF && bh.kind == NI_B_PINF)
                   || (bl.kind == NI_B_PINF && bh.kind == NI_B_NINF)) {
            Expr* den = ni_f2(SYM_Times, T(), ONE_MINUS_T());
            map = ni_f2(SYM_Times, ni_f2(SYM_Plus, ni_f2(SYM_Times, ni_int(2), T()), ni_int(-1)),
                        ni_inv(expr_copy(den)));
            J = ni_f2(SYM_Times,
                      ni_f3(SYM_Plus, ni_f2(SYM_Times, ni_int(2), ni_f2(SYM_Power, T(), ni_int(2))),
                            ni_f2(SYM_Times, ni_int(-2), T()), ni_int(1)),
                      ni_f2(SYM_Power, den, ni_int(-2)));
            if (bl.kind == NI_B_PINF) J = ni_neg(J);
        }
        #undef T
        #undef ONE_MINUS_T
        if (map) {
            rules[nr++] = eval_and_free(ni_f2(SYM_Rule, expr_copy(x), map));
            jac = ni_f2(SYM_Times, jac, J);
            nspec[i] = ni_f3(SYM_List, expr_copy(x), ni_int(0), ni_int(1));
        } else {
            nspec[i] = ni_f3(SYM_List, expr_copy(x), expr_copy(lo), expr_copy(hi));
        }
        expr_free(lo); expr_free(hi);
    }
    Expr* out = NULL;
    if (ok) {
        Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rules, nr);
        nr = 0;                                          /* consumed */
        Expr* body = ni_f2(SYM_Times,
                           ni_f2(SYM_ReplaceAll, expr_copy(res->data.function.args[0]), rl),
                           jac);
        jac = NULL;
        body = eval_and_free(body);
        size_t nargs = 1 + nspecs + (argc - pos_end) + 1, w = 0;
        Expr** args = malloc(nargs * sizeof(Expr*));
        args[w++] = body;
        for (size_t k = 0; k < nspecs; k++) { args[w++] = nspec[k]; nspec[k] = NULL; }
        for (size_t k = pos_end; k < argc; k++) {
            Expr* op = res->data.function.args[k];
            if (op->data.function.args[0]->type == EXPR_SYMBOL
                && op->data.function.args[0]->data.symbol.name == SYM_Method) continue;
            args[w++] = expr_copy(op);
        }
        if (o->ucr_method)
            args[w++] = ni_f2(SYM_Rule, expr_new_symbol(SYM_Method), expr_copy(o->ucr_method));
        Expr* call = expr_new_function(expr_new_symbol(SYM_NIntegrate), args, w);
        free(args);
        mth_block_leave(frame);
        frame = NULL;
        out = body ? eval_and_free(call) : (expr_free(call), (Expr*)NULL);
        if (out && out->type == EXPR_FUNCTION && out->data.function.head->type == EXPR_SYMBOL
            && out->data.function.head->data.symbol.name == SYM_NIntegrate) {
            expr_free(out);
            out = NULL;
        }
    }
    if (frame) mth_block_leave(frame);
    for (size_t k = 0; k < nr; k++) expr_free(rules[k]);
    for (size_t k = 0; k < i && !ok; k++) expr_free(nspec[k]);
    expr_free(jac);
    return out;
}

/* ------------------------------------------------------------------ *
 *  An NIntegrate written as the integrand of an NIntegrate            *
 * ------------------------------------------------------------------ *
 *
 * NIntegrate[NIntegrate[g, {y, c, d}, opts], {x, a, b}, opts] is the iterated
 * integral NIntegrate[g, {x, a, b}, {y, c, d}, opts]: the same integral, run
 * to the same options.  Integrated as written, the outer rule sees the inner
 * integral as a black box -- a kink where the inner range meets a jump of g
 * (x = 1 for g = If[x + y > 2, 0, 1] on y in [0, 1]) is found only by
 * bisection, every sample an inner WorkingPrecision integral, and three
 * levels never finished -- where the iterated form splits each axis at the
 * projections of g's jumps (ni_piecewise_outer_points) and lets the nested
 * and multidimensional rules see the whole integrand.  The outer integrand
 * may be c NIntegrate[...] with c free of the inner variables (c moves
 * inside).  Folded only when the two calls carry the same options (else the
 * levels would be run to different goals), every spec is an iterator, the
 * inner variables are not outer ones and appear in no outer limit (a name
 * the inner call localises means something else outside it).  NULL: not of
 * this form, or the iterated call did not evaluate (the call then runs as
 * written).  The inner call is never evaluated symbolically first, so its
 * NIntegrate::inumr for the unbound outer variable is not raised. */
static Expr* ni_fold_nested(Expr* res, size_t argc, size_t pos_end) {
    Expr* body = res->data.function.args[0];
    if (body->type != EXPR_FUNCTION || body->data.function.head->type != EXPR_SYMBOL)
        return NULL;
    Expr* inner = NULL;
    size_t inner_pos = 0;                         /* the factor's index in a Times */
    const char* bh = body->data.function.head->data.symbol.name;
    if (bh == SYM_NIntegrate) {
        inner = body;
    } else if (bh == SYM_Times) {
        for (size_t i = 0; i < body->data.function.arg_count; i++) {
            Expr* f = body->data.function.args[i];
            if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL
                && f->data.function.head->data.symbol.name == SYM_NIntegrate) {
                if (inner) return NULL;           /* a product of two: as written */
                inner = f;
                inner_pos = i;
            }
        }
    }
    if (!inner) return NULL;
    size_t iargc = inner->data.function.arg_count;
    size_t ipos = iargc;
    while (ipos > 0 && ni_is_option_arg(inner->data.function.args[ipos - 1])) ipos--;
    if (ipos < 2) return NULL;
    /* the same options, in any order */
    size_t nopt = argc - pos_end;
    if (iargc - ipos != nopt || nopt > 64) return NULL;
    bool used[64] = { false };
    for (size_t i = pos_end; i < argc; i++) {
        bool found = false;
        for (size_t k = 0; k < nopt && !found; k++)
            if (!used[k] && expr_eq(res->data.function.args[i], inner->data.function.args[ipos + k])) {
                used[k] = true;
                found = true;
            }
        if (!found) return NULL;
    }
    size_t nout = pos_end - 1, nin = ipos - 1;
    if (nout + nin > NI_MAX_VARS) return NULL;
    for (size_t i = 1; i < ipos; i++) {
        Expr* sp = inner->data.function.args[i];
        if (!ni_is_spec(sp)) return NULL;
        const char* v = sp->data.function.args[0]->data.symbol.name;
        for (size_t j = 1; j < pos_end; j++) {
            Expr* op = res->data.function.args[j];
            if (!ni_is_spec(op)) return NULL;
            if (op->data.function.args[0]->data.symbol.name == v) return NULL;
            for (size_t k = 1; k < op->data.function.arg_count; k++)
                if (ni_mentions(op->data.function.args[k], v)) return NULL;
        }
        if (inner != body)
            for (size_t k = 0; k < body->data.function.arg_count; k++)
                if (k != inner_pos && ni_mentions(body->data.function.args[k], v)) return NULL;
    }
    /* c g, the outer specs, the inner specs, the options */
    Expr* g = expr_copy(inner->data.function.args[0]);
    if (inner != body) {
        size_t nb = body->data.function.arg_count;
        Expr** fs = malloc(nb * sizeof(Expr*));
        for (size_t k = 0; k < nb; k++)
            fs[k] = (k == inner_pos) ? g : expr_copy(body->data.function.args[k]);
        g = expr_new_function(expr_new_symbol(SYM_Times), fs, nb);
        free(fs);
    }
    size_t nargs = 1 + nout + nin + nopt;
    Expr** v = malloc(nargs * sizeof(Expr*));
    size_t w = 0;
    v[w++] = g;
    for (size_t j = 1; j < pos_end; j++) v[w++] = expr_copy(res->data.function.args[j]);
    for (size_t i = 1; i < ipos; i++) v[w++] = expr_copy(inner->data.function.args[i]);
    for (size_t i = pos_end; i < argc; i++) v[w++] = expr_copy(res->data.function.args[i]);
    Expr* call = expr_new_function(expr_new_symbol(SYM_NIntegrate), v, w);
    free(v);
    Expr* r = evaluate(call);
    expr_free(call);
    if (r && r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL
        && r->data.function.head->data.symbol.name == SYM_NIntegrate) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* inherited_floor: the absolute error floor an enclosing iterated level
 * hands this call (ni_iter_claim; 0: none). */
static Expr* nintegrate_core(Expr* res, double inherited_floor) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2) return NULL;

    /* Peel trailing options. */
    size_t pos_end = argc;
    while (pos_end > 0 && ni_is_option_arg(res->data.function.args[pos_end - 1])) pos_end--;
    if (pos_end < 2) return NULL;                      /* need f + >= 1 spec */
    Expr* body = res->data.function.args[0];

    /* An option NIntegrate does not know: NIntegrate::optx, unevaluated. */
    for (size_t i = pos_end; i < argc; i++)
        if (!ni_is_known_option_arg(res->data.function.args[i])) {
            ni_warn_optx(res->data.function.args[i]->data.function.args[0], res);
            return NULL;
        }

    /* {x, y, ...} \[Element] reg: a mesh function over its own region takes
     * the finite element path below; any other region is lowered to ordinary
     * iterated integrals (nint_region.c).  Ordinary iterators are checked
     * (itraw / itform / dupv / nlim) when no region spec is present. */
    bool region_spec = false;
    for (size_t i = 1; i < pos_end; i++)
        if (ni_is_region_spec(res->data.function.args[i])) region_spec = true;
    if (!region_spec && !ni_check_specs(res, pos_end)) return NULL;
    for (size_t i = 1; i < pos_end; i++)
        if (!ni_is_region_spec(res->data.function.args[i])
            && !ni_is_spec(res->data.function.args[i])) return NULL;

    /* NIntegrate[NIntegrate[g, inner specs, opts], outer specs, opts]: the
     * iterated integral of g (ni_fold_nested) */
    if (!region_spec) {
        Expr* fr = ni_fold_nested(res, argc, pos_end);
        if (fr) return fr;
    }

    /* Localise the integration variables and evaluate the integrand
     * symbolically once, then integrate the result, which is the reference's
     * documented order. NIntegrate is HoldAll, so without this a held wrapper
     * such as f /. b -> 1 reached the arbitrary-precision sampler
     * unevaluated. NIntegrate[y^(b-1)/(1+y)^2 /. b -> 1, {y, 0, Infinity},
     * WorkingPrecision -> 20] returned 0. When the evaluated integrand
     * differs, the call is re-dispatched with it. The second entry finds it
     * unchanged, so this does not recurse. */
    {
        Expr* vars[NI_MAX_VARS]; size_t nv = 0;
        for (size_t i = 1; i < pos_end && nv < NI_MAX_VARS; i++) {
            Expr* sp = res->data.function.args[i];
            if (sp->type == EXPR_FUNCTION && sp->data.function.arg_count >= 1 &&
                sp->data.function.args[0]->type == EXPR_SYMBOL)
                vars[nv++] = expr_copy(sp->data.function.args[0]);
            else if (region_spec)
                for (size_t k = 0; k < sp->data.function.args[0]->data.function.arg_count && nv < NI_MAX_VARS; k++)
                    if (sp->data.function.args[0]->data.function.args[k]->type == EXPR_SYMBOL)
                        vars[nv++] = expr_copy(sp->data.function.args[0]->data.function.args[k]);
        }
        /* A Block frame without Block's re-evaluation on exit: the integrand
         * is evaluated with the variables unbound, and the result is used as
         * is. (Block[{y}, y^2] would come back as 25 under an outer y = 5.)
         * The frame is drained by a TimeConstrained unwind. */
        void* frame = mth_block_enter(vars, nv);
        Expr* eb = evaluate(body);
        mth_block_leave(frame);
        for (size_t i = 0; i < nv; i++) expr_free(vars[i]);
        /* a function on a finite element mesh integrated over its own
         * region: element by element (fem.c) */
        if (eb && pos_end <= 3) {
            Expr* r = fem_nintegrate(eb, res->data.function.args + 1, pos_end - 1);
            if (r) { expr_free(eb); return r; }
        }
        if (region_spec) {
            /* A finite-element solution over a region its mesh does not
             * cover: the region lowering would extrapolate the interpolant
             * (and grind through its kinks for minutes); unevaluated, as
             * before the region paths existed, with a message. */
            for (size_t i = 1; eb && i < pos_end; i++) {
                Expr* sp = res->data.function.args[i];
                double mlo[2], mhi[2], rlo[NI_MAX_VARS], rhi[NI_MAX_VARS];
                if (!ni_is_region_spec(sp) || !fem_mesh_bbox(eb, mlo, mhi)) continue;
                Expr* rv = eval_and_free(expr_copy(sp->data.function.args[1]));
                bool inside = rv && ni_region_bbox(rv, 2, rlo, rhi);
                expr_free(rv);
                for (int k = 0; k < 2 && inside; k++) {
                    double tol = 1e-9 * (1.0 + mhi[k] - mlo[k]);
                    if (rlo[k] < mlo[k] - tol || rhi[k] > mhi[k] + tol) inside = false;
                }
                if (!inside) {
                    ni_warn("reg", "The region of integration is not contained in the "
                            "domain of the finite-element interpolating function in the "
                            "integrand; integrate over the mesh region or a region "
                            "inside it.");
                    expr_free(eb);
                    return NULL;
                }
            }
            Expr* r = eb ? ni_region_integrate(eb, res, pos_end) : NULL;
            expr_free(eb);
            return r;
        }
        /* an expansion that swells the integrand is not used when the held
         * integrand samples numerically (ni_symbolic_swell) */
        if (eb && ni_symbolic_swell(body, eb) &&
            ni_held_body_numeric(body, res->data.function.args + 1, pos_end - 1)) {
            expr_free(eb);
            eb = NULL;
        }
        if (eb && !expr_eq(eb, body)) {
            Expr** args = malloc(argc * sizeof(Expr*));
            args[0] = eb;
            for (size_t i = 1; i < argc; i++) args[i] = expr_copy(res->data.function.args[i]);
            Expr* call = expr_new_function(expr_new_symbol(SYM_NIntegrate), args, argc);
            free(args);
            /* the re-dispatched call inherits this one's floor */
            bool fp = ni_iter_push(inherited_floor);
            Expr* r = evaluate(call);
            ni_iter_pop(fp);
            expr_free(call);
            /* still unevaluated: hand back NULL so the original call stays */
            if (r && r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
                r->data.function.head->data.symbol.name == SYM_NIntegrate) {
                expr_free(r);
                return NULL;
            }
            return r;
        }
        if (eb) expr_free(eb);
    }

    /* This call's context: its own escalation verdict and precision records
     * (see NiContext), never shared with an inner NIntegrate. */
    NiContext cx;
    ni_context_init(&cx);
    NiOpts o;
    ni_opts_init(&o, &cx);
    for (size_t i = pos_end; i < argc; i++)
        if (!ni_apply_option(res->data.function.args[i], &o)) return NULL;
    long round_bits = 0;
    bool lowered = false;
    if (g_ni_probe_depth > 0) {
        /* A probe of an enclosing WorkingPrecision integral (g_ni_probe_depth:
         * a machine-precision sample of its integrand, which this call is part
         * of): a machine value is all it uses.  The machine rules, at their
         * default goals, with no diagnostic refinement -- the golden-section,
         * endpoint and singularity probes of an outer axis each ran a full
         * WorkingPrecision inner integral (63 of them, 10 s for one of
         * issue #316's). */
        if (o.prec_mpfr) {
            o.prec_mpfr = false;
            o.bits = o.target_bits = 0;
            if (o.prec_goal > -log10(NI_MACHINE_MIN_RELTOL) && isfinite(o.prec_goal))
                o.prec_goal = -1.0;
        }
        cx.probe = true;
    }
#ifdef USE_MPFR
    else lowered = ni_lower_to_input_precision(res, &o, &round_bits);
#endif
    cx.wp = o.prec_mpfr;
    /* the inner integral of an enclosing iterated level: its absolute share
     * of that level's goal (issue #315); a probe runs at machine precision */
    if (o.prec_mpfr && !cx.probe && inherited_floor > 0.0) o.mp_abs_floor = inherited_floor;
    ni_check_goals(&o);
    cx.ndim = (int)(pos_end - 1);
    /* Compiled -> False, and an EvaluationMonitor (which must see every
     * sample with the variables bound), keep every sample in the
     * interpreter. */
    cx.no_compile = o.compiled_off || o.monitor != NULL;

    /* Run the MPFR double-exponential path at extra guard precision and round
     * the result back to the requested precision (the integrand can lose digits
     * to cancellation at off-node sample points, as in NSum). */
    if (o.prec_mpfr && o.bits > 0) {
        o.target_bits = o.bits;
        o.bits = o.target_bits + NI_MPFR_GUARD_BITS;
    }

    /* An explicitly requested but not-yet-implemented Method must not be
     * silently approximated: warn and stay unevaluated so the gap is visible. */
    if (!ni_method_implemented(o.method)) {
        ni_warn("method", "the method \"%s\" is not implemented; "
                "returning unevaluated", o.method_name ? o.method_name : "?");
        return NULL;
    }

    if (lowered) g_ni_precw_said++;
    /* the ranges on the unit cube, then the inner method */
    if (o.ucr) {
        bool any_region = false;
        for (size_t i = 1; i < pos_end; i++)
            if (!ni_is_spec(res->data.function.args[i])) any_region = true;
        if (!any_region) {
            Expr* r = ni_unit_cube_rescale(res, argc, pos_end, &o);
            if (lowered) g_ni_precw_said--;
            return r;
        }
        o.ucr = false;   /* a region: integrated as given, by the inner method */
    }

    /* The monitor of this call, or an empty frame shadowing an enclosing
     * call's (see ni_monitor_push). */
    int mon = (o.monitor || ni_monitor_active()) ? ni_monitor_push(o.monitor) : -1;

    /* Machine pass; when a sample left the double range, the pass is replaced
     * by an MPFR pass at machine-equivalent precision (see NiContext.beyond). */
    Expr* out = ni_integrate(res, argc, pos_end, &o);
#ifdef USE_MPFR
    if (!o.prec_mpfr && cx.beyond && !cx.osc_divergent) {
        NiOpts m = o;
        m.prec_mpfr = true;
        m.target_bits = numeric_digits_to_bits(NUMERIC_MACHINE_PRECISION_DIGITS);
        m.bits = m.target_bits + NI_MPFR_GUARD_BITS;
        /* PrecisionGoal 12 unless given: the result carries 53 bits, and the
         * nested rules make the last few digits nearly free */
        if (!(m.prec_goal > 0.0)) m.prec_goal = NI_ESCALATED_PREC_GOAL;
        cx.beyond = false;
        cx.escalated = true;
        /* the machine pass's diagnostics are discarded with its value */
        cx.fail_kind = NI_FAIL_NONE;
        cx.budget_spent = false;
        Expr* mo = ni_integrate(res, argc, pos_end, &m);
        /* the machine pass dropped its out-of-range samples: never keep it */
        expr_free(out);
        out = mo;
    }
#endif
    ni_monitor_pop(mon);
    if (lowered) g_ni_precw_said--;
    out = ni_finish_precision(out, &o);
    /* inputs carrying fewer digits than a machine number: the machine result
     * carries theirs */
    if (out && round_bits > 0 && expr_is_numeric_quantity(out)) {
        Expr* sp = expr_new_function(expr_new_symbol(SYM_SetPrecision),
                                     (Expr*[]){ out, expr_new_real(numeric_bits_to_digits(round_bits)) }, 2);
        out = eval_and_free(sp);
    }
    return out;
}


/* ------------------------------------------------------------------ *
 *  Registration                                                       *
 * ------------------------------------------------------------------ */

void nintegrate_init(void) {
    symtab_add_builtin("NIntegrate", builtin_nintegrate);
    ni_monitor_init();
    tc_register_unwind_counter(&g_ni_precw_said);
    tc_register_unwind_counter(&g_ni_probe_depth);
    tc_register_unwind_counter(&g_ni_iter_top);
    tc_register_unwind_counter(&g_ni_core_depth);
    /* HoldAll: the integrand and iterator specs must not be pre-evaluated;
     * the variable is Block-localised internally. Not Listable. */
    symtab_get_def("NIntegrate")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("NIntegrate",
        "NIntegrate[f, {x, a, b}] numerically integrates f over a..b. Bounds may "
        "be real, complex (a straight-line/contour) or infinite. Options: Method "
        "(\"GlobalAdaptive\", \"LocalAdaptive\", \"GaussKronrodRule\", "
        "\"LobattoKronrodRule\", \"ClenshawCurtisRule\", \"DoubleExponential\", "
        "\"DoubleExponentialOscillatory\", \"ExtrapolatingOscillatory\", "
        "\"Trapezoidal\" (plain doubling, for periodic integrands), "
        "\"TrapezoidalRule\", \"RiemannRule\", \"NewtonCotesRule\", \"LevinRule\", "
        "\"OscillatorySingularity\", \"MonteCarlo\", \"QuasiMonteCarlo\", "
        "\"AdaptiveMonteCarlo\", \"AdaptiveQuasiMonteCarlo\", \"MultiPeriodic\", "
        "\"DuffyCoordinates\", \"MultidimensionalRule\", \"CartesianRule\", "
        "\"PrincipalValue\", {\"SymbolicPreprocessing\", \"EvenOddSubdivision\" | "
        "\"SymbolicPiecewiseSubdivision\" | \"OscillatorySelection\" -> True|False, "
        "Method -> m}, {\"UnitCubeRescaling\", \"FunctionalRangeChange\" -> True|False, "
        "Method -> m}, ...), "
        "WorkingPrecision (also on complex contours, rays and principal values), "
        "PrecisionGoal, AccuracyGoal, MaxRecursion, MinRecursion (start from 2^m panels), MaxPoints, "
        "Exclusions (None | Automatic | points), Compiled (False: interpreter "
        "samples only), EvaluationMonitor (evaluated at every sample with the "
        "variables bound). An unknown option or sub-option gives NIntegrate::optx, "
        "a bad value badopt, a malformed Method method, a non-numeric limit nlim, "
        "and the call stays unevaluated; a run that misses its goal says why "
        "(ncvb, maxp, eincr, slwcon, accgl); an oscillatory integral on an infinite "
        "range whose half-period integrals do not decrease is reported divergent "
        "(slwcon). Fixed rules take Method sub-options "
        "\"Type\" (\"Left\"/\"Right\"/\"Midpoint\"), \"RombergQuadrature\" and \"Points\"; "
        "the Gauss-Kronrod, Lobatto-Kronrod and Clenshaw-Curtis rules \"Points\"; "
        "the strategies Method -> rule, \"SingularityHandler\" (Automatic, None, "
        "\"IMT\", \"DoubleExponential\", \"SidiSin\"), \"SingularityDepth\", "
        "\"MaxErrorIncreases\" and \"Partitioning\". "
        "A machine-precision integrand that leaves the double range is "
        "re-integrated at machine-equivalent arbitrary precision. "
        "NIntegrate[f, {x, y, ...} \\[Element] reg] integrates over a region "
        "(Rectangle, Cuboid, Interval, Disk, Annulus, Ball, Ellipsoid, Triangle, "
        "Simplex, Tetrahedron, Polygon, Parallelogram, Parallelepiped, "
        "Hexahedron, Prism, Pyramid, ParametricRegion, ImplicitRegion, "
        "RegionUnion/Intersection/Difference; curves and surfaces Circle, Line, "
        "Sphere, RegionBoundary[...]) by mapping it onto boxes with its Jacobian.");
}
