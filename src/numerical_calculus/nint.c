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

    /* Monte-Carlo: explicitly requested, or chosen automatically for region
     * (Boole / UnitStep) integrands and high-dimensional boxes where adaptive
     * cubature is impractical. */
    bool mc_quasi = (o.method == NI_QMC);
    bool want_mc = (o.method == NI_MC || o.method == NI_QMC || o.method == NI_AMC);
    /* A region integrand in up to five dimensions is first integrated
     * deterministically as the piecewise function it is, with the jump
     * locations of a 1-D integrand given as Exclusions: Monte Carlo reached
     * only ~4 digits on NIntegrate[Boole[x < 1/3], {x, 0, 1}] and cannot take
     * a variable inner bound at all (audit NIntegrate#2, #3).  Monte Carlo
     * stays the fallback. */
    /* Several dimensions go this way only when a bound depends on another
     * variable (Monte Carlo needs a constant box); over a constant box Monte
     * Carlo is kept, as the nested piecewise rules are far slower there. */
    bool region_dependent = false;
    for (size_t i = 1; i < pos_end && nspecs >= 2; i++) {
        const Expr* sp = res->data.function.args[i];
        if (!sp || sp->type != EXPR_FUNCTION || sp->data.function.arg_count < 3) continue;
        for (size_t j = 1; j < pos_end; j++) {
            const Expr* sj = res->data.function.args[j];
            if (j == i || !sj || sj->type != EXPR_FUNCTION || sj->data.function.arg_count < 1) continue;
            const Expr* vj = sj->data.function.args[0];
            if (vj->type != EXPR_SYMBOL) continue;
            for (size_t k = 1; k < sp->data.function.arg_count; k++)
                if (ni_mentions(sp->data.function.args[k], vj->data.symbol.name))
                    region_dependent = true;
        }
    }
    if (o.method == NI_AUTO && ni_body_has_region(body) &&
        (nspecs == 1 || (nspecs < 6 && region_dependent))) {
        Expr* pw = ni_region_to_piecewise(body);
        size_t extra = 0;
        Expr* excl = NULL;
        if (nspecs == 1 && !o.exclusions) {
            Expr** eqs = NULL; size_t ne = 0, ecap = 0;
            ni_region_boundaries(body, false, &eqs, &ne, &ecap);
            if (ne > 0) {
                Expr* l = expr_new_function(expr_new_symbol(SYM_List), eqs, ne);
                excl = expr_new_function(expr_new_symbol(SYM_Rule),
                           (Expr*[]){ expr_new_symbol(SYM_Exclusions), l }, 2);
                extra = 1;
            }
            free(eqs);
        }
        Expr** v = malloc((argc + extra) * sizeof(Expr*));
        v[0] = pw;
        for (size_t i = 1; i < argc; i++) v[i] = expr_copy(res->data.function.args[i]);
        if (excl) v[argc] = excl;
        /* the Exclusions solve is a probe: its Solve::ifun is not the user's */
        mth_msg_ifun_suppress_push();
        Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_NIntegrate), v, argc + extra));
        mth_msg_ifun_suppress_pop();
        free(v);
        if (r && (r->type == EXPR_REAL || numeric_expr_is_mpfr(r) ||
                  (r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
                   r->data.function.head->data.symbol.name == SYM_Complex)))
            return r;
        if (r) expr_free(r);
    }
    if (o.method == NI_AUTO && (ni_body_has_region(body) || nspecs >= 6)) {
        want_mc = true; mc_quasi = true;   /* quasi-MC is the better default */
    }
    if (want_mc)
        return ni_run_mc(body, &res->data.function.args[1], nspecs, &o, mc_quasi);

    /* Multidimensional over a constant rectangular box: a single adaptive
     * Genz-Malik cubature is far cheaper than nested 1-D adaptive quadrature
     * (whose cost is multiplicative in dimension).  Falls through to the
     * iterated path when the box is not a constant finite real rectangle
     * (dependent / infinite / complex bounds) or at arbitrary precision. */
    /* Multivariate Levin: reduce an oscillatory axis by collocation so the
     * remaining integral costs one inner solve per outer sample instead of a
     * nested adaptive quadrature.  Requested explicitly, or chosen by Automatic
     * (ni_try_levin_nd self-gates: it returns NULL unless an axis carries a
     * detectable, regular oscillatory kernel that converges), before the more
     * general cubature / iterated paths. */
    if ((o.method == NI_LEVIN || o.method == NI_AUTO)
        && nspecs == 2 && !o.prec_mpfr && !o.exclusions && !o.monitor) {
        Expr* lv = ni_try_levin_nd(body, &res->data.function.args[1], nspecs, &o);
        if (lv) return lv;
    }

    /* At WorkingPrecision the cubature runs with MPFR-evaluated samples but
     * double accumulation, so it is taken only for a precision goal a double
     * sum still holds; a higher goal keeps the iterated MPFR rules. */
    if (o.method == NI_AUTO && nspecs >= 2 && !o.exclusions
        && (!o.prec_mpfr || ni_cub_mpfr_goal_ok(&o))) {
        Expr* cub = ni_try_cubature(body, &res->data.function.args[1], nspecs, &o);
        if (cub) return cub;
    }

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
    Expr* out = ni_integrate_axis(res, argc, pos_end, &o, eff_body);
    ni_monitor_pop(shadow);
    expr_free(inner);
    return out;
}

/* The one-dimensional (or outer-axis) part of ni_integrate: the first spec's
 * range, integrating `eff_body` (the integrand, or the inner NIntegrate of an
 * iterated integral). */
static Expr* ni_integrate_axis(Expr* res, size_t argc, size_t pos_end,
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
        if (o.method == NI_AUTO && nspecs == 1 && !o.exclusions && !o.monitor) {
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
#ifdef USE_MPFR
        /* interior points of non-analyticity, split exactly at WorkingPrecision */
        if (real_finite && o.prec_mpfr && o.method == NI_AUTO && nspecs == 1
            && !o.exclusions && a != b) {
            Expr* roots[NI_SING_MAX];
            double vals[NI_SING_MAX];
            double lo = a < b ? a : b, hi = a < b ? b : a;
            int nr = ni_interior_singular_points(eff_body, var, lo, hi, roots, vals,
                                                 NI_SING_MAX,
                                                 NI_SING_ANALYTIC | NI_SING_PIECEWISE);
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
#ifdef USE_MPFR
        /* kinks and jumps of the piecewise heads (UnitStep, HeavisideTheta,
         * UnitBox, UnitTriangle, Clip, Ramp, Abs, Max, Boole, Piecewise, ...),
         * split exactly at machine precision too: the adaptive rule would
         * only bisect towards each one. */
        if (real_finite && !o.prec_mpfr && o.method == NI_AUTO && nspecs == 1
            && !o.exclusions && a != b) {
            Expr* roots[NI_SING_MAX];
            double vals[NI_SING_MAX];
            double lo = a < b ? a : b, hi = a < b ? b : a;
            int nr = ni_interior_singular_points(eff_body, var, lo, hi, roots, vals,
                                                 NI_SING_MAX, NI_SING_PIECEWISE);
            if (nr > 0) {
                double _Complex nodes[NI_SING_MAX + 2];
                int nn = 0;
                bool rev = a > b;
                nodes[nn++] = a;
                for (int i = 0; i < nr; i++) nodes[nn++] = vals[rev ? nr - 1 - i : i];
                nodes[nn++] = b;
                for (int i = 0; i < nr; i++) expr_free(roots[i]);
                out = ni_run_contour(eff_body, var, nodes, nn, &o);
                expr_free(amin);
                expr_free(amax);
                return out;
            }
        }
#endif
        /* kinks of a piecewise-linear interpolant, split exactly */
        if (real_finite && !o.prec_mpfr && o.method == NI_AUTO && nspecs == 1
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
        } else if (real_finite && npts > 0) {
            /* Split the real interval at the excluded points (singularities are
             * then handled at the panel endpoints by the tanh-sinh rule). */
            double _Complex nodes[NI_MAX_EXCLUSIONS + 2];
            int nn = 0;
            nodes[nn++] = a;
            for (int i = 0; i < npts; i++) nodes[nn++] = pts[i];
            nodes[nn++] = b;
            out = ni_run_contour(eff_body, var, nodes, nn, &o);
        } else {
            out = ni_dispatch_1d(eff_body, var, amin, amax, &o);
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

static Expr* nintegrate_core(Expr* res);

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

Expr* builtin_nintegrate(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    Expr* r = nintegrate_core(res);
    double d = r ? ni_sub_machine_wp(res) : 0.0;
    if (d > 0.0 && expr_is_numeric_quantity(r)) {
        Expr* sp = expr_new_function(expr_new_symbol(SYM_SetPrecision),
                                     (Expr*[]){ r, expr_new_real(d) }, 2);
        return eval_and_free(sp);
    }
    return r;
}

static Expr* nintegrate_core(Expr* res) {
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

    /* {x, y} \[Element] reg is accepted only for the finite element path
     * below (a mesh function integrated over its own region) */
    bool region_spec = pos_end == 2 && fem_is_region_spec(res->data.function.args[1]);
    if (!region_spec && !ni_check_specs(res, pos_end)) return NULL;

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
        if (region_spec) { expr_free(eb); return NULL; }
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
            Expr* r = evaluate(call);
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

    /* The monitor of this call, or an empty frame shadowing an enclosing
     * call's (see ni_monitor_push). */
    int mon = (o.monitor || ni_monitor_active()) ? ni_monitor_push(o.monitor) : -1;

    /* Machine pass; when a sample left the double range, the pass is replaced
     * by an MPFR pass at machine-equivalent precision (see NiContext.beyond). */
    Expr* out = ni_integrate(res, argc, pos_end, &o);
#ifdef USE_MPFR
    if (!o.prec_mpfr && cx.beyond) {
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
    return ni_finish_precision(out, &o);
}


/* ------------------------------------------------------------------ *
 *  Registration                                                       *
 * ------------------------------------------------------------------ */

void nintegrate_init(void) {
    symtab_add_builtin("NIntegrate", builtin_nintegrate);
    ni_monitor_init();
    /* HoldAll: the integrand and iterator specs must not be pre-evaluated;
     * the variable is Block-localised internally. Not Listable. */
    symtab_get_def("NIntegrate")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("NIntegrate",
        "NIntegrate[f, {x, a, b}] numerically integrates f over a..b. Bounds may "
        "be real, complex (a straight-line/contour) or infinite. Options: Method "
        "(\"GlobalAdaptive\", \"DoubleExponential\", \"Trapezoidal\" (plain "
        "doubling, for periodic integrands), \"TrapezoidalRule\", "
        "\"RiemannRule\", \"NewtonCotesRule\", \"LevinRule\", "
        "\"OscillatorySingularity\", \"MonteCarlo\", \"PrincipalValue\", ...), "
        "WorkingPrecision, PrecisionGoal, AccuracyGoal, MaxRecursion, MinRecursion, "
        "MaxPoints, Exclusions (None | Automatic | points), Compiled (False: "
        "interpreter samples only), EvaluationMonitor (evaluated at every sample "
        "with the variables bound). An unknown option gives NIntegrate::optx, a "
        "non-numeric limit NIntegrate::nlim, and the call stays unevaluated; a "
        "run that misses its goal says why (ncvb, maxp, eincr, slwcon, accgl). Fixed rules take Method sub-options \"Type\" "
        "(\"Left\"/\"Right\"/\"Midpoint\"), \"RombergQuadrature\" and \"Points\". "
        "A machine-precision integrand that leaves the double range is "
        "re-integrated at machine-equivalent arbitrary precision.");
}
