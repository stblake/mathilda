/* findmin_lbfgsb.c — L-BFGS-B bound-constrained local solver.
 * Split from the original findmin.c; shared declarations in
 * findmin_internal.h. Do not add cross-file helpers here without a
 * prototype in that header. */
#include "findmin_internal.h"


/* ------------------------------------------------------------------ *
 *  L-BFGS-B — limited-memory BFGS with bound constraints              *
 * ------------------------------------------------------------------ *
 *
 * A Mathilda extension to FindMinimum's Method set (Mathematica exposes no
 * such method name), selected by Method -> "LBFGSB" (aliases "LBFGS",
 * "LimitedMemoryBFGS"). Unlike the full-memory QuasiNewton solver
 * (fm_run_bfgs), which stores a dense n×n inverse-Hessian approximation and is
 * therefore O(n^2) in memory and per-iteration cost, this keeps only the m most
 * recent correction pairs and forms the search direction by the Nocedal
 * two-loop recursion at O(m·n) — so it scales to n in the thousands where the
 * dense method does not. Reference: Byrd, Lu, Nocedal & Zhu 1995, with the
 * Morales–Nocedal 2011 correction (the variant scipy's L-BFGS-B ships).
 *
 * This is milestone M1 (limited-memory core): the direction is the
 * unconstrained two-loop step and bound constraints are honoured by the
 * projecting line search (fm_line_search projects each trial onto the box),
 * exactly as fm_run_bfgs handles boxes today. When no bound is active this is
 * L-BFGS-B; the true generalized-Cauchy-point / subspace-minimization path
 * (M2) refines the bound-active case. The augmented-objective branch (mu > 0)
 * makes L-BFGS-B usable as the inner solver of the augmented-Lagrangian outer
 * loop for general constraints (M3, via fm_run_penalty). */

#ifndef FM_LBFGS_DEFAULT_M
#define FM_LBFGS_DEFAULT_M 10   /* history depth (scipy L-BFGS-B maxcor) */
#endif

/* d = -H_k · g by the Nocedal two-loop recursion. `alpha` (length m) and `q`
 * (length n) are caller-provided scratch. With an empty memory (cnt == 0) this
 * degrades to d = -gamma·g (scaled steepest descent), so it is always valid. */
static void fm_lbfgs_direction(const FmLbfgsMem* mem, const double* g,
                               double* alpha, double* q, double* d) {
    size_t n = mem->n, m = mem->m;
    for (size_t i = 0; i < n; i++) q[i] = g[i];
    /* First loop, newest → oldest. */
    for (size_t t = 0; t < mem->cnt; t++) {
        size_t j = (mem->head + m - 1 - t) % m;   /* t-th newest pair */
        const double* s = mem->S + j * n;
        const double* y = mem->Y + j * n;
        double sq = 0.0;
        for (size_t i = 0; i < n; i++) sq += s[i] * q[i];
        double a = mem->rho[j] * sq;
        alpha[j] = a;
        for (size_t i = 0; i < n; i++) q[i] -= a * y[i];
    }
    /* r = H0 q, H0 = gamma·I (gamma == 1 before any pair is stored). */
    double g0 = (mem->cnt > 0) ? mem->gamma : 1.0;
    for (size_t i = 0; i < n; i++) d[i] = g0 * q[i];
    /* Second loop, oldest → newest. */
    for (size_t t = 0; t < mem->cnt; t++) {
        size_t j = (mem->head + m - mem->cnt + t) % m;   /* t-th oldest pair */
        const double* s = mem->S + j * n;
        const double* y = mem->Y + j * n;
        double yr = 0.0;
        for (size_t i = 0; i < n; i++) yr += y[i] * d[i];
        double coef = alpha[j] - mem->rho[j] * yr;
        for (size_t i = 0; i < n; i++) d[i] += coef * s[i];
    }
    for (size_t i = 0; i < n; i++) d[i] = -d[i];
}

/* Insert a correction pair (s = x_new - x, y = g_new - g), skipping it when the
 * curvature s·y is not sufficiently positive (keeps H0 and the stored pairs
 * positive-definite — the standard L-BFGS damping-free skip). */
static void fm_lbfgs_push(FmLbfgsMem* mem, const double* s, const double* y) {
    size_t n = mem->n;
    double sy = 0.0, yy = 0.0;
    for (size_t i = 0; i < n; i++) { sy += s[i] * y[i]; yy += y[i] * y[i]; }
    const double curv_eps = 2.220446049250313e-16;   /* machine epsilon */
    if (yy <= 0.0 || sy <= curv_eps * yy) return;    /* skip, keep memory */
    size_t j = mem->head;
    double* Sj = mem->S + j * n;
    double* Yj = mem->Y + j * n;
    for (size_t i = 0; i < n; i++) { Sj[i] = s[i]; Yj[i] = y[i]; }
    mem->rho[j] = 1.0 / sy;
    mem->gamma  = sy / yy;
    mem->head = (mem->head + 1) % mem->m;
    if (mem->cnt < mem->m) mem->cnt++;
}

/* Objective value AND gradient at point p (length n): plain or augmented. */
bool fm_lbfgs_fg(const FmLbfgsCtx* c, const double* p, double* fval, double* g) {
    bool ok = c->augmented
        ? fm_eval_augmented(c->f, c->binds, p, c->n, c->gens, c->ngens, c->mu, c->opts, fval)
        : fm_eval_scalar(c->f, c->binds, p, c->n, c->opts, fval);
    if (!ok) return false;
    if (c->augmented)
        return fm_eval_aug_gradient(c->f, c->g_exprs, c->gens, c->ngens, c->mu,
                                    c->binds, p, c->n, c->opts, g);
    bool gok = c->g_exprs && fm_eval_gradient(c->g_exprs, c->binds, p, c->n, c->opts, g);
    if (!gok) gok = fm_grad_finite_diff(c->f, c->binds, p, c->n, c->opts, g);
    return gok;
}

/* phi(alpha) = f(x + alpha d) and its slope phi'(alpha) = grad(x+alpha d)·d.
 * xa/ga receive the trial point and its gradient. The box projection is a
 * no-op while alpha <= alpha_max (the search is bounded there), so the slope
 * is exact. */
static bool fm_lbfgs_phi(const FmLbfgsCtx* c, const double* x, const double* d,
                         double alpha, double* xa, double* ga,
                         double* phi, double* dphi) {
    size_t n = c->n;
    for (size_t i = 0; i < n; i++) xa[i] = x[i] + alpha * d[i];
    if (c->boxes) fm_project_box(xa, n, c->boxes);
    if (!fm_lbfgs_fg(c, xa, phi, ga)) return false;
    double sdot = 0.0;
    for (size_t i = 0; i < n; i++) sdot += ga[i] * d[i];
    *dphi = sdot;
    return true;
}

/* The trial step inside the bracket [a_lo, a_hi]: the minimiser of the cubic
 * through (a_lo, f_lo, g_lo) and (a_hi, f_hi, g_hi) (Nocedal & Wright
 * (3.59)), else of the quadratic through f_lo, g_lo, f_hi, safeguarded to the
 * middle 80% of the bracket; bisection when neither is usable (g_hi unknown
 * is passed as NAN, f_hi unknown as NAN). */
static double fm_ls_interp(double a_lo, double f_lo, double g_lo,
                           double a_hi, double f_hi, double g_hi) {
    double lo = a_lo < a_hi ? a_lo : a_hi, hi = a_lo < a_hi ? a_hi : a_lo;
    double w = hi - lo, pad = 0.1 * w;
    double a = NAN;
    if (isfinite(f_hi) && isfinite(g_hi) && isfinite(g_lo)) {
        double d1 = g_lo + g_hi - 3.0 * (f_lo - f_hi) / (a_lo - a_hi);
        double disc = d1 * d1 - g_lo * g_hi;
        if (disc >= 0.0) {
            double d2 = (a_hi > a_lo ? 1.0 : -1.0) * sqrt(disc);
            double den = g_hi - g_lo + 2.0 * d2;
            if (den != 0.0) a = a_hi - (a_hi - a_lo) * (g_hi + d2 - d1) / den;
        }
    }
    if (!(isfinite(a) && a >= lo + pad && a <= hi - pad) && isfinite(f_hi) && isfinite(g_lo)) {
        double da = a_hi - a_lo;
        double den = 2.0 * (f_hi - f_lo - g_lo * da);
        a = (den > 0.0) ? a_lo - g_lo * da * da / den : NAN;
    }
    if (!(isfinite(a) && a >= lo + pad && a <= hi - pad)) a = 0.5 * (a_lo + a_hi);
    return a;
}

/* "zoom" between a bracketing pair (Nocedal & Wright, Alg. 3.6). a_lo has the
 * lower function value and satisfies Armijo; the strong-Wolfe minimiser lies
 * between a_lo and a_hi. The trial points are interpolated (fm_ls_interp),
 * with a bisection whenever two trials in a row fail to halve the bracket.
 * Always returns a usable point (the bracket's low end if the curvature
 * condition is not met within the budget), so the search never aborts a
 * solve. On return xa/ga hold the accepted point and its gradient. */
static bool fm_lbfgs_zoom(const FmLbfgsCtx* c, const double* x, const double* d,
                          double f0, double dphi0, double c1, double c2,
                          double a_lo, double f_lo, double g_lo,
                          double a_hi, double f_hi, double g_hi,
                          double* xa, double* ga, double* f_out, double* a_out) {
    /* The bracket is closed RELATIVE to its own size: a first step of
     * 1/|d| = 1e-19 (a 1e8-scaled objective) made every alpha smaller than
     * the old absolute 1e-18 cutoff, so the zoom quit at once and the solve
     * stopped at its start with lstol. */
    double w_prev2 = HUGE_VAL, w_prev = fabs(a_hi - a_lo);
    for (int it = 0; it < 60; it++) {
        double w = fabs(a_hi - a_lo);
        double a_j = (w > 0.5 * w_prev2)
                   ? 0.5 * (a_lo + a_hi)                   /* stalled: bisect */
                   : fm_ls_interp(a_lo, f_lo, g_lo, a_hi, f_hi, g_hi);
        w_prev2 = w_prev; w_prev = w;
        double phi, dphi;
        if (!fm_lbfgs_phi(c, x, d, a_j, xa, ga, &phi, &dphi)) {
            a_hi = a_j; f_hi = NAN; g_hi = NAN;
            continue;
        }
        if (phi > f0 + c1 * a_j * dphi0 || phi >= f_lo) {
            a_hi = a_j; f_hi = phi; g_hi = dphi;
        } else {
            if (fabs(dphi) <= -c2 * dphi0) { *f_out = phi; *a_out = a_j; return true; }
            if (dphi * (a_hi - a_lo) >= 0.0) { a_hi = a_lo; f_hi = f_lo; g_hi = g_lo; }
            a_lo = a_j; f_lo = phi; g_lo = dphi;
        }
        double amag = fabs(a_lo) > fabs(a_hi) ? fabs(a_lo) : fabs(a_hi);
        if (fabs(a_hi - a_lo) <= 1e-18 * amag) break;
    }
    /* Curvature not met in budget: settle on the low bracket point, which is a
     * genuine sufficient-decrease step (so the outer loop keeps progressing). */
    double phi, dphi;
    if (a_lo <= 0.0 || !fm_lbfgs_phi(c, x, d, a_lo, xa, ga, &phi, &dphi)) return false;
    *f_out = phi; *a_out = a_lo;
    return true;
}

/* Line search for the L-BFGS direction: the quasi-Newton UNIT step (alpha = 1)
 * is tried FIRST and the step is EXPANDED (alpha doubled) while the objective
 * keeps decreasing steeply — essential for following a curved valley (extended
 * Rosenbrock), and the reason the shared fm_line_search (which only backtracks
 * from a 1/||d||-capped step) stalls here. Implements the strong-Wolfe
 * bracketing of Nocedal & Wright Alg. 3.5, but is made robust: it falls back to
 * the best sufficient-decrease point rather than ever aborting the solve.
 * Restricted to [0, alpha_max]; a step reaching alpha_max lands on a box face
 * (that coordinate joins the active set next iteration). On success xa/ga hold
 * the accepted point and its gradient. */
bool fm_lbfgs_linesearch(const FmLbfgsCtx* c, const double* x, const double* d,
                                double f0, double dphi0, double alpha_max,
                                double* xa, double* ga, double* f_out, double* a_out) {
    return fm_lbfgs_linesearch_from(c, x, d, f0, dphi0, alpha_max, 1.0,
                                    xa, ga, f_out, a_out);
}

bool fm_lbfgs_linesearch_from(const FmLbfgsCtx* c, const double* x, const double* d,
                              double f0, double dphi0, double alpha_max, double a_init,
                              double* xa, double* ga, double* f_out, double* a_out) {
    g_fm_ls_unbounded = false;
    if (dphi0 >= 0.0) return false;             /* not a descent direction */
    const double c1 = 1e-4, c2 = 0.9;
    double a_prev = 0.0, f_prev = f0, g_prev = dphi0;
    double a_cur = (alpha_max < a_init) ? alpha_max : a_init;
    if (a_cur <= 0.0) return false;
    const double a_first = a_cur;
    bool have_prev_ok = false;                  /* a_prev is a valid Armijo point */
    for (int it = 0; it < 40; it++) {
        double phi, dphi;
        if (!fm_lbfgs_phi(c, x, d, a_cur, xa, ga, &phi, &dphi)) {
            a_cur = 0.5 * (a_prev + a_cur);     /* domain/non-finite: shrink */
            if (a_cur - a_prev <= 1e-18 * a_cur) break;
            continue;
        }
        if (phi > f0 + c1 * a_cur * dphi0 || (it > 0 && phi >= f_prev))
            return fm_lbfgs_zoom(c, x, d, f0, dphi0, c1, c2,
                                 a_prev, f_prev, g_prev, a_cur, phi, dphi,
                                 xa, ga, f_out, a_out);
        if (fabs(dphi) <= -c2 * dphi0) { *f_out = phi; *a_out = a_cur; return true; }
        if (dphi >= 0.0)
            return fm_lbfgs_zoom(c, x, d, f0, dphi0, c1, c2,
                                 a_cur, phi, dphi, a_prev, f_prev, g_prev,
                                 xa, ga, f_out, a_out);
        /* Armijo holds and the slope is still steeply negative: expand. */
        if (a_cur >= alpha_max) { *f_out = phi; *a_out = a_cur; return true; }  /* on a face */
        a_prev = a_cur; f_prev = phi; g_prev = dphi; have_prev_ok = true;
        a_cur = (2.0 * a_cur < alpha_max) ? 2.0 * a_cur : alpha_max;
    }
    /* Budget exhausted: fall back to the last accepted Armijo point.  When
     * the expansions multiplied the first trial step FM_LS_UNBOUNDED_STEP-fold
     * (or until f overflowed) with the slope still steep, the objective falls
     * without bound along d: say so in g_fm_ls_unbounded for the caller
     * (NMinimize::ubnd; BFGS stops). */
    if (have_prev_ok) {
        double phi, dphi;
        if (fm_lbfgs_phi(c, x, d, a_prev, xa, ga, &phi, &dphi)) {
            if (a_prev >= FM_LS_UNBOUNDED_STEP * a_first && phi < f0)
                g_fm_ls_unbounded = true;
            *f_out = phi; *a_out = a_prev; return true;
        }
    }
    return false;
}

bool g_fm_ls_unbounded = false;

/* L-BFGS-B: the projected gradient, active-set masking, face-bounded
 * strong-Wolfe line search and stopping tests. */
static bool fm_lbfgsb_core(Expr* f, size_t n,
                           FmVarBind* binds, Expr** g_exprs,
                           double* x, /* in/out */
                           const FmGenCon* gens, size_t ngens, double mu,
                           const FmBox* boxes,
                           const FmOpts* opts,
                           double* fx_out) {
    /* "StepMemory" -> m of Method -> {"QuasiNewton", ...} sets the depth */
    size_t m = opts->step_memory > 0 ? (size_t)opts->step_memory : FM_LBFGS_DEFAULT_M;
    FmLbfgsMem mem;
    mem.n = n; mem.m = m; mem.cnt = 0; mem.head = 0; mem.gamma = 1.0;
    mem.S   = (double*)malloc(sizeof(double) * m * n);
    mem.Y   = (double*)malloc(sizeof(double) * m * n);
    mem.rho = (double*)malloc(sizeof(double) * m);
    double* alpha = (double*)malloc(sizeof(double) * m);
    double* g     = (double*)malloc(sizeof(double) * n);
    double* gm    = (double*)malloc(sizeof(double) * n);   /* masked gradient */
    double* g_new = (double*)malloc(sizeof(double) * n);
    double* d     = (double*)malloc(sizeof(double) * n);
    double* x_new = (double*)malloc(sizeof(double) * n);
    double* s     = (double*)malloc(sizeof(double) * n);
    double* y     = (double*)malloc(sizeof(double) * n);
    double* q     = (double*)malloc(sizeof(double) * n);
    bool ok = false;
    double fx = 0.0;
    if (!mem.S || !mem.Y || !mem.rho || !alpha || !g || !gm || !g_new || !d
        || !x_new || !s || !y || !q)
        goto cleanup;

    FmLbfgsCtx ctx;
    ctx.f = f; ctx.g_exprs = g_exprs; ctx.binds = binds; ctx.n = n;
    ctx.gens = gens; ctx.ngens = ngens; ctx.mu = mu; ctx.boxes = boxes;
    ctx.opts = opts; ctx.augmented = (mu > 0.0 && gens && ngens > 0);

    if (boxes) fm_project_box(x, n, boxes);
    if (!fm_lbfgs_fg(&ctx, x, &fx, g)) {
        fm_warn(g_fm_name, "nlnum", "objective/gradient evaluation failed at start point");
        goto cleanup;
    }

    double tol_acc = pow(10.0, -opts->acc_goal_digits);   /* projected-grad tol */

    int64_t k;
    for (k = 0; k < opts->max_iter; k++) {
        /* Projected-gradient infinity-norm convergence, and the active-set /
         * masked gradient. A coordinate at a box face with the gradient
         * pushing outward is "active": it satisfies its KKT condition, so it
         * contributes zero to the projected-gradient norm and is masked to
         * zero for the direction computation. */
        double pgnorm = 0.0;
        for (size_t i = 0; i < n; i++) {
            double xi = x[i] - g[i];
            bool active = false;
            if (boxes) {
                double lt = (boxes[i].has_lo) ? 1e-12 * (1.0 + fabs(boxes[i].lo)) : 0.0;
                double ut = (boxes[i].has_hi) ? 1e-12 * (1.0 + fabs(boxes[i].hi)) : 0.0;
                if (boxes[i].has_lo && xi < boxes[i].lo) xi = boxes[i].lo;
                if (boxes[i].has_hi && xi > boxes[i].hi) xi = boxes[i].hi;
                if ((boxes[i].has_lo && x[i] <= boxes[i].lo + lt && g[i] > 0.0) ||
                    (boxes[i].has_hi && x[i] >= boxes[i].hi - ut && g[i] < 0.0))
                    active = true;
            }
            double pg = fabs(x[i] - xi);
            if (pg > pgnorm) pgnorm = pg;
            gm[i] = active ? 0.0 : g[i];
        }
        if (pgnorm < tol_acc) { ok = true; break; }

        /* Search direction d = -H_k g on the free subspace. */
        fm_lbfgs_direction(&mem, gm, alpha, q, d);
        /* Keep d in the feasible cone: no motion on a masked (active) face, and
         * no component that would immediately drive a coordinate through a
         * bound it already sits on. */
        if (boxes) {
            for (size_t i = 0; i < n; i++) {
                if (gm[i] == 0.0 && g[i] != 0.0) { d[i] = 0.0; continue; }
                double lt = (boxes[i].has_lo) ? 1e-12 * (1.0 + fabs(boxes[i].lo)) : 0.0;
                double ut = (boxes[i].has_hi) ? 1e-12 * (1.0 + fabs(boxes[i].hi)) : 0.0;
                if (boxes[i].has_hi && x[i] >= boxes[i].hi - ut && d[i] > 0.0) d[i] = 0.0;
                if (boxes[i].has_lo && x[i] <= boxes[i].lo + lt && d[i] < 0.0) d[i] = 0.0;
            }
        }
        double dphi0 = 0.0;
        for (size_t i = 0; i < n; i++) dphi0 += g[i] * d[i];
        if (dphi0 >= 0.0) {
            /* Non-descent (stale memory): reset and take a projected steepest
             * step on the free coordinates. */
            mem.cnt = 0; mem.head = 0; mem.gamma = 1.0;
            for (size_t i = 0; i < n; i++) d[i] = -gm[i];
            dphi0 = 0.0; for (size_t i = 0; i < n; i++) dphi0 += g[i] * d[i];
            if (dphi0 >= 0.0) { ok = true; break; }   /* no feasible descent → KKT */
        }

        /* Cap the step at the nearest box face reached along d. */
        double alpha_max = HUGE_VAL;
        if (boxes) {
            for (size_t i = 0; i < n; i++) {
                if (d[i] > 0.0 && boxes[i].has_hi) {
                    double amx = (boxes[i].hi - x[i]) / d[i];
                    if (amx < alpha_max) alpha_max = amx;
                } else if (d[i] < 0.0 && boxes[i].has_lo) {
                    double amx = (boxes[i].lo - x[i]) / d[i];
                    if (amx < alpha_max) alpha_max = amx;
                }
            }
            if (alpha_max < 0.0) alpha_max = 0.0;
        }
        if (alpha_max <= 0.0) { ok = true; break; }   /* pinned at a corner */

        /* With no curvature pair stored (the first iteration, or after a
         * reset) d is the bare projected gradient, whose length says nothing
         * about a good step: start the search at 1/|d|, as the reference
         * L-BFGS-B does (it may still expand from there).  The unit step it
         * took instead jumped a fit's exponent from b = 0.5 to b = -211, onto
         * the plateau where Exp[b x] underflows and the gradient vanishes,
         * and stopped there (SS 1069 for an optimum of 0.022). */
        double a_init = 1.0;
        if (mem.cnt == 0) {
            double dn = 0.0;
            for (size_t i = 0; i < n; i++) dn += d[i] * d[i];
            dn = sqrt(dn);
            if (dn > 1.0) a_init = 1.0 / dn;
        }
        double a, fx_new;
        if (!fm_lbfgs_linesearch_from(&ctx, x, d, fx, dphi0, alpha_max, a_init,
                                      x_new, g_new, &fx_new, &a)) {
            /* Silent at high mu in the penalty schedule — fm_run_penalty's
             * feasibility check is the authoritative signal there.  A
             * quasi-Newton step already inside the goals is convergence. */
            if (mem.cnt > 0 && fm_step_within_goals(x, d, g, fx, n, opts)) { ok = true; break; }
            if (!ctx.augmented)
                fm_warn_lstol(opts);
            break;
        }
        fm_fire_monitor(opts->step_monitor);

        /* Relative function-value change (cf. scipy L-BFGS-B's "factr" test).
         * A conservative threshold is used purely as a stall detector — the
         * projected-gradient test above is the primary convergence criterion.
         * A single-step DISPLACEMENT test was tried here first and rejected: on
         * a narrow curved valley (extended Rosenbrock at large n) a legitimate
         * small step would trip it and declare convergence far from the
         * optimum. */
        double fdenom = fabs(fx);
        if (fabs(fx_new) > fdenom) fdenom = fabs(fx_new);
        if (fdenom < 1.0) fdenom = 1.0;
        double f_rel = (fx - fx_new) / fdenom;

        /* fm_lbfgs_linesearch already left g_new = grad(x_new). Store the
         * correction pair (curvature-guarded). */
        for (size_t i = 0; i < n; i++) { s[i] = x_new[i] - x[i]; y[i] = g_new[i] - g[i]; }
        fm_lbfgs_push(&mem, s, y);

        for (size_t i = 0; i < n; i++) { x[i] = x_new[i]; g[i] = g_new[i]; }
        fx = fx_new;
        /* Genuine numerical stall (relative change at the machine-noise floor).
         * Deliberately far tighter than scipy's factr so it cannot pre-empt the
         * projected-gradient test on a slowly-improving valley. */
        if (f_rel >= 0.0 && f_rel < 1e-14) { ok = true; break; }
    }
    /* Loop exhausted without meeting the goals: say so (cvmit). */
    if (k >= opts->max_iter && !ctx.augmented) fm_warn_maxit(opts);
    *fx_out = fx;
    ok = true;
cleanup:
    free(mem.S); free(mem.Y); free(mem.rho); free(alpha);
    free(g); free(gm); free(g_new); free(d); free(x_new); free(s); free(y); free(q);
    return ok;
}

bool fm_run_lbfgsb(Expr* f, Expr** vars, size_t n,
                          FmVarBind* binds, Expr** g_exprs,
                          double* x, /* in/out */
                          const FmGenCon* gens, size_t ngens, double mu,
                          const FmBox* boxes,
                          const FmOpts* opts,
                          double* fx_out) {
    (void)vars;
    return fm_lbfgsb_core(f, n, binds, g_exprs, x, gens, ngens, mu, boxes, opts,
                          fx_out);
}

/* Method -> "Gradient": steepest descent, as the spectral projected gradient
 * method (Birgin, Martinez & Raydan 2000, SPG2).  The direction is the
 * projected negative gradient d = P(x - lam g) - x; the step length lam is
 * the Barzilai-Borwein one, s.s / s.y, which carries the curvature seen along
 * the last step, and it is accepted by a nonmonotone Armijo test against the
 * largest of the last FM_SPG_MEMORY values (backtracking by safeguarded
 * quadratic interpolation).  Exact line searches along -g zigzag on a badly
 * scaled problem -- the exponential fit a Exp[b x] stopped with cvmit at
 * a = 1.353 after 500 iterations; the reference's Gradient converges there --
 * while the Barzilai-Borwein step converges in a few dozen.  Still a gradient
 * method: no Hessian approximation is kept, only the scalar lam. */
#define FM_SPG_MEMORY 10

/* phi(a) = f(x + a d), value only; +inf at a bad point */
static double fm_spg_phi(const FmLbfgsCtx* c, const double* x, const double* d,
                         double a, double* xt) {
    for (size_t i = 0; i < c->n; i++) xt[i] = x[i] + a * d[i];
    double v;
    bool ok = c->augmented
        ? fm_eval_augmented(c->f, c->binds, xt, c->n, c->gens, c->ngens, c->mu, c->opts, &v)
        : fm_eval_scalar(c->f, c->binds, xt, c->n, c->opts, &v);
    return ok && isfinite(v) ? v : INFINITY;
}

/* The first step, which has no curvature to scale it: the minimiser of f
 * along d (to ~1e-5 of the bracket), by bracketing and golden sections.
 * The Barzilai-Borwein steps that follow inherit their scale from it; an
 * Armijo-accepted unit step instead overshot the exponential fit's valley
 * (b from 1 to 0, where Exp[b x] is flat) and the iteration crawled there.
 * A box keeps a in [0, 1] (d already ends on the projection).  False when
 * no decrease is found. */
static bool fm_spg_line_min(const FmLbfgsCtx* c, const double* x, const double* d,
                            double f0, double* xt, double* a_out) {
    double A = 1.0, fA = fm_spg_phi(c, x, d, A, xt), hi;
    if (!(fA < f0)) {
        int k = 0;
        for (; k < 60; k++) { A *= 0.5; fA = fm_spg_phi(c, x, d, A, xt); if (fA < f0) break; }
        if (k == 60) return false;
        hi = 2.0 * A;
    } else if (c->boxes) {
        hi = 1.0;
    } else {
        hi = 2.0 * A;
        for (int k = 0; k < 40; k++) {
            double fh = fm_spg_phi(c, x, d, hi, xt);
            if (!(fh < fA)) break;
            A = hi; fA = fh; hi *= 2.0;
        }
    }
    const double r = 0.6180339887498949;
    double lo = 0.0, best = A, fbest = fA;
    double u = hi - r * (hi - lo), v = lo + r * (hi - lo);
    double fu = fm_spg_phi(c, x, d, u, xt), fv = fm_spg_phi(c, x, d, v, xt);
    for (int k = 0; k < 25; k++) {
        if (fu < fbest) { fbest = fu; best = u; }
        if (fv < fbest) { fbest = fv; best = v; }
        if (fu < fv) { hi = v; v = u; fv = fu; u = hi - r * (hi - lo); fu = fm_spg_phi(c, x, d, u, xt); }
        else         { lo = u; u = v; fu = fv; v = lo + r * (hi - lo); fv = fm_spg_phi(c, x, d, v, xt); }
    }
    if (fu < fbest) { fbest = fu; best = u; }
    if (fv < fbest) { fbest = fv; best = v; }
    *a_out = best;
    return fbest < f0;
}

bool fm_run_gradient(Expr* f, Expr** vars, size_t n,
                     FmVarBind* binds, Expr** g_exprs,
                     double* x, /* in/out */
                     const FmGenCon* gens, size_t ngens, double mu,
                     const FmBox* boxes,
                     const FmOpts* opts,
                     double* fx_out) {
    (void)vars;
    FmLbfgsCtx ctx;
    ctx.f = f; ctx.g_exprs = g_exprs; ctx.binds = binds; ctx.n = n;
    ctx.gens = gens; ctx.ngens = ngens; ctx.mu = mu; ctx.boxes = boxes;
    ctx.opts = opts; ctx.augmented = (mu > 0.0 && gens && ngens > 0);
    const double lam_min = 1e-30, lam_max = 1e30, gam = 1e-4;
    double* g  = (double*)malloc(sizeof(double) * (n ? n : 1));
    double* gt = (double*)malloc(sizeof(double) * (n ? n : 1));
    double* d  = (double*)malloc(sizeof(double) * (n ? n : 1));
    double* xt = (double*)malloc(sizeof(double) * (n ? n : 1));
    double fhist[FM_SPG_MEMORY];
    bool ok = false;
    double fx = 0.0;
    if (!g || !gt || !d || !xt) goto cleanup;
    if (boxes) fm_project_box(x, n, boxes);
    if (!fm_lbfgs_fg(&ctx, x, &fx, g)) {
        fm_warn(g_fm_name, "nlnum", "objective/gradient evaluation failed at start point");
        goto cleanup;
    }
    for (int j = 0; j < FM_SPG_MEMORY; j++) fhist[j] = fx;
    double tol_acc = pow(10.0, -opts->acc_goal_digits);
    /* the first step: 1 / |P(x - g) - x|_inf, the scale-free choice */
    double lam = 1.0;
    {
        double pn = 0.0;
        for (size_t i = 0; i < n; i++) xt[i] = x[i] - g[i];
        if (boxes) fm_project_box(xt, n, boxes);
        for (size_t i = 0; i < n; i++) if (fabs(xt[i] - x[i]) > pn) pn = fabs(xt[i] - x[i]);
        if (pn > 0.0 && isfinite(pn)) lam = 1.0 / pn;
    }
    int64_t k;
    for (k = 0; k < opts->max_iter; k++) {
        /* projected-gradient infinity norm */
        double pgnorm = 0.0;
        for (size_t i = 0; i < n; i++) xt[i] = x[i] - g[i];
        if (boxes) fm_project_box(xt, n, boxes);
        for (size_t i = 0; i < n; i++) if (fabs(xt[i] - x[i]) > pgnorm) pgnorm = fabs(xt[i] - x[i]);
        if (pgnorm < tol_acc) { ok = true; break; }
        if (lam < lam_min) lam = lam_min;
        if (lam > lam_max) lam = lam_max;
        for (size_t i = 0; i < n; i++) xt[i] = x[i] - lam * g[i];
        if (boxes) fm_project_box(xt, n, boxes);
        double gd = 0.0, dmax = 0.0, xmax = 0.0;
        for (size_t i = 0; i < n; i++) {
            d[i] = xt[i] - x[i];
            gd += g[i] * d[i];
            if (fabs(d[i]) > dmax) dmax = fabs(d[i]);
            if (fabs(x[i]) > xmax) xmax = fabs(x[i]);
        }
        if (!(gd < 0.0) || !isfinite(gd)) { ok = true; break; }   /* no descent: KKT */
        double fmax = fhist[0];
        for (int j = 1; j < FM_SPG_MEMORY; j++) if (fhist[j] > fmax) fmax = fhist[j];
        /* nonmonotone backtracking; the first step is a line minimisation */
        double a = 1.0, ft = 0.0;
        bool acc = false;
        if (k == 0) {
            if (fm_spg_line_min(&ctx, x, d, fx, xt, &a)) {
                for (size_t i = 0; i < n; i++) xt[i] = x[i] + a * d[i];
                acc = fm_lbfgs_fg(&ctx, xt, &ft, gt);
            }
            if (!acc) a = 1.0;
        }
        for (int ls = 0; ls < 60 && !acc; ls++) {
            for (size_t i = 0; i < n; i++) xt[i] = x[i] + a * d[i];
            bool good = fm_lbfgs_fg(&ctx, xt, &ft, gt);
            if (good && ft <= fmax + gam * a * gd) { acc = true; break; }
            double at = 0.5 * a;
            if (good) {
                double den = ft - fx - a * gd;
                double q = den > 0.0 ? -0.5 * a * a * gd / den : -1.0;
                if (q >= 0.1 * a && q <= 0.9 * a) at = q;
            }
            a = at;
            if (a * dmax <= 1e-16 * (1.0 + xmax)) break;
        }
        if (!acc) {
            /* no decrease even on a step below the round-off of x: the
             * iterate is the minimiser to machine resolution when the
             * projected gradient is already small next to f's scale */
            if (!ctx.augmented) fm_warn_lstol(opts);
            break;
        }
        double ss = 0.0, sy = 0.0, smax = 0.0;
        for (size_t i = 0; i < n; i++) {
            double si = xt[i] - x[i], yi = gt[i] - g[i];
            ss += si * si; sy += si * yi;
            if (fabs(si) > smax) smax = fabs(si);
            x[i] = xt[i]; g[i] = gt[i];
        }
        fx = ft;
        fhist[(k + 1) % FM_SPG_MEMORY] = fx;
        fm_fire_monitor(opts->step_monitor);
        /* s.y <= 0 (negative curvature along the step): SPG's lam_max
         * assumes a bounded feasible set; unbounded, it launched the next
         * trial to 1e30 and the backtracking never came back.  Take a step
         * as long as the last one instead. */
        if (sy > 0.0) lam = ss / sy;
        else {
            double gg = 0.0;
            for (size_t i = 0; i < n; i++) gg += g[i] * g[i];
            if (gg > 0.0) lam = sqrt(ss / gg);
        }
        if (smax <= 1e-15 * (1.0 + xmax)) { ok = true; break; }   /* stagnated */
    }
    if (k >= opts->max_iter && !ctx.augmented) fm_warn_maxit(opts);
    *fx_out = fx;
    ok = true;
cleanup:
    free(g); free(gt); free(d); free(xt);
    return ok;
}
