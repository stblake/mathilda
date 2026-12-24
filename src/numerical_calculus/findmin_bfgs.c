/* findmin_bfgs.c — BFGS (machine precision) local solver.
 * Split from the original findmin.c; shared declarations in
 * findmin_internal.h. Do not add cross-file helpers here without a
 * prototype in that header. */
#include "findmin_internal.h"


/* ------------------------------------------------------------------ *
 *  BFGS (machine precision)                                            *
 * ------------------------------------------------------------------ *
 *
 * Dense inverse-Hessian BFGS with a projected active set for box bounds,
 * written to be invariant under a rescaling of the objective or of the
 * variables (finding #10/#12 of the second optimiser audit):
 *
 *  - The line search is the strong-Wolfe bracketing search shared with
 *    L-BFGS-B (fm_lbfgs_linesearch_from): it EXPANDS a step that is still
 *    descending steeply.  The Armijo backtracking it replaces only ever
 *    shrank a step capped at |alpha d| <= 1, so every iteration moved the
 *    point by at most one unit: (x - 1e6)^2 ran out of iterations, and
 *    NMinimize's polish of Abs[x - 777.7] stopped at x = 210 (200 steps).
 *  - The first step, taken with no curvature, starts at 1/|d| (as the
 *    reference BFGS and L-BFGS-B codes do) and may expand from there; the
 *    first curvature pair then rescales H0 = I to (s.y / y.y) I before the
 *    first update (Nocedal & Wright (6.20)), so the quasi-Newton unit step
 *    is right for an objective of any magnitude -- the 1e8-scaled
 *    least-squares objective stopped at its start with lstol.
 *  - Box bounds cap the search at the nearest face along d, instead of
 *    projecting each trial (a projected trial is no longer along d, so its
 *    Wolfe slope would be meaningless).
 *  - Convergence: the gradient test |grad f| < 10^-AccuracyGoal, OR the
 *    quasi-Newton estimate of x_k - x* (the accepted unit step, or, when
 *    the line search can no longer decrease f, the predicted step -H g) is
 *    a few ulps in every coordinate.  The absolute gradient test alone cannot
 *    be met by 1e20 ((x - 3)^2 + (y - 4)^2) at most representable points,
 *    which turned a correct answer into lstol. */

/* The augmented-objective inner solve of the penalty / augmented-Lagrangian
 * schedule (mu > 0): the original Armijo-backtracking BFGS, whose first step
 * is capped at |alpha d| <= 1.  The strong-Wolfe search of the plain solver
 * below expands the step, and on an augmented objective that lets the first
 * inner solve jump to a stationary point of the penalty (x^2 + y^2 with
 * x^2 + y^2 >= 1 from (2, 2) went straight to the origin, where both
 * gradients vanish, and the schedule ended infeasible). */
static bool fm_run_bfgs_augmented(Expr* f, Expr** vars, size_t n,
                        FmVarBind* binds, Expr** g_exprs,
                        double* x, /* in/out */
                        const FmGenCon* gens, size_t ngens, double mu,
                        const FmBox* boxes,
                        const FmOpts* opts,
                        double* fx_out) {
    (void)vars;
    /* Inverse Hessian approximation H, stored row-major. Initialise to I. */
    double* H = (double*)calloc(n * n, sizeof(double));
    double* g = (double*)malloc(sizeof(double) * n);
    double* g_new = (double*)malloc(sizeof(double) * n);
    double* d = (double*)malloc(sizeof(double) * n);
    double* x_new = (double*)malloc(sizeof(double) * n);
    double* s = (double*)malloc(sizeof(double) * n);
    double* y = (double*)malloc(sizeof(double) * n);
    double* Hy = (double*)malloc(sizeof(double) * n);
    bool* act = boxes ? (bool*)calloc(n ? n : 1, sizeof(bool)) : NULL;
    bool ok = false;

    for (size_t i = 0; i < n; i++) H[i*n + i] = 1.0;
    if (boxes) fm_project_box(x, n, boxes);

    double fx;
    bool augmented = (mu > 0.0 && gens && ngens > 0);
    if (augmented) {
        if (!fm_eval_augmented(f, binds, x, n, gens, ngens, mu, opts, &fx)) goto cleanup;
    } else {
        if (!fm_eval_scalar(f, binds, x, n, opts, &fx)) goto cleanup;
    }

    bool got_grad;
    if (augmented) {
        got_grad = fm_eval_aug_gradient(f, g_exprs, gens, ngens, mu,
                                        binds, x, n, opts, g);
    } else {
        got_grad = g_exprs && fm_eval_gradient(g_exprs, binds, x, n, opts, g);
        if (!got_grad) got_grad = fm_grad_finite_diff(f, binds, x, n, opts, g);
    }
    if (!got_grad) {
        fm_warn(g_fm_name, "nlnum", "gradient evaluation failed at start point");
        goto cleanup;
    }

    double tol_acc  = pow(10.0, -opts->acc_goal_digits);
    double tol_prec = pow(10.0, -opts->prec_goal_digits);

    int64_t k;
    for (k = 0; k < opts->max_iter; k++) {
        /* Binding box bounds (at a bound with the gradient pushing outward).
         * Those coordinates are held fixed for this step and excluded from
         * the gradient test -- the projected-quasi-Newton active set. With no
         * binding bound (every unboxed problem) nact == 0 and the step below
         * is the plain d = -H g. */
        size_t nact = act ? fm_box_binding_mask(x, g, n, boxes, act) : 0;

        /* Projected-gradient norm convergence. */
        double gnorm = 0.0;
        for (size_t i = 0; i < n; i++) if (!nact || !act[i]) gnorm += g[i] * g[i];
        gnorm = sqrt(gnorm);
        if (gnorm < tol_acc) { ok = true; break; }

        /* d = -H g over the free coordinates (d_A = 0). Without this a
         * projected step whose H-direction pointed into an active bound was
         * clipped to (almost) nothing in the free coordinates too, the line
         * search stalled, and the augmented-Lagrangian rounds "stabilised" at
         * a non-stationary point (HS071 stopped at 19.84, not 17.014). */
        for (size_t i = 0; i < n; i++) {
            if (nact && act[i]) { d[i] = 0.0; continue; }
            double s_ = 0.0;
            for (size_t j = 0; j < n; j++)
                if (!nact || !act[j]) s_ += H[i*n + j] * g[j];
            d[i] = -s_;
        }
        double g_dot_d = 0.0;
        for (size_t i = 0; i < n; i++) g_dot_d += g[i] * d[i];
        if (!isfinite(g_dot_d)) {
            /* A gradient near the top of the machine range (Cosh[x] at
             * x = 700, 5e303): g.d overflows, and every Armijo test against
             * it is meaningless -- the search stopped at its start with
             * lstol.  The direction's length is free (the line search sets
             * the step), so scale it to a largest component of 1. */
            double dm = 0.0;
            for (size_t i = 0; i < n; i++) if (fabs(d[i]) > dm) dm = fabs(d[i]);
            if (dm > 0.0 && isfinite(dm)) {
                for (size_t i = 0; i < n; i++) d[i] /= dm;
                g_dot_d = 0.0;
                for (size_t i = 0; i < n; i++) g_dot_d += g[i] * d[i];
            }
        }
        if (g_dot_d >= 0.0) {
            /* Not a descent direction — reset H to I and use steepest. */
            for (size_t i = 0; i < n*n; i++) H[i] = 0.0;
            for (size_t i = 0; i < n; i++) {
                H[i*n + i] = 1.0;
                d[i] = (nact && act[i]) ? 0.0 : -g[i];
            }
            g_dot_d = 0.0; for (size_t i = 0; i < n; i++) g_dot_d += g[i] * d[i];
        }

        double alpha, fx_new;
        bool ls_ok;
        if (augmented) {
            ls_ok = fm_line_search(f, binds, n, x, d, fx, g_dot_d,
                                   gens, ngens, mu, boxes, opts,
                                   &alpha, &fx_new, x_new);
        } else {
            ls_ok = fm_line_search(f, binds, n, x, d, fx, g_dot_d,
                                   NULL, 0, 0.0, boxes, opts,
                                   &alpha, &fx_new, x_new);
        }
        if (!ls_ok) {
            /* Line-search exhaustion is expected at high μ in the penalty
             * schedule (steep walls, large directional curvature). The
             * outer fm_run_penalty loop's feasibility check is the
             * authoritative signal in that case, so stay silent here and
             * let it speak instead. */
            if (!augmented) {
                fm_warn_lstol(opts);
            }
            break;
        }
        fm_fire_monitor(opts->step_monitor);

        /* Step magnitude check (PrecisionGoal). */
        double max_step = 0.0, max_x = 0.0;
        for (size_t i = 0; i < n; i++) {
            double ds = fabs(x_new[i] - x[i]);
            if (ds > max_step) max_step = ds;
            if (fabs(x_new[i]) > max_x) max_x = fabs(x_new[i]);
        }

        /* Compute new gradient. */
        bool ng_ok;
        if (augmented) {
            ng_ok = fm_eval_aug_gradient(f, g_exprs, gens, ngens, mu,
                                         binds, x_new, n, opts, g_new);
        } else {
            ng_ok = g_exprs && fm_eval_gradient(g_exprs, binds, x_new, n, opts, g_new);
            if (!ng_ok) ng_ok = fm_grad_finite_diff(f, binds, x_new, n, opts, g_new);
        }
        if (!ng_ok) {
            fm_warn(g_fm_name, "nlnum", "gradient evaluation failed in iteration");
            /* Take the step and stop. */
            for (size_t i = 0; i < n; i++) x[i] = x_new[i];
            fx = fx_new;
            break;
        }

        /* BFGS update: s = x_new - x; y = g_new - g; ρ = 1 / (y . s). */
        for (size_t i = 0; i < n; i++) { s[i] = x_new[i] - x[i]; y[i] = g_new[i] - g[i]; }
        /* Held (binding-bound) coordinates did not move, so their gradient
         * change carries no curvature information about the free subspace:
         * keep the pair in the free subspace only. */
        if (nact) for (size_t i = 0; i < n; i++) if (act[i]) { s[i] = 0.0; y[i] = 0.0; }
        double sy = 0.0;
        for (size_t i = 0; i < n; i++) sy += s[i] * y[i];
        if (sy > 1e-12) {
            double rho = 1.0 / sy;
            /* Hy = H y. */
            for (size_t i = 0; i < n; i++) {
                double t = 0.0;
                for (size_t j = 0; j < n; j++) t += H[i*n + j] * y[j];
                Hy[i] = t;
            }
            double yHy = 0.0;
            for (size_t i = 0; i < n; i++) yHy += y[i] * Hy[i];
            /* H ← H + ((sy + yHy) ρ²) s s^T − ρ (Hy s^T + s (Hy)^T). */
            double coef = (sy + yHy) * rho * rho;
            for (size_t i = 0; i < n; i++) {
                for (size_t j = 0; j < n; j++) {
                    H[i*n + j] += coef * s[i] * s[j]
                                - rho * (Hy[i] * s[j] + s[i] * Hy[j]);
                }
            }
        }

        for (size_t i = 0; i < n; i++) { x[i] = x_new[i]; g[i] = g_new[i]; }
        fx = fx_new;
        if (max_step < tol_prec * (max_x + 1e-300)) { ok = true; break; }
    }
    /* Loop exhausted without meeting the goals: say so (cvmit). */
    if (k >= opts->max_iter && !augmented) fm_warn_maxit(opts);
    if (!ok) {
        /* Either max iters or line search exhausted — still report best. */
    }
    *fx_out = fx;
    /* Always return true so the driver gets the best iterate; warnings
     * already emitted above when convergence failed. */
    ok = true;
cleanup:
    free(H); free(g); free(g_new); free(d); free(x_new);
    free(s); free(y); free(Hy); free(act);
    return ok;
}

bool g_fm_bfgs_unbounded = false;

/* The step tolerance of the reference's FindMinimum for coordinate value v:
 * max(10^-a, 10^-p |v|). */
#define FM_BFGS_XTOL(v) (tol_acc > tol_prec * fabs(v) ? tol_acc : tol_prec * fabs(v))

/* A step this small in coordinate value v cannot change it any more at
 * machine precision: a few ulps. */
#define FM_BFGS_XROUND(v) (8.0 * 2.220446049250313e-16 * fabs(v) + 1e-300)

/* The step-capped (Armijo, |alpha d| <= 1) BFGS on f itself: a LOCAL
 * minimizer that stays in the basin it starts in.  BasinHopping's quench needs
 * exactly that -- Monte-Carlo minimization maps each hop to the minimum of ITS
 * basin -- whereas the expanding strong-Wolfe search of fm_run_bfgs may leap
 * across basins (3-D Rastrigin: 4 of 480 seeded runs one basin short under it,
 * none under this). */
bool fm_run_bfgs_local(Expr* f, Expr** vars, size_t n,
                       FmVarBind* binds, Expr** g_exprs,
                       double* x, /* in/out */
                       const FmBox* boxes,
                       const FmOpts* opts,
                       double* fx_out) {
    g_fm_bfgs_unbounded = false;
    return fm_run_bfgs_augmented(f, vars, n, binds, g_exprs, x, NULL, 0, 0.0,
                                 boxes, opts, fx_out);
}

bool fm_run_bfgs(Expr* f, Expr** vars, size_t n,
                        FmVarBind* binds, Expr** g_exprs,
                        double* x, /* in/out */
                        const FmGenCon* gens, size_t ngens, double mu,
                        const FmBox* boxes,
                        const FmOpts* opts,
                        double* fx_out) {
    g_fm_bfgs_unbounded = false;
    if (mu > 0.0 && gens && ngens > 0)
        return fm_run_bfgs_augmented(f, vars, n, binds, g_exprs, x, gens, ngens, mu,
                                     boxes, opts, fx_out);
    /* Inverse Hessian approximation H, stored row-major. Initialise to I. */
    double* H = (double*)calloc((n * n) > 0 ? n * n : 1, sizeof(double));
    double* g = (double*)malloc(sizeof(double) * (n ? n : 1));
    double* g_new = (double*)malloc(sizeof(double) * (n ? n : 1));
    double* d = (double*)malloc(sizeof(double) * (n ? n : 1));
    double* x_new = (double*)malloc(sizeof(double) * (n ? n : 1));
    double* s = (double*)malloc(sizeof(double) * (n ? n : 1));
    double* y = (double*)malloc(sizeof(double) * (n ? n : 1));
    double* Hy = (double*)malloc(sizeof(double) * (n ? n : 1));
    bool* act = boxes ? (bool*)calloc(n ? n : 1, sizeof(bool)) : NULL;
    bool ok = false;
    if (!H || !g || !g_new || !d || !x_new || !s || !y || !Hy || (boxes && !act))
        goto cleanup;

    for (size_t i = 0; i < n; i++) H[i*n + i] = 1.0;
    if (boxes) fm_project_box(x, n, boxes);

    FmLbfgsCtx ctx;
    ctx.f = f; ctx.g_exprs = g_exprs; ctx.binds = binds; ctx.n = n;
    ctx.gens = NULL; ctx.ngens = 0; ctx.mu = 0.0; ctx.boxes = boxes;
    ctx.opts = opts; ctx.augmented = false;

    double fx;
    if (!fm_eval_scalar(f, binds, x, n, opts, &fx)) goto cleanup;
    bool got_grad = g_exprs && fm_eval_gradient(g_exprs, binds, x, n, opts, g);
    if (!got_grad) got_grad = fm_grad_finite_diff(f, binds, x, n, opts, g);
    if (!got_grad) {
        fm_warn(g_fm_name, "nlnum", "gradient evaluation failed at start point");
        goto cleanup;
    }

    double tol_acc  = pow(10.0, -opts->acc_goal_digits);
    double tol_prec = pow(10.0, -opts->prec_goal_digits);
    bool have_curv = false;      /* H carries at least one curvature pair */

    int64_t k;
    for (k = 0; k < opts->max_iter; k++) {
        /* Binding box bounds (at a bound with the gradient pushing outward).
         * Those coordinates are held fixed for this step and excluded from
         * the gradient test -- the projected-quasi-Newton active set. With no
         * binding bound (every unboxed problem) nact == 0 and the step below
         * is the plain d = -H g. */
        size_t nact = act ? fm_box_binding_mask(x, g, n, boxes, act) : 0;

        /* Projected-gradient norm convergence. */
        double gnorm = 0.0;
        for (size_t i = 0; i < n; i++) if (!nact || !act[i]) gnorm += g[i] * g[i];
        gnorm = sqrt(gnorm);
        if (gnorm < tol_acc) { ok = true; break; }

        /* d = -H g over the free coordinates (d_A = 0). Without this a
         * projected step whose H-direction pointed into an active bound was
         * clipped to (almost) nothing in the free coordinates too, the line
         * search stalled, and the augmented-Lagrangian rounds "stabilised" at
         * a non-stationary point (HS071 stopped at 19.84, not 17.014). */
        for (size_t i = 0; i < n; i++) {
            if (nact && act[i]) { d[i] = 0.0; continue; }
            double s_ = 0.0;
            for (size_t j = 0; j < n; j++)
                if (!nact || !act[j]) s_ += H[i*n + j] * g[j];
            d[i] = -s_;
        }
        double g_dot_d = 0.0;
        for (size_t i = 0; i < n; i++) g_dot_d += g[i] * d[i];
        if (!isfinite(g_dot_d)) {
            /* g.d overflowed (a gradient near the top of the machine range):
             * scale the direction to a largest component of 1, as above */
            double dm = 0.0;
            for (size_t i = 0; i < n; i++) if (fabs(d[i]) > dm) dm = fabs(d[i]);
            if (dm > 0.0 && isfinite(dm)) {
                for (size_t i = 0; i < n; i++) d[i] /= dm;
                g_dot_d = 0.0;
                for (size_t i = 0; i < n; i++) g_dot_d += g[i] * d[i];
            }
        }
        if (g_dot_d >= 0.0) {
            /* Not a descent direction — reset H to I and use steepest. */
            for (size_t i = 0; i < n*n; i++) H[i] = 0.0;
            for (size_t i = 0; i < n; i++) {
                H[i*n + i] = 1.0;
                d[i] = (nact && act[i]) ? 0.0 : -g[i];
            }
            have_curv = false;
            g_dot_d = 0.0; for (size_t i = 0; i < n; i++) g_dot_d += g[i] * d[i];
            if (g_dot_d >= 0.0) { ok = true; break; }   /* no descent left: KKT */
        }

        /* A free coordinate on a face, with d pushing through it, is held
         * (its gradient pulls inward, so the masked H-step may still push
         * out); then cap the step at the nearest remaining face. */
        double alpha_max = HUGE_VAL;
        if (boxes) {
            for (size_t i = 0; i < n; i++) {
                double lt = boxes[i].has_lo ? 1e-12 * (1.0 + fabs(boxes[i].lo)) : 0.0;
                double ut = boxes[i].has_hi ? 1e-12 * (1.0 + fabs(boxes[i].hi)) : 0.0;
                if (boxes[i].has_hi && x[i] >= boxes[i].hi - ut && d[i] > 0.0) d[i] = 0.0;
                if (boxes[i].has_lo && x[i] <= boxes[i].lo + lt && d[i] < 0.0) d[i] = 0.0;
            }
            g_dot_d = 0.0; for (size_t i = 0; i < n; i++) g_dot_d += g[i] * d[i];
            if (g_dot_d >= 0.0) { ok = true; break; }   /* pinned: KKT on the box */
            for (size_t i = 0; i < n; i++) {
                double amx = HUGE_VAL;
                if (d[i] > 0.0 && boxes[i].has_hi) amx = (boxes[i].hi - x[i]) / d[i];
                else if (d[i] < 0.0 && boxes[i].has_lo) amx = (boxes[i].lo - x[i]) / d[i];
                if (amx < alpha_max) alpha_max = amx;
            }
            if (alpha_max < 0.0) alpha_max = 0.0;
            if (alpha_max <= 0.0) { ok = true; break; }
        }

        /* First trial step: the quasi-Newton unit step once H carries
         * curvature; before that d = -g has no scale, so 1/|d| (expanded by
         * the search if the function keeps falling). */
        double a_init = 1.0;
        if (!have_curv) {
            double dn = 0.0;
            for (size_t i = 0; i < n; i++) dn += d[i] * d[i];
            dn = sqrt(dn);
            if (dn > 1.0) a_init = 1.0 / dn;
        }
        double alpha = 0.0, fx_new = fx;
        bool ls_ok = fm_lbfgs_linesearch_from(&ctx, x, d, fx, g_dot_d, alpha_max, a_init,
                                              x_new, g_new, &fx_new, &alpha);
        if (!ls_ok) {
            /* No decrease along d at this precision.  When the predicted
             * quasi-Newton step -H g (the estimate of x - x*) is already
             * inside the requested tolerance max(10^-AccuracyGoal,
             * 10^-PrecisionGoal |x_i|) the iterate IS the minimiser to the
             * requested goals: converged, no message.  Otherwise report
             * lstol.  (An 8-ulp bound stood here: a 3000-term objective
             * written as Sum[..] or r . r, whose value carries ~1e-13 of
             * rounding, stopped at the scipy minimiser with a 3e-10 step
             * left and reported lstol.) */
            bool within = have_curv && fm_step_within_goals(x, d, g, fx, n, opts);
            if (within) { ok = true; break; }
            fm_warn_lstol(opts);
            break;
        }
        fm_fire_monitor(opts->step_monitor);

        /* The search ran out of expansions while f was still falling steeply:
         * the objective decreases without bound along d.  Stop: another
         * iteration only multiplies the step again (until overflow). */
        if (g_fm_ls_unbounded) {
            g_fm_bfgs_unbounded = true;
            for (size_t i = 0; i < n; i++) x[i] = x_new[i];
            fx = fx_new;
            fm_warn(g_fm_name, "cvmit", "The objective appears to decrease without "
                        "bound; failed to converge to the requested accuracy or precision.");
            break;
        }

        /* BFGS update: s = x_new - x; y = g_new - g; ρ = 1 / (y . s). */
        for (size_t i = 0; i < n; i++) { s[i] = x_new[i] - x[i]; y[i] = g_new[i] - g[i]; }
        /* Held (binding-bound) coordinates did not move, so their gradient
         * change carries no curvature information about the free subspace:
         * keep the pair in the free subspace only. */
        if (nact) for (size_t i = 0; i < n; i++) if (act[i]) { s[i] = 0.0; y[i] = 0.0; }
        double sy = 0.0, yy = 0.0, ss = 0.0;
        for (size_t i = 0; i < n; i++) { sy += s[i] * y[i]; yy += y[i] * y[i]; ss += s[i] * s[i]; }
        /* Scale-free curvature test: s.y > eps |s| |y| (the old absolute
         * 1e-12 skipped every update of a tiny-scaled objective). */
        if (sy > 2.220446049250313e-16 * sqrt(ss * yy) && sy > 0.0) {
            if (!have_curv) {
                /* H0 = (s.y / y.y) I before the first update. */
                double gam = sy / yy;
                for (size_t i = 0; i < n*n; i++) H[i] = 0.0;
                for (size_t i = 0; i < n; i++) H[i*n + i] = gam;
            }
            have_curv = true;
            double rho = 1.0 / sy;
            /* Hy = H y. */
            for (size_t i = 0; i < n; i++) {
                double t = 0.0;
                for (size_t j = 0; j < n; j++) t += H[i*n + j] * y[j];
                Hy[i] = t;
            }
            double yHy = 0.0;
            for (size_t i = 0; i < n; i++) yHy += y[i] * Hy[i];
            /* H ← H + ((sy + yHy) ρ²) s s^T − ρ (Hy s^T + s (Hy)^T). */
            double coef = (sy + yHy) * rho * rho;
            for (size_t i = 0; i < n; i++) {
                for (size_t j = 0; j < n; j++) {
                    H[i*n + j] += coef * s[i] * s[j]
                                - rho * (Hy[i] * s[j] + s[i] * Hy[j]);
                }
            }
        }

        /* Roundoff stop: an accepted unit quasi-Newton step (s = -H g, the
         * estimate of x_k - x*) of a few ulps in every coordinate.  The
         * gradient of a large-magnitude objective cannot fall below
         * 10^-AccuracyGoal at any representable point (1e20 (x - 3)^2 has
         * |grad| ~ 1e5 one ulp from 3), and the minimiser is then resolved to
         * the last bit.  A step merely below 10^-PrecisionGoal |x| is NOT a
         * stop: on an ill-conditioned problem the step is short because H is
         * poor, not because x is converged (a 1e8-scaled least-squares
         * objective stopped silently 1e17 above its minimum that way). */
        bool small = (have_curv && alpha == 1.0);
        for (size_t i = 0; small && i < n; i++)
            if (fabs(s[i]) > FM_BFGS_XROUND(x_new[i])) small = false;
        /* Step test of the reference: the unit step is inside the tolerance
         * max(10^-a, 10^-p |x_i|) in every coordinate, AND the gradient moves
         * f by less than 10^-p |f| across that tolerance box, so the gradient
         * is noise at f's own precision (a finite-difference gradient at its
         * floor).  The second half is what tells a converged point from an
         * ill-conditioned crawl, whose short step comes with a large
         * gradient. */
        if (!small && have_curv && alpha == 1.0) {
            bool in_tol = true;
            double lin = 0.0;
            for (size_t i = 0; in_tol && i < n; i++) {
                double tx = FM_BFGS_XTOL(x_new[i]);
                if (fabs(s[i]) > tx) in_tol = false;
                lin += fabs(g_new[i]) * tx;
            }
            if (in_tol && lin <= tol_prec * fabs(fx_new)) small = true;
        }

        for (size_t i = 0; i < n; i++) { x[i] = x_new[i]; g[i] = g_new[i]; }
        fx = fx_new;
        if (small) { ok = true; break; }
    }
    /* Loop exhausted without meeting the goals: say so (cvmit). */
    if (k >= opts->max_iter) fm_warn_maxit(opts);
    *fx_out = fx;
    /* Always return true so the driver gets the best iterate; warnings
     * already emitted above when convergence failed. */
    ok = true;
cleanup:
    free(H); free(g); free(g_new); free(d); free(x_new);
    free(s); free(y); free(Hy); free(act);
    return ok;
}
