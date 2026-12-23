/* findmin_newton.c — Newton local solver.
 * Split from the original findmin.c; shared declarations in
 * findmin_internal.h. Do not add cross-file helpers here without a
 * prototype in that header. */
#include "findmin_internal.h"


/* ------------------------------------------------------------------ *
 *  Newton (machine precision, modified Cholesky)                       *
 * ------------------------------------------------------------------ */

bool fm_run_newton(Expr* f, Expr** vars, size_t n,
                          FmVarBind* binds, Expr** g_exprs, Expr*** H_exprs,
                          double* x,
                          const FmGenCon* gens, size_t ngens, double mu,
                          const FmBox* boxes,
                          const FmOpts* opts,
                          double* fx_out) {
    (void)vars;
    double* g = (double*)malloc(sizeof(double) * n);
    double* d = (double*)malloc(sizeof(double) * n);
    double* x_new = (double*)malloc(sizeof(double) * n);
    double* H = (double*)malloc(sizeof(double) * n * n);
    double* Hcopy = (double*)malloc(sizeof(double) * n * n);
    double* neg_g = (double*)malloc(sizeof(double) * n);
    bool* act = boxes ? (bool*)calloc(n ? n : 1, sizeof(bool)) : NULL;
    bool ok = false;
    bool augmented = (mu > 0.0 && gens && ngens > 0);
    if (boxes) fm_project_box(x, n, boxes);

    double fx;
    if (augmented) {
        if (!fm_eval_augmented(f, binds, x, n, gens, ngens, mu, opts, &fx)) goto cleanup;
    } else {
        if (!fm_eval_scalar(f, binds, x, n, opts, &fx)) goto cleanup;
    }

    double tol_acc  = pow(10.0, -opts->acc_goal_digits);
    double tol_prec = pow(10.0, -opts->prec_goal_digits);

    int64_t k;
    for (k = 0; k < opts->max_iter; k++) {
        bool gok;
        if (augmented) {
            gok = fm_eval_aug_gradient(f, g_exprs, gens, ngens, mu,
                                       binds, x, n, opts, g);
        } else {
            gok = g_exprs && fm_eval_gradient(g_exprs, binds, x, n, opts, g);
            if (!gok) gok = fm_grad_finite_diff(f, binds, x, n, opts, g);
        }
        if (!gok) {
            fm_warn(g_fm_name, "nlnum", "gradient failed during Newton");
            goto cleanup;
        }
        /* Binding box bounds are held fixed (d_A = 0) and excluded from the
         * gradient test -- the same projected active set as fm_run_bfgs. */
        size_t nact = act ? fm_box_binding_mask(x, g, n, boxes, act) : 0;
        double gnorm = 0.0;
        for (size_t i = 0; i < n; i++) if (!nact || !act[i]) gnorm += g[i] * g[i];
        gnorm = sqrt(gnorm);
        if (gnorm < tol_acc) { ok = true; break; }

        bool Hok = H_exprs && fm_eval_hessian(H_exprs, binds, x, n, opts, H);
        if (Hok && nact) {
            /* Reduced Newton system: decouple each held coordinate. */
            for (size_t i = 0; i < n; i++) if (act[i]) {
                for (size_t j = 0; j < n; j++) { H[i*n + j] = 0.0; H[j*n + i] = 0.0; }
                H[i*n + i] = 1.0;
            }
        }
        if (!Hok) {
            /* Fall back to BFGS-style steepest. */
            for (size_t i = 0; i < n; i++) d[i] = (nact && act[i]) ? 0.0 : -g[i];
        } else {
            /* Try Cholesky with increasing τ. */
            double tau = 0.0;
            bool factored = false;
            for (int t = 0; t < 30 && !factored; t++) {
                for (size_t i = 0; i < n*n; i++) Hcopy[i] = H[i];
                factored = fm_chol_factor(Hcopy, n, tau);
                if (!factored) tau = (tau == 0.0) ? 1e-3 : tau * 2.0;
            }
            if (!factored) {
                fm_warn(g_fm_name, "dsing", "Hessian not positive definite");
                for (size_t i = 0; i < n; i++) d[i] = (nact && act[i]) ? 0.0 : -g[i];
            } else {
                for (size_t i = 0; i < n; i++) neg_g[i] = (nact && act[i]) ? 0.0 : -g[i];
                fm_chol_solve(Hcopy, n, neg_g, d);
            }
        }
        double g_dot_d = 0.0;
        for (size_t i = 0; i < n; i++) g_dot_d += g[i] * d[i];
        if (g_dot_d >= 0.0) { for (size_t i = 0; i < n; i++) d[i] = (nact && act[i]) ? 0.0 : -g[i];
                              g_dot_d = 0.0;
                              for (size_t i = 0; i < n; i++) g_dot_d += g[i]*d[i]; }
        double alpha, fx_new;
        bool ls_ok = fm_line_search(f, binds, n, x, d, fx, g_dot_d,
                                    augmented ? gens : NULL,
                                    augmented ? ngens : 0,
                                    augmented ? mu : 0.0,
                                    boxes, opts, &alpha, &fx_new, x_new);
        if (!ls_ok) {
            if (!augmented) fm_warn(g_fm_name, "lstol", "Newton line search failed");
            break;
        }
        fm_fire_monitor(opts->step_monitor);
        double max_step = 0.0, max_x = 0.0;
        for (size_t i = 0; i < n; i++) {
            double ds = fabs(x_new[i] - x[i]);
            if (ds > max_step) max_step = ds;
            if (fabs(x_new[i]) > max_x) max_x = fabs(x_new[i]);
            x[i] = x_new[i];
        }
        fx = fx_new;
        if (max_step < tol_prec * (max_x + 1e-300)) { ok = true; break; }
    }
    /* Loop exhausted without meeting the goals: say so (cvmit). */
    if (k >= opts->max_iter && !augmented) fm_warn_maxit(opts);
    *fx_out = fx;
    ok = true;
cleanup:
    free(g); free(d); free(x_new); free(H); free(Hcopy); free(neg_g); free(act);
    return ok;
}

#ifdef USE_MPFR
/* ------------------------------------------------------------------ *
 *  Newton at WorkingPrecision (MPFR)                                   *
 * ------------------------------------------------------------------ *
 * fm_run_newton at the working precision.  The Hessian is the exact one --
 * the symbolic D matrix, or the user's "Hessian" sub-option -- evaluated
 * through the same MPFR programs as the gradient (the driver registers its
 * entries); only when it does not evaluate to real numbers is it replaced by
 * a difference Hessian of the gradient (the machine method falls back to
 * steepest descent there, which at 50 digits would never finish).  A
 * Hessian that is not positive definite is shifted by tau I, tau = 10^-3,
 * doubled until the Cholesky factorisation succeeds -- the machine method's
 * Levenberg modification.  Binding box bounds are held (decoupled rows of
 * the reduced system) and left out of the gradient test, the MPFR line
 * search is the projected Armijo search of the quasi-Newton method, and the
 * final steps are fm_polish_min_mpfr's gradient polish seeded with the exact
 * inverse Hessian: the line search compares values of f and so stops at
 * half the working digits, the polish takes Newton's quadratic convergence
 * the rest of the way. */

/* In place: the lower Cholesky factor of A + tau I (A n x n, row-major),
 * false on a pivot <= floor.  sum, t: scratch. */
static bool fm_chol_factor_mpfr(mpfr_t* A, size_t n, const mpfr_t tau,
                                const mpfr_t floor, mpfr_t sum, mpfr_t t) {
    for (size_t i = 0; i < n; i++) mpfr_add(A[i * n + i], A[i * n + i], tau, MPFR_RNDN);
    for (size_t j = 0; j < n; j++) {
        mpfr_set(sum, A[j * n + j], MPFR_RNDN);
        for (size_t k = 0; k < j; k++) {
            mpfr_sqr(t, A[j * n + k], MPFR_RNDN);
            mpfr_sub(sum, sum, t, MPFR_RNDN);
        }
        if (!mpfr_number_p(sum) || mpfr_cmp(sum, floor) <= 0) return false;
        mpfr_sqrt(A[j * n + j], sum, MPFR_RNDN);
        for (size_t i = j + 1; i < n; i++) {
            mpfr_set(sum, A[i * n + j], MPFR_RNDN);
            for (size_t k = 0; k < j; k++) {
                mpfr_mul(t, A[i * n + k], A[j * n + k], MPFR_RNDN);
                mpfr_sub(sum, sum, t, MPFR_RNDN);
            }
            mpfr_div(A[i * n + j], sum, A[j * n + j], MPFR_RNDN);
        }
    }
    return true;
}

/* x = (L L^T)^-1 b; y, s, t: scratch. */
static void fm_chol_solve_mpfr(mpfr_t* L, size_t n, mpfr_t* b, mpfr_t* x,
                               mpfr_t* y, mpfr_t s, mpfr_t t) {
    for (size_t i = 0; i < n; i++) {
        mpfr_set(s, b[i], MPFR_RNDN);
        for (size_t k = 0; k < i; k++) {
            mpfr_mul(t, L[i * n + k], y[k], MPFR_RNDN);
            mpfr_sub(s, s, t, MPFR_RNDN);
        }
        mpfr_div(y[i], s, L[i * n + i], MPFR_RNDN);
    }
    for (size_t i_p1 = n; i_p1 > 0; i_p1--) {
        size_t i = i_p1 - 1;
        mpfr_set(s, y[i], MPFR_RNDN);
        for (size_t k = i + 1; k < n; k++) {
            mpfr_mul(t, L[k * n + i], x[k], MPFR_RNDN);
            mpfr_sub(s, s, t, MPFR_RNDN);
        }
        mpfr_div(x[i], s, L[i * n + i], MPFR_RNDN);
    }
}

bool fm_run_newton_mpfr(Expr* f, size_t n, FmVarBind* binds, Expr** g_exprs,
                        Expr*** H_exprs, mpfr_t* x, const FmBox* boxes,
                        const FmOpts* opts, mpfr_t fx_out) {
    long bits = opts->wp_bits;
    long p = numeric_width_precision_bits(bits);
    mpfr_t* g     = fm_mpfr_array(n, bits);
    mpfr_t* pg    = fm_mpfr_array(n, bits);
    mpfr_t* d     = fm_mpfr_array(n, bits);
    mpfr_t* x_new = fm_mpfr_array(n, bits);
    mpfr_t* H     = fm_mpfr_array(n * n, bits);
    mpfr_t* L     = fm_mpfr_array(n * n, bits);
    mpfr_t* y     = fm_mpfr_array(n, bits);
    bool* act = (bool*)calloc(n ? n : 1, sizeof(bool));
    mpfr_t fx, fx_new, alpha, g_dot_d, gnorm, tol_acc, tol_prec, tau, floor_p,
           tmp, s1, max_step, max_x;
    mpfr_inits2(bits, fx, fx_new, alpha, g_dot_d, gnorm, tol_acc, tol_prec, tau,
                floor_p, tmp, s1, max_step, max_x, (mpfr_ptr)0);
    fm_tol_from_digits(tol_acc, opts->acc_goal_digits);
    fm_tol_from_digits(tol_prec, opts->prec_goal_digits);
    bool ok = false, converged = false, ls_failed = false, exhausted = true;
    if (!act) goto cleanup;
    if (boxes) fm_project_box_mpfr(x, n, boxes);
    if (!fm_eval_at_mpfr(f, binds, x, n, opts, fx)) goto cleanup;

    for (int64_t k = 0; k < opts->max_iter; k++) {
        if (!fm_gradient_mpfr(f, binds, g_exprs, x, n, opts, g)) {
            fm_warn(g_fm_name, "nlnum", "gradient failed during Newton");
            goto cleanup;
        }
        /* binding bounds: on the bound with the gradient pushing outward */
        for (size_t i = 0; i < n; i++) {
            act[i] = false;
            if (boxes && boxes[i].has_lo && mpfr_sgn(g[i]) > 0) {
                fm_box_bound_mpfr(&boxes[i], false, tmp);
                if (mpfr_cmp(x[i], tmp) <= 0) act[i] = true;
            }
            if (boxes && !act[i] && boxes[i].has_hi && mpfr_sgn(g[i]) < 0) {
                fm_box_bound_mpfr(&boxes[i], true, tmp);
                if (mpfr_cmp(x[i], tmp) >= 0) act[i] = true;
            }
            if (act[i]) mpfr_set_zero(pg[i], +1);
            else        mpfr_set(pg[i], g[i], MPFR_RNDN);
        }
        fm_mpfr_norm2(gnorm, pg, n);
        if (mpfr_cmp(gnorm, tol_acc) < 0) { converged = true; exhausted = false; break; }

        bool Hok = fm_eval_hessian_mpfr(H_exprs, binds, x, n, opts, H);
        if (!Hok) {
            bool saved_quiet = g_fm_quiet;
            g_fm_quiet = true;
            Hok = fm_fd_hessian_mpfr(f, binds, g_exprs, x, n, opts, act, H);
            g_fm_quiet = saved_quiet;
        }
        bool factored = false;
        if (Hok) {
            /* the reduced system: each held coordinate decoupled */
            mpfr_set_ui(floor_p, 1, MPFR_RNDN);
            for (size_t i = 0; i < n; i++) {
                if (act[i]) {
                    for (size_t j = 0; j < n; j++) {
                        mpfr_set_zero(H[i * n + j], +1);
                        mpfr_set_zero(H[j * n + i], +1);
                    }
                    mpfr_set_ui(H[i * n + i], 1, MPFR_RNDN);
                }
                mpfr_abs(tmp, H[i * n + i], MPFR_RNDN);
                if (mpfr_cmp(tmp, floor_p) > 0) mpfr_set(floor_p, tmp, MPFR_RNDN);
            }
            /* a pivot below 2^-(p-6) max(1, max |H_ii|) is not positive */
            mpfr_mul_2si(floor_p, floor_p, -(p - 6), MPFR_RNDN);
            mpfr_set_zero(tau, +1);
            for (int t = 0; t < 60 && !factored; t++) {
                for (size_t i = 0; i < n * n; i++) mpfr_set(L[i], H[i], MPFR_RNDN);
                factored = fm_chol_factor_mpfr(L, n, tau, floor_p, s1, tmp);
                if (!factored) {
                    if (mpfr_zero_p(tau)) mpfr_set_d(tau, 1e-3, MPFR_RNDN);
                    else                  mpfr_mul_2ui(tau, tau, 1, MPFR_RNDN);
                }
            }
            if (!factored) fm_warn(g_fm_name, "dsing", "Hessian not positive definite");
        }
        if (factored) {
            for (size_t i = 0; i < n; i++) mpfr_neg(x_new[i], pg[i], MPFR_RNDN);
            fm_chol_solve_mpfr(L, n, x_new, d, y, s1, tmp);
            for (size_t i = 0; i < n; i++) if (act[i]) mpfr_set_zero(d[i], +1);
        } else {
            for (size_t i = 0; i < n; i++) mpfr_neg(d[i], pg[i], MPFR_RNDN);
        }
        mpfr_set_zero(g_dot_d, +1);
        for (size_t i = 0; i < n; i++) {
            mpfr_mul(tmp, g[i], d[i], MPFR_RNDN);
            mpfr_add(g_dot_d, g_dot_d, tmp, MPFR_RNDN);
        }
        if (mpfr_sgn(g_dot_d) >= 0) {           /* not a descent direction */
            mpfr_set_zero(g_dot_d, +1);
            for (size_t i = 0; i < n; i++) {
                mpfr_neg(d[i], pg[i], MPFR_RNDN);
                mpfr_mul(tmp, g[i], d[i], MPFR_RNDN);
                mpfr_add(g_dot_d, g_dot_d, tmp, MPFR_RNDN);
            }
        }
        if (!fm_line_search_mpfr(f, binds, n, (mpfr_t const*)x, (mpfr_t const*)d,
                                 (mpfr_t const*)g, fx, g_dot_d, boxes, opts,
                                 alpha, fx_new, x_new)) {
            ls_failed = true; exhausted = false;
            break;
        }
        fm_fire_monitor(opts->step_monitor);
        mpfr_set_zero(max_step, +1);
        mpfr_set_zero(max_x, +1);
        for (size_t i = 0; i < n; i++) {
            mpfr_sub(tmp, x_new[i], x[i], MPFR_RNDN); mpfr_abs(tmp, tmp, MPFR_RNDN);
            if (mpfr_cmp(tmp, max_step) > 0) mpfr_set(max_step, tmp, MPFR_RNDN);
            mpfr_abs(tmp, x_new[i], MPFR_RNDN);
            if (mpfr_cmp(tmp, max_x) > 0) mpfr_set(max_x, tmp, MPFR_RNDN);
            mpfr_set(x[i], x_new[i], MPFR_RNDN);
        }
        mpfr_set(fx, fx_new, MPFR_RNDN);
        mpfr_mul(tmp, tol_prec, max_x, MPFR_RNDN);
        if (mpfr_cmp(max_step, tmp) < 0) { converged = true; exhausted = false; break; }
    }
    if (exhausted) fm_warn_maxit(opts);
    if (converged || ls_failed) {
        bool better = fm_polish_min_mpfr(f, binds, g_exprs, H_exprs, n, opts, boxes, x, fx);
        if (ls_failed && !better)
            fm_warn(g_fm_name, "lstol", "Newton line search (MPFR) failed");
    }
    mpfr_set(fx_out, fx, MPFR_RNDN);
    ok = true;
cleanup:
    fm_mpfr_array_free(g, n); fm_mpfr_array_free(pg, n); fm_mpfr_array_free(d, n);
    fm_mpfr_array_free(x_new, n); fm_mpfr_array_free(H, n * n);
    fm_mpfr_array_free(L, n * n); fm_mpfr_array_free(y, n);
    free(act);
    mpfr_clears(fx, fx_new, alpha, g_dot_d, gnorm, tol_acc, tol_prec, tau,
                floor_p, tmp, s1, max_step, max_x, (mpfr_ptr)0);
    return ok;
}
#endif /* USE_MPFR */
