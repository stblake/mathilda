/* findmin_cg.c — conjugate-gradient local solver.
 * Split from the original findmin.c; shared declarations in
 * findmin_internal.h. Do not add cross-file helpers here without a
 * prototype in that header. */
#include "findmin_internal.h"


/* ------------------------------------------------------------------ *
 *  Conjugate gradient (Polak-Ribière+ with restart)                    *
 * ------------------------------------------------------------------ *
 * Nonlinear CG only works as well as its line search: the PR+ direction is
 * built on the assumption that the previous step ended (nearly) at a line
 * minimum, i.e. that g_new . d_old ~ 0. The shared Armijo backtracking search
 * (fm_line_search) never lengthens a step past ||alpha d|| = 1 and stops at the
 * first sufficient decrease, so on a curved valley such as Rosenbrock's CG
 * degenerated into short, poorly-conjugate steps and ran out its 500
 * iterations at f ~ 6e-4. The unconstrained, unbounded path therefore uses a
 * STRONG-WOLFE line search (Nocedal & Wright, Alg. 3.5/3.6, with c2 = 0.1 as
 * recommended for CG), seeded by the N&W (3.60) initial step
 * alpha_prev * (g_prev.d_prev)/(g.d), and restarts on Powell's orthogonality
 * test |g_new.g| >= 0.2 |g_new|^2. The penalty-wrapped (augmented) and
 * box-bounded solves keep the original projected Armijo search and n-periodic
 * restart unchanged, since the Wolfe curvature test is not meaningful on a
 * projected path. */

/* f and its gradient at x: exact symbolic (compiled) gradient first, central
 * differences as the fallback -- the same pattern as the main loop. */
static bool fm_cg_eval_fg(Expr* f, FmVarBind* binds, Expr** g_exprs,
                          const double* x, size_t n, const FmOpts* opts,
                          double* fv, double* g) {
    if (!fm_eval_scalar(f, binds, x, n, opts, fv) || !isfinite(*fv)) return false;
    bool ok = g_exprs && fm_eval_gradient(g_exprs, binds, x, n, opts, g);
    if (!ok) ok = fm_grad_finite_diff(f, binds, x, n, opts, g);
    return ok;
}

/* Safeguarded minimiser of the cubic interpolating (a, fa, da) and
 * (b, fb, db) on the interval between a and b (N&W eq. 3.59); falls back to
 * bisection when the cubic is degenerate or its minimiser lies too close to
 * an endpoint. */
static double fm_cg_interp(double a, double fa, double da,
                           double b, double fb, double db) {
    double lo = (a < b) ? a : b, hi = (a < b) ? b : a;
    double d1 = da + db - 3.0 * (fa - fb) / (a - b);
    double disc = d1 * d1 - da * db;
    double t = 0.5 * (a + b);
    if (disc >= 0.0 && isfinite(disc)) {
        double d2 = sqrt(disc);
        if (b < a) d2 = -d2;
        double den = db - da + 2.0 * d2;
        if (den != 0.0) {
            double c = b - (b - a) * (db + d2 - d1) / den;
            if (isfinite(c)) t = c;
        }
    }
    double margin = 0.1 * (hi - lo);
    if (t < lo + margin || t > hi - margin) t = 0.5 * (a + b);
    return t;
}

/* Strong-Wolfe line search along d from x (f0, dphi0 = g.d < 0). On success
 * writes the accepted point to xt, its value to *ft and gradient to gt, the
 * step to *alpha_out, and returns true. When no point meets the strong Wolfe
 * conditions within the budget but some trial decreased f (Armijo), that best
 * trial is returned instead -- still a descent step. Returns false only when
 * no trial decreased f at all. */
static bool fm_cg_wolfe(Expr* f, FmVarBind* binds, Expr** g_exprs, size_t n,
                        const double* x, const double* d, double f0, double dphi0,
                        double alpha_init, const FmOpts* opts,
                        double* xt, double* gt, double* ft, double* alpha_out,
                        double* xbest, double* gbest) {
    const double c1 = 1e-4, c2 = 0.1;
    double a_prev = 0.0, f_prev = f0, dp_prev = dphi0;
    double alpha = alpha_init;
    double best_a = 0.0, best_f = f0;

#define FM_CG_TRY(a_, fa_, da_, okv_)                                          \
    do {                                                                       \
        for (size_t i_ = 0; i_ < n; i_++) xt[i_] = x[i_] + (a_) * d[i_];      \
        okv_ = fm_cg_eval_fg(f, binds, g_exprs, xt, n, opts, &(fa_), gt);      \
        if (okv_) {                                                            \
            (da_) = 0.0;                                                       \
            for (size_t i_ = 0; i_ < n; i_++) (da_) += gt[i_] * d[i_];         \
            if ((fa_) < best_f && (fa_) <= f0 + c1 * (a_) * dphi0) {           \
                best_f = (fa_); best_a = (a_);                                 \
                for (size_t i_ = 0; i_ < n; i_++) { xbest[i_] = xt[i_]; gbest[i_] = gt[i_]; } \
            }                                                                  \
        }                                                                      \
    } while (0)

    double lo = 0.0, flo = f0, dlo = dphi0, hi = 0.0, fhi = 0.0, dhi = 0.0;
    bool zoom = false;
    for (int it = 0; it < 25 && !zoom; it++) {
        double fa = 0.0, da = 0.0; bool okv;
        FM_CG_TRY(alpha, fa, da, okv);
        if (!okv) {                       /* outside the domain: shorten */
            alpha = a_prev + 0.5 * (alpha - a_prev);
            if (alpha - a_prev < 1e-16 * (1.0 + a_prev)) break;
            continue;
        }
        if (fa > f0 + c1 * alpha * dphi0 || (it > 0 && fa >= f_prev)) {
            lo = a_prev; flo = f_prev; dlo = dp_prev;
            hi = alpha;  fhi = fa;     dhi = da;
            zoom = true; break;
        }
        if (fabs(da) <= -c2 * dphi0) {
            *alpha_out = alpha; *ft = fa;           /* xt, gt already hold it */
            return true;
        }
        if (da >= 0.0) {
            lo = alpha;  flo = fa;     dlo = da;
            hi = a_prev; fhi = f_prev; dhi = dp_prev;
            zoom = true; break;
        }
        a_prev = alpha; f_prev = fa; dp_prev = da;
        alpha *= 2.0;
    }
    if (zoom) {
        for (int it = 0; it < 30; it++) {
            double aj = fm_cg_interp(lo, flo, dlo, hi, fhi, dhi);
            if (fabs(hi - lo) < 1e-16 * (1.0 + fabs(lo))) break;
            double fj = 0.0, dj = 0.0; bool okv;
            FM_CG_TRY(aj, fj, dj, okv);
            if (!okv) { hi = aj; fhi = HUGE_VAL; dhi = 0.0; continue; }
            if (fj > f0 + c1 * aj * dphi0 || fj >= flo) {
                hi = aj; fhi = fj; dhi = dj;
            } else {
                if (fabs(dj) <= -c2 * dphi0) {
                    *alpha_out = aj; *ft = fj;
                    return true;
                }
                if (dj * (hi - lo) >= 0.0) { hi = lo; fhi = flo; dhi = dlo; }
                lo = aj; flo = fj; dlo = dj;
            }
        }
    }
#undef FM_CG_TRY
    if (best_a > 0.0) {
        for (size_t i = 0; i < n; i++) { xt[i] = xbest[i]; gt[i] = gbest[i]; }
        *alpha_out = best_a; *ft = best_f;
        return true;
    }
    return false;
}

bool fm_run_cg(Expr* f, Expr** vars, size_t n,
                      FmVarBind* binds, Expr** g_exprs,
                      double* x,
                      const FmGenCon* gens, size_t ngens, double mu,
                      const FmBox* boxes,
                      const FmOpts* opts,
                      double* fx_out) {
    (void)vars;
    double* g = (double*)malloc(sizeof(double) * n);
    double* g_new = (double*)malloc(sizeof(double) * n);
    double* d = (double*)malloc(sizeof(double) * n);
    double* x_new = (double*)malloc(sizeof(double) * n);
    double* xb = (double*)malloc(sizeof(double) * n);   /* Wolfe scratch */
    double* gb = (double*)malloc(sizeof(double) * n);
    bool ok = false;

    if (boxes) fm_project_box(x, n, boxes);
    double fx;
    bool augmented = (mu > 0.0 && gens && ngens > 0);
    bool any_box = false;
    if (boxes)
        for (size_t i = 0; i < n; i++)
            if (boxes[i].has_lo || boxes[i].has_hi) { any_box = true; break; }
    bool use_wolfe = !augmented && !any_box;
    bool* act = any_box ? (bool*)calloc(n ? n : 1, sizeof(bool)) : NULL;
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
        fm_warn(g_fm_name, "nlnum", "gradient failed at start point");
        goto cleanup;
    }
    for (size_t i = 0; i < n; i++) d[i] = -g[i];

    double tol_acc  = pow(10.0, -opts->acc_goal_digits);
    double tol_prec = pow(10.0, -opts->prec_goal_digits);
    bool converged = false;
    bool stopped = false;          /* line-search / gradient failure: warned */
    double alpha_last = 0.0, gd_last = 0.0;

    for (int64_t k = 0; k < opts->max_iter; k++) {
        /* Binding box bounds are held fixed (d_A = 0) and left out of the
         * gradient test, as in fm_run_bfgs: a projected step that points into
         * an active bound otherwise clips to nothing and stalls the solve. */
        size_t nact = act ? fm_box_binding_mask(x, g, n, boxes, act) : 0;
        double gnorm = 0.0;
        for (size_t i = 0; i < n; i++) if (!nact || !act[i]) gnorm += g[i] * g[i];
        gnorm = sqrt(gnorm);
        if (gnorm < tol_acc) { converged = true; break; }
        if (nact) for (size_t i = 0; i < n; i++) if (act[i]) d[i] = 0.0;

        double g_dot_d = 0.0;
        for (size_t i = 0; i < n; i++) g_dot_d += g[i] * d[i];
        if (g_dot_d >= 0.0) {
            /* Restart with steepest descent. */
            for (size_t i = 0; i < n; i++) d[i] = (nact && act[i]) ? 0.0 : -g[i];
            g_dot_d = 0.0; for (size_t i = 0; i < n; i++) g_dot_d += g[i] * d[i];
        }
        double alpha, fx_new;
        bool ls_ok;
        bool have_g_new = false;
        if (use_wolfe) {
            double dnorm = sqrt(fm_dot(d, d, n));
            double a0 = (k == 0 || alpha_last <= 0.0)
                ? ((dnorm > 1.0) ? 1.0 / dnorm : 1.0)
                : alpha_last * gd_last / g_dot_d;           /* N&W (3.60) */
            if (!(a0 > 0.0) || !isfinite(a0)) a0 = (dnorm > 1.0) ? 1.0 / dnorm : 1.0;
            ls_ok = fm_cg_wolfe(f, binds, g_exprs, n, x, d, fx, g_dot_d, a0, opts,
                                x_new, g_new, &fx_new, &alpha, xb, gb);
            have_g_new = ls_ok;
            if (ls_ok) { alpha_last = alpha; gd_last = g_dot_d; }
        } else {
            ls_ok = fm_line_search(f, binds, n, x, d, fx, g_dot_d,
                                   augmented ? gens : NULL,
                                   augmented ? ngens : 0,
                                   augmented ? mu : 0.0,
                                   boxes, opts, &alpha, &fx_new, x_new);
        }
        if (!ls_ok) {
            if (!augmented) fm_warn(g_fm_name, "lstol", "line search failed");
            stopped = true;
            break;
        }
        fm_fire_monitor(opts->step_monitor);

        bool ng_ok = have_g_new;
        if (!ng_ok) {
            if (augmented) {
                ng_ok = fm_eval_aug_gradient(f, g_exprs, gens, ngens, mu,
                                             binds, x_new, n, opts, g_new);
            } else {
                ng_ok = g_exprs && fm_eval_gradient(g_exprs, binds, x_new, n, opts, g_new);
                if (!ng_ok) ng_ok = fm_grad_finite_diff(f, binds, x_new, n, opts, g_new);
            }
        }
        if (!ng_ok) {
            for (size_t i = 0; i < n; i++) x[i] = x_new[i];
            fx = fx_new;
            stopped = true;
            break;
        }
        /* Polak-Ribière+. */
        double num = 0.0, den = 0.0, gg = 0.0, gn2 = 0.0;
        for (size_t i = 0; i < n; i++) {
            num += g_new[i] * (g_new[i] - g[i]);
            den += g[i] * g[i];
            gg  += g_new[i] * g[i];
            gn2 += g_new[i] * g_new[i];
        }
        double beta = (den > 0.0) ? num / den : 0.0;
        if (beta < 0.0) beta = 0.0;
        if (use_wolfe) {
            /* Powell's restart: successive gradients far from orthogonal. */
            if (fabs(gg) >= 0.2 * gn2) beta = 0.0;
        } else if ((k + 1) % n == 0) {
            beta = 0.0;
        }
        double max_step = 0.0, max_x = 0.0;
        for (size_t i = 0; i < n; i++) {
            double ds = fabs(x_new[i] - x[i]);
            if (ds > max_step) max_step = ds;
            if (fabs(x_new[i]) > max_x) max_x = fabs(x_new[i]);
        }
        for (size_t i = 0; i < n; i++) {
            d[i] = -g_new[i] + beta * d[i];
            x[i] = x_new[i];
            g[i] = g_new[i];
        }
        fx = fx_new;
        if (max_step < tol_prec * (max_x + 1e-300)) { converged = true; break; }
    }
    if (!converged && !stopped && !augmented) fm_warn_maxit(opts);
    *fx_out = fx;
    ok = true;
cleanup:
    free(g); free(g_new); free(d); free(x_new); free(xb); free(gb); free(act);
    return ok;
}

#ifdef USE_MPFR
/* ------------------------------------------------------------------ *
 *  Conjugate gradient at WorkingPrecision (MPFR)                       *
 * ------------------------------------------------------------------ *
 * fm_run_cg at the working precision, step for step: Polak-Ribiere+ with
 * the strong-Wolfe search (c2 = 0.1, the N&W (3.60) initial step, Powell's
 * restart |g_new.g| >= 0.2 |g_new|^2) when no variable is bounded, the
 * projected Armijo search of the quasi-Newton method and an n-periodic
 * restart when one is.  The Wolfe search ends -- by construction -- where
 * f's changes fall under its resolution, with x at half the working digits;
 * fm_polish_min_mpfr's gradient polish then resolves the minimiser to the
 * working precision, as it does for the quasi-Newton method. */

/* f and its gradient at x. */
static bool fm_cg_eval_fg_mpfr(Expr* f, FmVarBind* binds, Expr** g_exprs,
                               mpfr_t* x, size_t n, const FmOpts* opts,
                               mpfr_t fv, mpfr_t* g) {
    if (!fm_eval_at_mpfr(f, binds, x, n, opts, fv) || !mpfr_number_p(fv)) return false;
    return fm_gradient_mpfr(f, binds, g_exprs, x, n, opts, g);
}

/* fm_cg_interp: the safeguarded cubic minimiser on [a, b] into t. */
static void fm_cg_interp_mpfr(mpfr_t t, const mpfr_t a, const mpfr_t fa, const mpfr_t da,
                              const mpfr_t b, const mpfr_t fb, const mpfr_t db) {
    long bits = mpfr_get_prec(t);
    mpfr_t d1, d2, disc, den, w, lo, hi, margin;
    mpfr_inits2(bits, d1, d2, disc, den, w, lo, hi, margin, (mpfr_ptr)0);
    if (mpfr_cmp(a, b) < 0) { mpfr_set(lo, a, MPFR_RNDN); mpfr_set(hi, b, MPFR_RNDN); }
    else                    { mpfr_set(lo, b, MPFR_RNDN); mpfr_set(hi, a, MPFR_RNDN); }
    /* d1 = da + db - 3 (fa - fb)/(a - b) */
    mpfr_sub(w, fa, fb, MPFR_RNDN);
    mpfr_sub(den, a, b, MPFR_RNDN);
    mpfr_div(w, w, den, MPFR_RNDN);
    mpfr_mul_ui(w, w, 3, MPFR_RNDN);
    mpfr_add(d1, da, db, MPFR_RNDN);
    mpfr_sub(d1, d1, w, MPFR_RNDN);
    mpfr_sqr(disc, d1, MPFR_RNDN);
    mpfr_mul(w, da, db, MPFR_RNDN);
    mpfr_sub(disc, disc, w, MPFR_RNDN);
    mpfr_add(t, a, b, MPFR_RNDN);
    mpfr_div_2ui(t, t, 1, MPFR_RNDN);
    if (mpfr_number_p(disc) && mpfr_sgn(disc) >= 0) {
        mpfr_sqrt(d2, disc, MPFR_RNDN);
        if (mpfr_cmp(b, a) < 0) mpfr_neg(d2, d2, MPFR_RNDN);
        mpfr_sub(den, db, da, MPFR_RNDN);              /* db - da + 2 d2 */
        mpfr_mul_2ui(w, d2, 1, MPFR_RNDN);
        mpfr_add(den, den, w, MPFR_RNDN);
        if (!mpfr_zero_p(den)) {
            mpfr_add(w, db, d2, MPFR_RNDN);             /* b - (b-a)(db+d2-d1)/den */
            mpfr_sub(w, w, d1, MPFR_RNDN);
            mpfr_div(w, w, den, MPFR_RNDN);
            mpfr_sub(d1, b, a, MPFR_RNDN);
            mpfr_mul(w, w, d1, MPFR_RNDN);
            mpfr_sub(w, b, w, MPFR_RNDN);
            if (mpfr_number_p(w)) mpfr_set(t, w, MPFR_RNDN);
        }
    }
    mpfr_sub(margin, hi, lo, MPFR_RNDN);
    mpfr_div_ui(margin, margin, 10, MPFR_RNDN);
    mpfr_add(w, lo, margin, MPFR_RNDN);
    mpfr_sub(den, hi, margin, MPFR_RNDN);
    if (mpfr_cmp(t, w) < 0 || mpfr_cmp(t, den) > 0) {
        mpfr_add(t, a, b, MPFR_RNDN);
        mpfr_div_2ui(t, t, 1, MPFR_RNDN);
    }
    mpfr_clears(d1, d2, disc, den, w, lo, hi, margin, (mpfr_ptr)0);
}

/* The MPFR twin of fm_cg_wolfe; same contract. */
typedef struct {
    Expr* f; FmVarBind* binds; Expr** g_exprs; size_t n; const FmOpts* opts;
    mpfr_t* x; mpfr_t* d; mpfr_t* xt; mpfr_t* gt; mpfr_t* xbest; mpfr_t* gbest;
} FmCgLine;

/* f, the directional derivative, at x + a d (into xt, gt); the best Armijo
 * point so far kept in xbest/gbest. */
static bool fm_cg_try_mpfr(FmCgLine* L, const mpfr_t a, mpfr_t fa, mpfr_t da,
                           const mpfr_t f0, const mpfr_t c1dphi0,
                           mpfr_t best_a, mpfr_t best_f, mpfr_t tmp) {
    size_t n = L->n;
    for (size_t i = 0; i < n; i++) {
        mpfr_mul(tmp, a, L->d[i], MPFR_RNDN);
        mpfr_add(L->xt[i], L->x[i], tmp, MPFR_RNDN);
    }
    if (!fm_cg_eval_fg_mpfr(L->f, L->binds, L->g_exprs, L->xt, n, L->opts, fa, L->gt))
        return false;
    mpfr_set_zero(da, +1);
    for (size_t i = 0; i < n; i++) {
        mpfr_mul(tmp, L->gt[i], L->d[i], MPFR_RNDN);
        mpfr_add(da, da, tmp, MPFR_RNDN);
    }
    /* fa < best_f && fa <= f0 + c1 a dphi0 */
    mpfr_mul(tmp, a, c1dphi0, MPFR_RNDN);
    mpfr_add(tmp, tmp, f0, MPFR_RNDN);
    if (mpfr_cmp(fa, best_f) < 0 && mpfr_cmp(fa, tmp) <= 0) {
        mpfr_set(best_f, fa, MPFR_RNDN);
        mpfr_set(best_a, a, MPFR_RNDN);
        for (size_t i = 0; i < n; i++) {
            mpfr_set(L->xbest[i], L->xt[i], MPFR_RNDN);
            mpfr_set(L->gbest[i], L->gt[i], MPFR_RNDN);
        }
    }
    return true;
}

static bool fm_cg_wolfe_mpfr(FmCgLine* L, const mpfr_t f0, const mpfr_t dphi0,
                             const mpfr_t alpha_init, mpfr_t ft, mpfr_t alpha_out) {
    long bits = L->opts->wp_bits;
    size_t n = L->n;
    mpfr_t c1dphi0, c2dphi0, a_prev, f_prev, dp_prev, alpha, best_a, best_f,
           lo, flo, dlo, hi, fhi, dhi, fa, da, tmp, w;
    mpfr_inits2(bits, c1dphi0, c2dphi0, a_prev, f_prev, dp_prev, alpha, best_a, best_f,
                lo, flo, dlo, hi, fhi, dhi, fa, da, tmp, w, (mpfr_ptr)0);
    mpfr_mul_d(c1dphi0, dphi0, 1e-4, MPFR_RNDN);        /* c1 dphi0 */
    mpfr_mul_d(c2dphi0, dphi0, -0.1, MPFR_RNDN);        /* -c2 dphi0 > 0 */
    mpfr_set_zero(a_prev, +1);
    mpfr_set(f_prev, f0, MPFR_RNDN);
    mpfr_set(dp_prev, dphi0, MPFR_RNDN);
    mpfr_set(alpha, alpha_init, MPFR_RNDN);
    mpfr_set_zero(best_a, +1);
    mpfr_set(best_f, f0, MPFR_RNDN);
    /* the width below which a bracket of t is no longer resolved */
    long p = numeric_width_precision_bits(bits);
    bool found = false, zoom = false;
    for (int it = 0; it < 25 && !zoom; it++) {
        if (!fm_cg_try_mpfr(L, alpha, fa, da, f0, c1dphi0, best_a, best_f, tmp)) {
            /* outside the domain: shorten */
            mpfr_sub(tmp, alpha, a_prev, MPFR_RNDN);
            mpfr_div_2ui(tmp, tmp, 1, MPFR_RNDN);
            mpfr_add(alpha, a_prev, tmp, MPFR_RNDN);
            mpfr_add_ui(w, a_prev, 1, MPFR_RNDN);
            mpfr_mul_2si(w, w, -p, MPFR_RNDN);
            if (mpfr_cmp(tmp, w) < 0) break;
            continue;
        }
        mpfr_mul(tmp, alpha, c1dphi0, MPFR_RNDN);
        mpfr_add(tmp, tmp, f0, MPFR_RNDN);
        if (mpfr_cmp(fa, tmp) > 0 || (it > 0 && mpfr_cmp(fa, f_prev) >= 0)) {
            mpfr_set(lo, a_prev, MPFR_RNDN); mpfr_set(flo, f_prev, MPFR_RNDN);
            mpfr_set(dlo, dp_prev, MPFR_RNDN);
            mpfr_set(hi, alpha, MPFR_RNDN); mpfr_set(fhi, fa, MPFR_RNDN);
            mpfr_set(dhi, da, MPFR_RNDN);
            zoom = true; break;
        }
        if (mpfr_cmpabs(da, c2dphi0) <= 0) {
            mpfr_set(alpha_out, alpha, MPFR_RNDN); mpfr_set(ft, fa, MPFR_RNDN);
            found = true; goto done;
        }
        if (mpfr_sgn(da) >= 0) {
            mpfr_set(lo, alpha, MPFR_RNDN); mpfr_set(flo, fa, MPFR_RNDN);
            mpfr_set(dlo, da, MPFR_RNDN);
            mpfr_set(hi, a_prev, MPFR_RNDN); mpfr_set(fhi, f_prev, MPFR_RNDN);
            mpfr_set(dhi, dp_prev, MPFR_RNDN);
            zoom = true; break;
        }
        mpfr_set(a_prev, alpha, MPFR_RNDN); mpfr_set(f_prev, fa, MPFR_RNDN);
        mpfr_set(dp_prev, da, MPFR_RNDN);
        mpfr_mul_2ui(alpha, alpha, 1, MPFR_RNDN);
    }
    if (zoom) {
        for (int it = 0; it < 30 + p / 4; it++) {
            fm_cg_interp_mpfr(alpha, lo, flo, dlo, hi, fhi, dhi);
            mpfr_sub(tmp, hi, lo, MPFR_RNDN);
            mpfr_abs(w, lo, MPFR_RNDN);
            mpfr_add_ui(w, w, 1, MPFR_RNDN);
            mpfr_mul_2si(w, w, -p, MPFR_RNDN);
            if (mpfr_cmpabs(tmp, w) < 0) break;
            if (!fm_cg_try_mpfr(L, alpha, fa, da, f0, c1dphi0, best_a, best_f, tmp)) {
                mpfr_set(hi, alpha, MPFR_RNDN); mpfr_set_inf(fhi, +1);
                mpfr_set_zero(dhi, +1);
                continue;
            }
            mpfr_mul(tmp, alpha, c1dphi0, MPFR_RNDN);
            mpfr_add(tmp, tmp, f0, MPFR_RNDN);
            if (mpfr_cmp(fa, tmp) > 0 || mpfr_cmp(fa, flo) >= 0) {
                mpfr_set(hi, alpha, MPFR_RNDN); mpfr_set(fhi, fa, MPFR_RNDN);
                mpfr_set(dhi, da, MPFR_RNDN);
            } else {
                if (mpfr_cmpabs(da, c2dphi0) <= 0) {
                    mpfr_set(alpha_out, alpha, MPFR_RNDN); mpfr_set(ft, fa, MPFR_RNDN);
                    found = true; goto done;
                }
                mpfr_sub(tmp, hi, lo, MPFR_RNDN);
                mpfr_mul(tmp, tmp, da, MPFR_RNDN);
                if (mpfr_sgn(tmp) >= 0) {
                    mpfr_set(hi, lo, MPFR_RNDN); mpfr_set(fhi, flo, MPFR_RNDN);
                    mpfr_set(dhi, dlo, MPFR_RNDN);
                }
                mpfr_set(lo, alpha, MPFR_RNDN); mpfr_set(flo, fa, MPFR_RNDN);
                mpfr_set(dlo, da, MPFR_RNDN);
            }
        }
    }
    if (mpfr_sgn(best_a) > 0) {
        for (size_t i = 0; i < n; i++) {
            mpfr_set(L->xt[i], L->xbest[i], MPFR_RNDN);
            mpfr_set(L->gt[i], L->gbest[i], MPFR_RNDN);
        }
        mpfr_set(alpha_out, best_a, MPFR_RNDN); mpfr_set(ft, best_f, MPFR_RNDN);
        found = true;
    }
done:
    mpfr_clears(c1dphi0, c2dphi0, a_prev, f_prev, dp_prev, alpha, best_a, best_f,
                lo, flo, dlo, hi, fhi, dhi, fa, da, tmp, w, (mpfr_ptr)0);
    return found;
}

bool fm_run_cg_mpfr(Expr* f, size_t n, FmVarBind* binds, Expr** g_exprs,
                    mpfr_t* x, const FmBox* boxes, const FmOpts* opts, mpfr_t fx_out) {
    long bits = opts->wp_bits;
    mpfr_t* g     = fm_mpfr_array(n, bits);
    mpfr_t* g_new = fm_mpfr_array(n, bits);
    mpfr_t* d     = fm_mpfr_array(n, bits);
    mpfr_t* x_new = fm_mpfr_array(n, bits);
    mpfr_t* xb    = fm_mpfr_array(n, bits);
    mpfr_t* gb    = fm_mpfr_array(n, bits);
    bool* act = (bool*)calloc(n ? n : 1, sizeof(bool));
    mpfr_t fx, fx_new, alpha, g_dot_d, gnorm, tol_acc, tol_prec, tmp, a0,
           alpha_last, gd_last, num, den, gg, gn2, beta, max_step, max_x;
    mpfr_inits2(bits, fx, fx_new, alpha, g_dot_d, gnorm, tol_acc, tol_prec, tmp, a0,
                alpha_last, gd_last, num, den, gg, gn2, beta, max_step, max_x, (mpfr_ptr)0);
    fm_tol_from_digits(tol_acc, opts->acc_goal_digits);
    fm_tol_from_digits(tol_prec, opts->prec_goal_digits);
    mpfr_set_zero(alpha_last, +1);
    mpfr_set_zero(gd_last, +1);
    bool ok = false, converged = false, stopped = false, ls_failed = false;
    bool any_box = false;
    if (boxes)
        for (size_t i = 0; i < n; i++)
            if (boxes[i].has_lo || boxes[i].has_hi) { any_box = true; break; }
    bool use_wolfe = !any_box;
    FmCgLine L = { f, binds, g_exprs, n, opts, x, d, x_new, g_new, xb, gb };
    if (!act) goto cleanup;
    if (boxes) fm_project_box_mpfr(x, n, boxes);
    if (!fm_eval_at_mpfr(f, binds, x, n, opts, fx)) goto cleanup;
    if (!fm_gradient_mpfr(f, binds, g_exprs, x, n, opts, g)) {
        fm_warn(g_fm_name, "nlnum", "gradient failed at start point");
        goto cleanup;
    }
    for (size_t i = 0; i < n; i++) mpfr_neg(d[i], g[i], MPFR_RNDN);

    for (int64_t k = 0; k < opts->max_iter; k++) {
        /* binding bounds held, as in fm_run_cg */
        for (size_t i = 0; i < n; i++) {
            act[i] = false;
            if (any_box && boxes[i].has_lo && mpfr_sgn(g[i]) > 0) {
                fm_box_bound_mpfr(&boxes[i], false, tmp);
                if (mpfr_cmp(x[i], tmp) <= 0) act[i] = true;
            }
            if (any_box && !act[i] && boxes[i].has_hi && mpfr_sgn(g[i]) < 0) {
                fm_box_bound_mpfr(&boxes[i], true, tmp);
                if (mpfr_cmp(x[i], tmp) >= 0) act[i] = true;
            }
            if (act[i]) mpfr_set_zero(d[i], +1);
        }
        mpfr_set_zero(gnorm, +1);
        for (size_t i = 0; i < n; i++) if (!act[i]) {
            mpfr_sqr(tmp, g[i], MPFR_RNDN);
            mpfr_add(gnorm, gnorm, tmp, MPFR_RNDN);
        }
        mpfr_sqrt(gnorm, gnorm, MPFR_RNDN);
        if (mpfr_cmp(gnorm, tol_acc) < 0) { converged = true; break; }

        mpfr_set_zero(g_dot_d, +1);
        for (size_t i = 0; i < n; i++) {
            mpfr_mul(tmp, g[i], d[i], MPFR_RNDN);
            mpfr_add(g_dot_d, g_dot_d, tmp, MPFR_RNDN);
        }
        if (mpfr_sgn(g_dot_d) >= 0) {            /* restart: steepest descent */
            mpfr_set_zero(g_dot_d, +1);
            for (size_t i = 0; i < n; i++) {
                if (act[i]) mpfr_set_zero(d[i], +1);
                else        mpfr_neg(d[i], g[i], MPFR_RNDN);
                mpfr_mul(tmp, g[i], d[i], MPFR_RNDN);
                mpfr_add(g_dot_d, g_dot_d, tmp, MPFR_RNDN);
            }
        }
        bool ls_ok, have_g_new = false;
        if (use_wolfe) {
            fm_mpfr_norm2(tmp, d, n);
            if (k == 0 || mpfr_sgn(alpha_last) <= 0) {
                if (mpfr_cmp_ui(tmp, 1) > 0) mpfr_ui_div(a0, 1, tmp, MPFR_RNDN);
                else                         mpfr_set_ui(a0, 1, MPFR_RNDN);
            } else {                                     /* N&W (3.60) */
                mpfr_mul(a0, alpha_last, gd_last, MPFR_RNDN);
                mpfr_div(a0, a0, g_dot_d, MPFR_RNDN);
            }
            if (!mpfr_number_p(a0) || mpfr_sgn(a0) <= 0) {
                if (mpfr_cmp_ui(tmp, 1) > 0) mpfr_ui_div(a0, 1, tmp, MPFR_RNDN);
                else                         mpfr_set_ui(a0, 1, MPFR_RNDN);
            }
            ls_ok = fm_cg_wolfe_mpfr(&L, fx, g_dot_d, a0, fx_new, alpha);
            have_g_new = ls_ok;
            if (ls_ok) { mpfr_set(alpha_last, alpha, MPFR_RNDN); mpfr_set(gd_last, g_dot_d, MPFR_RNDN); }
        } else {
            ls_ok = fm_line_search_mpfr(f, binds, n, (mpfr_t const*)x, (mpfr_t const*)d,
                                        (mpfr_t const*)g, fx, g_dot_d, boxes, opts,
                                        alpha, fx_new, x_new);
        }
        if (!ls_ok) { ls_failed = true; stopped = true; break; }
        fm_fire_monitor(opts->step_monitor);
        if (!have_g_new && !fm_gradient_mpfr(f, binds, g_exprs, x_new, n, opts, g_new)) {
            for (size_t i = 0; i < n; i++) mpfr_set(x[i], x_new[i], MPFR_RNDN);
            mpfr_set(fx, fx_new, MPFR_RNDN);
            stopped = true;
            break;
        }
        /* Polak-Ribiere+ */
        mpfr_set_zero(num, +1); mpfr_set_zero(den, +1);
        mpfr_set_zero(gg, +1);  mpfr_set_zero(gn2, +1);
        for (size_t i = 0; i < n; i++) {
            mpfr_sub(tmp, g_new[i], g[i], MPFR_RNDN);
            mpfr_mul(tmp, tmp, g_new[i], MPFR_RNDN);
            mpfr_add(num, num, tmp, MPFR_RNDN);
            mpfr_sqr(tmp, g[i], MPFR_RNDN);
            mpfr_add(den, den, tmp, MPFR_RNDN);
            mpfr_mul(tmp, g_new[i], g[i], MPFR_RNDN);
            mpfr_add(gg, gg, tmp, MPFR_RNDN);
            mpfr_sqr(tmp, g_new[i], MPFR_RNDN);
            mpfr_add(gn2, gn2, tmp, MPFR_RNDN);
        }
        if (mpfr_sgn(den) > 0) mpfr_div(beta, num, den, MPFR_RNDN);
        else                   mpfr_set_zero(beta, +1);
        if (mpfr_sgn(beta) < 0) mpfr_set_zero(beta, +1);
        if (use_wolfe) {
            mpfr_mul_d(tmp, gn2, 0.2, MPFR_RNDN);       /* Powell's restart */
            if (mpfr_cmpabs(gg, tmp) >= 0) mpfr_set_zero(beta, +1);
        } else if ((uint64_t)(k + 1) % (uint64_t)n == 0) {
            mpfr_set_zero(beta, +1);
        }
        mpfr_set_zero(max_step, +1);
        mpfr_set_zero(max_x, +1);
        for (size_t i = 0; i < n; i++) {
            mpfr_sub(tmp, x_new[i], x[i], MPFR_RNDN); mpfr_abs(tmp, tmp, MPFR_RNDN);
            if (mpfr_cmp(tmp, max_step) > 0) mpfr_set(max_step, tmp, MPFR_RNDN);
            mpfr_abs(tmp, x_new[i], MPFR_RNDN);
            if (mpfr_cmp(tmp, max_x) > 0) mpfr_set(max_x, tmp, MPFR_RNDN);
        }
        for (size_t i = 0; i < n; i++) {
            mpfr_mul(tmp, beta, d[i], MPFR_RNDN);
            mpfr_sub(d[i], tmp, g_new[i], MPFR_RNDN);
            mpfr_set(x[i], x_new[i], MPFR_RNDN);
            mpfr_set(g[i], g_new[i], MPFR_RNDN);
        }
        mpfr_set(fx, fx_new, MPFR_RNDN);
        mpfr_mul(tmp, tol_prec, max_x, MPFR_RNDN);
        if (mpfr_cmp(max_step, tmp) < 0) { converged = true; break; }
    }
    if (!converged && !stopped) fm_warn_maxit(opts);
    if (converged || ls_failed) {
        bool better = fm_polish_min_mpfr(f, binds, g_exprs, NULL, n, opts, boxes, x, fx);
        if (ls_failed && !better)
            fm_warn(g_fm_name, "lstol", "conjugate-gradient line search (MPFR) failed");
    }
    mpfr_set(fx_out, fx, MPFR_RNDN);
    ok = true;
cleanup:
    fm_mpfr_array_free(g, n); fm_mpfr_array_free(g_new, n); fm_mpfr_array_free(d, n);
    fm_mpfr_array_free(x_new, n); fm_mpfr_array_free(xb, n); fm_mpfr_array_free(gb, n);
    free(act);
    mpfr_clears(fx, fx_new, alpha, g_dot_d, gnorm, tol_acc, tol_prec, tmp, a0,
                alpha_last, gd_last, num, den, gg, gn2, beta, max_step, max_x, (mpfr_ptr)0);
    return ok;
}
#endif /* USE_MPFR */
