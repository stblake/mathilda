/* findmin_powell.c — Powell conjugate-direction derivative-free local solver.
 * Split from the original findmin.c; shared declarations in
 * findmin_internal.h. Do not add cross-file helpers here without a
 * prototype in that header. */
#include "findmin_internal.h"


/* ------------------------------------------------------------------ *
 *  Powell's conjugate-direction method (derivative-free)               *
 * ------------------------------------------------------------------ *
 * Minimises f by sweeping 1-D line minimisations along an evolving set
 * of n directions (initialised to the unit basis), replacing the
 * direction of largest decrease with the averaged cycle step when
 * Powell's parabolic test accepts it.  Function values only -- no
 * gradient -- so it serves the non-smooth / black-box objectives the
 * gradient methods cannot.  The line search reuses the same Brent
 * parabolic-interpolation minimiser as the 1-D "Brent" method,
 * restricted to phi(t) = f(p + t d) via fm_eval_line.  It rides the
 * compiled objective in g_fm_obj_prog through fm_eval_scalar; the
 * WorkingPrecision twin is fm_run_powell_mpfr below.  The
 * replace-direction test, the direction cycling and the extrapolated point
 * all match scipy's _minimize_powell, so the two agree on the minimiser to
 * rounding.  Exposed as Method -> "Powell" and the reference's name for it,
 * "PrincipalAxis". */

/* phi(t) = f(p + t d), written into xtmp.  No box projection here:
 * clamping t (fm_bracket_line / fm_brent_line) is what keeps the line
 * feasible; projecting inside the eval would make phi non-smooth and
 * defeat Brent's parabolic model. */
static bool fm_eval_line(Expr* f, FmVarBind* binds, size_t n,
                         const double* p, const double* d, double t,
                         const FmOpts* opts, double* xtmp, double* fval_out) {
    for (size_t i = 0; i < n; i++) xtmp[i] = p[i] + t * d[i];
    return fm_eval_scalar(f, binds, xtmp, n, opts, fval_out);
}

/* mnbrak-style bracketing of phi(t) = f(p + t d) over t in [t_lo, t_hi].
 * Mirrors fm_bracket, but the step scale lives in d (unit-norm basis
 * rows, or a replaced row carrying its own magnitude), so it starts at
 * t = 0 with unit step h = 1 -- scipy's mnbrak default (xa=0, xb=1) --
 * rather than the coordinate-scaled 1e-2 of the 1-D fm_bracket.  When
 * unbounded the interval is [-HUGE_VAL, +HUGE_VAL] and every clamp is a
 * no-op. */
static bool fm_bracket_line(Expr* f, FmVarBind* binds, size_t n,
                            const double* p, const double* d, const FmOpts* opts,
                            double t_lo, double t_hi, double* xtmp,
                            double* a_out, double* b_out, double* c_out) {
    double a = 0.0, b, fa, fb;
    if (!fm_eval_line(f, binds, n, p, d, a, opts, xtmp, &fa)) return false;
    b = a + 1.0;
    if (b > t_hi) b = 0.5 * (a + t_hi);
    if (b < t_lo) b = 0.5 * (a + t_lo);
    if (!fm_eval_line(f, binds, n, p, d, b, opts, xtmp, &fb)) return false;
    if (fb > fa) {
        double t = a; a = b; b = t;
        t = fa; fa = fb; fb = t;
    }
    double c = b + 1.618 * (b - a);
    if (c > t_hi) c = t_hi;
    if (c < t_lo) c = t_lo;
    double fc;
    if (!fm_eval_line(f, binds, n, p, d, c, opts, xtmp, &fc)) return false;
    /* Strict `<` (scipy's mnbrak), NOT the 1-D fm_bracket's `<=`: on a flat
     * coordinate direction (e.g. Beale is constant in x at y==1) `<=` keeps
     * growing the bracket to where floating-point cancellation fakes a
     * spurious minimum at ~1e37; strict `<` stops at the flat region. */
    for (int k = 0; k < 100 && fc < fb; k++) {
        a = b; fa = fb;
        b = c; fb = fc;
        c = b + 1.618 * (b - a);
        if (c >= t_hi) {
            c = t_hi;
            if (!fm_eval_line(f, binds, n, p, d, c, opts, xtmp, &fc)) return false;
            break;
        }
        if (c <= t_lo) {
            c = t_lo;
            if (!fm_eval_line(f, binds, n, p, d, c, opts, xtmp, &fc)) return false;
            break;
        }
        if (!fm_eval_line(f, binds, n, p, d, c, opts, xtmp, &fc)) return false;
    }
    if (a > c) { double t = a; a = c; c = t; }
    *a_out = a; *b_out = b; *c_out = c;
    return true;
}

/* Brent parabolic-interpolation minimiser of phi(t) = f(p + t d) on the
 * bracket [a, c], clamped to [t_lo, t_hi].  One-for-one transliteration
 * of fm_brent_min with abscissa t and line evaluation, omitting the
 * per-step StepMonitor (Powell fires it once per cycle instead) and the
 * non-convergence warning (the outer loop's function-decrease test is the
 * authoritative signal). */
static bool fm_brent_line(Expr* f, FmVarBind* binds, size_t n,
                          const double* p, const double* d, const FmOpts* opts,
                          double a, double b, double c, double t_lo, double t_hi,
                          double* xtmp, double* t_out, double* fx_out) {
    if (a > c) { double t = a; a = c; c = t; }
    double tol = pow(10.0, -opts->prec_goal_digits);
    double e = 0.0, dd = 0.0;
    double x, w, v;
    x = w = v = b;
    if (x < a || x > c) x = w = v = 0.5 * (a + c);
    double fx;
    if (!fm_eval_line(f, binds, n, p, d, x, opts, xtmp, &fx)) return false;
    double fw = fx, fv = fx;
    for (int64_t k = 0; k < opts->max_iter; k++) {
        double xm = 0.5 * (a + c);
        double tol1 = tol * fabs(x) + FM_ZEPS;
        double tol2 = 2.0 * tol1;
        /* Bracket-width test only.  An absolute test on the VALUE,
         * |phi| < 10^-AccuracyGoal, stopped every line search of an
         * objective whose minimum value is 0 as soon as phi fell below 1e-8,
         * so (x - 3)^2 + (y + 1)^2 from the two-start form ended at
         * y = -0.99997899 (|phi| = 4e-10). */
        if (fabs(x - xm) <= tol2 - 0.5 * (c - a)) {
            *t_out = x; *fx_out = fx; return true;
        }
        double u = x;
        if (fabs(e) > tol1) {
            double r = (x - w) * (fx - fv);
            double q = (x - v) * (fx - fw);
            double pp = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if (q > 0.0) pp = -pp;
            q = fabs(q);
            double etemp = e;
            e = dd;
            if (fabs(pp) >= fabs(0.5 * q * etemp)
                || pp <= q * (a - x) || pp >= q * (c - x)) {
                e = (x >= xm) ? (a - x) : (c - x);
                dd = FM_CGOLD * e;
            } else {
                dd = pp / q;
                u = x + dd;
                if (u - a < tol2 || c - u < tol2)
                    dd = (xm - x >= 0.0) ? tol1 : -tol1;
            }
        } else {
            e = (x >= xm) ? (a - x) : (c - x);
            dd = FM_CGOLD * e;
        }
        u = (fabs(dd) >= tol1) ? (x + dd) : (x + ((dd >= 0.0) ? tol1 : -tol1));
        if (u < t_lo) u = t_lo;
        if (u > t_hi) u = t_hi;
        double fu;
        if (!fm_eval_line(f, binds, n, p, d, u, opts, xtmp, &fu)) return false;
        if (fu <= fx) {
            if (u >= x) a = x; else c = x;
            v = w; w = x; x = u;
            fv = fw; fw = fx; fx = fu;
        } else {
            if (u < x) a = u; else c = u;
            if (fu <= fw || w == x) { v = w; w = u; fv = fw; fw = fu; }
            else if (fu <= fv || v == x || v == w) { v = u; fv = fu; }
        }
    }
    *t_out = x; *fx_out = fx;
    return true;
}

/* Feasible t-interval for p + t d against the per-variable box, then
 * bracket + Brent-minimise phi(t).  On a strict improvement, advance p by
 * t*.d (re-projected), update *f_cur, and report the realised step t*.
 * Returns false (leaving p and *f_cur untouched, *t_star = 0) when the
 * direction is degenerate, the feasible interval collapses, or an
 * evaluation fails -- the caller simply skips that direction. */
static bool fm_powell_line_min(Expr* f, FmVarBind* binds, size_t n,
                               double* p, const double* d,
                               const FmBox* boxes, const FmOpts* opts,
                               double* xtmp, double* f_cur, double* t_star) {
    *t_star = 0.0;
    double dn = 0.0;
    for (size_t i = 0; i < n; i++) dn += d[i] * d[i];
    if (dn < 1e-60) return false;                 /* ||d|| < 1e-30 */

    double t_lo = -HUGE_VAL, t_hi = HUGE_VAL;
    if (boxes) {
        for (size_t i = 0; i < n; i++) {
            if (fabs(d[i]) < 1e-30) continue;     /* component fixed */
            double tl, tu;
            if (d[i] > 0.0) {
                tl = boxes[i].has_lo ? (boxes[i].lo - p[i]) / d[i] : -HUGE_VAL;
                tu = boxes[i].has_hi ? (boxes[i].hi - p[i]) / d[i] :  HUGE_VAL;
            } else {                              /* sign flip */
                tl = boxes[i].has_hi ? (boxes[i].hi - p[i]) / d[i] : -HUGE_VAL;
                tu = boxes[i].has_lo ? (boxes[i].lo - p[i]) / d[i] :  HUGE_VAL;
            }
            if (tl > t_lo) t_lo = tl;
            if (tu < t_hi) t_hi = tu;
        }
        if (t_hi - t_lo < 1e-15) return false;    /* pinned in a corner along d */
    }

    double ta, tb, tc;
    if (!fm_bracket_line(f, binds, n, p, d, opts, t_lo, t_hi, xtmp, &ta, &tb, &tc))
        return false;
    double tmin, fmin;
    if (!fm_brent_line(f, binds, n, p, d, opts, ta, tb, tc, t_lo, t_hi, xtmp, &tmin, &fmin))
        return false;
    if (fmin < *f_cur) {
        for (size_t i = 0; i < n; i++) p[i] += tmin * d[i];
        if (boxes) fm_project_box(p, n, boxes);
        *f_cur = fmin;
        *t_star = tmin;
        return true;
    }
    return false;
}

/* Overwrite the n x n direction set with a pseudo-random orthonormal basis:
 * rows drawn uniformly from [-1, 1]^n by a 64-bit LCG (state carried across
 * restarts, so each restart gets a new rotation), then orthonormalised by
 * modified Gram-Schmidt. A row that degenerates (norm below 1e-8 after
 * projection -- vanishingly unlikely) falls back to the matching unit vector,
 * re-orthogonalised the same way. */
static void fm_powell_rotated_basis(double* direc, size_t n, uint64_t* state) {
    for (size_t r = 0; r < n; r++) {
        double* row = &direc[r * n];
        for (int attempt = 0; attempt < 2; attempt++) {
            for (size_t i = 0; i < n; i++) {
                if (attempt == 0) {
                    *state = *state * 6364136223846793005ULL + 1442695040888963407ULL;
                    row[i] = (double)(*state >> 11) * (2.0 / 9007199254740992.0) - 1.0;
                } else {
                    row[i] = (i == r) ? 1.0 : 0.0;
                }
            }
            for (size_t q = 0; q < r; q++) {
                const double* prev = &direc[q * n];
                double dp = 0.0;
                for (size_t i = 0; i < n; i++) dp += row[i] * prev[i];
                for (size_t i = 0; i < n; i++) row[i] -= dp * prev[i];
            }
            double nrm = 0.0;
            for (size_t i = 0; i < n; i++) nrm += row[i] * row[i];
            nrm = sqrt(nrm);
            if (nrm > 1e-8) {
                for (size_t i = 0; i < n; i++) row[i] /= nrm;
                break;
            }
        }
    }
}

bool fm_run_powell(Expr* f, Expr** vars, size_t n,
                          FmVarBind* binds, Expr** g_exprs,
                          double* x, /* in/out */
                          const FmGenCon* gens, size_t ngens, double mu,
                          const FmBox* boxes,
                          const FmOpts* opts,
                          double* fx_out) {
    (void)vars; (void)g_exprs; (void)gens; (void)ngens; (void)mu;

    /* n == 1 degenerates to a single Brent line search along e_0; delegate
     * to the exact 1-D path (identical result, cheaper) rather than run the
     * full direction-set machinery over one coordinate. */
    if (n == 1) {
        if (boxes) fm_project_box(x, 1, boxes);
        double a, b, c;
        const FmBox* box1 = boxes ? &boxes[0] : NULL;
        if (box1 && box1->has_lo && box1->has_hi) {
            a = box1->lo; c = box1->hi; b = 0.5 * (a + c);
            if (x[0] > a && x[0] < c) b = x[0];
        } else if (!fm_bracket(f, binds, opts, x[0], box1, &a, &b, &c)) {
            fm_warn(g_fm_name, "nlnum", "bracket-finding failed");
            return false;
        }
        double xm, fmv;
        bool ok1 = fm_brent_min(f, binds, opts, a, b, c, box1, &xm, &fmv);
        if (ok1) { x[0] = xm; *fx_out = fmv; }
        return ok1;
    }

    double* direc   = (double*)calloc(n * n, sizeof(double));
    double* x_start = (double*)malloc(sizeof(double) * n);
    double* x_extra = (double*)malloc(sizeof(double) * n);
    double* d_avg   = (double*)malloc(sizeof(double) * n);
    double* xtmp    = (double*)malloc(sizeof(double) * n);
    bool ok = false;
    if (!direc || !x_start || !x_extra || !d_avg || !xtmp) goto cleanup;

    for (size_t i = 0; i < n; i++) direc[i*n + i] = 1.0;
    if (boxes) fm_project_box(x, n, boxes);

    double f_cur;
    if (!fm_eval_scalar(f, binds, x, n, opts, &f_cur)) {
        fm_warn(g_fm_name, "nlnum", "objective evaluation failed at start point");
        goto cleanup;
    }

    double ftol     = pow(10.0, -opts->acc_goal_digits);
    double tol_prec = pow(10.0, -opts->prec_goal_digits);

    /* Restart-on-stall (the escape Brent's PRAXIS uses): when a cycle makes no
     * progress the direction set is replaced by a fresh ROTATED orthonormal
     * basis and one more cycle is run; only a cycle that also fails in the new
     * basis is accepted as convergence. On a smooth objective this costs one
     * confirming sweep. On a non-smooth one it is what lets the method leave a
     * kink: at a corner of Max[|x-a|, |y|] or of a sum of |.| terms every
     * axis-aligned direction is flat or uphill (the descent cone is bounded by
     * the axes), so the plain method stopped where it started, while a basis
     * rotated by a generic angle has a +/- ray strictly inside that cone. The
     * rotation is deterministic (fixed-seed LCG + Gram-Schmidt), so the solver
     * stays reproducible. */
    const int max_restarts = 10 + 2 * (int)n;
    int restarts = 0;
    bool just_restarted = false;
    bool converged = false;
    uint64_t rot_state = 0x9E3779B97F4A7C15ULL;

    for (int64_t k = 0; k < opts->max_iter; k++) {
        for (size_t i = 0; i < n; i++) x_start[i] = x[i];
        double f_start = f_cur;
        double delta = 0.0;
        size_t ibig = 0;

        /* One sweep of n line minimisations over the current direction set. */
        for (size_t i = 0; i < n; i++) {
            double f_before = f_cur;
            double tstep;
            fm_powell_line_min(f, binds, n, x, &direc[i*n], boxes, opts,
                               xtmp, &f_cur, &tstep);
            double dec = f_before - f_cur;
            if (dec > delta) { delta = dec; ibig = i; }
        }

        /* Convergence: relative function decrease over a full cycle (scipy's
         * Powell test), or a PrecisionGoal step-size floor. */
        bool stalled =
            2.0 * (f_start - f_cur) <= ftol * (fabs(f_start) + fabs(f_cur)) + 1e-20;
        if (!stalled) {
            double max_step = 0.0, max_x = 0.0;
            for (size_t i = 0; i < n; i++) {
                double ds = fabs(x[i] - x_start[i]);
                if (ds > max_step) max_step = ds;
                if (fabs(x[i]) > max_x) max_x = fabs(x[i]);
            }
            stalled = (max_step < tol_prec * (max_x + 1e-300));
        }
        if (stalled) {
            if (just_restarted || restarts >= max_restarts) {
                converged = true; break;
            }
            fm_powell_rotated_basis(direc, n, &rot_state);
            restarts++;
            just_restarted = true;
            fm_fire_monitor(opts->step_monitor);
            continue;
        }
        just_restarted = false;

        /* Averaged direction d_avg = x - x_start and extrapolated point
         * x_e = 2x - x_start (== x + d_avg). */
        for (size_t i = 0; i < n; i++) {
            d_avg[i]   = x[i] - x_start[i];
            x_extra[i] = 2.0 * x[i] - x_start[i];
        }
        if (boxes) fm_project_box(x_extra, n, boxes);
        double f_extra;
        if (!fm_eval_scalar(f, binds, x_extra, n, opts, &f_extra)) {
            /* Non-finite extrapolate -> keep the direction set, continue. */
            fm_fire_monitor(opts->step_monitor);
            continue;
        }

        /* Powell's replace-direction test (Numerical Recipes / scipy form). */
        if (f_start > f_extra) {
            double s1 = f_start - f_cur - delta;
            double s2 = f_start - f_extra;
            double t = 2.0 * (f_start + f_extra - 2.0 * f_cur) * s1 * s1
                     - delta * s2 * s2;
            if (t < 0.0) {
                double tstep;
                bool moved = fm_powell_line_min(f, binds, n, x, d_avg, boxes,
                                                opts, xtmp, &f_cur, &tstep);
                /* Linear-dependence guard: rotate in only a non-zero step. */
                if (moved && tstep != 0.0) {
                    for (size_t i = 0; i < n; i++) {
                        direc[ibig*n + i]  = direc[(n-1)*n + i];
                        direc[(n-1)*n + i] = tstep * d_avg[i];
                    }
                }
            }
        }
        fm_fire_monitor(opts->step_monitor);
    }
    if (!converged) fm_warn_maxit(opts);

    *fx_out = f_cur;
    ok = true;
cleanup:
    free(direc); free(x_start); free(x_extra); free(d_avg); free(xtmp);
    return ok;
}

#ifdef USE_MPFR
/* ------------------------------------------------------------------ *
 *  Powell / principal axis at WorkingPrecision (MPFR)                  *
 * ------------------------------------------------------------------ *
 * fm_run_powell at the working precision, sweep for sweep: the same
 * direction set, line bracket (unit first step, strict descent), Brent line
 * minimiser (fm_brent_core_mpfr, the 1-D method's MPFR Brent with the
 * bracket-width test alone), replace-direction test and rotated-basis
 * restarts.  The search compares values of f only, which locate a minimiser
 * whose value is not 0 to half the working digits; the final
 * fm_polish_min_mpfr resolves it to the working precision on the gradient --
 * the symbolic one when the driver could form it, else differences of f --
 * holding any coordinate the search left on a bound.  One variable is the
 * driver's MPFR Brent path. */

typedef struct {
    Expr* f; FmVarBind* binds; size_t n; const FmOpts* opts;
    mpfr_t* p; mpfr_t* d; mpfr_t* xt; mpfr_t tmp;
} FmPowLineMpfr;

/* phi(t) = f(p + t d) */
static bool fm_powell_phi_mpfr(void* ctx, const mpfr_t t, mpfr_t out) {
    FmPowLineMpfr* L = (FmPowLineMpfr*)ctx;
    for (size_t i = 0; i < L->n; i++) {
        mpfr_mul(L->tmp, t, L->d[i], MPFR_RNDN);
        mpfr_add(L->xt[i], L->p[i], L->tmp, MPFR_RNDN);
    }
    return fm_eval_at_mpfr(L->f, L->binds, L->xt, L->n, L->opts, out);
}

/* c = b + 1.618 (b - a) */
static void fm_powell_golden_step(mpfr_t c, const mpfr_t a, const mpfr_t b) {
    mpfr_sub(c, b, a, MPFR_RNDN);
    mpfr_mul_d(c, c, 1.618, MPFR_RNDN);
    mpfr_add(c, b, c, MPFR_RNDN);
}

/* fm_bracket_line at the working precision: a < b < c (after ordering) in
 * [t_lo, t_hi] (either may be infinite). */
static bool fm_bracket_line_mpfr(FmPowLineMpfr* L, const mpfr_t t_lo, const mpfr_t t_hi,
                                 mpfr_t a, mpfr_t b, mpfr_t c) {
    long bits = L->opts->wp_bits;
    mpfr_t fa, fb, fc;
    mpfr_inits2(bits, fa, fb, fc, (mpfr_ptr)0);
    bool ok = false;
    mpfr_set_zero(a, +1);
    if (!fm_powell_phi_mpfr(L, a, fa)) goto done;
    mpfr_set_ui(b, 1, MPFR_RNDN);
    if (mpfr_cmp(b, t_hi) > 0) { mpfr_add(b, a, t_hi, MPFR_RNDN); mpfr_div_2ui(b, b, 1, MPFR_RNDN); }
    if (mpfr_cmp(b, t_lo) < 0) { mpfr_add(b, a, t_lo, MPFR_RNDN); mpfr_div_2ui(b, b, 1, MPFR_RNDN); }
    if (!fm_powell_phi_mpfr(L, b, fb)) goto done;
    if (mpfr_cmp(fb, fa) > 0) { mpfr_swap(a, b); mpfr_swap(fa, fb); }
    fm_powell_golden_step(c, a, b);
    if (mpfr_cmp(c, t_hi) > 0) mpfr_set(c, t_hi, MPFR_RNDN);
    if (mpfr_cmp(c, t_lo) < 0) mpfr_set(c, t_lo, MPFR_RNDN);
    if (!fm_powell_phi_mpfr(L, c, fc)) goto done;
    /* strict <, as fm_bracket_line (a flat direction stops the growth) */
    for (int k = 0; k < 100 && mpfr_cmp(fc, fb) < 0; k++) {
        mpfr_swap(a, b); mpfr_swap(fa, fb);            /* a = b */
        mpfr_set(b, c, MPFR_RNDN); mpfr_set(fb, fc, MPFR_RNDN);
        fm_powell_golden_step(c, a, b);
        if (mpfr_cmp(c, t_hi) >= 0) {
            mpfr_set(c, t_hi, MPFR_RNDN);
            if (!fm_powell_phi_mpfr(L, c, fc)) goto done;
            break;
        }
        if (mpfr_cmp(c, t_lo) <= 0) {
            mpfr_set(c, t_lo, MPFR_RNDN);
            if (!fm_powell_phi_mpfr(L, c, fc)) goto done;
            break;
        }
        if (!fm_powell_phi_mpfr(L, c, fc)) goto done;
    }
    if (mpfr_cmp(a, c) > 0) mpfr_swap(a, c);
    ok = true;
done:
    mpfr_clears(fa, fb, fc, (mpfr_ptr)0);
    return ok;
}

/* fm_powell_line_min at the working precision: minimise along d from p
 * within the box; on a strict decrease advance p (a coordinate the step left
 * within rounding of a bound is put on it), update f_cur and t_star. */
static bool fm_powell_line_min_mpfr(FmPowLineMpfr* L, const FmBox* boxes,
                                    mpfr_t f_cur, mpfr_t t_star) {
    size_t n = L->n;
    long bits = L->opts->wp_bits;
    long p = numeric_width_precision_bits(bits);
    mpfr_t* pp = L->p;
    mpfr_t* d = L->d;
    mpfr_t t_lo, t_hi, tl, tu, bnd, ta, tb, tc, tmin, fmin, w;
    mpfr_inits2(bits, t_lo, t_hi, tl, tu, bnd, ta, tb, tc, tmin, fmin, w, (mpfr_ptr)0);
    bool moved = false;
    mpfr_set_zero(t_star, +1);
    fm_mpfr_norm2(w, d, n);
    if (mpfr_zero_p(w) || !mpfr_number_p(w)) goto done;
    mpfr_set_inf(t_lo, -1);
    mpfr_set_inf(t_hi, +1);
    if (boxes) {
        for (size_t i = 0; i < n; i++) {
            if (mpfr_zero_p(d[i])) continue;           /* component fixed */
            bool pos = mpfr_sgn(d[i]) > 0;
            const bool has_l = pos ? boxes[i].has_lo : boxes[i].has_hi;
            const bool has_u = pos ? boxes[i].has_hi : boxes[i].has_lo;
            if (has_l) {
                fm_box_bound_mpfr(&boxes[i], !pos, bnd);
                mpfr_sub(tl, bnd, pp[i], MPFR_RNDN);
                mpfr_div(tl, tl, d[i], MPFR_RNDN);
                if (mpfr_cmp(tl, t_lo) > 0) mpfr_set(t_lo, tl, MPFR_RNDN);
            }
            if (has_u) {
                fm_box_bound_mpfr(&boxes[i], pos, bnd);
                mpfr_sub(tu, bnd, pp[i], MPFR_RNDN);
                mpfr_div(tu, tu, d[i], MPFR_RNDN);
                if (mpfr_cmp(tu, t_hi) < 0) mpfr_set(t_hi, tu, MPFR_RNDN);
            }
        }
        /* pinned in a corner along d */
        mpfr_sub(w, t_hi, t_lo, MPFR_RNDN);
        mpfr_set_ui(tl, 1, MPFR_RNDN);
        mpfr_mul_2si(tl, tl, -(p - 4), MPFR_RNDN);
        if (mpfr_cmp(w, tl) < 0) goto done;
    }
    if (!fm_bracket_line_mpfr(L, t_lo, t_hi, ta, tb, tc)) goto done;
    if (!fm_brent_core_mpfr(fm_powell_phi_mpfr, L, L->opts, ta, tb, tc,
                            mpfr_inf_p(t_lo) ? NULL : t_lo,
                            mpfr_inf_p(t_hi) ? NULL : t_hi, true, tmin, fmin))
        goto done;
    if (mpfr_cmp(fmin, f_cur) < 0) {
        bool snapped = false;
        for (size_t i = 0; i < n; i++) {          /* xt: the point found */
            mpfr_mul(w, tmin, d[i], MPFR_RNDN);
            mpfr_add(L->xt[i], pp[i], w, MPFR_RNDN);
            mpfr_set(pp[i], L->xt[i], MPFR_RNDN);
        }
        if (boxes) {
            fm_project_box_mpfr(pp, n, boxes);
            for (size_t i = 0; i < n; i++)
                for (int side = 0; side < 2; side++) {
                    bool upper = side == 1;
                    if (upper ? !boxes[i].has_hi : !boxes[i].has_lo) continue;
                    fm_box_bound_mpfr(&boxes[i], upper, bnd);
                    if (mpfr_equal_p(pp[i], bnd)) continue;
                    mpfr_sub(w, pp[i], bnd, MPFR_RNDN);
                    mpfr_abs(tl, bnd, MPFR_RNDN);
                    mpfr_add_ui(tl, tl, 1, MPFR_RNDN);
                    mpfr_mul_2si(tl, tl, -(p - 8), MPFR_RNDN);
                    if (mpfr_cmpabs(w, tl) <= 0) { mpfr_set(pp[i], bnd, MPFR_RNDN); snapped = true; }
                }
        }
        if (snapped) {
            mpfr_set(w, fmin, MPFR_RNDN);
            /* the bound itself does not evaluate: keep the point found */
            if (!fm_eval_at_mpfr(L->f, L->binds, pp, n, L->opts, fmin)) {
                for (size_t i = 0; i < n; i++) mpfr_set(pp[i], L->xt[i], MPFR_RNDN);
                mpfr_set(fmin, w, MPFR_RNDN);
            }
        }
        mpfr_set(f_cur, fmin, MPFR_RNDN);
        mpfr_set(t_star, tmin, MPFR_RNDN);
        moved = true;
    }
done:
    mpfr_clears(t_lo, t_hi, tl, tu, bnd, ta, tb, tc, tmin, fmin, w, (mpfr_ptr)0);
    return moved;
}

bool fm_run_powell_mpfr(Expr* f, size_t n, FmVarBind* binds, Expr** g_exprs,
                        mpfr_t* x, const FmBox* boxes, const FmOpts* opts, mpfr_t fx_out) {
    long bits = opts->wp_bits;
    long p = numeric_width_precision_bits(bits);
    mpfr_t* direc   = fm_mpfr_array(n * n, bits);
    mpfr_t* x_start = fm_mpfr_array(n, bits);
    mpfr_t* x_extra = fm_mpfr_array(n, bits);
    mpfr_t* d_avg   = fm_mpfr_array(n, bits);
    mpfr_t* xt      = fm_mpfr_array(n, bits);
    double* rot     = (double*)malloc(sizeof(double) * (n > 0 ? n * n : 1));
    mpfr_t f_cur, f_start, f_extra, delta, dec, f_before, tstep, ftol, tol_prec,
           tiny, s1, s2, t, tmp, max_step, max_x;
    mpfr_inits2(bits, f_cur, f_start, f_extra, delta, dec, f_before, tstep, ftol,
                tol_prec, tiny, s1, s2, t, tmp, max_step, max_x, (mpfr_ptr)0);
    FmPowLineMpfr L;
    L.f = f; L.binds = binds; L.n = n; L.opts = opts; L.p = x; L.d = NULL; L.xt = xt;
    mpfr_init2(L.tmp, bits);
    bool ok = false, converged = false;
    if (!rot) goto cleanup;
    for (size_t i = 0; i < n * n; i++) mpfr_set_zero(direc[i], +1);
    for (size_t i = 0; i < n; i++) mpfr_set_ui(direc[i * n + i], 1, MPFR_RNDN);
    if (boxes) fm_project_box_mpfr(x, n, boxes);
    if (!fm_eval_at_mpfr(f, binds, x, n, opts, f_cur)) {
        fm_warn(g_fm_name, "nlnum", "objective evaluation failed at start point");
        goto cleanup;
    }
    fm_tol_from_digits(ftol, opts->acc_goal_digits);
    fm_tol_from_digits(tol_prec, opts->prec_goal_digits);
    mpfr_set_ui(tiny, 1, MPFR_RNDN);
    mpfr_mul_2si(tiny, tiny, -(p + 16), MPFR_RNDN);    /* the machine method's 1e-20 */

    /* restart-on-stall in a rotated basis, as fm_run_powell */
    const int max_restarts = 10 + 2 * (int)n;
    int restarts = 0;
    bool just_restarted = false;
    uint64_t rot_state = UINT64_C(0x9E3779B97F4A7C15);

    for (int64_t k = 0; k < opts->max_iter; k++) {
        for (size_t i = 0; i < n; i++) mpfr_set(x_start[i], x[i], MPFR_RNDN);
        mpfr_set(f_start, f_cur, MPFR_RNDN);
        mpfr_set_zero(delta, +1);
        size_t ibig = 0;
        for (size_t i = 0; i < n; i++) {
            mpfr_set(f_before, f_cur, MPFR_RNDN);
            L.d = &direc[i * n];
            fm_powell_line_min_mpfr(&L, boxes, f_cur, tstep);
            mpfr_sub(dec, f_before, f_cur, MPFR_RNDN);
            if (mpfr_cmp(dec, delta) > 0) { mpfr_set(delta, dec, MPFR_RNDN); ibig = i; }
        }
        /* 2 (f_start - f_cur) <= ftol (|f_start| + |f_cur|) + tiny */
        mpfr_sub(s1, f_start, f_cur, MPFR_RNDN);
        mpfr_mul_2ui(s1, s1, 1, MPFR_RNDN);
        mpfr_abs(s2, f_start, MPFR_RNDN);
        mpfr_abs(tmp, f_cur, MPFR_RNDN);
        mpfr_add(s2, s2, tmp, MPFR_RNDN);
        mpfr_mul(s2, s2, ftol, MPFR_RNDN);
        mpfr_add(s2, s2, tiny, MPFR_RNDN);
        bool stalled = mpfr_cmp(s1, s2) <= 0;
        if (!stalled) {
            mpfr_set_zero(max_step, +1);
            mpfr_set_zero(max_x, +1);
            for (size_t i = 0; i < n; i++) {
                mpfr_sub(tmp, x[i], x_start[i], MPFR_RNDN); mpfr_abs(tmp, tmp, MPFR_RNDN);
                if (mpfr_cmp(tmp, max_step) > 0) mpfr_set(max_step, tmp, MPFR_RNDN);
                mpfr_abs(tmp, x[i], MPFR_RNDN);
                if (mpfr_cmp(tmp, max_x) > 0) mpfr_set(max_x, tmp, MPFR_RNDN);
            }
            mpfr_mul(tmp, tol_prec, max_x, MPFR_RNDN);
            stalled = mpfr_cmp(max_step, tmp) < 0;
        }
        if (stalled) {
            if (just_restarted || restarts >= max_restarts) { converged = true; break; }
            fm_powell_rotated_basis(rot, n, &rot_state);
            for (size_t i = 0; i < n * n; i++) mpfr_set_d(direc[i], rot[i], MPFR_RNDN);
            restarts++;
            just_restarted = true;
            fm_fire_monitor(opts->step_monitor);
            continue;
        }
        just_restarted = false;
        for (size_t i = 0; i < n; i++) {
            mpfr_sub(d_avg[i], x[i], x_start[i], MPFR_RNDN);
            mpfr_add(x_extra[i], x[i], d_avg[i], MPFR_RNDN);
        }
        if (boxes) fm_project_box_mpfr(x_extra, n, boxes);
        if (!fm_eval_at_mpfr(f, binds, x_extra, n, opts, f_extra)) {
            fm_fire_monitor(opts->step_monitor);
            continue;
        }
        if (mpfr_cmp(f_start, f_extra) > 0) {
            /* t = 2 (f_start + f_extra - 2 f_cur) s1^2 - delta s2^2,
             * s1 = f_start - f_cur - delta, s2 = f_start - f_extra */
            mpfr_sub(s1, f_start, f_cur, MPFR_RNDN);
            mpfr_sub(s1, s1, delta, MPFR_RNDN);
            mpfr_sub(s2, f_start, f_extra, MPFR_RNDN);
            mpfr_add(t, f_start, f_extra, MPFR_RNDN);
            mpfr_mul_2ui(tmp, f_cur, 1, MPFR_RNDN);
            mpfr_sub(t, t, tmp, MPFR_RNDN);
            mpfr_mul_2ui(t, t, 1, MPFR_RNDN);
            mpfr_sqr(s1, s1, MPFR_RNDN);
            mpfr_mul(t, t, s1, MPFR_RNDN);
            mpfr_sqr(s2, s2, MPFR_RNDN);
            mpfr_mul(s2, s2, delta, MPFR_RNDN);
            mpfr_sub(t, t, s2, MPFR_RNDN);
            if (mpfr_sgn(t) < 0) {
                L.d = d_avg;
                bool moved = fm_powell_line_min_mpfr(&L, boxes, f_cur, tstep);
                if (moved && !mpfr_zero_p(tstep)) {
                    for (size_t i = 0; i < n; i++) {
                        mpfr_set(direc[ibig * n + i], direc[(n - 1) * n + i], MPFR_RNDN);
                        mpfr_mul(direc[(n - 1) * n + i], tstep, d_avg[i], MPFR_RNDN);
                    }
                }
            }
        }
        fm_fire_monitor(opts->step_monitor);
    }
    if (!converged) fm_warn_maxit(opts);
    else (void)fm_polish_min_mpfr(f, binds, g_exprs, NULL, n, opts, boxes, x, f_cur);
    mpfr_set(fx_out, f_cur, MPFR_RNDN);
    ok = true;
cleanup:
    fm_mpfr_array_free(direc, n * n); fm_mpfr_array_free(x_start, n);
    fm_mpfr_array_free(x_extra, n); fm_mpfr_array_free(d_avg, n);
    fm_mpfr_array_free(xt, n);
    free(rot);
    mpfr_clear(L.tmp);
    mpfr_clears(f_cur, f_start, f_extra, delta, dec, f_before, tstep, ftol, tol_prec,
                tiny, s1, s2, t, tmp, max_step, max_x, (mpfr_ptr)0);
    return ok;
}
#endif /* USE_MPFR */
