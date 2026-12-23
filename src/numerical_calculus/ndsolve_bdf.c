/* Mathilda — NDSolve "BDF" and "NDF": variable-order (1-5) backward
 * differentiation, quasi-constant step size (Shampine & Reichelt's ode15s
 * design, as in scipy's BDF).
 *
 * The history is the array of backward differences D[0..q+2] of the solution
 * on an equally spaced grid of step h.  A step-size change re-interpolates
 * the differences onto the new grid (the R U transform), so the coefficients
 * stay the fixed-step ones and the method keeps the fixed-step BDF stability.
 *
 *   predictor  y_p = sum_{j<=q} D_j
 *   corrector  c f(t+h, y_p + d) - psi - d = 0,   c = h / alpha_q,
 *              psi = sum_{j=1..q} gamma_j D_j / alpha_q
 *   error      error_const_q * d
 *
 * with gamma_j = sum_{i<=j} 1/i, alpha_q = (1 - kappa_q) gamma_q and the NDF
 * kappa = (0, -0.1850, -1/9, -0.0823, -0.0415) when "NDF" -> True (pure BDF,
 * kappa = 0, otherwise, as the reference and CVODE).  The corrector is a
 * modified Newton iteration on (I - c J), at most 4 iterations with the
 * convergence-rate test; the Jacobian is reused until Newton fails with it,
 * and the LU until h or q changes.  Order and step are reconsidered after
 * q + 1 steps at a constant step, from the error estimates at orders q-1, q,
 * q+1 (the last from D[q+2]). */
#include "ndsolve_stiff.h"
#include <math.h>
#include <float.h>
#include <string.h>
#include <stdlib.h>

#define BDF_MAXORD 5
#define BDF_NEWTON_MAXITER 4
#define BDF_MIN_FACTOR 0.2
#define BDF_MAX_FACTOR 10.0

typedef struct {
    NdsEngine base;
    size_t d;
    bool ndf;
    int maxorder;
    int order;
    int n_equal;
    double h_abs;
    double* D;               /* (BDF_MAXORD + 3) rows of d */
    double kappa[BDF_MAXORD + 2], gamma[BDF_MAXORD + 2], alpha[BDF_MAXORD + 2], econst[BDF_MAXORD + 2];
    NdsLu lu;
    bool lu_ok;
    bool current_jac;
    double newton_tol;
    double *ypred, *psi, *dd, *ynew, *scale, *fv, *dy, *err, *tmpD;
    /* dense output of the last step: D, h, order at the end of the step */
    double dense_h;
    int dense_order;
} BdfEngine;

#define DROW(E, j) (&(E)->D[(size_t)(j) * (E)->d])

/* R(order, factor) as in scipy: cumulative product of M, M[0][*] = 1,
 * M[i][j] = (i - 1 - factor j) / i. */
static void compute_R(int order, double factor, double* R /* (order+1)^2 */) {
    int n = order + 1;
    for (int j = 0; j < n; j++) R[j] = 1.0;
    for (int i = 1; i < n; i++)
        for (int j = 0; j < n; j++) {
            double m = (j == 0) ? 0.0 : ((double)i - 1.0 - factor * (double)j) / (double)i;
            R[i * n + j] = R[(i - 1) * n + j] * m;
        }
}

static void change_D(BdfEngine* E, int order, double factor) {
    int n = order + 1;
    double R[(BDF_MAXORD + 1) * (BDF_MAXORD + 1)], U[(BDF_MAXORD + 1) * (BDF_MAXORD + 1)];
    double RU[(BDF_MAXORD + 1) * (BDF_MAXORD + 1)];
    compute_R(order, factor, R);
    compute_R(order, 1.0, U);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++) s += R[i * n + k] * U[k * n + j];
            RU[i * n + j] = s;
        }
    /* D[:n] = RU^T D[:n] */
    size_t d = E->d;
    for (size_t c = 0; c < d; c++) {
        double col[BDF_MAXORD + 1];
        for (int k = 0; k < n; k++) col[k] = E->D[(size_t)k * d + c];
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++) s += RU[k * n + j] * col[k];
            E->D[(size_t)j * d + c] = s;
        }
    }
}

static double wnorm(const double* x, const double* scale, size_t d) {
    double s = 0.0;
    for (size_t i = 0; i < d; i++) { double v = x[i] / scale[i]; s += v * v; }
    return sqrt(s / (double)d);
}

static void bdf_restart(NdsEngine* E_, NdsCtx* C, double h) {
    BdfEngine* E = (BdfEngine*)E_;
    size_t d = E->d;
    if (h <= 0.0) h = nds_initial_step(C, 1);
    if (C->hmax > 0.0 && h > C->hmax) h = C->hmax;
    E->h_abs = h;
    E->order = 1;
    E->n_equal = 0;
    memset(E->D, 0, sizeof(double) * (size_t)(BDF_MAXORD + 3) * d);
    memcpy(DROW(E, 0), C->y, sizeof(double) * d);
    for (size_t i = 0; i < d; i++) DROW(E, 1)[i] = C->f[i] * h * C->dir;
    E->lu_ok = false;
    E->current_jac = nds_jac_eval(C->jac, C->P, C->t, C->y, C->f);
    E->dense_h = h * C->dir; E->dense_order = 1;
}

/* Newton on the corrector; returns convergence, the iterations and d. */
static bool solve_bdf_system(BdfEngine* E, NdsCtx* C, double tn, double c, int* nit) {
    size_t d = E->d;
    double* y = E->ynew;
    memcpy(y, E->ypred, sizeof(double) * d);
    memset(E->dd, 0, sizeof(double) * d);
    double dyn_old = -1.0;
    bool conv = false;
    int k;
    for (k = 0; k < BDF_NEWTON_MAXITER; k++) {
        nds_stats.nnewton++;
        if (!nds_f(C, tn, y, E->fv)) break;
        /* (I - cJ) dy = c f - psi - d   <=>   (1/c I - J) dy = (c f - psi - d) / c */
        for (size_t i = 0; i < d; i++) E->dy[i] = (c * E->fv[i] - E->psi[i] - E->dd[i]) / c;
        nds_lu_solve(&E->lu, E->dy);
        double dyn = wnorm(E->dy, E->scale, d);
        if (!(dyn == dyn)) break;
        double rate = dyn_old >= 0.0 ? (dyn_old > 0.0 ? dyn / dyn_old : 0.0) : -1.0;
        if (rate >= 0.0 && (rate >= 1.0 || pow(rate, (double)(BDF_NEWTON_MAXITER - k)) / (1.0 - rate) * dyn > E->newton_tol))
            break;
        for (size_t i = 0; i < d; i++) { y[i] += E->dy[i]; E->dd[i] += E->dy[i]; }
        if (dyn == 0.0 || (rate >= 0.0 && rate / (1.0 - rate) * dyn < E->newton_tol)) { conv = true; break; }
        dyn_old = dyn;
    }
    *nit = k + 1;
    return conv;
}

static NdStatus bdf_step(NdsEngine* E_, NdsCtx* C) {
    BdfEngine* E = (BdfEngine*)E_;
    size_t d = E->d;
    double t = C->t;
    int order = E->order;
    if (C->hmax > 0.0 && E->h_abs > C->hmax) {
        change_D(E, order, C->hmax / E->h_abs);
        E->n_equal = 0; E->h_abs = C->hmax; E->lu_ok = false;
    }
    double hmin = nds_hmin(C, t);
    if (E->h_abs < hmin) {
        change_D(E, order, hmin / E->h_abs);
        E->n_equal = 0; E->h_abs = hmin; E->lu_ok = false;
    }
    double safety = 0.9, errn = 0.0;
    int nit = 0;
    double tn = t, h = 0.0;
    bool last = false;
    for (;;) {
        if (E->h_abs < hmin * 0.999) return ND_ERR_STEPSIZE;
        h = E->h_abs * C->dir;
        tn = t + h;
        last = false;
        if (C->dir * (tn - C->t_end) >= 0.0) {
            double nh = fabs(C->t_end - t);
            change_D(E, order, nh / E->h_abs);
            E->n_equal = 0; E->lu_ok = false;
            E->h_abs = nh; h = C->t_end - t; tn = C->t_end; last = true;
        }
        /* predictor and scale */
        for (size_t i = 0; i < d; i++) {
            double s = 0.0;
            for (int j = 0; j <= order; j++) s += DROW(E, j)[i];
            E->ypred[i] = s;
            E->scale[i] = C->tol.atol + C->tol.rtol * fabs(s);
            if (E->scale[i] <= 0.0) E->scale[i] = 1e-300;
        }
        for (size_t i = 0; i < d; i++) {
            double s = 0.0;
            for (int j = 1; j <= order; j++) s += DROW(E, j)[i] * E->gamma[j];
            E->psi[i] = s / E->alpha[order];
        }
        double c = h / E->alpha[order];
        bool conv = false;
        for (;;) {
            if (!E->lu_ok) {
                if (!nds_lu_factor(&E->lu, C->jac, 1.0 / c, 0.0)) {
                    if (!E->current_jac && nds_jac_eval(C->jac, C->P, tn, E->ypred, NULL)) { E->current_jac = true; continue; }
                    break;
                }
                E->lu_ok = true;
            }
            conv = solve_bdf_system(E, C, tn, c, &nit);
            if (conv || E->current_jac) break;
            if (!nds_jac_eval(C->jac, C->P, tn, E->ypred, NULL)) break;
            E->current_jac = true; E->lu_ok = false;
        }
        if (!conv) {
            nds_stats.rejects++;
            change_D(E, order, 0.5);
            E->h_abs *= 0.5; E->n_equal = 0; E->lu_ok = false;
            continue;
        }
        safety = 0.9 * (2.0 * BDF_NEWTON_MAXITER + 1.0) / (2.0 * BDF_NEWTON_MAXITER + nit);
        for (size_t i = 0; i < d; i++) {
            E->scale[i] = C->tol.atol + C->tol.rtol * fabs(E->ynew[i]);
            if (E->scale[i] <= 0.0) E->scale[i] = 1e-300;
            E->err[i] = E->econst[order] * E->dd[i];
        }
        errn = wnorm(E->err, E->scale, d);
        if (errn > 1.0) {
            nds_stats.rejects++;
            double factor = safety * pow(errn, -1.0 / (order + 1));
            if (factor < BDF_MIN_FACTOR) factor = BDF_MIN_FACTOR;
            change_D(E, order, factor);
            E->h_abs *= factor; E->n_equal = 0; E->lu_ok = false;
            continue;
        }
        break;
    }
    /* accepted */
    E->n_equal++;
    memcpy(C->y_old, C->y, sizeof(double) * d);
    memcpy(C->f_old, C->f, sizeof(double) * d);
    C->t_old = t;
    C->t = last ? C->t_end : tn;
    memcpy(C->y, E->ynew, sizeof(double) * d);
    /* f(t_new, y_new) from the converged corrector: c f = psi + d */
    {
        double c = h / E->alpha[order];
        for (size_t i = 0; i < d; i++) C->f[i] = (E->psi[i] + E->dd[i]) / c;
    }
    /* update the differences */
    for (size_t i = 0; i < d; i++) {
        DROW(E, order + 2)[i] = E->dd[i] - DROW(E, order + 1)[i];
        DROW(E, order + 1)[i] = E->dd[i];
    }
    for (int j = order; j >= 0; j--)
        for (size_t i = 0; i < d; i++) DROW(E, j)[i] += DROW(E, j + 1)[i];
    E->current_jac = false;
    E->dense_h = h; E->dense_order = order;
    if (E->n_equal < order + 1) return ND_OK;
    /* order and step selection */
    double em = HUGE_VAL, ep = HUGE_VAL;
    if (order > 1) {
        for (size_t i = 0; i < d; i++) E->err[i] = E->econst[order - 1] * DROW(E, order)[i];
        em = wnorm(E->err, E->scale, d);
    }
    if (order < E->maxorder) {
        for (size_t i = 0; i < d; i++) E->err[i] = E->econst[order + 1] * DROW(E, order + 2)[i];
        ep = wnorm(E->err, E->scale, d);
    }
    double norms[3] = { em, errn, ep };
    double best = -1.0; int bi = 1;
    for (int q = 0; q < 3; q++) {
        double f = (norms[q] == HUGE_VAL) ? 0.0
                 : (norms[q] <= 0.0 ? HUGE_VAL : pow(norms[q], -1.0 / (double)(order + q)));
        if (f > best) { best = f; bi = q; }
    }
    order += bi - 1;
    E->order = order;
    double factor = safety * best;
    if (factor > BDF_MAX_FACTOR) factor = BDF_MAX_FACTOR;
    E->h_abs *= factor;
    change_D(E, order, factor);
    E->n_equal = 0; E->lu_ok = false;
    return ND_OK;
}

static void bdf_dense(NdsEngine* E_, NdsCtx* C, double s, double* ys) {
    BdfEngine* E = (BdfEngine*)E_;
    size_t d = E->d;
    /* the interpolating polynomial in the current differences (on the grid
     * of the current step size, ending at C->t) */
    int q = E->order;
    double h = E->h_abs * C->dir;
    double p[BDF_MAXORD + 1];
    double acc = 1.0;
    for (int i = 0; i < q; i++) {
        double x = (s - (C->t - h * i)) / (h * (1 + i));
        acc *= x; p[i] = acc;
    }
    for (size_t k = 0; k < d; k++) {
        double v = DROW(E, 0)[k];
        for (int j = 1; j <= q; j++) v += DROW(E, j)[k] * p[j - 1];
        ys[k] = v;
    }
}

static double bdf_hnext(NdsEngine* E_) { return ((BdfEngine*)E_)->h_abs; }

static void bdf_destroy(NdsEngine* E_) {
    BdfEngine* E = (BdfEngine*)E_;
    nds_lu_free(&E->lu);
    free(E->D); free(E->ypred); free(E->psi); free(E->dd); free(E->ynew);
    free(E->scale); free(E->fv); free(E->dy); free(E->err); free(E->tmpD);
    free(E);
}

NdsEngine* nds_bdf_create(NdsCtx* C, bool ndf, int maxorder) {
    BdfEngine* E = calloc(1, sizeof(*E));
    if (!E) return NULL;
    E->base.name = ndf ? "NDF" : "BDF";
    E->base.restart = bdf_restart;
    E->base.step = bdf_step;
    E->base.dense = bdf_dense;
    E->base.hnext = bdf_hnext;
    E->base.stiffness = NULL;
    E->base.destroy = bdf_destroy;
    size_t d = C->d;
    E->d = d; E->ndf = ndf; E->maxorder = maxorder < 1 ? 1 : (maxorder > BDF_MAXORD ? BDF_MAXORD : maxorder);
    static const double KAPPA_NDF[BDF_MAXORD + 2] = { 0.0, -0.1850, -1.0 / 9.0, -0.0823, -0.0415, 0.0, 0.0 };
    E->gamma[0] = 0.0;
    for (int k = 0; k <= BDF_MAXORD + 1; k++) {
        E->kappa[k] = ndf ? KAPPA_NDF[k] : 0.0;
        if (k > 0) E->gamma[k] = E->gamma[k - 1] + 1.0 / k;
        E->alpha[k] = (1.0 - E->kappa[k]) * E->gamma[k];
        E->econst[k] = E->kappa[k] * E->gamma[k] + 1.0 / (k + 1);
    }
    E->D = calloc((size_t)(BDF_MAXORD + 3) * d, sizeof(double));
    E->ypred = malloc(sizeof(double) * d); E->psi = malloc(sizeof(double) * d);
    E->dd = malloc(sizeof(double) * d); E->ynew = malloc(sizeof(double) * d);
    E->scale = malloc(sizeof(double) * d); E->fv = malloc(sizeof(double) * d);
    E->dy = malloc(sizeof(double) * d); E->err = malloc(sizeof(double) * d);
    if (!E->D || !E->ypred || !E->psi || !E->dd || !E->ynew || !E->scale || !E->fv || !E->dy || !E->err) {
        bdf_destroy(&E->base); return NULL;
    }
    nds_lu_init(&E->lu, d, false);
    double rtol = C->tol.rtol > 1e-15 ? C->tol.rtol : 1e-15;
    E->newton_tol = fmax(10.0 * DBL_EPSILON / rtol, fmin(0.03, sqrt(rtol)));
    return &E->base;
}
