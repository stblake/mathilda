/* Mathilda — NDSolve linearly implicit methods and their extrapolation:
 * "LinearlyImplicitEuler", "LinearlyImplicitMidpoint",
 * "LinearlyImplicitModifiedMidpoint", and Method -> {"Extrapolation",
 * Method -> one of these} (Deuflhard; Hairer & Wanner's SEULEX and SODEX).
 *
 * No Newton iteration: each substep solves one linear system with the
 * iteration matrix I - h_j J, J evaluated once per (big) step.
 *
 *   Euler (n substeps of hs = H/n):
 *       (I - hs J) D_i = hs f(y_i),  y_{i+1} = y_i + D_i.
 *     The result has an asymptotic expansion in powers of hs, so the
 *     Aitken-Neville tableau T_{j,k+1} = T_{j,k} + (T_{j,k} - T_{j-1,k}) /
 *     (n_j / n_{j-k} - 1) over the harmonic sequence 1, 2, 3, ... raises the
 *     order by one per column (SEULEX).
 *   Midpoint (Bader & Deuflhard, n even):
 *       (I - hs J) D_0 = hs f(y_0),  y_1 = y_0 + D_0,
 *       (I - hs J)(D_i - D_{i-1}) = 2 (hs f(y_i) - D_{i-1}),  y_{i+1} = y_i + D_i,
 *     and, for the modified (smoothed) rule, the final half step
 *       (I - hs J)(D_n - D_{n-1}) = hs f(y_n) - D_{n-1},  T = y_n + D_n.
 *     The expansion is in hs^2; the sequence is 2, 6, 10, 14, 22, 34, 50, ...
 *     (SODEX) and each column raises the order by two.
 *
 * The extrapolation controller is Hairer's (ODEX/SEULEX): the target column
 * k is chosen to minimise the work per unit step, with the convergence
 * monitor rejecting early when column k - 1 is too far from tolerance.  Alone
 * (no "Extrapolation") the base method runs at its own order with a
 * Richardson (step-doubling) error estimate.  A substep whose increments grow
 * (||D_1|| > ||D_0||: the linearisation is not contracting) fails the
 * stability test and halves the step (the reference's StabilityTest). */
#include "ndsolve_stiff.h"
#include <math.h>
#include <float.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

#define LI_KMAX 10

typedef struct {
    NdsEngine base;
    size_t d;
    int basek;            /* 0 Euler, 1 midpoint, 2 modified midpoint     */
    bool extrap;
    int kmax;             /* columns                                      */
    int k;                /* target column (1-based)                      */
    int nseq[LI_KMAX + 2];
    double cost[LI_KMAX + 2];
    double h;
    NdsLu lu;
    double lu_hs;
    double* T;            /* (kmax + 1) rows                              */
    double* S;            /* end-point slope estimates, extrapolated alike */
    double *yi, *Di, *fi, *tmp, *scale;
    bool stab_test;
    bool last_rejected;
    int expo;             /* 1: Euler (h), 2: midpoint (h^2)              */
} LiEngine;

#define TROW(E, j) (&(E)->T[(size_t)(j) * (E)->d])
#define SROW(E, j) (&(E)->S[(size_t)(j) * (E)->d])

static double li_norm(const LiEngine* E, const double* v) {
    double s = 0.0;
    for (size_t i = 0; i < E->d; i++) { double x = v[i] / E->scale[i]; s += x * x; }
    return sqrt(s / (double)E->d);
}

static bool li_factor(LiEngine* E, NdsCtx* C, double hs) {
    if (E->lu.ok && E->lu_hs == hs) return true;
    E->lu_hs = hs;
    return nds_lu_factor(&E->lu, C->jac, 1.0 / hs, 0.0);
}

/* (I - hs J) x = r   <=>   (1/hs I - J) x = r / hs */
static void li_solve(LiEngine* E, double hs, double* r) {
    for (size_t i = 0; i < E->d; i++) r[i] /= hs;
    nds_lu_solve(&E->lu, r);
}

/* One base-method sweep of n substeps over [t, t + H]; result in out.
 * Returns 0 ok, 1 sampling failure, 2 stability-test failure. */
/* out: the sweep's value at t + H; slope: its damped estimate of y'(t + H)
 * -- the last increment over hs (Euler; an expansion in hs), or the
 * symmetric (y_{n+1} - y_{n-1}) / (2 hs) of the smoothing step (midpoint; in
 * hs^2).  Extrapolated like the values, it is the node slope of the dense
 * output: f(t + H, T) itself carries the stiff eigenvalues times the
 * off-manifold part of T and is useless for interpolation over long steps. */
static int li_sweep(LiEngine* E, NdsCtx* C, double t, double H, int n, double* out, double* slope, bool check) {
    size_t d = E->d;
    double hs = H / n;
    if (!li_factor(E, C, hs)) return 2;
    memcpy(E->yi, C->y, sizeof(double) * d);
    double dn0 = -1.0;
    if (E->basek == 0) {
        for (int i = 0; i < n; i++) {
            if (i == 0) memcpy(E->fi, C->f, sizeof(double) * d);
            else if (!nds_f(C, t + i * hs, E->yi, E->fi)) return 1;
            if (E->stab_test && check && i == 1) {
                /* SEULEX's stability test: the Newton correction of the implicit
                 * Euler equation after the first substep, (I - hs J)^-1 (hs f(y_1)
                 * - D_0), must be small against max(1, |D_0|) -- else the
                 * linearisation is not contracting at this step size */
                for (size_t q = 0; q < d; q++) E->tmp[q] = hs * E->fi[q] - E->Di[q];
                li_solve(E, hs, E->tmp);
                if (li_norm(E, E->tmp) > fmax(1.0, dn0)) return 2;
            }
            for (size_t q = 0; q < d; q++) E->Di[q] = hs * E->fi[q];
            li_solve(E, hs, E->Di);
            if (i == 0) dn0 = li_norm(E, E->Di);
            for (size_t q = 0; q < d; q++) E->yi[q] += E->Di[q];
        }
        memcpy(out, E->yi, sizeof(double) * d);
        for (size_t q = 0; q < d; q++) slope[q] = E->Di[q] / hs;
        return 0;
    }
    /* midpoint */
    for (size_t q = 0; q < d; q++) E->Di[q] = hs * C->f[q];
    li_solve(E, hs, E->Di);
    dn0 = li_norm(E, E->Di);
    for (size_t q = 0; q < d; q++) E->yi[q] += E->Di[q];
    for (int i = 1; i < n; i++) {
        if (!nds_f(C, t + i * hs, E->yi, E->fi)) return 1;
        for (size_t q = 0; q < d; q++) E->tmp[q] = 2.0 * (hs * E->fi[q] - E->Di[q]);
        li_solve(E, hs, E->tmp);
        if (E->stab_test && check && i == 1) {
            double dn = 0.5 * li_norm(E, E->tmp);   /* (I - hs J)^-1 (hs f(y_1) - D_0) */
            if (dn > fmax(1.0, dn0)) return 2;
        }
        for (size_t q = 0; q < d; q++) { E->Di[q] += E->tmp[q]; E->yi[q] += E->Di[q]; }
    }
    /* the smoothing quantities: (I - hs J)^-1 (hs f(y_n) - D_{n-1}) = (D_n - D_{n-1}) / 2 */
    if (!nds_f(C, t + H, E->yi, E->fi)) return 1;
    for (size_t q = 0; q < d; q++) E->tmp[q] = hs * E->fi[q] - E->Di[q];
    li_solve(E, hs, E->tmp);
    /* (y_{n+1} - y_{n-1}) / (2 hs) = (D_n + D_{n-1}) / (2 hs) = (D_{n-1} + tmp) / hs */
    for (size_t q = 0; q < d; q++) slope[q] = (E->Di[q] + E->tmp[q]) / hs;
    /* smoothed value S = (y_{n-1} + y_{n+1}) / 2 = y_n + tmp */
    if (E->basek == 2) for (size_t q = 0; q < d; q++) E->yi[q] += E->tmp[q];
    memcpy(out, E->yi, sizeof(double) * d);
    return 0;
}

static void li_restart(NdsEngine* E_, NdsCtx* C, double h) {
    LiEngine* E = (LiEngine*)E_;
    if (h <= 0.0) h = nds_initial_step(C, E->extrap ? 3 : (E->basek == 0 ? 1 : 2));
    E->h = h;
    E->lu.ok = false;
    E->last_rejected = false;
    if (E->extrap) {
        /* starting column from the tolerance (Hairer) */
        double r = C->tol.rtol > 1e-15 ? C->tol.rtol : 1e-15;
        int k = (int)floor(-log10(r) * (E->expo == 2 ? 0.3 : 0.6) + 1.5);
        if (k < 2) k = 2;
        if (k > E->kmax - 1) k = E->kmax - 1;
        E->k = k;
    }
}

static NdStatus li_step(NdsEngine* E_, NdsCtx* C) {
    LiEngine* E = (LiEngine*)E_;
    size_t d = E->d;
    double t = C->t;
    for (size_t i = 0; i < d; i++) {
        double s = C->tol.atol + C->tol.rtol * fabs(C->y[i]);
        E->scale[i] = s > 0.0 ? s : 1e-300;
    }
    if (!nds_jac_eval(C->jac, C->P, t, C->y, C->f)) return ND_ERR_SAMPLE;
    E->lu.ok = false;
    for (;;) {
        if (E->h < nds_hmin(C, t)) return ND_ERR_STEPSIZE;
        bool last;
        double H = nds_clamp_step(C, E->h, &last);
        double aH = fabs(H);
        double errk[LI_KMAX + 2];
        int kacc = -1, jlast = 1;
        bool reject = false, stab = false;
        int jmax = E->extrap ? E->k + 1 : 2;
        if (jmax > E->kmax) jmax = E->kmax;
        for (int j = 1; j <= jmax; j++) {
            int r = li_sweep(E, C, t, H, E->nseq[j], TROW(E, j), SROW(E, j), j <= 2);
            if (r == 1) return ND_ERR_SAMPLE;
            if (r == 2) { stab = true; break; }
            if (j == 1) continue;
            /* Aitken-Neville on row j (in place, rows hold the latest entries) */
            if (E->extrap) {
                for (int l = j - 1; l >= 1; l--) {
                    double ratio = (double)E->nseq[j] / (double)E->nseq[l];
                    double fac = (E->expo == 2 ? ratio * ratio : ratio) - 1.0;
                    for (size_t q = 0; q < d; q++) {
                        TROW(E, l)[q] = TROW(E, l + 1)[q] + (TROW(E, l + 1)[q] - TROW(E, l)[q]) / fac;
                        SROW(E, l)[q] = SROW(E, l + 1)[q] + (SROW(E, l + 1)[q] - SROW(E, l)[q]) / fac;
                    }
                }
                /* TROW(1) is T_jj; the previous diagonal T_{j,j-1} is in TROW(2) */
                for (size_t q = 0; q < d; q++) E->tmp[q] = TROW(E, 1)[q] - TROW(E, 2)[q];
                errk[j] = li_norm(E, E->tmp);
                jlast = j;
                if (!(errk[j] == errk[j])) { reject = true; errk[j] = 1e10; break; }
                if (j >= E->k - 1 && errk[j] <= 1.0) { kacc = j; break; }
                /* convergence monitor */
                if (j == E->k - 1 && E->k >= 3) {
                    double q1 = (double)E->nseq[E->k] * E->nseq[E->k + 1 <= E->kmax ? E->k + 1 : E->kmax]
                              / ((double)E->nseq[1] * E->nseq[1]);
                    if (errk[j] > q1 * q1) { reject = true; break; }
                }
                if (j == E->k) {
                    int kp = E->k + 1 <= E->kmax ? E->k + 1 : E->kmax;
                    double q1 = (double)E->nseq[kp] / (double)E->nseq[1];
                    if (errk[j] > q1 * q1) { reject = true; break; }
                }
            } else {
                /* base method alone: Richardson estimate, propagate the fine value */
                double ratio = (double)E->nseq[2] / (double)E->nseq[1];
                double fac = (E->expo == 2 ? ratio * ratio : ratio) - 1.0;
                for (size_t q = 0; q < d; q++) E->tmp[q] = (TROW(E, 2)[q] - TROW(E, 1)[q]) / fac;
                errk[j] = li_norm(E, E->tmp);
                jlast = j;
                if (!(errk[j] == errk[j])) errk[j] = 1e10;
                if (errk[j] <= 1.0) {
                    kacc = j;
                    for (size_t q = 0; q < d; q++) { TROW(E, 1)[q] = TROW(E, 2)[q]; SROW(E, 1)[q] = SROW(E, 2)[q]; }
                }
                else reject = true;
            }
        }
        if (stab) { nds_stats.rejects++; E->h = aH * 0.5; E->last_rejected = true; E->lu.ok = false; continue; }
        /* step-size factors per column */
        double hopt[LI_KMAX + 2], work[LI_KMAX + 2];
        int jtop = jlast;
        for (int j = 0; j <= LI_KMAX + 1; j++) { hopt[j] = 0.0; work[j] = HUGE_VAL; }
        for (int j = 2; j <= jtop; j++) {
            if (!E->extrap && j != 2) continue;
            double e = errk[j];
            /* err_j estimates the error of T_{j,j-1}: ~ H^j (Euler), H^(2j-1)
             * (midpoint), H^(2j-2) (smoothed midpoint: its leading error term
             * does not carry the extra factor H) */
            int ordj = E->extrap ? (E->expo == 1 ? j : (E->basek == 2 ? 2 * j - 2 : 2 * j - 1))
                                 : (E->basek == 1 ? 3 : 2);
            double fac = e > 0.0 ? 0.94 * pow(0.65 / e, 1.0 / ordj) : 4.0;
            if (fac > 4.0) fac = 4.0;
            if (fac < 0.02) fac = 0.02;
            hopt[j] = aH * fac;
            work[j] = E->cost[j] / hopt[j];
        }
        if (kacc < 0 || reject) {
            nds_stats.rejects++;
            /* ODEX after a rejection: the cheaper of the columns reached */
            int j = jtop;
            int kn = E->k;
            if (E->extrap && j >= 3) {
                kn = (work[j - 1] < 0.9 * work[j]) ? j - 1 : j;
                if (kn > E->k) kn = E->k;
                if (kn < 2) kn = 2;
                E->k = kn;
            }
            double hn = (j >= 2 && hopt[E->extrap ? (kn <= j ? kn : j) : 2] > 0.0)
                      ? hopt[E->extrap ? (kn <= j ? kn : j) : 2] : aH * 0.5;
            if (hn > aH * 0.5) hn = aH * 0.5;
            E->h = hn; E->last_rejected = true; E->lu.ok = false;
            continue;
        }
        /* accept T_kacc,kacc (row 1) */
        memcpy(C->y_old, C->y, sizeof(double) * d);
        memcpy(C->f_old, C->f, sizeof(double) * d);
        C->t_old = t;
        C->t = last ? C->t_end : t + H;
        memcpy(C->y, TROW(E, 1), sizeof(double) * d);
        if (!nds_f(C, C->t, C->y, C->f)) return ND_ERR_SAMPLE;
        memcpy(C->fnode, SROW(E, 1), sizeof(double) * d);
        C->fnode_valid = true;
        double hn;
        if (E->extrap) {
            /* ODEX order and step selection (work per unit step) */
            int kc = kacc, km = E->kmax, kopt;
            if (kc == 2) kopt = 3 < km - 1 ? 3 : km - 1;
            else if (kc <= E->k) {
                kopt = kc;
                if (work[kc - 1] < 0.9 * work[kc]) kopt = kc - 1;
                if (work[kc] < 0.9 * work[kc - 1]) kopt = kc + 1 < km - 1 ? kc + 1 : km - 1;
            } else {
                kopt = kc - 1;
                if (kc > 3 && work[kc - 2] < 0.9 * work[kc - 1]) kopt = kc - 2;
                if (work[kc] < 0.9 * work[kopt]) kopt = kc < km - 1 ? kc : km - 1;
            }
            if (kopt < 2) kopt = 2;
            if (E->last_rejected) {
                kopt = kopt < kc ? kopt : kc;
                hn = hopt[kopt] < aH ? hopt[kopt] : aH;
            } else if (kopt <= kc) {
                hn = hopt[kopt];
            } else if (kc < E->k && work[kc] < 0.9 * work[kc - 1]) {
                hn = hopt[kc] * E->cost[kopt + 1] / E->cost[kc];
            } else {
                hn = hopt[kc] * E->cost[kopt] / E->cost[kc];
            }
            E->k = kopt;
        } else {
            hn = hopt[2];
        }
        if (E->last_rejected && hn > aH) hn = aH;
        E->last_rejected = false;
        E->h = hn;
        return ND_OK;
    }
}

static void li_dense(NdsEngine* E_, NdsCtx* C, double s, double* ys) {
    (void)E_;
    double h = C->t - C->t_old, u = (s - C->t_old) / h;
    double h00 = (1.0 + 2.0 * u) * (1.0 - u) * (1.0 - u), h10 = u * (1.0 - u) * (1.0 - u);
    double h01 = u * u * (3.0 - 2.0 * u), h11 = u * u * (u - 1.0);
    for (size_t i = 0; i < C->d; i++)
        ys[i] = h00 * C->y_old[i] + h * h10 * C->f_old[i] + h01 * C->y[i] + h * h11 * C->f[i];
}

static double li_hnext(NdsEngine* E_) { return ((LiEngine*)E_)->h; }

static void li_destroy(NdsEngine* E_) {
    LiEngine* E = (LiEngine*)E_;
    nds_lu_free(&E->lu);
    free(E->T); free(E->S); free(E->yi); free(E->Di); free(E->fi); free(E->tmp); free(E->scale);
    free(E);
}

NdsEngine* nds_linimp_create(NdsCtx* C, int basek, bool extrapolate) {
    if (!C->jac) return NULL;
    LiEngine* E = calloc(1, sizeof(*E));
    if (!E) return NULL;
    E->base.name = basek == 0 ? "LinearlyImplicitEuler" : basek == 1 ? "LinearlyImplicitMidpoint"
                                                                      : "LinearlyImplicitModifiedMidpoint";
    E->base.restart = li_restart;
    E->base.step = li_step;
    E->base.dense = li_dense;
    E->base.hnext = li_hnext;
    E->base.stiffness = NULL;
    E->base.destroy = li_destroy;
    size_t d = C->d;
    E->d = d; E->basek = basek; E->extrap = extrapolate;
    E->expo = basek == 0 ? 1 : 2;
    E->kmax = extrapolate ? nds_subopt_int(C, "MaxDifferenceOrder", LI_KMAX) : 2;
    if (E->extrap) {
        if (E->kmax > LI_KMAX) E->kmax = LI_KMAX;
        if (E->expo == 2 && E->kmax > 7) E->kmax = 7;
        if (E->kmax < 3) E->kmax = 3;
    }
    static const int MID[LI_KMAX + 2] = { 0, 2, 6, 10, 14, 22, 34, 50, 70, 98, 138, 194 };
    for (int j = 1; j <= LI_KMAX + 1; j++) E->nseq[j] = E->expo == 2 ? MID[j] : j;
    /* cost of column j: f evaluations + one LU per sweep (the LU counts as d/4
     * evaluations for small systems, a fixed 6 otherwise) */
    double luc = d < 24 ? 1.0 + d / 8.0 : 6.0;
    E->cost[0] = 1.0;
    for (int j = 1; j <= LI_KMAX + 1; j++) E->cost[j] = E->cost[j - 1] + E->nseq[j] + luc;
    E->stab_test = true;
    Expr* st = nds_subopt(C, "StabilityTest");
    if (st && st->type == EXPR_SYMBOL && strcmp(st->data.symbol.name, "False") == 0) E->stab_test = false;
    E->T = malloc(sizeof(double) * (size_t)(LI_KMAX + 2) * d);
    E->S = malloc(sizeof(double) * (size_t)(LI_KMAX + 2) * d);
    E->yi = malloc(sizeof(double) * d); E->Di = malloc(sizeof(double) * d);
    E->fi = malloc(sizeof(double) * d); E->tmp = malloc(sizeof(double) * d);
    E->scale = malloc(sizeof(double) * d);
    if (!E->T || !E->S || !E->yi || !E->Di || !E->fi || !E->tmp || !E->scale) { li_destroy(&E->base); return NULL; }
    nds_lu_init(&E->lu, d, false);
    return &E->base;
}
