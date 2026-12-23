/* Mathilda — NDSolve at WorkingPrecision > MachinePrecision: the Adams
 * method (variable step, variable order 1-12, PECE).
 *
 * At the step t_n -> t_n + h with order k, over the history nodes
 * t_n, t_{n-1}, ... and their slopes f_n, f_{n-1}, ...:
 *
 *   predict  y_p = y_n + h sum_j b_j f_{n-j}          Adams-Bashforth, k nodes
 *   evaluate f_p = f(t_{n+1}, y_p)
 *   correct  y_c = y_n + h (b*_0 f_p + sum_j b*_{j+1} f_{n-j})
 *                                                 Adams-Moulton, k + 1 nodes
 *   evaluate f_{n+1} = f(t_{n+1}, y_c)
 *
 * The weights are the integrals over [t_n, t_{n+1}] of the Lagrange basis on
 * the (unequally spaced) nodes.  They solve the moment equations
 *     sum_j w_j x_j^m = 1/(m + 1),  x_j = (t_{n-j} - t_n)/h,
 * a transposed Vandermonde system, by the Bjorck-Pereyra algorithm: O(k^2)
 * in MPFR at the working precision, so the coefficients are exact to it at
 * every step size ratio.
 *
 * y_c - y_p estimates the local error of the order-k predictor.  The
 * corrector (order k + 1) is propagated.  The order moves down when the
 * order-(k-1) predictor would allow a longer step, and up after k + 1 steps
 * at order k when the order-(k+1) predictor would.  The step ratio is held to
 * [0.2, 2] (variable-step Adams is stable for moderate ratios).
 *
 * Dense output and event location use the corrector's own interpolant, so
 * they are as accurate as the step. */
#include "ndsolve_mpfr_internal.h"

#ifdef USE_MPFR
#include "ndsolve_events.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define MPA_KMAX 12

/* Bjorck-Pereyra (Golub-Van Loan, Alg. 4.6.2): solve sum_j z_j x_j^i = b_i,
 * i = 0..n, in place (b becomes z).  x must be distinct. */
static void mp_bp_dual(int n1, mpfr_t* x, mpfr_t* b, mpfr_t tmp) {
    int n = n1 - 1;
    for (int k = 0; k < n; k++)
        for (int i = n; i > k; i--) {
            mpfr_mul(tmp, x[k], b[i - 1], MPFR_RNDN);
            mpfr_sub(b[i], b[i], tmp, MPFR_RNDN);
        }
    for (int k = n - 1; k >= 0; k--) {
        for (int i = k + 1; i <= n; i++) {
            mpfr_sub(tmp, x[i], x[i - k - 1], MPFR_RNDN);
            mpfr_div(b[i], b[i], tmp, MPFR_RNDN);
        }
        for (int i = k; i < n; i++) mpfr_sub(b[i], b[i], b[i + 1], MPFR_RNDN);
    }
}

typedef struct {
    MpCtx* C;
    mpfr_t th[MPA_KMAX + 2];     /* history times, [0] newest */
    mpfr_t* fh;                  /* (KMAX+2)*d slopes          */
    int m;                       /* history length             */
    mpfr_t x[MPA_KMAX + 3], w[MPA_KMAX + 3];
    mpfr_t tmp, hh;
} Mpa;

/* Weights of the integral over [0, xi] (units of h) of the interpolant
 * through `nn` nodes: the corrector node x = 1 (when withnew) followed by
 * history nodes 0..; into A->w[0..nn). */
static void mpa_weights(Mpa* A, const mpfr_t tn, const mpfr_t h, int nn, bool withnew,
                        const mpfr_t xi) {
    int j0 = 0;
    if (withnew) { mpfr_set_ui(A->x[0], 1, MPFR_RNDN); j0 = 1; }
    for (int j = j0; j < nn; j++) {
        mpfr_sub(A->x[j], A->th[j - j0], tn, MPFR_RNDN);
        mpfr_div(A->x[j], A->x[j], h, MPFR_RNDN);
    }
    /* moments xi^(m+1)/(m+1) */
    mpfr_set(A->tmp, xi, MPFR_RNDN);
    for (int i = 0; i < nn; i++) {
        mpfr_div_ui(A->w[i], A->tmp, (unsigned long)(i + 1), MPFR_RNDN);
        mpfr_mul(A->tmp, A->tmp, xi, MPFR_RNDN);
    }
    mp_bp_dual(nn, A->x, A->w, A->tmp);
}

/* y = y_n + h sum_j w_j F_j, F_0 = fnew (when withnew), then the history. */
static void mpa_combine(Mpa* A, mpfr_t* yn, const mpfr_t h, int nn, bool withnew,
                        mpfr_t* fnew, mpfr_t* out) {
    size_t d = A->C->d;
    for (size_t i = 0; i < d; i++) {
        mpfr_set_zero(A->tmp, 1);
        for (int j = 0; j < nn; j++) {
            mpfr_ptr f = (withnew && j == 0) ? fnew[i] : A->fh[(size_t)(j - (withnew ? 1 : 0)) * d + i];
            mpfr_fma(A->tmp, A->w[j], f, A->tmp, MPFR_RNDN);
        }
        mpfr_fma(out[i], A->tmp, h, yn[i], MPFR_RNDN);
    }
}

typedef struct { Mpa* A; mpfr_ptr tn; mpfr_t* yn; mpfr_ptr h; int nn; mpfr_t* fnew; mpfr_ptr xi; } MpaAdv;
static bool mpa_advance(void* ctx, const mpfr_t s, mpfr_t* Ys) {
    MpaAdv* a = (MpaAdv*)ctx;
    mpfr_sub(a->xi, s, a->tn, MPFR_RNDN);
    mpfr_div(a->xi, a->xi, a->h, MPFR_RNDN);
    mpa_weights(a->A, a->tn, a->h, a->nn, true, a->xi);
    mpa_combine(a->A, a->yn, a->h, a->nn, true, a->fnew, Ys);
    return true;
}

NdStatus mp_adams_dir(MpCtx* C, MpSol* sol, const mpfr_t t0, mpfr_t* Y0,
                      const mpfr_t target, int64_t* budget) {
    NdProblem* P = C->P;
    size_t d = C->d;
    long bits = C->bits;
    int cmp0 = mpfr_cmp(target, t0);
    if (cmp0 == 0) return ND_OK;
    double dir = cmp0 > 0 ? 1.0 : -1.0;
    double span = fabs(P->tmax - P->tmin);
    Mpa A; memset(&A, 0, sizeof A);
    A.C = C;
    for (int j = 0; j < MPA_KMAX + 2; j++) mpfr_init2(A.th[j], bits);
    for (int j = 0; j < MPA_KMAX + 3; j++) { mpfr_init2(A.x[j], bits); mpfr_init2(A.w[j], bits); }
    mpfr_inits2(bits, A.tmp, A.hh, (mpfr_ptr)0);
    A.fh = mp_vec((size_t)(MPA_KMAX + 2) * d, bits);
    mpfr_t* Y = mp_vec(d, bits);  mpfr_t* Yp = mp_vec(d, bits); mpfr_t* Yq = mp_vec(d, bits);
    mpfr_t* Yc = mp_vec(d, bits); mpfr_t* fp = mp_vec(d, bits); mpfr_t* fc = mp_vec(d, bits);
    mpfr_t* Yev = mp_vec(d, bits); mpfr_t* Yr = mp_vec(d, bits);
    mpfr_t t, h, t1, rem, one, te, xi;
    mpfr_inits2(bits, t, h, t1, rem, one, te, xi, (mpfr_ptr)0);
    mpfr_set_ui(one, 1, MPFR_RNDN);
    mpfr_set(t, t0, MPFR_RNDN);
    for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Y0[i], MPFR_RNDN);
    NdStatus st = ND_OK;
    if (!mpc_rhs(C, t, Y, &A.fh[0])) { st = ND_ERR_SAMPLE; goto out; }
    mpfr_set(A.th[0], t, MPFR_RNDN);
    A.m = 1;
    int k = 1, hold = 0;
    double hcur = mpc_initial_step(C, t, Y, &A.fh[0], 1, span);
    double hcap = mpc_step_cap(C);
    if (P->events) nd_events_begin_mp(P, t0, Y0, bits);
    for (;;) {
        mpfr_sub(rem, target, t, MPFR_RNDN);
        double remd = mpfr_get_d(rem, MPFR_RNDN);
        if (mpfr_zero_p(rem) || dir * remd <= 0.0) break;
        remd = fabs(remd);
        double hm = hcur < hcap ? hcur : hcap;
        double tscale = fabs(mpfr_get_d(t, MPFR_RNDN)) + span;
        if (!(hm > tscale * ldexp(1.0, -(int)C->ubits + 8))) { st = ND_ERR_STEPSIZE; break; }
        if (--(*budget) < 0) { st = ND_ERR_MAXSTEPS; break; }
        bool last = hm >= remd;
        if (last) mpfr_set(h, rem, MPFR_RNDN); else mpfr_set_d(h, dir * hm, MPFR_RNDN);
        double hd = fabs(mpfr_get_d(h, MPFR_RNDN));
        if (k > A.m) k = A.m;
        if (last) mpfr_set(t1, target, MPFR_RNDN); else mpfr_add(t1, t, h, MPFR_RNDN);
        /* P E C E */
        mpa_weights(&A, t, h, k, false, one);
        mpa_combine(&A, Y, h, k, false, NULL, Yp);
        if (!mpc_rhs(C, t1, Yp, fp)) { hcur = 0.5 * hd; C->nrej++; continue; }
        mpa_weights(&A, t, h, k + 1, true, one);
        mpa_combine(&A, Y, h, k + 1, true, fp, Yc);
        double err = mpc_err_diff(C, Yc, Yp, Y);
        double errd = HUGE_VAL, erru = HUGE_VAL;
        if (k >= 2) {                                   /* order k - 1 predictor */
            mpa_weights(&A, t, h, k - 1, false, one);
            mpa_combine(&A, Y, h, k - 1, false, NULL, Yq);
            errd = mpc_err_diff(C, Yc, Yq, Y);
        }
        if (err > 1.0) {
            double fac = 0.9 * pow(err, -1.0 / (k + 1));
            if (fac < 0.2) fac = 0.2;
            if (fac > 0.9) fac = 0.9;
            if (k >= 2 && errd < err) k--;
            hcur = hd * fac; hold = 0; C->nrej++;
            continue;
        }
        if (k < MPA_KMAX && k < A.m && hold >= k + 1) {  /* order k + 1 predictor */
            mpa_weights(&A, t, h, k + 1, false, one);
            mpa_combine(&A, Y, h, k + 1, false, NULL, Yq);
            erru = mpc_err_diff(C, Yc, Yq, Y);
        }
        if (!mpc_rhs(C, t1, Yc, fc)) { hcur = 0.5 * hd; C->nrej++; continue; }
        int ev = -1;
        if (P->events) {
            MpaAdv a = { &A, t, Y, h, k + 1, fp, xi };
            ev = nd_events_locate_mp(P, t, Y, t1, Yc, mpa_advance, &a, te, Yev, bits, C->ubits);
            if (ev >= 0) {
                mpfr_set(t1, te, MPFR_RNDN);
                for (size_t i = 0; i < d; i++) mpfr_set(Yc[i], Yev[i], MPFR_RNDN);
                if (!mpc_rhs(C, t1, Yc, fc)) { st = ND_ERR_SAMPLE; break; }
            }
        }
        /* accept: shift the history */
        int keep = A.m < MPA_KMAX + 1 ? A.m : MPA_KMAX + 1;
        for (int j = keep; j >= 1; j--) {
            mpfr_set(A.th[j], A.th[j - 1], MPFR_RNDN);
            for (size_t i = 0; i < d; i++) mpfr_set(A.fh[(size_t)j * d + i], A.fh[(size_t)(j - 1) * d + i], MPFR_RNDN);
        }
        mpfr_set(A.th[0], t1, MPFR_RNDN);
        for (size_t i = 0; i < d; i++) mpfr_set(A.fh[i], fc[i], MPFR_RNDN);
        if (A.m < MPA_KMAX + 1) A.m++;
        mpfr_set(t, t1, MPFR_RNDN);
        for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yc[i], MPFR_RNDN);
        if (!mpc_push(C, sol, t, Y, fc)) { st = ND_ERR_SAMPLE; break; }
        mpc_step_monitor(C, t, Y);
        if (ev >= 0) {
            unsigned fl = nd_events_fire_mp(P, ev, t, Y, Yr, bits);
            if (fl & ND_EVF_STOP) break;
            if (fl & ND_EVF_RESET) {
                for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yr[i], MPFR_RNDN);
                if (!mpc_rhs(C, t, Y, fc) || !mpc_push(C, sol, t, Y, fc)) { st = ND_ERR_SAMPLE; break; }
                mpsol_order_jump(sol, (int)dir);
            }
            /* restart: order 1 from the event */
            mpfr_set(A.th[0], t, MPFR_RNDN);
            for (size_t i = 0; i < d; i++) mpfr_set(A.fh[i], fc[i], MPFR_RNDN);
            A.m = 1; k = 1; hold = 0;
            hcur = mpc_initial_step(C, t, Y, fc, 1, span);
            continue;
        }
        /* order and step for the next step */
        double fk = err > 0.0 ? pow(err, -1.0 / (k + 1)) : 10.0;
        double fd = errd < HUGE_VAL ? (errd > 0.0 ? pow(errd, -1.0 / k) : 10.0) : 0.0;
        double fu = erru < HUGE_VAL ? (erru > 0.0 ? pow(erru, -1.0 / (k + 2)) : 10.0) : 0.0;
        double fac = fk;
        if (fd > fk && fd >= fu) { k--; fac = fd; hold = 0; }
        else if (fu > fk) { k++; fac = fu; hold = 0; }
        else hold++;
        fac *= 0.9;
        if (fac < 0.2) fac = 0.2;
        if (fac > 2.0) fac = 2.0;
        if (!(last && fac * hd < hm)) hcur = fac * hd;
    }
out:
    for (int j = 0; j < MPA_KMAX + 2; j++) mpfr_clear(A.th[j]);
    for (int j = 0; j < MPA_KMAX + 3; j++) { mpfr_clear(A.x[j]); mpfr_clear(A.w[j]); }
    mpfr_clears(A.tmp, A.hh, (mpfr_ptr)0);
    mp_vec_free(A.fh, (size_t)(MPA_KMAX + 2) * d);
    mp_vec_free(Y, d); mp_vec_free(Yp, d); mp_vec_free(Yq, d);
    mp_vec_free(Yc, d); mp_vec_free(fp, d); mp_vec_free(fc, d);
    mp_vec_free(Yev, d); mp_vec_free(Yr, d);
    mpfr_clears(t, h, t1, rem, one, te, xi, (mpfr_ptr)0);
    return st;
}

#endif /* USE_MPFR */
