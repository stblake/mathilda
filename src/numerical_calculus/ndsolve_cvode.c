/* Mathilda — NDSolve variable-coefficient Nordsieck multistep engine (the
 * VODE / CVODE design): "Adams" (orders 1-12, functional iteration), and
 * "VODE" / "ZVODE" (BDF orders 1-5 with modified Newton, or Adams).
 *
 * Unlike the fixed-coefficient LSODE/LSODA engine (ndsolve_adams.c), whose
 * Nordsieck array is rescaled by interpolation and whose method coefficients
 * are those of a constant step, the coefficient vector l and the error-test
 * quantities tq are recomputed before every step from the actual history of
 * step sizes tau_1..tau_q (Byrne & Hindmarsh, Jackson & Sacks-Davis's
 * fixed-leading-coefficient form).  So the formulas are exact for the
 * non-uniform mesh the integrator produced, and order changes adjust the
 * Nordsieck array for that mesh (AdjustAdams / IncreaseBDF / DecreaseBDF).
 *
 *   predict    z <- z P (Pascal)
 *   correct    y = z_0 + e,  l_1 e = h f(t, y) - z_1   (gamma = h / l_1)
 *              BDF: modified Newton on (I - gamma J), J and its LU reused
 *              (LU while gamma moves < 30%, J for 20 steps or until the
 *              iteration fails); Adams: functional iteration.
 *   accept     ||e|| tq_2 <= 1;  z_j += l_j e
 *   next step  after q + 1 steps at (q, h): eta from orders q-1, q, q+1
 *              (biases 6, 6, 10), unchanged below a 1.5x gain.
 * The constants are CVODE's (ETAMX1 = 1e4 on the first step, 10 after;
 * 0.2 after an error failure, 0.25 after a convergence failure). */
#include "ndsolve_stiff.h"
#include <math.h>
#include <float.h>
#include <string.h>
#include <stdlib.h>

#define CV_QMAX_ADAMS 12
#define CV_QMAX_BDF   5
#define CV_BIAS1 6.0
#define CV_BIAS2 6.0
#define CV_BIAS3 10.0
#define CV_ADDON 1e-6
#define CV_THRESH 1.5
#define CV_ETAMX1 10000.0
#define CV_ETAMX2 10.0
#define CV_ETAMX3 10.0
#define CV_ETAMXF 0.2
#define CV_ETAMIN 0.1
#define CV_ETACF 0.25
#define CV_CRDOWN 0.3
#define CV_RDIV 2.0
#define CV_MSBP 20
#define CV_DGMAX 0.3
#define CV_NLSCOEF 0.1
#define CV_MAXCOR 3
#define CV_MXNEF1 3
#define CV_SMALL_NEF 2
#define CV_MAXNEF 7
#define CV_MAXNCF 10
#define CV_SMALL_NST 10
#define CV_LONG_WAIT 10

typedef struct {
    NdsEngine base;
    size_t d;
    bool bdf;                 /* lmm: BDF (Newton) or Adams (functional)       */
    int qmax;
    int q, qprime, qwait, L;
    double h, hprime, hscale, eta, etamax;
    double tn;
    double* zn;               /* qmax + 1 rows                                 */
    double tau[CV_QMAX_ADAMS + 2];
    double l[CV_QMAX_ADAMS + 2];
    double tq[6];
    double rl1, gamma, gammap, gamrat, crate, saved_tq5;
    long nst, nstlp, nstlj;
    bool jcur;
    bool first_setup;
    NdsLu lu;
    bool lu_ok;
    double *acor, *y, *ftemp, *tempv, *ewt, *delta;
    double acnrm;
} CvEngine;

#define ZN(E, j) (&(E)->zn[(size_t)(j) * (E)->d])

static double cv_wnorm(const CvEngine* E, const double* v) {
    double s = 0.0;
    for (size_t i = 0; i < E->d; i++) { double x = v[i] * E->ewt[i]; s += x * x; }
    return sqrt(s / (double)E->d);
}

static double alt_sum(int iend, const double* a, int k) {
    if (iend < 0) return 0.0;
    double sum = 0.0, sign = 1.0;
    for (int i = 0; i <= iend; i++) { sum += sign * (a[i] / (i + k)); sign = -sign; }
    return sum;
}

/* ---- method coefficients for the current (q, h, tau) ---- */
static void set_adams(CvEngine* E) {
    int q = E->q;
    if (q == 1) {
        E->l[0] = E->l[1] = E->tq[1] = E->tq[5] = 1.0;
        E->tq[2] = 0.5; E->tq[3] = 1.0 / 12.0;
        E->tq[4] = CV_NLSCOEF / E->tq[2];
        return;
    }
    double m[CV_QMAX_ADAMS + 2], M[3];
    /* AdamsStart */
    double hsum = E->h;
    m[0] = 1.0;
    for (int i = 1; i <= q; i++) m[i] = 0.0;
    for (int j = 1; j < q; j++) {
        if (j == q - 1 && E->qwait == 1) {
            double sum = alt_sum(q - 2, m, 2);
            E->tq[1] = q * sum / m[q - 2];
        }
        double xi_inv = E->h / hsum;
        for (int i = j; i >= 1; i--) m[i] += m[i - 1] * xi_inv;
        hsum += E->tau[j];
    }
    M[0] = alt_sum(q - 1, m, 1);
    M[1] = alt_sum(q - 1, m, 2);
    /* AdamsFinish */
    double M0_inv = 1.0 / M[0];
    E->l[0] = 1.0;
    for (int i = 1; i <= q; i++) E->l[i] = M0_inv * (m[i - 1] / i);
    double xi = hsum / E->h, xi_inv = 1.0 / xi;
    E->tq[2] = M[1] * M0_inv / xi;
    E->tq[5] = xi / E->l[q];
    if (E->qwait == 1) {
        for (int i = q; i >= 1; i--) m[i] += m[i - 1] * xi_inv;
        M[2] = alt_sum(q, m, 2);
        E->tq[3] = M[2] * M0_inv / (q + 1);
    }
    E->tq[4] = CV_NLSCOEF / E->tq[2];
}

static void set_bdf(CvEngine* E) {
    int q = E->q;
    double alpha0, alpha0_hat, xi_inv, xistar_inv, hsum;
    E->l[0] = E->l[1] = xi_inv = xistar_inv = 1.0;
    for (int i = 2; i <= q; i++) E->l[i] = 0.0;
    alpha0 = alpha0_hat = -1.0;
    hsum = E->h;
    if (q > 1) {
        for (int j = 2; j < q; j++) {
            hsum += E->tau[j - 1];
            xi_inv = E->h / hsum;
            alpha0 -= 1.0 / j;
            for (int i = j; i >= 1; i--) E->l[i] += E->l[i - 1] * xi_inv;
        }
        alpha0 -= 1.0 / q;
        xistar_inv = -E->l[1] - alpha0;
        hsum += E->tau[q - 1];
        xi_inv = E->h / hsum;
        alpha0_hat = -E->l[1] - xi_inv;
        for (int i = q; i >= 1; i--) E->l[i] += E->l[i - 1] * xistar_inv;
    }
    /* SetTqBDF */
    double A1 = 1.0 - alpha0_hat + alpha0;
    double A2 = 1.0 + q * A1;
    E->tq[2] = fabs(A1 / (alpha0 * A2));
    E->tq[5] = fabs(A2 * xistar_inv / (E->l[q] * xi_inv));
    if (E->qwait == 1) {
        if (q > 1) {
            double Cc = xistar_inv / E->l[q];
            double A3 = alpha0 + 1.0 / q;
            double A4 = alpha0_hat + xi_inv;
            double Cpinv = (1.0 - A4 + A3) / A3;
            E->tq[1] = fabs(Cc * Cpinv);
        } else E->tq[1] = 1.0;
        hsum += E->tau[q];
        xi_inv = E->h / hsum;
        double A5 = alpha0 - 1.0 / (q + 1);
        double A6 = alpha0_hat - xi_inv;
        double Cppinv = (1.0 - A6 + A5) / A2;
        E->tq[3] = fabs(Cppinv / (xi_inv * (q + 2) * A5));
    }
    E->tq[4] = CV_NLSCOEF / E->tq[2];
}

static void cv_set(CvEngine* E) {
    if (E->bdf) set_bdf(E); else set_adams(E);
    E->rl1 = 1.0 / E->l[1];
    E->gamma = E->h * E->rl1;
    if (E->nst == 0) E->gammap = E->gamma;
    E->gamrat = (E->nst > 0) ? E->gamma / E->gammap : 1.0;
}

/* ---- Nordsieck manipulation ---- */
static void cv_predict(CvEngine* E) {
    size_t d = E->d;
    E->tn += E->h;
    for (int k = 1; k <= E->q; k++)
        for (int j = E->q; j >= k; j--) {
            double* a = ZN(E, j - 1); const double* b = ZN(E, j);
            for (size_t i = 0; i < d; i++) a[i] += b[i];
        }
}

static void cv_restore(CvEngine* E, double saved_t) {
    size_t d = E->d;
    E->tn = saved_t;
    for (int k = 1; k <= E->q; k++)
        for (int j = E->q; j >= k; j--) {
            double* a = ZN(E, j - 1); const double* b = ZN(E, j);
            for (size_t i = 0; i < d; i++) a[i] -= b[i];
        }
}

static void cv_rescale(CvEngine* E) {
    size_t d = E->d;
    double factor = E->eta;
    for (int j = 1; j <= E->q; j++) {
        double* z = ZN(E, j);
        for (size_t i = 0; i < d; i++) z[i] *= factor;
        factor *= E->eta;
    }
    E->h = E->hscale * E->eta;
    E->hscale = E->h;
}

static void adjust_adams(CvEngine* E, int deltaq) {
    size_t d = E->d;
    if (deltaq == 1) { memset(ZN(E, E->L), 0, sizeof(double) * d); return; }
    int q = E->q;
    for (int i = 0; i <= E->qmax; i++) E->l[i] = 0.0;
    E->l[1] = 1.0;
    double hsum = 0.0;
    for (int j = 1; j <= q - 2; j++) {
        hsum += E->tau[j];
        double xi = hsum / E->hscale;
        for (int i = j + 1; i >= 1; i--) E->l[i] = E->l[i] * xi + E->l[i - 1];
    }
    for (int j = 1; j <= q - 2; j++) E->l[j + 1] = q * (E->l[j] / (j + 1));
    for (int j = 2; j < q; j++) {
        double* z = ZN(E, j); const double* zq = ZN(E, q);
        for (size_t i = 0; i < d; i++) z[i] -= E->l[j] * zq[i];
    }
}

static void increase_bdf(CvEngine* E) {
    size_t d = E->d;
    int q = E->q;
    for (int i = 0; i <= E->qmax; i++) E->l[i] = 0.0;
    E->l[2] = 1.0;
    double alpha1 = 1.0, prod = 1.0, xiold = 1.0, alpha0 = -1.0, hsum = E->hscale;
    if (q > 1) {
        for (int j = 1; j < q; j++) {
            hsum += E->tau[j + 1];
            double xi = hsum / E->hscale;
            prod *= xi;
            alpha0 -= 1.0 / (j + 1);
            alpha1 += 1.0 / xi;
            for (int i = j + 2; i >= 2; i--) E->l[i] = E->l[i] * xiold + E->l[i - 1];
            xiold = xi;
        }
    }
    double A1 = (-alpha0 - alpha1) / prod;
    double* zL = ZN(E, E->L);
    const double* za = ZN(E, E->qmax);       /* the saved correction */
    for (size_t i = 0; i < d; i++) zL[i] = A1 * za[i];
    for (int j = 2; j <= q; j++) {
        double* z = ZN(E, j);
        for (size_t i = 0; i < d; i++) z[i] += E->l[j] * zL[i];
    }
}

static void decrease_bdf(CvEngine* E) {
    size_t d = E->d;
    int q = E->q;
    for (int i = 0; i <= E->qmax; i++) E->l[i] = 0.0;
    E->l[2] = 1.0;
    double hsum = 0.0;
    for (int j = 1; j <= q - 2; j++) {
        hsum += E->tau[j];
        double xi = hsum / E->hscale;
        for (int i = j + 2; i >= 2; i--) E->l[i] = E->l[i] * xi + E->l[i - 1];
    }
    for (int j = 2; j < q; j++) {
        double* z = ZN(E, j); const double* zq = ZN(E, q);
        for (size_t i = 0; i < d; i++) z[i] -= E->l[j] * zq[i];
    }
}

static void adjust_order(CvEngine* E, int deltaq) {
    if (E->q == 2 && deltaq != 1) return;
    if (E->bdf) { if (deltaq == 1) increase_bdf(E); else decrease_bdf(E); }
    else adjust_adams(E, deltaq);
}

/* ---- the step ---- */
static void cv_restart(NdsEngine* E_, NdsCtx* C, double h) {
    CvEngine* E = (CvEngine*)E_;
    size_t d = E->d;
    if (h <= 0.0) h = 0.5 * nds_initial_step(C, 1);
    if (C->hmax > 0.0 && h > C->hmax) h = C->hmax;
    E->h = E->hscale = E->hprime = h * C->dir;
    E->tn = C->t;
    memset(E->zn, 0, sizeof(double) * (size_t)(E->qmax + 1) * d);
    memcpy(ZN(E, 0), C->y, sizeof(double) * d);
    for (size_t i = 0; i < d; i++) ZN(E, 1)[i] = E->h * C->f[i];
    E->q = E->qprime = 1; E->L = 2; E->qwait = E->L;
    E->etamax = CV_ETAMX1; E->eta = 1.0;
    memset(E->tau, 0, sizeof(E->tau));
    E->nst = 0; E->nstlp = 0; E->nstlj = 0;
    E->saved_tq5 = 0.0;
    E->crate = 1.0;
    E->lu_ok = false; E->jcur = false;
    E->first_setup = true;
}

/* Newton (BDF) or functional (Adams) corrector.  Returns 0 converged, 1
 * convergence failure, -1 sampling failure.  conv_fail_bad_j: retry with a
 * new Jacobian before declaring failure. */
static int cv_nls(CvEngine* E, NdsCtx* C, int prev_fail) {
    size_t d = E->d;
    if (E->bdf) {
        bool call_setup = E->first_setup || prev_fail != 0 || E->nst >= E->nstlp + CV_MSBP
                       || fabs(E->gamrat - 1.0) > CV_DGMAX || !E->lu_ok;
        if (call_setup) {
            bool jbad = E->first_setup || E->nst >= E->nstlj + 50 || prev_fail == 2 || !C->jac->valid;
            if (jbad || (prev_fail == 1 && !E->jcur)) {
                if (!nds_jac_eval(C->jac, C->P, E->tn, ZN(E, 0), NULL)) return -1;
                E->jcur = true; E->nstlj = E->nst;
            } else E->jcur = false;
            if (!nds_lu_factor(&E->lu, C->jac, 1.0 / E->gamma, 0.0)) return 1;
            E->lu_ok = true;
            E->gammap = E->gamma; E->gamrat = 1.0;
            E->nstlp = E->nst; E->crate = 1.0;
            E->first_setup = false;
        }
    }
    for (int attempt = 0; attempt < 2; attempt++) {
        memset(E->acor, 0, sizeof(double) * d);
        memcpy(E->y, ZN(E, 0), sizeof(double) * d);
        if (!nds_f(C, E->tn, E->y, E->ftemp)) return -1;
        double delp = 0.0;
        int m;
        bool conv = false;
        for (m = 0; ; ) {
            nds_stats.nnewton++;
            if (E->bdf) {
                /* (I - gamma J) delta = -(rl1 z1 + acor - gamma f): as (a I - J), a = 1/gamma */
                for (size_t i = 0; i < d; i++)
                    E->delta[i] = (E->gamma * E->ftemp[i] - E->rl1 * ZN(E, 1)[i] - E->acor[i]) / E->gamma;
                nds_lu_solve(&E->lu, E->delta);
            } else {
                for (size_t i = 0; i < d; i++) {
                    double nc = E->rl1 * (E->h * E->ftemp[i] - ZN(E, 1)[i]);
                    E->delta[i] = nc - E->acor[i];
                }
            }
            for (size_t i = 0; i < d; i++) { E->acor[i] += E->delta[i]; E->y[i] = ZN(E, 0)[i] + E->acor[i]; }
            double del = cv_wnorm(E, E->delta);
            if (!(del == del)) break;
            if (m > 0) E->crate = fmax(CV_CRDOWN * E->crate, del / delp);
            double dcon = del * fmin(1.0, E->crate) / E->tq[4];
            if (dcon <= 1.0) {
                E->acnrm = (m == 0) ? del : cv_wnorm(E, E->acor);
                conv = true; break;
            }
            m++;
            if (m == CV_MAXCOR || (m >= 2 && del > CV_RDIV * delp)) break;
            delp = del;
            if (!nds_f(C, E->tn, E->y, E->ftemp)) return -1;
        }
        if (conv) return 0;
        /* failed with an old Jacobian: refresh it and try once more */
        if (E->bdf && !E->jcur) {
            if (!nds_jac_eval(C->jac, C->P, E->tn, ZN(E, 0), NULL)) return -1;
            E->jcur = true; E->nstlj = E->nst;
            if (!nds_lu_factor(&E->lu, C->jac, 1.0 / E->gamma, 0.0)) return 1;
            E->lu_ok = true; E->gammap = E->gamma; E->gamrat = 1.0; E->nstlp = E->nst; E->crate = 1.0;
            continue;
        }
        return 1;
    }
    return 1;
}

static void set_eta(CvEngine* E, NdsCtx* C) {
    if (E->eta < CV_THRESH) { E->eta = 1.0; E->hprime = E->h; return; }
    E->eta = fmin(E->eta, E->etamax);
    if (C->hmax > 0.0) E->eta /= fmax(1.0, fabs(E->h) * E->eta / C->hmax);
    E->hprime = E->h * E->eta;
}

static void prepare_next(CvEngine* E, NdsCtx* C, double dsm) {
    size_t d = E->d;
    if (E->etamax == 1.0) {
        E->qwait = E->qwait > 2 ? E->qwait : 2;
        E->qprime = E->q; E->hprime = E->h; E->eta = 1.0;
        return;
    }
    double etaq = 1.0 / (pow(CV_BIAS2 * dsm, 1.0 / E->L) + CV_ADDON);
    if (E->qwait != 0) { E->eta = etaq; E->qprime = E->q; set_eta(E, C); return; }
    E->qwait = 2;
    double etaqm1 = 0.0, etaqp1 = 0.0;
    if (E->q > 1) {
        double ddn = cv_wnorm(E, ZN(E, E->q)) * E->tq[1];
        etaqm1 = 1.0 / (pow(CV_BIAS1 * ddn, 1.0 / E->q) + CV_ADDON);
    }
    if (E->q != E->qmax && E->saved_tq5 != 0.0) {
        double cquot = (E->tq[5] / E->saved_tq5) * pow(E->h / E->tau[2], (double)E->L);
        for (size_t i = 0; i < d; i++) E->tempv[i] = E->acor[i] - cquot * ZN(E, E->qmax)[i];
        double dup = cv_wnorm(E, E->tempv) * E->tq[3];
        etaqp1 = 1.0 / (pow(CV_BIAS3 * dup, 1.0 / (E->L + 1)) + CV_ADDON);
    }
    double etam = fmax(etaqm1, fmax(etaq, etaqp1));
    if (etam < CV_THRESH) { E->eta = 1.0; E->qprime = E->q; E->hprime = E->h; return; }
    if (etam == etaq) { E->eta = etaq; E->qprime = E->q; }
    else if (etam == etaqm1) { E->eta = etaqm1; E->qprime = E->q - 1; }
    else {
        E->eta = etaqp1; E->qprime = E->q + 1;
        if (E->bdf) memcpy(ZN(E, E->qmax), E->acor, sizeof(double) * d);
    }
    set_eta(E, C);
}

static NdStatus cv_step(NdsEngine* E_, NdsCtx* C) {
    CvEngine* E = (CvEngine*)E_;
    size_t d = E->d;
    /* apply the step/order chosen after the last step */
    if (E->nst > 0 && (E->hprime != E->h || E->qprime != E->q)) {
        if (E->qprime != E->q) {
            adjust_order(E, E->qprime - E->q);
            E->q = E->qprime; E->L = E->q + 1; E->qwait = E->L;
        }
        E->eta = E->hprime / E->h;
        cv_rescale(E);
    }
    /* do not pass the end point */
    bool last = false;
    if ((E->tn + E->h - C->t_end) * C->dir >= 0.0) {
        E->eta = (C->t_end - E->tn) / E->h;
        if (E->eta != 1.0) cv_rescale(E);
        last = true;
    }
    double saved_t = E->tn;
    for (size_t i = 0; i < d; i++) {
        double w = C->tol.rtol * fabs(ZN(E, 0)[i]) + C->tol.atol;
        E->ewt[i] = w > 0.0 ? 1.0 / w : 1e300;
    }
    int ncf = 0, nef = 0, prev_fail = 0;
    double dsm = 0.0;
    for (;;) {
        if (fabs(E->h) < nds_hmin(C, saved_t)) return ND_ERR_STEPSIZE;
        cv_predict(E);
        cv_set(E);
        int r = cv_nls(E, C, prev_fail);
        if (r < 0) return ND_ERR_SAMPLE;
        if (r > 0) {
            /* convergence failure */
            cv_restore(E, saved_t);
            nds_stats.rejects++;
            ncf++;
            E->etamax = 1.0;
            if (ncf >= CV_MAXNCF) return ND_ERR_NONCONV;
            E->eta = CV_ETACF;
            prev_fail = 2;
            last = false;
            cv_rescale(E);
            E->lu_ok = false;
            continue;
        }
        dsm = E->acnrm * E->tq[2];
        if (dsm <= 1.0) break;
        /* error test failure */
        nds_stats.rejects++;
        nef++;
        prev_fail = 1;
        last = false;
        cv_restore(E, saved_t);
        if (nef >= CV_MAXNEF) return ND_ERR_STEPSIZE;
        E->etamax = 1.0;
        if (nef <= CV_MXNEF1) {
            E->eta = 1.0 / (pow(CV_BIAS2 * dsm, 1.0 / E->L) + CV_ADDON);
            E->eta = fmax(CV_ETAMIN, E->eta);
            if (nef >= CV_SMALL_NEF) E->eta = fmin(E->eta, CV_ETAMXF);
            cv_rescale(E);
            continue;
        }
        if (E->q > 1) {
            E->eta = CV_ETAMIN;
            adjust_order(E, -1);
            E->L = E->q; E->q--; E->qwait = E->L;
            cv_rescale(E);
            continue;
        }
        E->eta = CV_ETAMIN;
        E->h *= E->eta; E->hscale = E->h; E->qwait = CV_LONG_WAIT;
        if (!nds_f(C, E->tn, ZN(E, 0), E->tempv)) return ND_ERR_SAMPLE;
        for (size_t i = 0; i < d; i++) ZN(E, 1)[i] = E->h * E->tempv[i];
    }
    /* complete the step */
    E->nst++;
    for (int i = E->q; i >= 2; i--) E->tau[i] = E->tau[i - 1];
    if (E->q == 1 && E->nst > 1) E->tau[2] = E->tau[1];
    E->tau[1] = E->h;
    for (int j = 0; j <= E->q; j++) {
        double* z = ZN(E, j); double lj = E->l[j];
        for (size_t i = 0; i < d; i++) z[i] += lj * E->acor[i];
    }
    E->qwait--;
    if (E->qwait == 1 && E->q != E->qmax) {
        memcpy(ZN(E, E->qmax), E->acor, sizeof(double) * d);
        E->saved_tq5 = E->tq[5];
    }
    if (last) E->tn = C->t_end;
    memcpy(C->y_old, C->y, sizeof(double) * d);
    memcpy(C->f_old, C->f, sizeof(double) * d);
    C->t_old = C->t;
    C->t = E->tn;
    memcpy(C->y, ZN(E, 0), sizeof(double) * d);
    for (size_t i = 0; i < d; i++) C->f[i] = ZN(E, 1)[i] / E->h;
    prepare_next(E, C, dsm);
    E->etamax = (E->nst <= CV_SMALL_NST) ? CV_ETAMX2 : CV_ETAMX3;
    E->jcur = false;
    return ND_OK;
}

static void cv_dense(NdsEngine* E_, NdsCtx* C, double s, double* ys) {
    CvEngine* E = (CvEngine*)E_;
    (void)C;
    size_t d = E->d;
    double x = (s - E->tn) / E->h;
    for (size_t i = 0; i < d; i++) {
        double v = ZN(E, E->q)[i];
        for (int j = E->q - 1; j >= 0; j--) v = v * x + ZN(E, j)[i];
        ys[i] = v;
    }
}

static double cv_hnext(NdsEngine* E_) { return fabs(((CvEngine*)E_)->hprime); }

static void cv_destroy(NdsEngine* E_) {
    CvEngine* E = (CvEngine*)E_;
    nds_lu_free(&E->lu);
    free(E->zn); free(E->acor); free(E->y); free(E->ftemp); free(E->tempv); free(E->ewt); free(E->delta);
    free(E);
}

NdsEngine* nds_cvode_create(NdsCtx* C, bool bdf, int qmax) {
    if (bdf && !C->jac) return NULL;
    CvEngine* E = calloc(1, sizeof(*E));
    if (!E) return NULL;
    E->base.name = bdf ? "VODE/BDF" : "Adams";
    E->base.restart = cv_restart;
    E->base.step = cv_step;
    E->base.dense = cv_dense;
    E->base.hnext = cv_hnext;
    E->base.stiffness = NULL;
    E->base.destroy = cv_destroy;
    size_t d = C->d;
    E->d = d; E->bdf = bdf;
    int qm = bdf ? CV_QMAX_BDF : CV_QMAX_ADAMS;
    E->qmax = qmax < 1 ? 1 : (qmax > qm ? qm : qmax);
    E->zn = calloc((size_t)(E->qmax + 2) * d, sizeof(double));
    E->acor = malloc(sizeof(double) * d); E->y = malloc(sizeof(double) * d);
    E->ftemp = malloc(sizeof(double) * d); E->tempv = malloc(sizeof(double) * d);
    E->ewt = malloc(sizeof(double) * d); E->delta = malloc(sizeof(double) * d);
    if (!E->zn || !E->acor || !E->y || !E->ftemp || !E->tempv || !E->ewt || !E->delta) { cv_destroy(&E->base); return NULL; }
    nds_lu_init(&E->lu, d, false);
    return &E->base;
}
