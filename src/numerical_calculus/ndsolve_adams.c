/* Mathilda — NDSolve Nordsieck multistep integrators: "Adams", "LSODA"
 * (scipy's "LSODA" and odeint) and "VODE"/"ZVODE".
 *
 * One engine in the LSODE / LSODA design (Hindmarsh, Petzold):
 *
 *  * The history is the Nordsieck array z_j = h^j y^(j)(t_n) / j!,
 *    j = 0..q.  Prediction multiplies by the Pascal matrix; a step-size
 *    change by eta rescales z_j by eta^j; the corrected solution is
 *    z + l e, where e is the correction and l the method's coefficient
 *    vector (DCFODE: Adams-Moulton orders 1-12, BDF orders 1-5).
 *  * Adams corrects by functional iteration; BDF by modified Newton on
 *    I - h l_0 J, whose LU is kept until h l_0 changes by 30% and whose
 *    Jacobian is kept for 20 steps or until the iteration fails with it.
 *  * Local error ||e|| / tesco_2(q) <= 1 accepts.  After q + 1 steps at
 *    the same (h, q) the step for orders q-1, q, q+1 is estimated (from
 *    z_q, e and the previous e) and the best taken (LSODE's 1.3/1.2/1.4
 *    biases).
 *  * LSODA: a non-stiff Adams start; every 20 steps the step Adams could
 *    take, capped by its stability region (sm1(q) / (|h| rho), rho from the
 *    functional iteration's contraction or the Jacobian norm), is compared
 *    with the step BDF would take for the same error: Petzold's switch with
 *    ratio 5 each way.  Both methods share the Nordsieck array, so a switch
 *    only changes the coefficients. */
#include "ndsolve_stiff.h"
#include <math.h>
#include <float.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

#define NORD_MAXQ 12

/* DCFODE: el (1-based in the original, stored here 0-based: el[q][0..q])
 * and the test constants tesco[q][0..2]. */
typedef struct { double el[NORD_MAXQ + 1][NORD_MAXQ + 2]; double tesco[NORD_MAXQ + 2][3]; } Cfode;
static Cfode cf_adams, cf_bdf;
static bool cf_done = false;

static void cfode(int meth, Cfode* C) {
    double elco[14][13], tesco[4][14], pc[14];
    memset(elco, 0, sizeof(elco)); memset(tesco, 0, sizeof(tesco)); memset(pc, 0, sizeof(pc));
    if (meth == 1) {
        elco[1][1] = 1.0; elco[2][1] = 1.0;
        tesco[1][1] = 0.0; tesco[2][1] = 2.0; tesco[1][2] = 1.0; tesco[3][12] = 0.0;
        pc[1] = 1.0;
        double rqfac = 1.0;
        for (int nq = 2; nq <= 12; nq++) {
            double rq1fac = rqfac;
            rqfac = rqfac / nq;
            int nqm1 = nq - 1; double fnqm1 = nqm1; int nqp1 = nq + 1;
            pc[nq] = 0.0;
            for (int ib = 1; ib <= nqm1; ib++) { int i = nqp1 - ib; pc[i] = pc[i - 1] + fnqm1 * pc[i]; }
            pc[1] = fnqm1 * pc[1];
            double pint = pc[1], xpin = pc[1] / 2.0, tsign = 1.0;
            for (int i = 2; i <= nq; i++) { tsign = -tsign; pint += tsign * pc[i] / i; xpin += tsign * pc[i] / (i + 1); }
            elco[1][nq] = pint * rq1fac; elco[2][nq] = 1.0;
            for (int i = 2; i <= nq; i++) elco[i + 1][nq] = rq1fac * pc[i] / i;
            double agamq = rqfac * xpin, ragq = 1.0 / agamq;
            tesco[2][nq] = ragq;
            if (nq < 12) tesco[1][nqp1] = ragq * rqfac / nqp1;
            tesco[3][nqm1] = ragq;
        }
    } else {
        pc[1] = 1.0;
        double rq1fac = 1.0;
        for (int nq = 1; nq <= 5; nq++) {
            double fnq = nq; int nqp1 = nq + 1;
            pc[nqp1] = 0.0;
            for (int ib = 1; ib <= nq; ib++) { int i = nq + 2 - ib; pc[i] = pc[i - 1] + fnq * pc[i]; }
            pc[1] = fnq * pc[1];
            for (int i = 1; i <= nqp1; i++) elco[i][nq] = pc[i] / pc[2];
            elco[2][nq] = 1.0;
            tesco[1][nq] = rq1fac;
            tesco[2][nq] = nqp1 / elco[1][nq];
            tesco[3][nq] = (nq + 2) / elco[1][nq];
            rq1fac = rq1fac / fnq;
        }
    }
    for (int q = 1; q <= NORD_MAXQ; q++) {
        for (int i = 0; i <= q; i++) C->el[q][i] = elco[i + 1][q];
        for (int k = 0; k < 3; k++) C->tesco[q][k] = tesco[k + 1][q];
    }
}

static void cf_init(void) {
    if (cf_done) return;
    cfode(1, &cf_adams); cfode(2, &cf_bdf);
    cf_done = true;
}

/* LSODA's Adams stability-region sizes per order. */
static const double SM1[NORD_MAXQ + 1] = { 0.0, 0.5, 0.575, 0.55, 0.45, 0.35, 0.25, 0.20, 0.15, 0.10, 0.075, 0.050, 0.030 };

typedef struct {
    NdsEngine base;
    size_t d;
    int kind;                 /* 0 Adams, 1 BDF, 2 LSODA                         */
    int meth;                 /* current: 1 Adams, 2 BDF                         */
    int maxq_a, maxq_b;
    int nq, ialth;
    double h;                 /* signed current step                             */
    double rmax;
    double* z;                /* Nordsieck, (NORD_MAXQ + 2) rows                 */
    double* zsave;
    double *acor, *y, *savf, *ewt, *del;
    double *pv, *acor2;       /* LSODA power-iteration vector and scratch       */
    double el[NORD_MAXQ + 2], tesco[3];
    /* Newton */
    NdsLu lu;
    bool lu_ok;
    double hl0_fact;          /* h l0 the factor was built for                   */
    bool jcur;                /* the Jacobian is current                         */
    long nslj;                /* step count at the last Jacobian                 */
    long nst;
    double crate;
    double pdest, pdlast, pdnorm;
    long nslast;              /* step of the last method switch                  */
    int nstab;                /* consecutive steps at (or well inside) the Adams stability edge */
    int ncf;
    double rh_pending;        /* rescale to apply at the next step (1 = none)    */
} NordEngine;

#define ZROW(E, j) (&(E)->z[(size_t)(j) * (E)->d])

static void set_coeffs(NordEngine* E) {
    const Cfode* C = E->meth == 1 ? &cf_adams : &cf_bdf;
    for (int i = 0; i <= E->nq; i++) E->el[i] = C->el[E->nq][i];
    for (int k = 0; k < 3; k++) E->tesco[k] = C->tesco[E->nq][k];
}

static double vnorm(const NordEngine* E, const double* v) {
    double s = 0.0;
    for (size_t i = 0; i < E->d; i++) { double x = v[i] * E->ewt[i]; s += x * x; }
    return sqrt(s / (double)E->d);
}

static void nord_restart(NdsEngine* E_, NdsCtx* C, double h) {
    NordEngine* E = (NordEngine*)E_;
    size_t d = E->d;
    if (h <= 0.0) {
        h = nds_initial_step(C, 1);
        /* LSODE opens deliberately small: the order ramps up from 1 */
        h *= 0.5;
    }
    if (C->hmax > 0.0 && h > C->hmax) h = C->hmax;
    E->h = h * C->dir;
    E->nq = 1;
    E->meth = (E->kind == 1) ? 2 : 1;
    set_coeffs(E);
    memset(E->z, 0, sizeof(double) * (size_t)(NORD_MAXQ + 2) * d);
    memcpy(ZROW(E, 0), C->y, sizeof(double) * d);
    for (size_t i = 0; i < d; i++) ZROW(E, 1)[i] = E->h * C->f[i];
    E->ialth = 2;
    E->rmax = 1e4;
    E->lu_ok = false; E->jcur = false;
    E->crate = 0.7;
    E->rh_pending = 1.0;
    E->ncf = 0;
    E->pdest = 0.0; E->pdlast = 0.0;
    E->nslast = E->nst;
    if (E->meth == 2 && C->jac) {
        E->jcur = nds_jac_eval(C->jac, C->P, C->t, C->y, C->f);
        E->nslj = E->nst;
    }
}

/* Weighted max-row-sum norm of the Jacobian (LSODA's FNORM). */
static double jac_norm(NordEngine* E, NdsCtx* C) {
    size_t d = E->d;
    NdsJac* J = C->jac;
    double mx = 0.0;
    for (size_t i = 0; i < d; i++) {
        double s = 0.0;
        size_t j0 = 0, j1 = d - 1;
        if (J->banded) { j0 = (long)i - J->kl > 0 ? i - (size_t)J->kl : 0; j1 = i + (size_t)J->ku < d - 1 ? i + (size_t)J->ku : d - 1; }
        for (size_t j = j0; j <= j1; j++) {
            double v = J->banded ? J->J[(size_t)(J->ku + (long)i - (long)j) + j * (size_t)J->ldj] : J->J[i * d + j];
            s += fabs(v) / E->ewt[j];
        }
        s *= E->ewt[i];
        if (s > mx) mx = s;
    }
    return mx;
}

static bool new_jacobian(NordEngine* E, NdsCtx* C, double t, const double* y) {
    if (!nds_jac_eval(C->jac, C->P, t, y, NULL)) return false;
    E->jcur = true; E->nslj = E->nst; E->lu_ok = false;
    E->pdnorm = jac_norm(E, C);
    return true;
}

static void apply_rescale(NordEngine* E, double rh) {
    size_t d = E->d;
    double r = 1.0;
    for (int j = 1; j <= E->nq; j++) {
        r *= rh;
        double* zr = ZROW(E, j);
        for (size_t i = 0; i < d; i++) zr[i] *= r;
    }
    E->h *= rh;
}

/* Choose the next (order, step ratio) after an acceptance or a failure.
 * dsm: this step's error ratio.  Returns rh (1 means "no change").  May
 * change E->nq (and set the new top Nordsieck row on an increase). */
static double select_order(NordEngine* E, double dsm, bool failed, int maxq) {
    size_t d = E->d;
    int nq = E->nq;
    double rhsm = 1.0 / (1.2 * pow(dsm, 1.0 / (nq + 1)) + 1.2e-6);
    double rhdn = 0.0, rhup = 0.0;
    if (nq > 1) {
        double ddn = vnorm(E, ZROW(E, nq)) / E->tesco[0];
        rhdn = 1.0 / (1.3 * pow(ddn, 1.0 / nq) + 1.3e-6);
    }
    if (!failed && nq < maxq && E->tesco[2] > 0.0) {
        for (size_t i = 0; i < d; i++) E->del[i] = E->acor[i] - ZROW(E, NORD_MAXQ + 1)[i];
        double dup = vnorm(E, E->del) / E->tesco[2];
        rhup = 1.0 / (1.4 * pow(dup, 1.0 / (nq + 2)) + 1.4e-6);
    }
    /* LSODA (Adams phase): every candidate ratio stays inside the Adams
     * stability region, h rho <= sm1(q) -- so the error estimate measures
     * truncation, not the instability of a step at the stability edge, and
     * the stiffness switch sees the step BDF could take */
    bool stab = false;
    if (E->kind == 2 && E->meth == 1 && E->pdlast > 0.0) {
        stab = true;
        double pdh = fmax(fabs(E->h) * E->pdlast, 1e-6);
        if (nq < maxq) rhup = fmin(rhup, SM1[nq + 1] / pdh);
        rhsm = fmin(rhsm, SM1[nq] / pdh);
        if (nq > 1) rhdn = fmin(rhdn, SM1[nq - 1] / pdh);
    }
    int newq = nq; double rh = rhsm;
    if (rhup > rh && rhup >= rhdn) { newq = nq + 1; rh = rhup; }
    else if (rhdn > rh) { newq = nq - 1; rh = rhdn; }
    if (failed && rh > 1.0) rh = 1.0;
    if (!failed && rh < 1.1 && !(stab && rh < 0.9)) { E->ialth = 3; return 1.0; }
    if (failed && newq == nq && rh > 0.2 && E->ncf + 1 > 1) { /* LSODE: after 2 failures cap at 0.2 */ }
    if (newq > nq) {
        /* z_{q+1} = acor l_q / (q + 1) (old coefficients) */
        double r = E->el[nq] / (double)(nq + 1);
        for (size_t i = 0; i < d; i++) ZROW(E, nq + 1)[i] = E->acor[i] * r;
    }
    E->nq = newq;
    set_coeffs(E);
    E->ialth = newq + 1;
    return rh;
}

/* LSODA method switch test (after an acceptance).  Returns true when the
 * method was switched (coefficients updated; rh set in *rhp). */
/* Spectral-radius estimate for the Adams phase of LSODA: a few power
 * iterations on the analytic Jacobian (no RHS evaluations), else one
 * nonlinear power step on f (two evaluations).  The vector persists across
 * calls, so the estimate converges over successive checks.  (The contraction
 * of the functional iteration, LSODA's own estimate, sees only the
 * components present in the correction and underestimates rho by orders of
 * magnitude on Robertson.) */
static double adams_rho(NordEngine* E, NdsCtx* C) {
    size_t d = E->d;
    double* v = E->pv;
    double vn = 0.0;
    for (size_t i = 0; i < d; i++) vn += v[i] * v[i];
    if (!(vn > 0.0)) {
        for (size_t i = 0; i < d; i++) v[i] = ((i * 7 + 3) % 5) - 2.0 + 0.5;
        vn = 0.0; for (size_t i = 0; i < d; i++) vn += v[i] * v[i];
    }
    vn = sqrt(vn);
    for (size_t i = 0; i < d; i++) v[i] /= vn;
    double rho = 0.0;
    if (C->jac && C->jac->kind != NDS_JAC_FD) {
        if (!nds_jac_eval(C->jac, C->P, C->t, C->y, NULL)) return E->pdlast;
        for (int it = 0; it < 8; it++) {
            nds_jac_matvec(C->jac, v, E->del);
            double wn = 0.0;
            for (size_t i = 0; i < d; i++) wn += E->del[i] * E->del[i];
            wn = sqrt(wn);
            rho = wn;
            if (!(wn > 0.0)) break;
            for (size_t i = 0; i < d; i++) v[i] = E->del[i] / wn;
        }
        return rho;
    }
    double yn = 0.0;
    for (size_t i = 0; i < d; i++) yn += C->y[i] * C->y[i];
    double del = sqrt(DBL_EPSILON) * (1.0 + sqrt(yn));
    if (!nds_f(C, C->t, C->y, E->savf)) return E->pdlast;
    for (size_t i = 0; i < d; i++) E->del[i] = C->y[i] + del * v[i];
    if (!nds_f(C, C->t, E->del, E->acor2)) return E->pdlast;
    double wn = 0.0;
    for (size_t i = 0; i < d; i++) { double w = (E->acor2[i] - E->savf[i]) / del; E->del[i] = w; wn += w * w; }
    wn = sqrt(wn);
    if (wn > 0.0) for (size_t i = 0; i < d; i++) v[i] = E->del[i] / wn;
    return wn;
}

static bool lsoda_switch(NordEngine* E, NdsCtx* C, double dsm, double* rhp) {
    if (E->kind != 2) return false;
    if (E->nst < E->nslast + 20) return false;
    double ah = fabs(E->h);
    if (E->meth == 1) {
        if ((E->nst - E->nslast) % 10 == 0 || E->pdlast == 0.0) {
            double r = adams_rho(E, C);
            if (r > 0.0) E->pdlast = r;
        }
        int nqm2 = E->nq < E->maxq_b ? E->nq : E->maxq_b;
        double rh1 = 1.0 / (1.2 * pow(dsm, 1.0 / (E->nq + 1)) + 1.2e-6);
        double rh1it = 2.0 * rh1;
        double pdh = E->pdlast * ah;
        if (pdh * rh1 > 1e-5) rh1it = SM1[E->nq] / pdh;
        if (rh1it < rh1) rh1 = rh1it;
        if (pdh * rh1 <= 1e-5) return false;      /* not stability-limited */
        double cm1 = cf_adams.tesco[E->nq][1] * cf_adams.el[E->nq][E->nq];
        double cm2 = cf_bdf.tesco[nqm2][1] * cf_bdf.el[nqm2][nqm2];
        double dm2 = dsm * (cm1 / cm2);
        double rh2 = 1.0 / (1.2 * pow(dm2, 1.0 / (nqm2 + 1)) + 1.2e-6);
        /* a step held at the Adams stability edge for 20 steps running is a
         * stiff problem even when the Adams error estimate, inflated at that
         * edge, hides how large a BDF step would be */
        if (pdh >= 0.7 * SM1[E->nq]) E->nstab++; else E->nstab = 0;
        if (rh2 < 5.0 * rh1 && E->nstab < 20) return false;
        if (rh2 < 5.0 * rh1) rh2 = 1.0;
        E->nstab = 0;
        /* switch to BDF */
        E->meth = 2; E->nq = nqm2; set_coeffs(E);
        *rhp = rh2;
        if (!new_jacobian(E, C, C->t, C->y)) return false;
    } else {
        int nqm1 = E->nq;   /* BDF order <= 5 <= Adams max */
        if (nqm1 > E->maxq_a) nqm1 = E->maxq_a;
        double rh2 = 1.0 / (1.2 * pow(dsm, 1.0 / (E->nq + 1)) + 1.2e-6);
        double cm2 = cf_bdf.tesco[E->nq][1] * cf_bdf.el[E->nq][E->nq];
        double cm1 = cf_adams.tesco[nqm1][1] * cf_adams.el[nqm1][nqm1];
        double dm1 = dsm * (cm2 / cm1);
        double rh1 = 1.0 / (1.2 * pow(dm1, 1.0 / (nqm1 + 1)) + 1.2e-6);
        double rh1it = 2.0 * rh1;
        double pdh = E->pdnorm * ah;
        if (pdh * rh1 > 1e-5) rh1it = SM1[nqm1] / pdh;
        if (rh1it < rh1) rh1 = rh1it;
        /* back to Adams when the BDF step sits well inside the Adams region */
        if (pdh <= 0.3 * SM1[nqm1]) E->nstab++; else E->nstab = 0;
        if (rh1 < 5.0 * rh2 && E->nstab < 20) return false;
        if (rh1 < 5.0 * rh2) rh1 = 1.0;
        E->nstab = 0;
        E->meth = 1; E->nq = nqm1; set_coeffs(E);
        *rhp = rh1;
        E->pdest = 0.0;
    }
    E->nslast = E->nst;
    E->ialth = E->nq + 1;
    E->crate = 0.7;
    nds_stats.switches++;
    if (E->meth == 2) nds_stats.stiff_detected = true;
    return true;
}

static NdStatus nord_step(NdsEngine* E_, NdsCtx* C) {
    NordEngine* E = (NordEngine*)E_;
    size_t d = E->d;
    int kflag = 0;
    for (;;) {
        /* pending rescale (limited by rmax, hmax, hmin and the end point) */
        double rh = E->rh_pending;
        if (rh != 1.0) {
            if (rh > E->rmax) rh = E->rmax;
            double ah = fabs(E->h);
            if (C->hmax > 0.0 && ah * rh > C->hmax) rh = C->hmax / ah;
            apply_rescale(E, rh);
            E->rh_pending = 1.0;
        }
        /* never step past t_end: shorten (interpolatory rescale) */
        bool last = false;
        if ((C->t + E->h - C->t_end) * C->dir >= 0.0) {
            double r = (C->t_end - C->t) / E->h;
            if (r != 1.0) apply_rescale(E, r);
            last = true;
        }
        double ah = fabs(E->h);
        if (ah < nds_hmin(C, C->t)) return ND_ERR_STEPSIZE;
        double tn = last ? C->t_end : C->t + E->h;
        /* error weights at the start of the step */
        for (size_t i = 0; i < d; i++) {
            double w = C->tol.rtol * fabs(ZROW(E, 0)[i]) + C->tol.atol;
            E->ewt[i] = w > 0.0 ? 1.0 / w : 1e300;
        }
        /* save and predict */
        memcpy(E->zsave, E->z, sizeof(double) * (size_t)(E->nq + 1) * d);
        for (int k = 1; k <= E->nq; k++)
            for (int j = E->nq; j >= k; j--) {
                double* a = ZROW(E, j - 1); const double* b = ZROW(E, j);
                for (size_t i = 0; i < d; i++) a[i] += b[i];
            }
        bool newton = (E->meth == 2);
        double hl0 = E->h * E->el[0];
        if (newton) {
            if (E->nst >= E->nslj + 20 && !E->jcur) new_jacobian(E, C, tn, ZROW(E, 0));
            if (E->lu_ok && fabs(hl0 / E->hl0_fact - 1.0) > 0.3) E->lu_ok = false;
            if (!E->lu_ok) {
                if (!nds_lu_factor(&E->lu, C->jac, 1.0 / hl0, 0.0)) {
                    memcpy(E->z, E->zsave, sizeof(double) * (size_t)(E->nq + 1) * d);
                    E->rh_pending = 0.25; nds_stats.rejects++;
                    continue;
                }
                E->lu_ok = true; E->hl0_fact = hl0;
            }
        }
        /* corrector */
        memset(E->acor, 0, sizeof(double) * d);
        memcpy(E->y, ZROW(E, 0), sizeof(double) * d);
        double delp = 0.0, del = 0.0, rate = 0.0;
        bool conv = false;
        int m;
        double conit = 0.5 / (E->nq + 2);
        for (m = 0; m < 3; m++) {
            nds_stats.nnewton++;
            if (!nds_f(C, tn, E->y, E->savf)) break;
            if (!newton) {
                for (size_t i = 0; i < d; i++) {
                    double s = E->h * E->savf[i] - ZROW(E, 1)[i];
                    E->del[i] = s - E->acor[i];
                    E->acor[i] = s;
                    E->y[i] = ZROW(E, 0)[i] + E->el[0] * s;
                }
                del = vnorm(E, E->del);
            } else {
                /* Newton on G(e) = h f(z0 + l0 e) - z1 - e:
                 * (I - h l0 J) x = h f - z1 - e, as (a I - J) x = a (...), a = 1/(h l0) */
                double a = 1.0 / hl0;
                for (size_t i = 0; i < d; i++)
                    E->del[i] = a * (E->h * E->savf[i] - ZROW(E, 1)[i] - E->acor[i]);
                nds_lu_solve(&E->lu, E->del);
                del = vnorm(E, E->del);
                for (size_t i = 0; i < d; i++) {
                    E->acor[i] += E->del[i];
                    E->y[i] = ZROW(E, 0)[i] + E->el[0] * E->acor[i];
                }
            }
            if (!(del == del)) break;
            if (m != 0) {
                double rm = 1024.0;
                if (del <= 1024.0 * delp) rm = del / delp;
                if (rm > rate) rate = rm;
                E->crate = fmax(0.2 * E->crate, rm);
            }
            double dcon = del * fmin(1.0, 1.5 * E->crate) / (E->tesco[1] * conit);
            if (dcon <= 1.0) { conv = true; break; }
            if (m >= 1 && del > 2.0 * delp) break;
            delp = del;
        }
        if (!newton && m >= 1 && rate > 0.0) {
            double pd = rate / fabs(E->h * E->el[0]);
            if (pd > E->pdest) E->pdest = pd;
            if (E->pdest > E->pdlast) E->pdlast = E->pdest;
        }
        if (!conv) {
            memcpy(E->z, E->zsave, sizeof(double) * (size_t)(E->nq + 1) * d);
            if (newton && !E->jcur) {
                if (new_jacobian(E, C, C->t, ZROW(E, 0))) continue;
            }
            nds_stats.rejects++;
            E->ncf++;
            E->rmax = 2.0;
            E->rh_pending = 0.25;
            E->lu_ok = false;
            if (E->ncf >= 10) return ND_ERR_NONCONV;
            continue;
        }
        E->jcur = false;
        double dsm = vnorm(E, E->acor) / E->tesco[1];
        if (dsm > 1.0) {
            memcpy(E->z, E->zsave, sizeof(double) * (size_t)(E->nq + 1) * d);
            nds_stats.rejects++;
            kflag--;
            E->rmax = 2.0;
            if (kflag <= -3) {
                /* repeated failures: order 1, h / 10, fresh derivative */
                double r = 0.1;
                if (fabs(E->h) * r < nds_hmin(C, C->t)) return ND_ERR_STEPSIZE;
                E->h *= r;
                if (!nds_f(C, C->t, ZROW(E, 0), E->savf)) return ND_ERR_SAMPLE;
                for (size_t i = 0; i < d; i++) ZROW(E, 1)[i] = E->h * E->savf[i];
                E->nq = 1; set_coeffs(E); E->ialth = 5; E->lu_ok = false;
                continue;
            }
            int maxq = E->meth == 1 ? E->maxq_a : E->maxq_b;
            double r = select_order(E, dsm, true, maxq);
            if (kflag <= -2 && r > 0.2) r = 0.2;
            E->rh_pending = r;
            continue;
        }
        /* ---- accepted ---- */
        if (getenv("NDS_DEBUG")) fprintf(stderr, "nord t=%g h=%g q=%d meth=%d dsm=%g\n", C->t, E->h, E->nq, E->meth, dsm);
        E->ncf = 0;
        E->nst++;
        for (int j = 0; j <= E->nq; j++) {
            double* zr = ZROW(E, j);
            double l = E->el[j];
            for (size_t i = 0; i < d; i++) zr[i] += l * E->acor[i];
        }
        memcpy(C->y_old, C->y, sizeof(double) * d);
        memcpy(C->f_old, C->f, sizeof(double) * d);
        C->t_old = C->t;
        C->t = tn;
        memcpy(C->y, ZROW(E, 0), sizeof(double) * d);
        for (size_t i = 0; i < d; i++) C->f[i] = ZROW(E, 1)[i] / E->h;
        E->ialth--;
        double rhn = 1.0;
        bool switched = lsoda_switch(E, C, dsm, &rhn);
        if (switched) {
            E->rh_pending = rhn > E->rmax ? E->rmax : rhn;
        } else if (E->ialth == 0) {
            int maxq = E->meth == 1 ? E->maxq_a : E->maxq_b;
            double r = select_order(E, dsm, false, maxq);
            E->rh_pending = r;
        } else if (E->ialth == 1) {
            int maxq = E->meth == 1 ? E->maxq_a : E->maxq_b;
            if (E->nq < maxq) memcpy(ZROW(E, NORD_MAXQ + 1), E->acor, sizeof(double) * d);
        }
        E->rmax = 10.0;
        return ND_OK;
    }
}

static void nord_dense(NdsEngine* E_, NdsCtx* C, double s, double* ys) {
    NordEngine* E = (NordEngine*)E_;
    size_t d = E->d;
    double x = (s - C->t) / E->h;      /* the array is at C->t, step E->h */
    for (size_t i = 0; i < d; i++) {
        double v = ZROW(E, E->nq)[i];
        for (int j = E->nq - 1; j >= 0; j--) v = v * x + ZROW(E, j)[i];
        ys[i] = v;
    }
}

static double nord_hnext(NdsEngine* E_) {
    NordEngine* E = (NordEngine*)E_;
    return fabs(E->h) * E->rh_pending;
}

static void nord_destroy(NdsEngine* E_) {
    NordEngine* E = (NordEngine*)E_;
    nds_lu_free(&E->lu);
    free(E->pv); free(E->acor2);
    free(E->z); free(E->zsave); free(E->acor); free(E->y); free(E->savf); free(E->ewt); free(E->del);
    free(E);
}

NdsEngine* nds_nordsieck_create(NdsCtx* C, int kind, int maxord_adams, int maxord_bdf) {
    cf_init();
    if ((kind == 1 || kind == 2) && !C->jac) return NULL;
    NordEngine* E = calloc(1, sizeof(*E));
    if (!E) return NULL;
    E->base.name = kind == 0 ? "Adams" : kind == 1 ? "BDF" : "LSODA";
    E->base.restart = nord_restart;
    E->base.step = nord_step;
    E->base.dense = nord_dense;
    E->base.hnext = nord_hnext;
    E->base.stiffness = NULL;
    E->base.destroy = nord_destroy;
    size_t d = C->d;
    E->d = d; E->kind = kind;
    E->maxq_a = maxord_adams < 1 ? 1 : (maxord_adams > NORD_MAXQ ? NORD_MAXQ : maxord_adams);
    E->maxq_b = maxord_bdf < 1 ? 1 : (maxord_bdf > 5 ? 5 : maxord_bdf);
    E->z = calloc((size_t)(NORD_MAXQ + 2) * d, sizeof(double));
    E->zsave = malloc(sizeof(double) * (size_t)(NORD_MAXQ + 2) * d);
    E->acor = malloc(sizeof(double) * d); E->y = malloc(sizeof(double) * d);
    E->savf = malloc(sizeof(double) * d); E->ewt = malloc(sizeof(double) * d);
    E->del = malloc(sizeof(double) * d);
    E->pv = calloc(d, sizeof(double)); E->acor2 = malloc(sizeof(double) * d);
    if (!E->pv || !E->acor2 || !E->z || !E->zsave || !E->acor || !E->y || !E->savf || !E->ewt || !E->del) { nord_destroy(&E->base); return NULL; }
    nds_lu_init(&E->lu, d, false);
    return &E->base;
}

/* ------------------------------------------------------------------ *
 *  Stepper entry and the legacy multistep entry point                 *
 * ------------------------------------------------------------------ */
const NdStepper nd_stepper_adams = {
    "Adams", ND_MULTISTEP, 12, 12, 0, NULL,
    "NDSolve`Adams[eqns, u, {x, xmin, xmax}]\n"
    "\tVariable-order (1-12) Adams-Moulton predictor-corrector in Nordsieck\n"
    "\tform (LSODE design): functional-iteration corrector, local error control\n"
    "\tand order/step selection every q+1 steps.  \"MaxDifferenceOrder\" -> q."
};

NdStatus nd_multistep_adams(NdProblem* P, const NdOpts* o, NdSolution* sol) {
    return nd_stiff_integrate(P, &nd_stepper_adams, o, sol);
}
