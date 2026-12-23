/* Mathilda — NDSolve at WorkingPrecision > MachinePrecision: extrapolation
 * methods (the reference's preferred high-precision integrators).
 *
 * A step of length H runs a simple base method with n_j substeps for the
 * columns j = 1, 2, ..., and the Aitken-Neville scheme extrapolates the
 * column values T_j1 to substep zero:
 *
 *   T_{j,l+1} = T_{j,l} + (T_{j,l} - T_{j-1,l}) / ((n_j / n_{j-l})^w - 1)
 *
 * where w = 2 for a base method with an h^2 error expansion and w = 1 for an
 * h expansion.  T_kk has order w k, and err_k = ||T_kk - T_{k-1,k-1}|| is the
 * error estimate of order w (k - 1) + 1.  The four bases:
 *
 *   ExplicitModifiedMidpoint / ExplicitMidpoint   Gragg's method, n_j = 2j, w = 2
 *                                                 (Gragg-Bulirsch-Stoer, ODEX)
 *   ExplicitEuler                                 n_j = j, w = 1
 *   LinearlyImplicitEuler                         n_j = j, w = 1 (SEULEX): each
 *       substep solves (I - h J) D = h f(t_i, z_i) + h^2 f_t with the Jacobian
 *       frozen at the step's start -- for stiff problems
 *   LinearlyImplicitMidpoint / ...ModifiedMidpoint  Bader-Deuflhard semi-
 *       implicit midpoint, n_j = 4j - 2, w = 2 (SODEX)
 *
 * Order and step size follow Hairer-Norsett-Wanner's ODEX controller: after
 * columns k-1, k, k+1 the step is accepted as soon as err <= 1 (or rejected
 * early when convergence by column k+1 is hopeless), and the next order is
 * the one minimising the work per unit step A_k / H_k, A_k the cost of k
 * columns.  At high precision the column count -- the order -- grows with
 * the digits asked for (order about 1.15 times the goal digits minimises
 * the work for w = 2, so 30 columns are allowed at 50 digits).  Every
 * coefficient is an exact rational (ratios of integers); the Jacobian and
 * the linear solves are MPFR. */
#include "ndsolve_mpfr_internal.h"

#ifdef USE_MPFR
#include "ndsolve_events.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define MPX_KCAP 80

typedef struct {
    MpCtx* C;
    MpExtrapBase base;
    int w;                  /* expansion power        */
    int KM;                 /* max columns            */
    bool li;                /* linearly implicit      */
    long nj[MPX_KCAP + 2];
    double A[MPX_KCAP + 2]; /* work of j columns      */
    /* scratch */
    mpfr_t *z0, *z1, *z2, *f, *D, *r, *F0, *J, *ft;
    mpfr_t *prev, *cur;     /* Neville rows: KM * d each */
    MpLU lu;
    bool jac_ok;            /* J, ft valid at the step's start */
    mpfr_t h, ti, tmp, q;
} Mpx;

static long mpx_seq(MpExtrapBase b, int j) {
    switch (b) {
    case MPX_MIDPOINT:    return 2L * j;
    case MPX_LI_MIDPOINT: return 4L * j - 2;
    default:              return j;
    }
}

/* LU of I - h J */
static bool mpx_factor(Mpx* X) {
    size_t d = X->C->d;
    for (size_t i = 0; i < d; i++)
        for (size_t j = 0; j < d; j++) {
            mpfr_mul(X->lu.a[i*d + j], X->J[i*d + j], X->h, MPFR_RNDN);
            mpfr_neg(X->lu.a[i*d + j], X->lu.a[i*d + j], MPFR_RNDN);
            if (i == j) mpfr_add_ui(X->lu.a[i*d + j], X->lu.a[i*d + j], 1, MPFR_RNDN);
        }
    X->C->nlu++;
    return mp_lu_factor(&X->lu);
}

/* T_j1 for the step (t, Y) -> t + H with n substeps, into out.  *unstable
 * is set when a linearly implicit column diverges (the step must shrink). */
static bool mpx_column(Mpx* X, const mpfr_t t, mpfr_t* Y, const mpfr_t H, long n,
                       mpfr_t* out, bool* unstable) {
    MpCtx* C = X->C;
    size_t d = C->d;
    mpfr_div_si(X->h, H, n, MPFR_RNDN);
    switch (X->base) {
    case MPX_MIDPOINT: {
        /* z1 = z0 + h f0;  z_{i+1} = z_{i-1} + 2 h f(z_i) */
        for (size_t i = 0; i < d; i++) {
            mpfr_set(X->z0[i], Y[i], MPFR_RNDN);
            mpfr_fma(X->z1[i], X->h, X->F0[i], Y[i], MPFR_RNDN);
        }
        mpfr_mul_2ui(X->q, X->h, 1, MPFR_RNDN);
        for (long s = 1; s < n; s++) {
            mpfr_mul_si(X->ti, X->h, s, MPFR_RNDN);
            mpfr_add(X->ti, X->ti, t, MPFR_RNDN);
            if (!mpc_rhs(C, X->ti, X->z1, X->f)) return false;
            for (size_t i = 0; i < d; i++) {
                mpfr_fma(X->z0[i], X->q, X->f[i], X->z0[i], MPFR_RNDN);
                mpfr_swap(X->z0[i], X->z1[i]);
            }
        }
        for (size_t i = 0; i < d; i++) mpfr_set(out[i], X->z1[i], MPFR_RNDN);
        return true;
    }
    case MPX_EULER: {
        for (size_t i = 0; i < d; i++) mpfr_fma(X->z1[i], X->h, X->F0[i], Y[i], MPFR_RNDN);
        for (long s = 1; s < n; s++) {
            mpfr_mul_si(X->ti, X->h, s, MPFR_RNDN);
            mpfr_add(X->ti, X->ti, t, MPFR_RNDN);
            if (!mpc_rhs(C, X->ti, X->z1, X->f)) return false;
            for (size_t i = 0; i < d; i++) mpfr_fma(X->z1[i], X->h, X->f[i], X->z1[i], MPFR_RNDN);
        }
        for (size_t i = 0; i < d; i++) mpfr_set(out[i], X->z1[i], MPFR_RNDN);
        return true;
    }
    case MPX_LI_EULER: {
        /* (I - h J) D_i = h f(t_i, z_i) + h^2 f_t,  z_{i+1} = z_i + D_i */
        if (!mpx_factor(X)) { *unstable = true; return false; }
        mpfr_mul(X->q, X->h, X->h, MPFR_RNDN);
        double del0 = 0.0;
        for (size_t i = 0; i < d; i++) mpfr_set(X->z1[i], Y[i], MPFR_RNDN);
        for (long s = 0; s < n; s++) {
            mpfr_ptr* fs = NULL; (void)fs;
            if (s == 0) for (size_t i = 0; i < d; i++) mpfr_set(X->f[i], X->F0[i], MPFR_RNDN);
            else {
                mpfr_mul_si(X->ti, X->h, s, MPFR_RNDN);
                mpfr_add(X->ti, X->ti, t, MPFR_RNDN);
                if (!mpc_rhs(C, X->ti, X->z1, X->f)) return false;
            }
            for (size_t i = 0; i < d; i++) {
                mpfr_mul(X->D[i], X->h, X->f[i], MPFR_RNDN);
                mpfr_fma(X->D[i], X->q, X->ft[i], X->D[i], MPFR_RNDN);
            }
            mp_lu_solve(&X->lu, X->D);
            if (s <= 1 && n >= 2) {
                /* divergence of the frozen-Jacobian iteration: the stiff
                 * components are not damped at this step size */
                double del = mpc_err(C, X->D, Y, NULL);
                if (s == 0) del0 = del;
                else if (del0 > 1e-300 && del > 2.0 * del0 && del > 1.0) { *unstable = true; return false; }
            }
            for (size_t i = 0; i < d; i++) mpfr_add(X->z1[i], X->z1[i], X->D[i], MPFR_RNDN);
        }
        for (size_t i = 0; i < d; i++) mpfr_set(out[i], X->z1[i], MPFR_RNDN);
        return true;
    }
    case MPX_LI_MIDPOINT: {
        /* Bader-Deuflhard:  D_0 = (I - hJ)^-1 (h f0 + h^2 f_t),  z1 = z0 + D_0,
         * D_i = D_{i-1} + 2 (I - hJ)^-1 (h f(z_i) - D_{i-1}),  z_{i+1} = z_i + D_i,
         * smoothing: T = z_n + (I - hJ)^-1 (h f(z_n) - D_{n-1}) */
        if (!mpx_factor(X)) { *unstable = true; return false; }
        mpfr_mul(X->q, X->h, X->h, MPFR_RNDN);
        for (size_t i = 0; i < d; i++) {
            mpfr_mul(X->D[i], X->h, X->F0[i], MPFR_RNDN);
            mpfr_fma(X->D[i], X->q, X->ft[i], X->D[i], MPFR_RNDN);
        }
        mp_lu_solve(&X->lu, X->D);
        double del0 = mpc_err(C, X->D, Y, NULL);
        for (size_t i = 0; i < d; i++) mpfr_add(X->z1[i], Y[i], X->D[i], MPFR_RNDN);
        for (long s = 1; s <= n; s++) {
            mpfr_mul_si(X->ti, X->h, s, MPFR_RNDN);
            mpfr_add(X->ti, X->ti, t, MPFR_RNDN);
            if (!mpc_rhs(C, X->ti, X->z1, X->f)) return false;
            for (size_t i = 0; i < d; i++) {
                mpfr_mul(X->r[i], X->h, X->f[i], MPFR_RNDN);
                mpfr_sub(X->r[i], X->r[i], X->D[i], MPFR_RNDN);
            }
            mp_lu_solve(&X->lu, X->r);
            if (s == n) {
                for (size_t i = 0; i < d; i++) mpfr_add(out[i], X->z1[i], X->r[i], MPFR_RNDN);
                break;
            }
            for (size_t i = 0; i < d; i++) {
                mpfr_mul_2ui(X->r[i], X->r[i], 1, MPFR_RNDN);
                mpfr_add(X->D[i], X->D[i], X->r[i], MPFR_RNDN);
            }
            if (s == 1) {
                double del = mpc_err(C, X->D, Y, NULL);
                if (del0 > 1e-300 && del > 2.0 * del0 && del > 1.0) { *unstable = true; return false; }
            }
            for (size_t i = 0; i < d; i++) mpfr_add(X->z1[i], X->z1[i], X->D[i], MPFR_RNDN);
        }
        return true;
    }
    }
    return false;
}

/* Row j of the Neville tableau: cur[0..j) from prev[0..j-1) and T_j1. */
static void mpx_neville(Mpx* X, int j) {
    size_t d = X->C->d;
    for (int l = 1; l < j; l++) {
        /* cur[l] = cur[l-1] + (cur[l-1] - prev[l-1]) / ((n_j / n_{j-l})^w - 1) */
        double ratio = (double)X->nj[j] / (double)X->nj[j - l];
        mpfr_set_si(X->q, X->nj[j], MPFR_RNDN);
        mpfr_div_si(X->q, X->q, X->nj[j - l], MPFR_RNDN);
        if (X->w == 2) mpfr_sqr(X->q, X->q, MPFR_RNDN);
        mpfr_sub_ui(X->q, X->q, 1, MPFR_RNDN);
        (void)ratio;
        for (size_t i = 0; i < d; i++) {
            mpfr_ptr c0 = X->cur[(size_t)(l - 1) * d + i];
            mpfr_sub(X->tmp, c0, X->prev[(size_t)(l - 1) * d + i], MPFR_RNDN);
            mpfr_div(X->tmp, X->tmp, X->q, MPFR_RNDN);
            mpfr_add(X->cur[(size_t)l * d + i], c0, X->tmp, MPFR_RNDN);
        }
    }
}

static void mpx_swap_rows(Mpx* X) { mpfr_t* s = X->prev; X->prev = X->cur; X->cur = s; }

/* The step's start data: F0 = f(t, Y) is the caller's; J, f_t for the
 * linearly implicit bases. */
static bool mpx_prepare(Mpx* X, const mpfr_t t, mpfr_t* Y) {
    if (!X->li || X->jac_ok) return true;
    if (!mpc_jac(X->C, t, Y, X->F0, X->J, X->ft)) return false;
    X->jac_ok = true;
    return true;
}

/* A plain extrapolated step with k columns (event location's advance). */
typedef struct { Mpx* X; mpfr_ptr ta; mpfr_t* Ya; mpfr_t* Fa; int k; mpfr_ptr H; } MpxAdv;
static bool mpx_advance(void* ctx, const mpfr_t s, mpfr_t* Ys) {
    MpxAdv* a = (MpxAdv*)ctx;
    Mpx* X = a->X;
    size_t d = X->C->d;
    mpfr_sub(a->H, s, a->ta, MPFR_RNDN);
    if (mpfr_zero_p(a->H)) { for (size_t i = 0; i < d; i++) mpfr_set(Ys[i], a->Ya[i], MPFR_RNDN); return true; }
    for (size_t i = 0; i < d; i++) mpfr_set(X->F0[i], a->Fa[i], MPFR_RNDN);
    for (int j = 1; j <= a->k; j++) {
        bool unst = false;
        if (!mpx_column(X, a->ta, a->Ya, a->H, X->nj[j], X->cur, &unst)) return false;
        mpx_neville(X, j);
        mpx_swap_rows(X);
    }
    for (size_t i = 0; i < d; i++) mpfr_set(Ys[i], X->prev[(size_t)(a->k - 1) * d + i], MPFR_RNDN);
    return true;
}

NdStatus mp_extrap_dir(MpCtx* C, MpSol* sol, MpExtrapBase base, int kmax_user,
                       const mpfr_t t0, mpfr_t* Y0, const mpfr_t target, int64_t* budget) {
    NdProblem* P = C->P;
    size_t d = C->d;
    long bits = C->bits;
    int cmp0 = mpfr_cmp(target, t0);
    if (cmp0 == 0) return ND_OK;
    double dir = cmp0 > 0 ? 1.0 : -1.0;
    double span = fabs(P->tmax - P->tmin);

    Mpx X; memset(&X, 0, sizeof X);
    X.C = C; X.base = base;
    X.w = (base == MPX_MIDPOINT || base == MPX_LI_MIDPOINT) ? 2 : 1;
    X.li = (base == MPX_LI_EULER || base == MPX_LI_MIDPOINT);
    /* columns: the work optimum is near k = 0.58 D (w = 2) or 1.15 D (w = 1)
     * for D goal digits; allow some headroom above it */
    double D = C->tol.digits > 1.0 ? C->tol.digits : 1.0;
    int KM = (X.w == 2) ? (int)ceil(0.75 * D) + 3 : (int)ceil(1.3 * D) + 3;
    if (KM < 8) KM = 8;
    if (kmax_user > 0) KM = kmax_user + 1;
    if (KM > MPX_KCAP) KM = MPX_KCAP;
    X.KM = KM;
    for (int j = 1; j <= KM + 1; j++) X.nj[j] = mpx_seq(base, j);
    /* cost model: one f evaluation = 1, a Jacobian ~ d evaluations, an LU ~
     * d^3/3 multiplications against a tape of that many nodes */
    double nodes = C->tape ? (double)nd_taylor_node_count(C->tape) : 10.0 * (double)d;
    double wlu = X.li ? 1.0 + (double)(d * d * d) / (3.0 * (nodes > 1.0 ? nodes : 1.0)) : 0.0;
    double wjac = X.li ? (double)d : 0.0;
    X.A[1] = (double)X.nj[1] + 1.0 + wjac + wlu;
    for (int j = 2; j <= KM + 1; j++) X.A[j] = X.A[j - 1] + (double)X.nj[j] + wlu;

    X.z0 = mp_vec(d, bits); X.z1 = mp_vec(d, bits); X.z2 = mp_vec(d, bits);
    X.f = mp_vec(d, bits); X.D = mp_vec(d, bits); X.r = mp_vec(d, bits);
    X.F0 = mp_vec(d, bits); X.ft = mp_vec(d, bits);
    X.J = mp_vec(d * d, bits);
    X.prev = mp_vec((size_t)(KM + 1) * d, bits);
    X.cur = mp_vec((size_t)(KM + 1) * d, bits);
    if (X.li) mp_lu_init(&X.lu, d, bits);
    mpfr_inits2(bits, X.h, X.ti, X.tmp, X.q, (mpfr_ptr)0);

    mpfr_t* Y = mp_vec(d, bits);
    mpfr_t* Yn = mp_vec(d, bits);
    mpfr_t* Fs = mp_vec(d, bits);
    mpfr_t* Yev = mp_vec(d, bits); mpfr_t* Yr = mp_vec(d, bits);
    mpfr_t t, H, rem, tb, te, Hev;
    mpfr_inits2(bits, t, H, rem, tb, te, Hev, (mpfr_ptr)0);
    mpfr_set(t, t0, MPFR_RNDN);
    for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Y0[i], MPFR_RNDN);
    NdStatus st = ND_OK;
    double err[MPX_KCAP + 2], hh[MPX_KCAP + 2], W[MPX_KCAP + 2];
    int k = (X.w == 2) ? (int)lround(0.58 * D) + 1 : (int)lround(1.0 * D) + 1;
    if (k < 2) k = 2;
    if (k > KM - 1) k = KM - 1;
    if (!mpc_rhs(C, t, Y, X.F0)) { st = ND_ERR_SAMPLE; goto out; }
    double Hcur = mpc_initial_step(C, t, Y, X.F0, X.w * k, span);
    if (X.li && Hcur < 1e-3 * span && C->o->starting_step <= 0.0) Hcur = 1e-3 * span;
    double hcap = mpc_step_cap(C);
    bool reject = false, first = true;
    if (P->events) nd_events_begin_mp(P, t0, Y0, bits);

    for (;;) {
        mpfr_sub(rem, target, t, MPFR_RNDN);
        double remd = mpfr_get_d(rem, MPFR_RNDN);
        if (mpfr_zero_p(rem) || dir * remd <= 0.0) break;
        remd = fabs(remd);
        double hm = Hcur < hcap ? Hcur : hcap;
        double tscale = fabs(mpfr_get_d(t, MPFR_RNDN)) + span;
        if (!(hm > tscale * ldexp(1.0, -(int)C->ubits + 8))) { st = ND_ERR_STEPSIZE; break; }
        if (--(*budget) < 0) { st = ND_ERR_MAXSTEPS; break; }
        bool last = hm >= remd;
        if (last) mpfr_set(H, rem, MPFR_RNDN); else mpfr_set_d(H, dir * hm, MPFR_RNDN);
        double Hd = fabs(mpfr_get_d(H, MPFR_RNDN));
        if (!mpx_prepare(&X, t, Y)) { st = ND_ERR_SAMPLE; break; }

        int kc = 0, jtop = (first || reject) ? k : k + 1;
        if (jtop > KM) jtop = KM;
        bool accept = false, fail = false;
        for (int j = 1; j <= jtop; j++) {
            bool unst = false;
            if (!mpx_column(&X, t, Y, H, X.nj[j], X.cur, &unst)) { fail = true; break; }
            mpx_neville(&X, j);
            if (j >= 2) {
                double e = mpc_err_diff(C, &X.cur[(size_t)(j - 1) * d], &X.prev[(size_t)(j - 2) * d], Y);
                err[j] = e;
                double expo = 1.0 / (double)(X.w * (j - 1) + 1);
                double facmin = pow(0.02, expo);
                double fac = pow(e / 0.65, expo) / 0.94;
                if (fac < facmin) fac = facmin;
                if (fac > 4.0 / facmin) fac = 4.0 / facmin;
                hh[j] = Hd / fac;
                W[j] = X.A[j] / hh[j];
            }
            mpx_swap_rows(&X);          /* prev = row j */
            if (j < 2) continue;
            if (first || reject) {
                if (err[j] <= 1.0) { kc = j; accept = true; break; }
                if (j == jtop) { kc = j; break; }
                continue;
            }
            if (j == k - 1 && k > 2) {
                if (err[j] <= 1.0) { kc = j; accept = true; break; }
                double lim = (double)X.nj[k + 1] * (double)X.nj[k] / ((double)X.nj[1] * (double)X.nj[1]);
                if (X.w == 2) lim *= lim;
                if (err[j] > lim) { kc = j; break; }
            } else if (j == k) {
                if (err[j] <= 1.0) { kc = j; accept = true; break; }
                double lim = (double)X.nj[k + 1] / (double)X.nj[1];
                if (X.w == 2) lim *= lim;
                if (err[j] > lim || j == KM) { kc = j; break; }
            } else if (j == k + 1) {
                kc = j;
                if (err[j] <= 1.0) accept = true;
                break;
            }
        }
        if (fail || kc < 2) {
            /* a failed evaluation or an unstable linearly implicit column */
            Hcur = 0.5 * Hd; reject = true; C->nrej++;
            if (k > 2) k--;
            continue;
        }
        if (!accept) {
            k = kc < k ? kc : k;
            if (k > KM - 1) k = KM - 1;
            if (k > 2 && W[k - 1] < 0.9 * W[k]) k--;
            Hcur = hh[k] < Hd ? hh[k] : 0.5 * Hd;
            reject = true; C->nrej++;
            continue;
        }
        /* accepted: the value is T_{kc,kc} (prev row, entry kc-1) */
        for (size_t i = 0; i < d; i++) mpfr_set(Yn[i], X.prev[(size_t)(kc - 1) * d + i], MPFR_RNDN);
        int kopt;
        if (kc == 2) { kopt = 3 < KM - 1 ? 3 : KM - 1; if (reject) kopt = 2; }
        else if (kc <= k) {
            kopt = kc;
            if (W[kc - 1] < 0.9 * W[kc]) kopt = kc - 1;
            if (W[kc] < 0.9 * W[kc - 1]) kopt = kc + 1 < KM - 1 ? kc + 1 : KM - 1;
        } else {
            kopt = kc - 1;
            if (kc > 3 && W[kc - 2] < 0.9 * W[kc - 1]) kopt = kc - 2;
            if (W[kc] < 0.9 * W[kopt]) kopt = kc < KM - 1 ? kc : KM - 1;
        }
        double Hnew;
        if (reject) { k = kopt < kc ? kopt : kc; Hnew = Hd < hh[k] ? Hd : hh[k]; }
        else {
            if (kopt <= kc) Hnew = hh[kopt];
            else if (kc < k && W[kc] < 0.9 * W[kc - 1]) Hnew = hh[kc] * X.A[kopt + 1] / X.A[kc];
            else Hnew = hh[kc] * X.A[kopt] / X.A[kc];
            k = kopt;
        }
        if (k < 2) k = 2;
        reject = false; first = false;

        if (last) mpfr_set(tb, target, MPFR_RNDN); else mpfr_add(tb, t, H, MPFR_RNDN);
        int ev = -1;
        if (P->events) {
            for (size_t i = 0; i < d; i++) mpfr_set(Fs[i], X.F0[i], MPFR_RNDN);
            MpxAdv a = { &X, t, Y, Fs, kc, Hev };
            ev = nd_events_locate_mp(P, t, Y, tb, Yn, mpx_advance, &a, te, Yev, bits, C->ubits);
            if (ev >= 0) {
                mpfr_set(tb, te, MPFR_RNDN);
                for (size_t i = 0; i < d; i++) mpfr_set(Yn[i], Yev[i], MPFR_RNDN);
            }
        }
        mpfr_set(t, tb, MPFR_RNDN);
        for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yn[i], MPFR_RNDN);
        X.jac_ok = false;
        if (!mpc_rhs(C, t, Y, X.F0)) { st = ND_ERR_SAMPLE; break; }
        if (!mpc_push(C, sol, t, Y, X.F0)) { st = ND_ERR_SAMPLE; break; }
        mpc_step_monitor(C, t, Y);
        if (ev >= 0) {
            unsigned fl = nd_events_fire_mp(P, ev, t, Y, Yr, bits);
            if (fl & ND_EVF_STOP) break;
            if (fl & ND_EVF_RESET) {
                for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yr[i], MPFR_RNDN);
                if (!mpc_rhs(C, t, Y, X.F0) || !mpc_push(C, sol, t, Y, X.F0)) { st = ND_ERR_SAMPLE; break; }
                mpsol_order_jump(sol, (int)dir);
            }
            continue;
        }
        if (!(last && Hnew < hm)) Hcur = Hnew;
    }
out:
    mp_vec_free(X.z0, d); mp_vec_free(X.z1, d); mp_vec_free(X.z2, d);
    mp_vec_free(X.f, d); mp_vec_free(X.D, d); mp_vec_free(X.r, d);
    mp_vec_free(X.F0, d); mp_vec_free(X.ft, d); mp_vec_free(X.J, d * d);
    mp_vec_free(X.prev, (size_t)(KM + 1) * d); mp_vec_free(X.cur, (size_t)(KM + 1) * d);
    if (X.li) mp_lu_clear(&X.lu);
    mpfr_clears(X.h, X.ti, X.tmp, X.q, (mpfr_ptr)0);
    mp_vec_free(Y, d); mp_vec_free(Yn, d); mp_vec_free(Fs, d);
    mp_vec_free(Yev, d); mp_vec_free(Yr, d);
    mpfr_clears(t, H, rem, tb, te, Hev, (mpfr_ptr)0);
    return st;
}

#endif /* USE_MPFR */
