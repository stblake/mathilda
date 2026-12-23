/* Mathilda — NDSolve at WorkingPrecision > MachinePrecision: explicit
 * Runge-Kutta with exact tableaux.
 *
 * Every coefficient is an exact rational, rounded once to the working
 * precision.  (A tableau typed as doubles satisfies its order conditions
 * only to ~1e-17: the method's truncation error then floors there however
 * small the step and however high the working precision.)  Each table below
 * was generated from exact fractions and checked against every rooted-tree
 * order condition up to its order (benchmarks/ndsolve/mpfr/ordercheck.py):
 *
 *   order  name                      stages  embedded   source
 *     1    explicit Euler              1     doubling
 *     2    explicit midpoint           2     doubling
 *     2    Heun-Euler 2(1)             2     order 1
 *     3    Bogacki-Shampine 3(2)       4     order 2    FSAL (scipy RK23)
 *     4    classical Runge-Kutta       4     doubling
 *     5    Dormand-Prince 5(4)         7     order 4    FSAL (scipy RK45)
 *     7    Fehlberg 7(8)               13    order 8
 *     8    Fehlberg 8(7)               13    order 7    (local extrapolation)
 *
 * A method without an embedded formula is error-controlled by step doubling
 * (two half steps against one full step; the difference over 2^p - 1).
 * "DifferenceOrder" -> 6 runs the order-7 pair and 9 the order-8 pair (no
 * exact rational pair of those orders is tabulated here); DOP853's
 * coefficients are irrational and published to 30 digits only, so at the
 * working precision "DOP853" is the exact Fehlberg 8(7) pair. */
#include "ndsolve_mpfr_internal.h"

#ifdef USE_MPFR
#include "ndsolve_events.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static const long EU_C[1][2] = { {0,1} };
static const long EU_A[1][2] = {
    {0,1} };
static const long EU_B[1][2] = { {1,1} };
static const long MP_C[2][2] = { {0,1}, {1,2} };
static const long MP_A[4][2] = {
    {0,1}, {0,1},
    {1,2}, {0,1} };
static const long MP_B[2][2] = { {0,1}, {1,1} };
static const long RK4_C[4][2] = { {0,1}, {1,2}, {1,2}, {1,1} };
static const long RK4_A[16][2] = {
    {0,1}, {0,1}, {0,1}, {0,1},
    {1,2}, {0,1}, {0,1}, {0,1},
    {0,1}, {1,2}, {0,1}, {0,1},
    {0,1}, {0,1}, {1,1}, {0,1} };
static const long RK4_B[4][2] = { {1,6}, {1,3}, {1,3}, {1,6} };
static const long HE21_C[2][2] = { {0,1}, {1,1} };
static const long HE21_A[4][2] = {
    {0,1}, {0,1},
    {1,1}, {0,1} };
static const long HE21_B[2][2] = { {1,2}, {1,2} };
static const long HE21_E[2][2] = { {-1,2}, {1,2} };
static const long BS32_C[4][2] = { {0,1}, {1,2}, {3,4}, {1,1} };
static const long BS32_A[16][2] = {
    {0,1}, {0,1}, {0,1}, {0,1},
    {1,2}, {0,1}, {0,1}, {0,1},
    {0,1}, {3,4}, {0,1}, {0,1},
    {2,9}, {1,3}, {4,9}, {0,1} };
static const long BS32_B[4][2] = { {2,9}, {1,3}, {4,9}, {0,1} };
static const long BS32_E[4][2] = { {-5,72}, {1,12}, {1,9}, {-1,8} };
static const long DP54_C[7][2] = { {0,1}, {1,5}, {3,10}, {4,5}, {8,9}, {1,1}, {1,1} };
static const long DP54_A[49][2] = {
    {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {1,5}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {3,40}, {9,40}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {44,45}, {-56,15}, {32,9}, {0,1}, {0,1}, {0,1}, {0,1},
    {19372,6561}, {-25360,2187}, {64448,6561}, {-212,729}, {0,1}, {0,1}, {0,1},
    {9017,3168}, {-355,33}, {46732,5247}, {49,176}, {-5103,18656}, {0,1}, {0,1},
    {35,384}, {0,1}, {500,1113}, {125,192}, {-2187,6784}, {11,84}, {0,1} };
static const long DP54_B[7][2] = { {35,384}, {0,1}, {500,1113}, {125,192}, {-2187,6784}, {11,84}, {0,1} };
static const long DP54_E[7][2] = { {71,57600}, {0,1}, {-71,16695}, {71,1920}, {-17253,339200}, {22,525}, {-1,40} };
static const long RKF87_C[13][2] = { {0,1}, {2,27}, {1,9}, {1,6}, {5,12}, {1,2}, {5,6}, {1,6}, {2,3}, {1,3}, {1,1}, {0,1}, {1,1} };
static const long RKF87_A[169][2] = {
    {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {2,27}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {1,36}, {1,12}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {1,24}, {0,1}, {1,8}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {5,12}, {0,1}, {-25,16}, {25,16}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {1,20}, {0,1}, {0,1}, {1,4}, {1,5}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {-25,108}, {0,1}, {0,1}, {125,108}, {-65,27}, {125,54}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {31,300}, {0,1}, {0,1}, {0,1}, {61,225}, {-2,9}, {13,900}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {2,1}, {0,1}, {0,1}, {-53,6}, {704,45}, {-107,9}, {67,90}, {3,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {-91,108}, {0,1}, {0,1}, {23,108}, {-976,135}, {311,54}, {-19,60}, {17,6}, {-1,12}, {0,1}, {0,1}, {0,1}, {0,1},
    {2383,4100}, {0,1}, {0,1}, {-341,164}, {4496,1025}, {-301,82}, {2133,4100}, {45,82}, {45,164}, {18,41}, {0,1}, {0,1}, {0,1},
    {3,205}, {0,1}, {0,1}, {0,1}, {0,1}, {-6,41}, {-3,205}, {-3,41}, {3,41}, {6,41}, {0,1}, {0,1}, {0,1},
    {-1777,4100}, {0,1}, {0,1}, {-341,164}, {4496,1025}, {-289,82}, {2193,4100}, {51,82}, {33,164}, {12,41}, {0,1}, {1,1}, {0,1} };
static const long RKF87_B[13][2] = { {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {34,105}, {9,35}, {9,35}, {9,280}, {9,280}, {0,1}, {41,840}, {41,840} };
static const long RKF87_E[13][2] = { {-41,840}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {-41,840}, {41,840}, {41,840} };
static const long RKF78_C[13][2] = { {0,1}, {2,27}, {1,9}, {1,6}, {5,12}, {1,2}, {5,6}, {1,6}, {2,3}, {1,3}, {1,1}, {0,1}, {1,1} };
static const long RKF78_A[169][2] = {
    {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {2,27}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {1,36}, {1,12}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {1,24}, {0,1}, {1,8}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {5,12}, {0,1}, {-25,16}, {25,16}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {1,20}, {0,1}, {0,1}, {1,4}, {1,5}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {-25,108}, {0,1}, {0,1}, {125,108}, {-65,27}, {125,54}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {31,300}, {0,1}, {0,1}, {0,1}, {61,225}, {-2,9}, {13,900}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {2,1}, {0,1}, {0,1}, {-53,6}, {704,45}, {-107,9}, {67,90}, {3,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1},
    {-91,108}, {0,1}, {0,1}, {23,108}, {-976,135}, {311,54}, {-19,60}, {17,6}, {-1,12}, {0,1}, {0,1}, {0,1}, {0,1},
    {2383,4100}, {0,1}, {0,1}, {-341,164}, {4496,1025}, {-301,82}, {2133,4100}, {45,82}, {45,164}, {18,41}, {0,1}, {0,1}, {0,1},
    {3,205}, {0,1}, {0,1}, {0,1}, {0,1}, {-6,41}, {-3,205}, {-3,41}, {3,41}, {6,41}, {0,1}, {0,1}, {0,1},
    {-1777,4100}, {0,1}, {0,1}, {-341,164}, {4496,1025}, {-289,82}, {2193,4100}, {51,82}, {33,164}, {12,41}, {0,1}, {1,1}, {0,1} };
static const long RKF78_B[13][2] = { {41,840}, {0,1}, {0,1}, {0,1}, {0,1}, {34,105}, {9,35}, {9,35}, {9,280}, {9,280}, {41,840}, {0,1}, {0,1} };
static const long RKF78_E[13][2] = { {41,840}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {0,1}, {41,840}, {-41,840}, {-41,840} };

#define TAB(nm, ord, eord, st, fs, ad, E, label) \
    { ord, eord, st, fs, ad, nm##_C, nm##_A, nm##_B, E, label }
static const MpErkTableau MP_TABS[] = {
    TAB(EU,    1, 1, 1,  false, false, NULL,     "ExplicitEuler"),
    TAB(MP,    2, 2, 2,  false, false, NULL,     "ExplicitMidpoint"),
    TAB(HE21,  2, 1, 2,  false, true,  HE21_E,  "HeunEuler21"),
    TAB(BS32,  3, 2, 4,  true,  true,  BS32_E,  "BogackiShampine32"),
    TAB(RK4,   4, 4, 4,  false, false, NULL,     "RK4"),
    TAB(DP54,  5, 4, 7,  true,  true,  DP54_E,  "DormandPrince54"),
    TAB(RKF78, 7, 7, 13, false, true,  RKF78_E, "Fehlberg78"),
    TAB(RKF87, 8, 7, 13, false, true,  RKF87_E, "Fehlberg87"),
};
enum { T_EU, T_MP, T_HE21, T_BS32, T_RK4, T_DP54, T_RKF78, T_RKF87 };

const MpErkTableau* mp_erk_lookup(const char* name, int order) {
    if (name) {
        if (!strcmp(name, "ExplicitEuler")) return &MP_TABS[T_EU];
        if (!strcmp(name, "ExplicitMidpoint")) return &MP_TABS[T_MP];
        if (!strcmp(name, "RK4") || !strcmp(name, "RungeKutta")) return &MP_TABS[T_RK4];
        if (!strcmp(name, "RK23")) return &MP_TABS[T_BS32];
        if (!strcmp(name, "RK45") || !strcmp(name, "Dopri5") || !strcmp(name, "DOPRI5"))
            return &MP_TABS[T_DP54];
        if (!strcmp(name, "DOP853") || !strcmp(name, "Dop853")) return &MP_TABS[T_RKF87];
    }
    /* "ExplicitRungeKutta" by "DifferenceOrder" */
    switch (order) {
    case 1: return &MP_TABS[T_HE21];      /* the 2(1) pair: order 1 controlled */
    case 2: return &MP_TABS[T_HE21];
    case 3: return &MP_TABS[T_BS32];
    case 4: return &MP_TABS[T_RK4];       /* step doubling: a full-order estimate */
    case 5: return &MP_TABS[T_DP54];
    case 6: case 7: return &MP_TABS[T_RKF78];
    default: return &MP_TABS[T_RKF87];
    }
}

typedef struct { int s; mpfr_t* c; mpfr_t* a; mpfr_t* b; mpfr_t* e; } MpTab;

static void q_set(mpfr_t x, const long q[2]) {
    mpfr_set_si(x, q[0], MPFR_RNDN);
    if (q[1] != 1) mpfr_div_si(x, x, q[1], MPFR_RNDN);
}
static void mptab_init(MpTab* M, const MpErkTableau* T, long bits) {
    int s = T->s;
    M->s = s;
    M->c = mp_vec((size_t)s, bits); M->b = mp_vec((size_t)s, bits);
    M->e = mp_vec((size_t)s, bits); M->a = mp_vec((size_t)(s * s), bits);
    for (int i = 0; i < s; i++) {
        q_set(M->c[i], T->c[i]); q_set(M->b[i], T->b[i]);
        if (T->e) q_set(M->e[i], T->e[i]); else mpfr_set_zero(M->e[i], 1);
        for (int j = 0; j < s; j++) q_set(M->a[i*s + j], T->a[i*s + j]);
    }
}
static void mptab_clear(MpTab* M) {
    int s = M->s;
    mp_vec_free(M->c, (size_t)s); mp_vec_free(M->b, (size_t)s);
    mp_vec_free(M->e, (size_t)s); mp_vec_free(M->a, (size_t)(s * s));
}

/* One step from (t, Y) by h: Yn, and (Ye != NULL, adaptive) the embedded
 * error estimate.  K holds s*d stage slopes; k0_valid says K[0..d) already
 * holds f(t, Y) (FSAL). */
static bool erk_step(MpCtx* C, const MpTab* M, const mpfr_t t, mpfr_t* Y, const mpfr_t h,
                     mpfr_t* Yn, mpfr_t* Ye, mpfr_t* K, bool k0_valid,
                     mpfr_t* tmp, mpfr_t acc, mpfr_t ts) {
    size_t d = C->d;
    int s = M->s;
    if (!k0_valid && !mpc_rhs(C, t, Y, &K[0])) return false;
    for (int st = 1; st < s; st++) {
        for (size_t i = 0; i < d; i++) {
            mpfr_set_zero(acc, 1);
            for (int j = 0; j < st; j++)
                if (!mpfr_zero_p(M->a[st*s + j])) mpfr_fma(acc, K[(size_t)j*d + i], M->a[st*s + j], acc, MPFR_RNDN);
            mpfr_fma(tmp[i], acc, h, Y[i], MPFR_RNDN);
        }
        mpfr_fma(ts, h, M->c[st], t, MPFR_RNDN);
        if (!mpc_rhs(C, ts, tmp, &K[(size_t)st*d])) return false;
    }
    for (size_t i = 0; i < d; i++) {
        mpfr_set_zero(acc, 1);
        for (int j = 0; j < s; j++)
            if (!mpfr_zero_p(M->b[j])) mpfr_fma(acc, K[(size_t)j*d + i], M->b[j], acc, MPFR_RNDN);
        mpfr_fma(Yn[i], acc, h, Y[i], MPFR_RNDN);
        if (Ye) {
            mpfr_set_zero(acc, 1);
            for (int j = 0; j < s; j++)
                if (!mpfr_zero_p(M->e[j])) mpfr_fma(acc, K[(size_t)j*d + i], M->e[j], acc, MPFR_RNDN);
            mpfr_mul(Ye[i], acc, h, MPFR_RNDN);
        }
    }
    return true;
}

typedef struct {
    MpCtx* C; const MpTab* M; mpfr_ptr ta; mpfr_t* Ya; mpfr_t* K; mpfr_t* tmp;
    mpfr_ptr acc; mpfr_ptr ts; mpfr_ptr h;
} ErkAdv;
static bool erk_advance(void* ctx, const mpfr_t s, mpfr_t* Ys) {
    ErkAdv* a = (ErkAdv*)ctx;
    mpfr_sub(a->h, s, a->ta, MPFR_RNDN);
    if (mpfr_zero_p(a->h)) {
        for (size_t i = 0; i < a->C->d; i++) mpfr_set(Ys[i], a->Ya[i], MPFR_RNDN);
        return true;
    }
    return erk_step(a->C, a->M, a->ta, a->Ya, a->h, Ys, NULL, a->K, false, a->tmp, a->acc, a->ts);
}

NdStatus mp_erk_dir(MpCtx* C, MpSol* sol, const MpErkTableau* T,
                    const mpfr_t t0, mpfr_t* Y0, const mpfr_t target, int64_t* budget) {
    NdProblem* P = C->P;
    size_t d = C->d;
    long bits = C->bits;
    int cmp0 = mpfr_cmp(target, t0);
    if (cmp0 == 0) return ND_OK;
    double dir = cmp0 > 0 ? 1.0 : -1.0;
    double span = fabs(P->tmax - P->tmin);
    MpTab M; mptab_init(&M, T, bits);
    size_t s = (size_t)T->s;
    mpfr_t* Y = mp_vec(d, bits);   mpfr_t* Yn = mp_vec(d, bits);
    mpfr_t* Ye = mp_vec(d, bits);  mpfr_t* Yh = mp_vec(d, bits);
    mpfr_t* K = mp_vec(s * d, bits); mpfr_t* K2 = mp_vec(s * d, bits);
    mpfr_t* tmp = mp_vec(d, bits);
    mpfr_t* Yev = mp_vec(d, bits); mpfr_t* Yr = mp_vec(d, bits);
    mpfr_t t, h, h2, rem, tb, te, acc, ts, th, hev;
    mpfr_inits2(bits, t, h, h2, rem, tb, te, acc, ts, th, hev, (mpfr_ptr)0);
    mpfr_set(t, t0, MPFR_RNDN);
    for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Y0[i], MPFR_RNDN);
    NdStatus st = ND_OK;
    if (!mpc_rhs(C, t, Y, &K[0])) { st = ND_ERR_SAMPLE; goto out; }
    bool k0 = true;
    int q = T->order < T->err_order ? T->order : T->err_order;
    double hcur = mpc_initial_step(C, t, Y, &K[0], q, span);
    double hcap = mpc_step_cap(C);
    /* step doubling: the error of the two half steps is (Y2 - Y1)/(2^p - 1) */
    double dbl = 1.0 / (ldexp(1.0, T->order) - 1.0);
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
        bool ok;
        double err;
        if (T->adaptive) {
            ok = erk_step(C, &M, t, Y, h, Yn, Ye, K, k0, tmp, acc, ts);
            err = ok ? mpc_err(C, Ye, Y, Yn) : 0.0;
        } else {
            ok = erk_step(C, &M, t, Y, h, Ye, NULL, K, k0, tmp, acc, ts);         /* Ye: one step */
            mpfr_div_2ui(h2, h, 1, MPFR_RNDN);
            if (ok) ok = erk_step(C, &M, t, Y, h2, Yh, NULL, K2, false, tmp, acc, ts);
            mpfr_add(th, t, h2, MPFR_RNDN);
            if (ok) ok = erk_step(C, &M, th, Yh, h2, Yn, NULL, K2, false, tmp, acc, ts);
            if (ok) {
                for (size_t i = 0; i < d; i++) {
                    mpfr_sub(Ye[i], Yn[i], Ye[i], MPFR_RNDN);
                    mpfr_mul_d(Ye[i], Ye[i], dbl, MPFR_RNDN);
                }
                err = mpc_err(C, Ye, Y, Yn);
            } else err = 0.0;
        }
        k0 = true;                         /* K[0] = f(t, Y) still holds */
        if (!ok) { hcur = 0.5 * fabs(mpfr_get_d(h, MPFR_RNDN)); C->nrej++; continue; }
        double hd = fabs(mpfr_get_d(h, MPFR_RNDN));
        if (err > 1.0) {
            double fac = 0.9 * pow(err, -1.0 / (q + 1));
            if (fac < 0.2) fac = 0.2;
            if (fac > 0.9) fac = 0.9;
            hcur = hd * fac; C->nrej++;
            continue;
        }
        if (last) mpfr_set(tb, target, MPFR_RNDN); else mpfr_add(tb, t, h, MPFR_RNDN);
        int ev = -1;
        if (P->events) {
            ErkAdv a = { C, &M, t, Y, K2, tmp, acc, ts, hev };
            ev = nd_events_locate_mp(P, t, Y, tb, Yn, erk_advance, &a, te, Yev, bits, C->ubits);
            if (ev >= 0) {
                mpfr_set(tb, te, MPFR_RNDN);
                for (size_t i = 0; i < d; i++) mpfr_set(Yn[i], Yev[i], MPFR_RNDN);
            }
        }
        mpfr_set(t, tb, MPFR_RNDN);
        for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yn[i], MPFR_RNDN);
        /* FSAL: the last stage is f at the new point */
        bool fs = T->fsal && T->adaptive && ev < 0;
        if (fs) for (size_t i = 0; i < d; i++) mpfr_set(K[i], K[(s - 1) * d + i], MPFR_RNDN);
        else if (!mpc_rhs(C, t, Y, &K[0])) { st = ND_ERR_SAMPLE; break; }
        if (!mpc_push(C, sol, t, Y, &K[0])) { st = ND_ERR_SAMPLE; break; }
        mpc_step_monitor(C, t, Y);
        if (ev >= 0) {
            unsigned fl = nd_events_fire_mp(P, ev, t, Y, Yr, bits);
            if (fl & ND_EVF_STOP) break;
            if (fl & ND_EVF_RESET) {
                for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yr[i], MPFR_RNDN);
                if (!mpc_rhs(C, t, Y, &K[0]) || !mpc_push(C, sol, t, Y, &K[0])) { st = ND_ERR_SAMPLE; break; }
                mpsol_order_jump(sol, (int)dir);
            }
            continue;
        }
        double fac = err > 0.0 ? 0.9 * pow(err, -1.0 / (q + 1)) : 5.0;
        if (fac < 0.2) fac = 0.2;
        if (fac > 5.0) fac = 5.0;
        if (!(last && fac * hd < hm)) hcur = fac * hd;
    }
out:
    mptab_clear(&M);
    mp_vec_free(Y, d); mp_vec_free(Yn, d); mp_vec_free(Ye, d); mp_vec_free(Yh, d);
    mp_vec_free(K, s * d); mp_vec_free(K2, s * d); mp_vec_free(tmp, d);
    mp_vec_free(Yev, d); mp_vec_free(Yr, d);
    mpfr_clears(t, h, h2, rem, tb, te, acc, ts, th, hev, (mpfr_ptr)0);
    return st;
}

#endif /* USE_MPFR */
