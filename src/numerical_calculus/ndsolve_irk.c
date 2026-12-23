/* Mathilda — NDSolve "ImplicitRungeKutta": every family and every order, as
 * one engine.  RadauIIA with 3 stages is Hairer and Wanner's RADAU5 (scipy's
 * Radau); BackwardEuler, ImplicitMidpoint and ImplicitTrapezoid are the
 * one-stage RadauIIA, the one-stage Gauss and the two-stage LobattoIIIA
 * methods, run by the same code.
 *
 * Linear algebra (Hairer & Wanner, Solving ODEs II, IV.8).  The stage
 * equations z = h (A (x) I) F(y + z) are solved by simplified Newton.  With
 * A^-1 = T B T^-1 (B block diagonal: a real eigenvalue g, or a 2x2 block
 * [[a, b], [-b, a]] for each complex pair a +- i b), the transformed
 * increments decouple into one real system (g/h I - J) per real eigenvalue and
 * one complex system ((a - i b)/h I - J) per pair, each of the size of the
 * ODE.  The eigen-decomposition of A^-1 is computed once per (family, s) and
 * cached.  Lobatto IIIA (explicit first stage) and IIIB (explicit last stage)
 * run the Newton iteration on the invertible implicit block of A.
 *
 * Error estimate.  The embedded formula  y0 + h (g0 f(y0) + sum bh_j F_j),
 * with bh fixed by the quadrature conditions on the non-zero nodes, gives
 * err = (I - h g0 J)^-1 (g0 h f0 + sum e_j h F_j), filtered through the same
 * real factor as the Newton iteration (g0 = 1/g for the real eigenvalue g), so
 * a stiff component does not inflate the estimate (RADAU5's filter).  After a
 * rejection the estimate is recomputed with f(y0 + err) in place of f0.
 *
 * Step control and reuse (as scipy's Radau / RADAU5): Gustafsson's predictive
 * controller; the Jacobian is recomputed only when Newton converged slowly
 * (rate > 1e-3 after more than two iterations); the LU factors are kept when
 * the step is unchanged (a proposed change below 20% is not made); Newton
 * failure first refreshes the Jacobian, then halves the step.  Starting values
 * come from the previous step's collocation polynomial. */
#include "ndsolve_stiff.h"
#include "../message.h"
#include <math.h>
#include <float.h>
#include <string.h>
#include <stdlib.h>

/* ------------------------------------------------------------------ *
 *  Small dense complex helpers (no <complex.h>)                       *
 * ------------------------------------------------------------------ */
typedef struct { long double re, im; } cx;
static cx cx_mk(long double r, long double i) { cx z; z.re = r; z.im = i; return z; }
static cx cx_add(cx a, cx b) { return cx_mk(a.re + b.re, a.im + b.im); }
static cx cx_sub(cx a, cx b) { return cx_mk(a.re - b.re, a.im - b.im); }
static cx cx_mul(cx a, cx b) { return cx_mk(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re); }
static cx cx_div(cx a, cx b) {
    long double d = b.re * b.re + b.im * b.im;
    return cx_mk((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d);
}
static long double cx_abs(cx a) { return sqrtl(a.re * a.re + a.im * a.im); }

/* Solve the complex n x n system M x = r in place (row-major M). */
static bool cx_solve(int n, cx* M, cx* r) {
    for (int k = 0; k < n; k++) {
        int p = k;
        for (int i = k + 1; i < n; i++) if (cx_abs(M[i * n + k]) > cx_abs(M[p * n + k])) p = i;
        if (cx_abs(M[p * n + k]) == 0.0L) return false;
        if (p != k) {
            for (int j = 0; j < n; j++) { cx t = M[k * n + j]; M[k * n + j] = M[p * n + j]; M[p * n + j] = t; }
            cx t = r[k]; r[k] = r[p]; r[p] = t;
        }
        for (int i = k + 1; i < n; i++) {
            cx f = cx_div(M[i * n + k], M[k * n + k]);
            for (int j = k; j < n; j++) M[i * n + j] = cx_sub(M[i * n + j], cx_mul(f, M[k * n + j]));
            r[i] = cx_sub(r[i], cx_mul(f, r[k]));
        }
    }
    for (int k = n - 1; k >= 0; k--) {
        cx s = r[k];
        for (int j = k + 1; j < n; j++) s = cx_sub(s, cx_mul(M[k * n + j], r[j]));
        r[k] = cx_div(s, M[k * n + k]);
    }
    return true;
}

/* Real inverse of an n x n row-major matrix (long double), false if singular. */
static bool real_inverse(int n, const long double* A, long double* Ai) {
    long double M[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES];
    memcpy(M, A, sizeof(long double) * (size_t)(n * n));
    for (int i = 0; i < n * n; i++) Ai[i] = 0.0L;
    for (int i = 0; i < n; i++) Ai[i * n + i] = 1.0L;
    for (int k = 0; k < n; k++) {
        int p = k;
        for (int i = k + 1; i < n; i++) if (fabsl(M[i * n + k]) > fabsl(M[p * n + k])) p = i;
        if (M[p * n + k] == 0.0L) return false;
        if (p != k) for (int j = 0; j < n; j++) {
            long double t = M[k * n + j]; M[k * n + j] = M[p * n + j]; M[p * n + j] = t;
            t = Ai[k * n + j]; Ai[k * n + j] = Ai[p * n + j]; Ai[p * n + j] = t;
        }
        long double piv = M[k * n + k];
        for (int j = 0; j < n; j++) { M[k * n + j] /= piv; Ai[k * n + j] /= piv; }
        for (int i = 0; i < n; i++) {
            if (i == k) continue;
            long double f = M[i * n + k];
            if (f == 0.0L) continue;
            for (int j = 0; j < n; j++) { M[i * n + j] -= f * M[k * n + j]; Ai[i * n + j] -= f * Ai[k * n + j]; }
        }
    }
    return true;
}

/* Eigenvalues of a real n x n matrix: Durand-Kerner on the characteristic
 * polynomial (Faddeev-LeVerrier), then each polished by inverse iteration,
 * which also gives its eigenvector.  n <= NDS_IRK_MAXSTAGES. */
static bool eig_real(int n, const long double* M, cx* lam, cx* vec /* n*n, column k */) {
    long double coef[NDS_IRK_MAXSTAGES + 1];      /* monic: coef[n] = 1 */
    long double Mk[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES], T[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES];
    coef[n] = 1.0L;
    for (int i = 0; i < n * n; i++) Mk[i] = 0.0L;
    for (int k = 1; k <= n; k++) {
        /* Mk = M * Mk_prev + coef[n-k+1] I */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                long double s = 0.0L;
                for (int q = 0; q < n; q++) s += M[i * n + q] * Mk[q * n + j];
                T[i * n + j] = s + (i == j ? coef[n - k + 1] : 0.0L);
            }
        memcpy(Mk, T, sizeof(long double) * (size_t)(n * n));
        long double tr = 0.0L;
        for (int i = 0; i < n; i++) for (int q = 0; q < n; q++) tr += M[i * n + q] * Mk[q * n + i];
        coef[n - k] = -tr / k;
    }
    /* radius bound */
    long double R = 0.0L;
    for (int k = 0; k < n; k++) { long double a = fabsl(coef[k]); if (a > R) R = a; }
    R = 1.0L + R;
    cx z[NDS_IRK_MAXSTAGES];
    cx seed = cx_mk(0.4L, 0.9L), pw = cx_mk(1.0L, 0.0L);
    for (int i = 0; i < n; i++) { pw = cx_mul(pw, seed); z[i] = cx_mk(pw.re * R * 0.5L, pw.im * R * 0.5L); }
    for (int it = 0; it < 2000; it++) {
        long double delta = 0.0L;
        for (int i = 0; i < n; i++) {
            cx p = cx_mk(1.0L, 0.0L);                   /* Horner, monic */
            for (int k = n - 1; k >= 0; k--) p = cx_add(cx_mul(p, z[i]), cx_mk(coef[k], 0.0L));
            cx den = cx_mk(1.0L, 0.0L);
            for (int j = 0; j < n; j++) if (j != i) den = cx_mul(den, cx_sub(z[i], z[j]));
            cx dz = cx_div(p, den);
            z[i] = cx_sub(z[i], dz);
            long double a = cx_abs(dz) / (1.0L + cx_abs(z[i]));
            if (a > delta) delta = a;
        }
        if (delta < 1e-18L) break;
    }
    /* inverse iteration per eigenvalue */
    cx Mc[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES], v[NDS_IRK_MAXSTAGES];
    for (int e = 0; e < n; e++) {
        cx mu = z[e];
        for (int i = 0; i < n; i++) v[i] = cx_mk(1.0L + 0.1L * i, 0.05L * (n - i));
        for (int it = 0; it < 4; it++) {
            cx shift = cx_add(mu, cx_mk(1e-13L * (1.0L + cx_abs(mu)), 1e-13L * (1.0L + cx_abs(mu))));
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    Mc[i * n + j] = cx_mk(M[i * n + j] - (i == j ? shift.re : 0.0L), (i == j ? -shift.im : 0.0L));
            if (!cx_solve(n, Mc, v)) return false;
            long double mx = 0.0L; int im = 0;
            for (int i = 0; i < n; i++) if (cx_abs(v[i]) > mx) { mx = cx_abs(v[i]); im = i; }
            cx piv = v[im];
            for (int i = 0; i < n; i++) v[i] = cx_div(v[i], piv);
            /* eigenvalue from the largest component of M v */
            cx mv = cx_mk(0.0L, 0.0L);
            for (int j = 0; j < n; j++) mv = cx_add(mv, cx_mul(cx_mk(M[im * n + j], 0.0L), v[j]));
            mu = mv;
        }
        lam[e] = mu;
        for (int i = 0; i < n; i++) vec[i * n + e] = v[i];
    }
    return true;
}

/* ------------------------------------------------------------------ *
 *  Method data, per (family, s): cached                               *
 * ------------------------------------------------------------------ */
typedef struct {
    bool done, ok;
    int fam, s;
    int m;                 /* implicit stages                              */
    int imp[NDS_IRK_MAXSTAGES];  /* their indices                          */
    bool expl_first;       /* Lobatto IIIA: stage 0 is y0                  */
    bool expl_last;        /* Lobatto IIIB: stage s-1 explicit             */
    bool stiff_acc;        /* b = last row of A                            */
    bool collocation;      /* the stage polynomial is the dense output     */
    double A[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES], b[NDS_IRK_MAXSTAGES], c[NDS_IRK_MAXSTAGES];
    double Ai[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES];  /* inverse of the implicit block, m x m */
    double T[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES], TI[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES];
    int nblk;
    int blk_col[NDS_IRK_MAXSTAGES];   /* first column of block                */
    bool blk_cplx[NDS_IRK_MAXSTAGES];
    double blk_a[NDS_IRK_MAXSTAGES], blk_b[NDS_IRK_MAXSTAGES];  /* real g, or a, b */
    int real_blk;          /* index of a real block for the filter, or -1   */
    double g0;             /* embedded weight at y0                         */
    double eb[NDS_IRK_MAXSTAGES];      /* error weights on h F_j            */
    int est_order;         /* order of the error estimate                   */
    int order;
} IrkMethod;

static IrkMethod irk_cache[NDS_IRK_NFAMILIES][NDS_IRK_MAXSTAGES + 1];

static int stage_order(int fam, int s) {
    switch (fam) {
        case NDS_IRK_GAUSS: case NDS_IRK_RADAU_IIA: case NDS_IRK_LOBATTO_IIIA: return s;
        case NDS_IRK_RADAU_IA: case NDS_IRK_LOBATTO_IIIC: return s - 1;
        default: return s - 2 > 0 ? s - 2 : 1;
    }
}

static const IrkMethod* irk_method(int fam, int s) {
    if (fam < 0 || fam >= NDS_IRK_NFAMILIES || s < 1 || s > NDS_IRK_MAXSTAGES) return NULL;
    IrkMethod* M = &irk_cache[fam][s];
    if (M->done) return M->ok ? M : NULL;
    M->done = true; M->ok = false;
    M->fam = fam; M->s = s;
    if (!nds_irk_tableau(fam, s, M->A, M->b, M->c)) return NULL;
    M->order = nds_irk_order(fam, s);
    M->expl_first = (fam == NDS_IRK_LOBATTO_IIIA);
    M->expl_last = (fam == NDS_IRK_LOBATTO_IIIB);
    M->stiff_acc = (fam == NDS_IRK_RADAU_IIA || fam == NDS_IRK_LOBATTO_IIIA || fam == NDS_IRK_LOBATTO_IIIC);
    M->collocation = (fam == NDS_IRK_GAUSS || fam == NDS_IRK_RADAU_IIA || fam == NDS_IRK_LOBATTO_IIIA);
    int m = 0;
    for (int i = 0; i < s; i++) {
        if (M->expl_first && i == 0) continue;
        if (M->expl_last && i == s - 1) continue;
        M->imp[m++] = i;
    }
    M->m = m;
    long double Ahat[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES], Ainv[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES];
    for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) Ahat[i * m + j] = M->A[M->imp[i] * s + M->imp[j]];
    if (!real_inverse(m, Ahat, Ainv)) return NULL;
    for (int i = 0; i < m * m; i++) M->Ai[i] = (double)Ainv[i];
    cx lam[NDS_IRK_MAXSTAGES], V[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES];
    if (!eig_real(m, Ainv, lam, V)) return NULL;
    /* blocks: real eigenvalues, then one representative (Im > 0) per pair */
    long double Tl[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES], TIl[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES];
    int col = 0; M->nblk = 0; M->real_blk = -1;
    bool used[NDS_IRK_MAXSTAGES] = { false };
    for (int e = 0; e < m; e++) {
        if (used[e]) continue;
        long double sc = 1.0L + cx_abs(lam[e]);
        bool real = fabsl(lam[e].im) < 1e-9L * sc;
        /* normalise the eigenvector so its last component is 1 (Hairer's T) */
        cx last = V[(m - 1) * m + e];
        long double mx = 0.0L; int im = 0;
        for (int i = 0; i < m; i++) if (cx_abs(V[i * m + e]) > mx) { mx = cx_abs(V[i * m + e]); im = i; }
        cx nrm = (cx_abs(last) > 1e-3L * mx) ? last : V[im * m + e];
        for (int i = 0; i < m; i++) V[i * m + e] = cx_div(V[i * m + e], nrm);
        used[e] = true;
        int k = M->nblk++;
        M->blk_col[k] = col;
        if (real) {
            M->blk_cplx[k] = false; M->blk_a[k] = (double)lam[e].re; M->blk_b[k] = 0.0;
            for (int i = 0; i < m; i++) Tl[i * m + col] = V[i * m + e].re;
            col += 1;
            if (M->real_blk < 0) M->real_blk = k;
        } else {
            /* find the conjugate partner and mark it */
            int partner = -1; long double best = HUGE_VAL;
            for (int f = 0; f < m; f++) {
                if (used[f]) continue;
                long double dd = cx_abs(cx_sub(lam[f], cx_mk(lam[e].re, -lam[e].im)));
                if (dd < best) { best = dd; partner = f; }
            }
            if (partner < 0 || best > 1e-6L * sc) return NULL;
            used[partner] = true;
            cx L = lam[e];
            if (L.im < 0) {   /* use the Im > 0 member: conjugate the vector */
                L.im = -L.im;
                for (int i = 0; i < m; i++) V[i * m + e].im = -V[i * m + e].im;
            }
            M->blk_cplx[k] = true; M->blk_a[k] = (double)L.re; M->blk_b[k] = (double)L.im;
            for (int i = 0; i < m; i++) { Tl[i * m + col] = V[i * m + e].re; Tl[i * m + col + 1] = V[i * m + e].im; }
            col += 2;
        }
    }
    if (col != m || !real_inverse(m, Tl, TIl)) return NULL;
    /* verify  Ainv T = T B  */
    long double res = 0.0L, scl = 0.0L;
    for (int k = 0; k < M->nblk; k++) {
        int c0 = M->blk_col[k];
        for (int i = 0; i < m; i++) {
            long double av0 = 0.0L, av1 = 0.0L;
            for (int q = 0; q < m; q++) {
                av0 += Ainv[i * m + q] * Tl[q * m + c0];
                if (M->blk_cplx[k]) av1 += Ainv[i * m + q] * Tl[q * m + c0 + 1];
            }
            if (!M->blk_cplx[k]) {
                res += fabsl(av0 - M->blk_a[k] * Tl[i * m + c0]);
            } else {
                long double a = M->blk_a[k], b = M->blk_b[k];
                res += fabsl(av0 - (a * Tl[i * m + c0] - b * Tl[i * m + c0 + 1]));
                res += fabsl(av1 - (b * Tl[i * m + c0] + a * Tl[i * m + c0 + 1]));
            }
            scl += fabsl(av0) + fabsl(av1);
        }
    }
    if (res > 1e-11L * (1.0L + scl)) return NULL;
    for (int i = 0; i < m * m; i++) { M->T[i] = (double)Tl[i]; M->TI[i] = (double)TIl[i]; }
    /* embedded estimate: g0 and the weights on the non-zero nodes */
    M->g0 = M->real_blk >= 0 ? 1.0 / M->blk_a[M->real_blk] : 1.0 / M->blk_a[0];
    int nz[NDS_IRK_MAXSTAGES], q = 0;
    for (int j = 0; j < s; j++) if (M->c[j] != 0.0) nz[q++] = j;
    long double Vq[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES], Vqi[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES];
    for (int k = 0; k < q; k++)
        for (int j = 0; j < q; j++) { long double p = 1.0L; for (int r = 0; r < k; r++) p *= M->c[nz[j]]; Vq[k * q + j] = p; }
    if (!real_inverse(q, Vq, Vqi)) return NULL;
    for (int j = 0; j < s; j++) M->eb[j] = 0.0;
    for (int j = 0; j < q; j++) M->eb[nz[j]] = (double)(-M->g0 * Vqi[j * q + 0]);
    int so = stage_order(fam, s);
    M->est_order = q < so + 1 ? q : so + 1;
    if (q == 0) {
        /* every node is 0 (RadauIA, s = 1): compare with the stage at 0, whose
         * derivative F_1 = f(y0 + z_1) differs from f0 by O(h) */
        M->eb[0] = -M->g0;
        M->est_order = 1;
    }
    if (M->est_order < 1) M->est_order = 1;
    M->ok = true;
    return M;
}

/* ------------------------------------------------------------------ *
 *  The engine                                                         *
 * ------------------------------------------------------------------ */
typedef struct {
    NdsEngine base;
    const IrkMethod* M;
    size_t d;
    int m, s;
    NdsLu lu[NDS_IRK_MAXSTAGES];  /* one per block                          */
    NdsLu luf;                     /* filter factor when no real block       */
    bool lu_ok;
    double lu_h;
    double h_abs, h_old, err_old;  /* controller memory (err_old < 0: none)  */
    bool current_jac;
    bool have_poly;                /* the last step's stage polynomial        */
    double poly_t0, poly_h;
    double *py0, *pz;              /* y0 and z (s rows) of the last step      */
    double *zs, *zst;              /* scratch: stage increments, prediction   */
    double *Z, *W, *F, *dW, *G, *hF, *tmp, *tmp2, *err;
    double newton_tol;
    int maxit;
    bool use_newton;               /* ImplicitSolver: Newton (vs FixedPoint)  */
    bool first;
} IrkEngine;

static void irk_restart(NdsEngine* E_, NdsCtx* C, double h) {
    IrkEngine* E = (IrkEngine*)E_;
    E->have_poly = false;
    E->err_old = -1.0; E->h_old = -1.0;
    E->lu_ok = false;
    E->first = true;
    if (h <= 0.0) h = nds_initial_step(C, E->M->est_order);
    E->h_abs = h;
    if (E->use_newton) {
        if (nds_jac_eval(C->jac, C->P, C->t, C->y, C->f)) E->current_jac = true;
        else E->current_jac = false;
    }
}

/* Evaluate the stage polynomial of the last step at theta (in units of
 * poly_h from poly_t0): points (0, y0) when no node is 0, and (c_j, y0+z_j). */
static void irk_poly(const IrkEngine* E, double theta, double* out) {
    const IrkMethod* M = E->M;
    size_t d = E->d;
    int s = M->s;
    double th[NDS_IRK_MAXSTAGES + 1]; int np = 0; int idx[NDS_IRK_MAXSTAGES + 1];
    bool zero = false;
    for (int j = 0; j < s; j++) if (M->c[j] == 0.0) zero = true;
    if (!zero) { th[np] = 0.0; idx[np] = -1; np++; }
    for (int j = 0; j < s; j++) { th[np] = M->c[j]; idx[np] = j; np++; }
    double w[NDS_IRK_MAXSTAGES + 1];
    for (int k = 0; k < np; k++) {
        double num = 1.0, den = 1.0;
        for (int q = 0; q < np; q++) if (q != k) { num *= theta - th[q]; den *= th[k] - th[q]; }
        w[k] = num / den;
    }
    for (size_t i = 0; i < d; i++) {
        double acc = E->py0[i];
        for (int k = 0; k < np; k++) if (idx[k] >= 0) acc += w[k] * E->pz[(size_t)idx[k] * d + i];
        out[i] = acc;
    }
}

static void irk_dense(NdsEngine* E_, NdsCtx* C, double s, double* ys) {
    IrkEngine* E = (IrkEngine*)E_;
    size_t d = E->d;
    if (E->M->collocation && E->have_poly) {
        irk_poly(E, (s - E->poly_t0) / E->poly_h, ys);
        return;
    }
    /* cubic Hermite on the step */
    double h = C->t - C->t_old, u = (s - C->t_old) / h;
    double h00 = (1.0 + 2.0 * u) * (1.0 - u) * (1.0 - u), h10 = u * (1.0 - u) * (1.0 - u);
    double h01 = u * u * (3.0 - 2.0 * u), h11 = u * u * (u - 1.0);
    for (size_t i = 0; i < d; i++)
        ys[i] = h00 * C->y_old[i] + h * h10 * C->f_old[i] + h01 * C->y[i] + h * h11 * C->f[i];
}

static double irk_hnext(NdsEngine* E_) { return ((IrkEngine*)E_)->h_abs; }

static bool irk_factor(IrkEngine* E, NdsCtx* C, double h) {
    const IrkMethod* M = E->M;
    for (int k = 0; k < M->nblk; k++) {
        double a = M->blk_a[k] / h, b = M->blk_cplx[k] ? -M->blk_b[k] / h : 0.0;
        if (!nds_lu_factor(&E->lu[k], C->jac, a, b)) return false;
    }
    if (M->real_blk < 0 && !nds_lu_factor(&E->luf, C->jac, 1.0 / (M->g0 * h), 0.0)) return false;
    E->lu_ok = true; E->lu_h = h;
    return true;
}

/* Simplified Newton (or fixed point) on the implicit stages.  Z (m rows)
 * holds z~ (the stage increments less the explicit offset r), in/out.
 * r (m rows) is the explicit offset (Lobatto IIIA's h a_i1 f0) or NULL.
 * Returns convergence; *nit and *rate report the iteration. */
static bool irk_newton(IrkEngine* E, NdsCtx* C, double t, const double* y, double h,
                       const double* r, int* nit, double* rate_out) {
    const IrkMethod* M = E->M;
    size_t d = E->d;
    int m = M->m;
    double* Z = E->Z; double* W = E->W; double* F = E->F; double* dW = E->dW; double* G = E->G;
    /* W = TI Z */
    for (int k = 0; k < m; k++)
        for (size_t i = 0; i < d; i++) {
            double acc = 0.0;
            for (int j = 0; j < m; j++) acc += M->TI[k * m + j] * Z[(size_t)j * d + i];
            W[(size_t)k * d + i] = acc;
        }
    double dw_old = -1.0, rate = -1.0;
    bool conv = false;
    double* scale_y = E->tmp;
    int k;
    for (k = 0; k < E->maxit; k++) {
        nds_stats.nnewton++;
        for (int q = 0; q < m; q++) {
            int st = M->imp[q];
            for (size_t i = 0; i < d; i++)
                scale_y[i] = y[i] + Z[(size_t)q * d + i] + (r ? r[(size_t)q * d + i] : 0.0);
            if (!nds_f(C, t + M->c[st] * h, scale_y, &F[(size_t)q * d])) { *nit = k + 1; return false; }
        }
        double dwn;
        if (E->use_newton) {
            /* G = TI F */
            for (int q = 0; q < m; q++)
                for (size_t i = 0; i < d; i++) {
                    double acc = 0.0;
                    for (int j = 0; j < m; j++) acc += M->TI[q * m + j] * F[(size_t)j * d + i];
                    G[(size_t)q * d + i] = acc;
                }
            for (int b = 0; b < M->nblk; b++) {
                int c0 = M->blk_col[b];
                double a = M->blk_a[b] / h;
                double* g0 = &G[(size_t)c0 * d];
                double* w0 = &W[(size_t)c0 * d];
                double* d0 = &dW[(size_t)c0 * d];
                if (!M->blk_cplx[b]) {
                    for (size_t i = 0; i < d; i++) d0[i] = g0[i] - a * w0[i];
                    nds_lu_solve(&E->lu[b], d0);
                } else {
                    double bb = M->blk_b[b] / h;
                    double* g1 = &G[(size_t)(c0 + 1) * d];
                    double* w1 = &W[(size_t)(c0 + 1) * d];
                    double* d1 = &dW[(size_t)(c0 + 1) * d];
                    for (size_t i = 0; i < d; i++) {
                        d0[i] = g0[i] - (a * w0[i] + bb * w1[i]);
                        d1[i] = g1[i] - (a * w1[i] - bb * w0[i]);
                    }
                    nds_lu_solve_c(&E->lu[b], d0, d1);
                }
            }
        } else {
            /* fixed point: z~ <- h A~ F, written as an increment of W */
            for (int q = 0; q < m; q++)
                for (size_t i = 0; i < d; i++) {
                    double acc = 0.0;
                    for (int j = 0; j < m; j++) acc += M->A[M->imp[q] * M->s + M->imp[j]] * F[(size_t)j * d + i];
                    E->tmp2[i] = h * acc;
                    G[(size_t)q * d + i] = E->tmp2[i] - Z[(size_t)q * d + i];   /* dZ */
                }
            for (int q = 0; q < m; q++)
                for (size_t i = 0; i < d; i++) {
                    double acc = 0.0;
                    for (int j = 0; j < m; j++) acc += M->TI[q * m + j] * G[(size_t)j * d + i];
                    dW[(size_t)q * d + i] = acc;
                }
        }
        /* norm of the increment over all m*d transformed entries */
        double sum = 0.0;
        for (int q = 0; q < m; q++)
            for (size_t i = 0; i < d; i++) {
                double sc = C->tol.atol + C->tol.rtol * fabs(y[i]);
                if (sc <= 0.0) sc = 1e-300;
                double v = dW[(size_t)q * d + i] / sc;
                sum += v * v;
            }
        dwn = sqrt(sum / (double)((size_t)m * d));
        if (!(dwn == dwn) || isinf(dwn)) { *nit = k + 1; return false; }
        if (dw_old >= 0.0) rate = dw_old > 0.0 ? dwn / dw_old : 0.0;
        if (rate >= 0.0 && (rate >= 1.0 || pow(rate, (double)(E->maxit - k)) / (1.0 - rate) * dwn > E->newton_tol))
            break;
        for (size_t q = 0; q < (size_t)m * d; q++) W[q] += dW[q];
        /* Z = T W */
        for (int q = 0; q < m; q++)
            for (size_t i = 0; i < d; i++) {
                double acc = 0.0;
                for (int j = 0; j < m; j++) acc += M->T[q * m + j] * W[(size_t)j * d + i];
                Z[(size_t)q * d + i] = acc;
            }
        if (dwn == 0.0 || (rate >= 0.0 && rate / (1.0 - rate) * dwn < E->newton_tol)) { conv = true; k++; break; }
        /* the fixed point has no rate on its first pass: require two */
        dw_old = dwn;
    }
    *nit = k < E->maxit ? k : E->maxit;
    if (*nit < 1) *nit = 1;
    *rate_out = rate;
    return conv;
}

static NdStatus irk_step(NdsEngine* E_, NdsCtx* C) {
    IrkEngine* E = (IrkEngine*)E_;
    const IrkMethod* M = E->M;
    size_t d = E->d;
    int m = M->m, s = M->s;
    double t = C->t;
    double* y = C->y;
    bool rejected = false;
    for (;;) {
        double hmin = nds_hmin(C, t);
        if (E->h_abs < hmin) return ND_ERR_STEPSIZE;
        bool last;
        double h = nds_clamp_step(C, E->h_abs, &last);
        double ha = fabs(h);
        if (h != E->lu_h) E->lu_ok = false;
        /* explicit offset for Lobatto IIIA: r_q = h a_{q,0} f0 */
        double* r = NULL;
        if (M->expl_first) {
            r = E->hF;      /* scratch, m rows (hF is rebuilt later) */
            for (int q = 0; q < m; q++) {
                double a = M->A[M->imp[q] * s + 0];
                for (size_t i = 0; i < d; i++) r[(size_t)q * d + i] = h * a * C->f[i];
            }
        }
        /* starting values */
        if (E->have_poly) {
            for (int q = 0; q < m; q++) {
                double th = 1.0 + M->c[M->imp[q]] * h / E->poly_h;
                irk_poly(E, th, E->tmp2);
                for (size_t i = 0; i < d; i++)
                    E->Z[(size_t)q * d + i] = E->tmp2[i] - y[i] - (r ? r[(size_t)q * d + i] : 0.0);
            }
        } else memset(E->Z, 0, sizeof(double) * (size_t)m * d);
        /* keep a copy of r: hF is used as scratch */
        double* rc = NULL;
        if (r) { rc = E->err; memcpy(rc, r, sizeof(double) * (size_t)m * d); }

        bool conv = false; int nit = 0; double rate = -1.0;
        double* Zstart = E->zst;  /* the predicted Z, for a retry with a fresh J */
        memcpy(Zstart, E->Z, sizeof(double) * (size_t)m * d);
        for (;;) {
            if (E->use_newton && !E->lu_ok) {
                if (!irk_factor(E, C, h)) {
                    if (!E->current_jac && nds_jac_eval(C->jac, C->P, t, y, C->f)) { E->current_jac = true; continue; }
                    conv = false; break;
                }
            }
            if (!E->use_newton && !E->lu_ok && M->real_blk < 0) {
                /* fixed point needs a filter factor only for the estimate */
            }
            memcpy(E->Z, Zstart, sizeof(double) * (size_t)m * d);
            conv = irk_newton(E, C, t, y, h, rc, &nit, &rate);
            if (conv || !E->use_newton || E->current_jac) break;
            if (!nds_jac_eval(C->jac, C->P, t, y, C->f)) break;
            E->current_jac = true; E->lu_ok = false;
        }
        if (!conv) {
            nds_stats.rejects++;
            E->h_abs *= 0.5; E->lu_ok = false; rejected = true;
            continue;
        }
        /* stage increments z (all s), h F (all s) */
        double* Zs = E->zs;      /* s rows */
        double* hF = E->hF;
        for (int q = 0; q < m; q++) {
            int st = M->imp[q];
            for (size_t i = 0; i < d; i++) {
                double acc = 0.0;
                for (int j = 0; j < m; j++) acc += M->Ai[q * m + j] * E->Z[(size_t)j * d + i];
                hF[(size_t)st * d + i] = acc;
                Zs[(size_t)st * d + i] = E->Z[(size_t)q * d + i] + (rc ? rc[(size_t)q * d + i] : 0.0);
            }
        }
        if (M->expl_first) for (size_t i = 0; i < d; i++) { hF[i] = h * C->f[i]; Zs[i] = 0.0; }
        if (M->expl_last) {
            int st = s - 1;
            for (size_t i = 0; i < d; i++) {
                double acc = 0.0;
                for (int j = 0; j < s - 1; j++) acc += M->A[st * s + j] * hF[(size_t)j * d + i];
                Zs[(size_t)st * d + i] = acc;
                E->tmp[i] = y[i] + acc;
            }
            if (!nds_f(C, t + M->c[st] * h, E->tmp, E->tmp2)) { E->h_abs *= 0.5; E->lu_ok = false; rejected = true; continue; }
            for (size_t i = 0; i < d; i++) hF[(size_t)st * d + i] = h * E->tmp2[i];
        }
        double* ynew = E->tmp;
        if (M->stiff_acc) for (size_t i = 0; i < d; i++) ynew[i] = y[i] + Zs[(size_t)(s - 1) * d + i];
        else for (size_t i = 0; i < d; i++) {
            double acc = 0.0;
            for (int j = 0; j < s; j++) acc += M->b[j] * hF[(size_t)j * d + i];
            ynew[i] = y[i] + acc;
        }
        /* error estimate, filtered */
        if (!E->use_newton && !E->lu_ok) {
            /* the fixed-point iteration still filters its estimate */
            if (!E->current_jac) { nds_jac_eval(C->jac, C->P, t, y, C->f); E->current_jac = true; }
            if (!irk_factor(E, C, h)) { E->h_abs *= 0.5; rejected = true; continue; }
        }
        NdsLu* LF = M->real_blk >= 0 ? &E->lu[M->real_blk] : &E->luf;
        double gfac = M->real_blk >= 0 ? M->blk_a[M->real_blk] : 1.0 / M->g0;   /* = 1/g0 */
        double* er = E->err;
        double* ze = E->tmp2;
        /* (I - h g0 J) err = g0 h f0 + sum eb hF  <=>  (gfac/h I - J) err = f0 + gfac sum eb hF / h */
        for (size_t i = 0; i < d; i++) {
            double acc = 0.0;
            for (int j = 0; j < s; j++) acc += M->eb[j] * hF[(size_t)j * d + i];
            ze[i] = gfac * acc / h;
            er[i] = C->f[i] + ze[i];
        }
        nds_lu_solve(LF, er);
        double errn = 0.0;
        {
            double sum = 0.0;
            for (size_t i = 0; i < d; i++) {
                double sc = C->tol.atol + C->tol.rtol * fmax(fabs(y[i]), fabs(ynew[i]));
                if (sc <= 0.0) sc = 1e-300;
                sum += (er[i] / sc) * (er[i] / sc);
            }
            errn = sqrt(sum / (double)d);
        }
        if (errn > 1.0 && (rejected || E->first)) {
            double* yt = E->G;     /* scratch */
            for (size_t i = 0; i < d; i++) yt[i] = y[i] + er[i];
            if (nds_f(C, t, yt, E->W)) {
                for (size_t i = 0; i < d; i++) er[i] = E->W[i] + ze[i];
                nds_lu_solve(LF, er);
                double sum = 0.0;
                for (size_t i = 0; i < d; i++) {
                    double sc = C->tol.atol + C->tol.rtol * fmax(fabs(y[i]), fabs(ynew[i]));
                    if (sc <= 0.0) sc = 1e-300;
                    sum += (er[i] / sc) * (er[i] / sc);
                }
                errn = sqrt(sum / (double)d);
            }
        }
        double safety = 0.9 * (2.0 * E->maxit + 1.0) / (2.0 * E->maxit + nit);
        double ex = 1.0 / (M->est_order + 1.0);
        /* Gustafsson predictive factor */
        double mult = 1.0;
        if (E->err_old > 0.0 && E->h_old > 0.0 && errn > 0.0)
            mult = E->h_abs / E->h_old * pow(E->err_old / errn, ex);
        double fac = errn > 0.0 ? (mult < 1.0 ? mult : 1.0) * pow(errn, -ex) : 10.0;
        if (errn > 1.0) {
            nds_stats.rejects++;
            double f2 = safety * fac; if (f2 < 0.2) f2 = 0.2;
            E->h_abs = ha * f2;
            E->lu_ok = false; rejected = true;
            continue;
        }
        /* ---- accept ---- */
        bool recompute_jac = E->use_newton && C->jac->kind != NDS_JAC_CONST && nit > 2 && rate > 1e-3;
        fac = safety * fac; if (fac > 10.0) fac = 10.0;
        if (rejected && fac > 1.0) fac = 1.0;
        if (!recompute_jac && fac < 1.2) fac = 1.0;   /* keep h and the LU (scipy Radau; an accepted step need not shrink) */
        /* commit */
        memcpy(C->y_old, y, sizeof(double) * d);
        memcpy(C->f_old, C->f, sizeof(double) * d);
        C->t_old = t;
        double tn = last ? C->t_end : t + h;
        /* stage polynomial of this step */
        memcpy(E->py0, y, sizeof(double) * d);
        memcpy(E->pz, Zs, sizeof(double) * (size_t)s * d);
        E->poly_t0 = t; E->poly_h = h; E->have_poly = true;
        memcpy(C->y, ynew, sizeof(double) * d);
        C->t = tn;
        if (!nds_f(C, tn, C->y, C->f)) return ND_ERR_SAMPLE;
        E->h_old = ha; E->err_old = errn;
        E->h_abs = ha * fac;
        if (fac != 1.0) E->lu_ok = false;
        E->first = false;
        if (recompute_jac) {
            if (nds_jac_eval(C->jac, C->P, C->t, C->y, C->f)) { E->current_jac = true; E->lu_ok = false; }
        } else E->current_jac = false;
        return ND_OK;
    }
}

static void irk_destroy(NdsEngine* E_) {
    IrkEngine* E = (IrkEngine*)E_;
    for (int k = 0; k < NDS_IRK_MAXSTAGES; k++) nds_lu_free(&E->lu[k]);
    nds_lu_free(&E->luf);
    free(E->py0); free(E->pz); free(E->zs); free(E->zst); free(E->Z); free(E->W); free(E->F); free(E->dW);
    free(E->G); free(E->hF); free(E->tmp); free(E->tmp2); free(E->err);
    free(E);
}

NdsEngine* nds_irk_create(NdsCtx* C, int family, int stages) {
    const IrkMethod* M = irk_method(family, stages);
    if (!M) return NULL;
    IrkEngine* E = calloc(1, sizeof(*E));
    if (!E) return NULL;
    E->base.name = "ImplicitRungeKutta";
    E->base.restart = irk_restart;
    E->base.step = irk_step;
    E->base.dense = irk_dense;
    E->base.hnext = irk_hnext;
    E->base.stiffness = NULL;
    E->base.destroy = irk_destroy;
    E->M = M;
    size_t d = C->d;
    E->d = d; E->m = M->m; E->s = M->s;
    for (int k = 0; k < M->nblk; k++) nds_lu_init(&E->lu[k], d, M->blk_cplx[k]);
    nds_lu_init(&E->luf, d, false);
    size_t S = (size_t)M->s * d;
    E->py0 = malloc(sizeof(double) * d);
    E->pz = malloc(sizeof(double) * S);
    E->zs = malloc(sizeof(double) * S);
    E->zst = malloc(sizeof(double) * S);
    E->Z = malloc(sizeof(double) * S);
    E->W = malloc(sizeof(double) * (S > d ? S : d));
    E->F = malloc(sizeof(double) * S);
    E->dW = malloc(sizeof(double) * S);
    E->G = malloc(sizeof(double) * (S > d ? S : d));
    E->hF = malloc(sizeof(double) * S);
    E->tmp = malloc(sizeof(double) * d);
    E->tmp2 = malloc(sizeof(double) * d);
    E->err = malloc(sizeof(double) * (S > d ? S : d));
    if (!E->py0 || !E->pz || !E->zs || !E->zst || !E->Z || !E->W || !E->F || !E->dW || !E->G || !E->hF
        || !E->tmp || !E->tmp2 || !E->err) { irk_destroy(&E->base); return NULL; }
    double rtol = C->tol.rtol > 1e-15 ? C->tol.rtol : 1e-15;
    E->newton_tol = fmax(10.0 * DBL_EPSILON / rtol, fmin(0.03, sqrt(rtol)));
    E->newton_tol = nds_subopt_real(C, "NewtonTolerance", E->newton_tol);
    E->maxit = M->m <= 3 ? 6 : 6 + (int)(2.5 * (M->m - 3));
    E->maxit = nds_subopt_int(C, "MaxIterations", E->maxit);
    if (E->maxit < 2) E->maxit = 2;
    E->use_newton = true;
    return &E->base;
}

/* Exposed for the tests / the precision agent: the method's error-estimate
 * weights, real eigenvalue and transformation (via the cached method). */
bool nds_irk_method_info(int family, int s, int* m, int* nblk, double* g0, int* est_order);
bool nds_irk_method_info(int family, int s, int* m, int* nblk, double* g0, int* est_order) {
    const IrkMethod* M = irk_method(family, s);
    if (!M) return false;
    if (m) *m = M->m;
    if (nblk) *nblk = M->nblk;
    if (g0) *g0 = M->g0;
    if (est_order) *est_order = M->est_order;
    return true;
}

/* ImplicitSolver -> "FixedPoint": switch an engine to functional iteration. */
void nds_irk_set_fixed_point(NdsEngine* E_, bool fixed);
void nds_irk_set_fixed_point(NdsEngine* E_, bool fixed) {
    IrkEngine* E = (IrkEngine*)E_;
    E->use_newton = !fixed;
    if (fixed) E->maxit = E->maxit < 20 ? 20 : E->maxit;
}
