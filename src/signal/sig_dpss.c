/* sig_dpss.c — discrete prolate spheroidal (Slepian) sequences.
 *
 * scipy.signal.windows.dpss's construction (Percival & Walden 1993): the
 * tapers are the eigenvectors of the symmetric tridiagonal matrix with
 *     diagonal     ((M - 1 - 2 i)/2)^2 cos(2 Pi W)
 *     off-diagonal i (M - i)/2,
 * W = NW/M, for its K largest eigenvalues, found here by Sturm-sequence
 * bisection and inverse iteration (no LAPACK). scipy's sign conventions:
 * symmetric tapers have a positive sum, antisymmetric ones a positive first
 * lobe. The concentration ratios come from the autocorrelation technique of
 * Percival & Walden p. 390.
 */
#include "sig_dpss.h"
#include "sig_fft.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Sturm counts at K shifts in one sweep over the matrix. The K recurrences are
 * independent, so their divisions overlap in the pipeline instead of forming
 * one latency-bound chain, which is what bounded the bisection (a sweep per
 * shift: ~55 sweeps of 10^5 dependent divisions per taper). Each count uses
 * exactly the arithmetic of the one-shift count: q_0 = d_0 - x, then
 * q_i = d_i - x - e_{i-1}^2 / q_{i-1}, a |q| below pivmin replaced by -pivmin,
 * counting the negative q (the eigenvalues below x). */
static void sturm_many(const double* d, const double* e2, int64_t n, const double* x, int K,
                       double pivmin, int64_t* cnt) {
    enum { CH = 8 };
    for (int base = 0; base < K; base += CH) {
        int nk = (K - base < CH) ? K - base : CH;
        double q[CH];
        int64_t c[CH];
        for (int j = 0; j < nk; j++) {
            q[j] = d[0] - x[base + j];
            if (fabs(q[j]) < pivmin) q[j] = -pivmin;
            c[j] = q[j] < 0;
        }
        for (int64_t i = 1; i < n; i++) {
            double di = d[i], ei = e2[i - 1];
            for (int j = 0; j < nk; j++) {
                double t = di - x[base + j] - ei / q[j];
                if (fabs(t) < pivmin) t = -pivmin;
                q[j] = t;
                c[j] += t < 0;
            }
        }
        for (int j = 0; j < nk; j++) cnt[base + j] = c[j];
    }
}

/* (T - lam I) factored once by Gaussian elimination with partial pivoting
 * (LINPACK dgtsl, which fills one second superdiagonal), then solved for each
 * pass of the inverse iteration. The same operations as factoring inside every
 * solve, which the four passes used to repeat. */
typedef struct { double *D, *U1, *U2, *m; char* sw; int64_t n; double tiny; } TriLU;

static bool tri_factor(TriLU* f, const double* d, const double* e, int64_t n, double lam, double tiny) {
    f->n = n; f->tiny = tiny;
    f->D = malloc((size_t)n * sizeof(double));
    f->U1 = calloc((size_t)n + 1, sizeof(double));
    f->U2 = calloc((size_t)n + 2, sizeof(double));
    f->m = calloc((size_t)n, sizeof(double));
    f->sw = calloc((size_t)n, 1);
    double* L = calloc((size_t)n, sizeof(double));
    if (!f->D || !f->U1 || !f->U2 || !f->m || !f->sw || !L) {
        free(f->D); free(f->U1); free(f->U2); free(f->m); free(f->sw); free(L);
        return false;
    }
    double *D = f->D, *U1 = f->U1, *U2 = f->U2;
    for (int64_t i = 0; i < n; i++) D[i] = d[i] - lam;
    for (int64_t i = 0; i + 1 < n; i++) { U1[i] = e[i]; L[i] = e[i]; }
    for (int64_t i = 0; i + 1 < n; i++) {
        if (fabs(L[i]) > fabs(D[i])) {
            double tD = D[i], tU1 = U1[i];
            D[i] = L[i]; U1[i] = D[i + 1]; U2[i] = U1[i + 1];
            L[i] = tD; D[i + 1] = tU1; U1[i + 1] = 0.0;
            f->sw[i] = 1;
        }
        if (D[i] == 0.0) D[i] = tiny;
        double m = L[i] / D[i];
        f->m[i] = m;
        D[i + 1] -= m * U1[i];
        U1[i + 1] -= m * U2[i];
    }
    free(L);
    return true;
}

static void tri_lu_solve(const TriLU* f, double* b) {
    int64_t n = f->n;
    for (int64_t i = 0; i + 1 < n; i++) {
        if (f->sw[i]) { double tb = b[i]; b[i] = b[i + 1]; b[i + 1] = tb; }
        b[i + 1] -= f->m[i] * b[i];
    }
    for (int64_t i = n - 1; i >= 0; i--) {
        double s = b[i];
        if (i + 1 < n) s -= f->U1[i] * b[i + 1];
        if (i + 2 < n) s -= f->U2[i] * b[i + 2];
        b[i] = s / (f->D[i] == 0.0 ? f->tiny : f->D[i]);
    }
}

static void tri_lu_free(TriLU* f) {
    free(f->D); free(f->U1); free(f->U2); free(f->m); free(f->sw);
}

bool sig_dpss(int64_t M, double NW, int64_t K, bool sym, bool l2norm, double* win, double* ratios) {
    if (M < 1 || K < 1 || K > M || !(NW > 0.0)) return false;
    if (M == 1) {
        for (int64_t k = 0; k < K; k++) win[k] = 1.0;
        if (ratios) for (int64_t k = 0; k < K; k++) ratios[k] = 1.0;
        return true;
    }
    int64_t Mx = sym ? M : M + 1;
    double W = NW / (double)Mx;
    double* d = malloc((size_t)Mx * sizeof(double));
    double* e = malloc((size_t)Mx * sizeof(double));
    double* e2 = malloc((size_t)Mx * sizeof(double));
    double* V = malloc((size_t)(K * Mx) * sizeof(double));
    if (!d || !e || !e2 || !V) { free(d); free(e); free(e2); free(V); return false; }
    double cw = cos(2.0 * M_PI * W);
    for (int64_t i = 0; i < Mx; i++) {
        double t = ((double)(Mx - 1) - 2.0 * (double)i) / 2.0;
        d[i] = t * t * cw;
    }
    for (int64_t i = 1; i < Mx; i++) {
        e[i - 1] = (double)i * (double)(Mx - i) / 2.0;
        e2[i - 1] = e[i - 1] * e[i - 1];
    }
    /* Gershgorin bounds */
    double lo = INFINITY, hi = -INFINITY, nrm = 0.0;
    for (int64_t i = 0; i < Mx; i++) {
        double r = (i > 0 ? fabs(e[i - 1]) : 0.0) + (i + 1 < Mx ? fabs(e[i]) : 0.0);
        if (d[i] - r < lo) lo = d[i] - r;
        if (d[i] + r > hi) hi = d[i] + r;
    }
    nrm = fmax(fabs(lo), fabs(hi));
    double pivmin = 1e-300 + nrm * 2.2e-16 * 1e-6;
    /* The K largest eigenvalues, bisected together: every interval follows the
     * same sequence of midpoints as bisecting it alone (the (Mx - 1 - k)-th
     * smallest: count(x) <= idx < count(hi)), but one sweep evaluates all the
     * active midpoints at once. */
    double* ba = malloc((size_t)K * sizeof(double));
    double* bb = malloc((size_t)K * sizeof(double));
    double* mids = malloc((size_t)K * sizeof(double));
    int64_t* cnts = malloc((size_t)K * sizeof(int64_t));
    int* act = malloc((size_t)K * sizeof(int));
    if (!ba || !bb || !mids || !cnts || !act) {
        free(ba); free(bb); free(mids); free(cnts); free(act);
        free(d); free(e); free(e2); free(V);
        return false;
    }
    for (int64_t k = 0; k < K; k++) { ba[k] = lo; bb[k] = hi; }
    for (int it = 0; it < 200; it++) {
        int na = 0;
        for (int64_t k = 0; k < K; k++)
            if (bb[k] - ba[k] > 2.2e-16 * fmax(fabs(ba[k]), fabs(bb[k])) + 1e-300) {
                act[na] = (int)k; mids[na] = 0.5 * (ba[k] + bb[k]); na++;
            }
        if (na == 0) break;
        sturm_many(d, e2, Mx, mids, na, pivmin, cnts);
        for (int j = 0; j < na; j++) {
            int64_t k = act[j];
            if (cnts[j] <= Mx - 1 - k) ba[k] = mids[j]; else bb[k] = mids[j];
        }
    }
    for (int64_t k = 0; k < K; k++) {
        double lam = 0.5 * (ba[k] + bb[k]);
        /* inverse iteration from a deterministic start, re-orthogonalised */
        double* v = V + k * Mx;
        for (int64_t i = 0; i < Mx; i++) v[i] = 1.0 + 0.001 * (double)((i * 7919 + k * 104729) % 1000) / 1000.0;
        double tiny = nrm * 2.2e-16;
        TriLU lu;
        if (!tri_factor(&lu, d, e, Mx, lam, tiny)) {
            free(ba); free(bb); free(mids); free(cnts); free(act);
            free(d); free(e); free(e2); free(V);
            return false;
        }
        for (int pass = 0; pass < 4; pass++) {
            tri_lu_solve(&lu, v);
            for (int64_t j = 0; j < k; j++) {
                const double* u = V + j * Mx;
                double dot = 0.0;
                for (int64_t i = 0; i < Mx; i++) dot += u[i] * v[i];
                for (int64_t i = 0; i < Mx; i++) v[i] -= dot * u[i];
            }
            double s = 0.0;
            for (int64_t i = 0; i < Mx; i++) s += v[i] * v[i];
            s = sqrt(s);
            for (int64_t i = 0; i < Mx; i++) v[i] /= s;
        }
        tri_lu_free(&lu);
        /* scipy's sign conventions */
        if (k % 2 == 0) {
            double s = 0.0;
            for (int64_t i = 0; i < Mx; i++) s += v[i];
            if (s < 0) for (int64_t i = 0; i < Mx; i++) v[i] = -v[i];
        } else {
            double thresh = fmax(1e-7, 1.0 / (double)Mx);
            for (int64_t i = 0; i < Mx; i++)
                if (v[i] * v[i] > thresh) {
                    if (v[i] < 0) for (int64_t j = 0; j < Mx; j++) v[j] = -v[j];
                    break;
                }
        }
    }
    free(ba); free(bb); free(mids); free(cnts); free(act);
    if (ratios) {
        /* ratios_k = sum_j rxx_k[j] r[j], r = 4 W sinc(2 W j), r[0] = 2 W, with
         * the autocorrelations rxx_k by FFT as scipy's _fftautocorr does (rfft
         * of a fast length >= 2 Mx - 1, |X|^2, irfft): O(K Mx log Mx), where
         * the direct sums were O(K Mx^2) -- 31 s for Mx = 10^5. */
        int64_t Lf = sig_fft_good_size(2 * Mx - 1);
        int64_t nb = Lf / 2 + 1;
        double* in = sig_fft_alloc((size_t)Lf);
        double* X = sig_fft_alloc((size_t)nb * 2);
        double* rx = sig_fft_alloc((size_t)Lf);
        double* rr = malloc((size_t)Mx * sizeof(double));
        if (!in || !X || !rx || !rr) {
            sig_fft_free(in); sig_fft_free(X); sig_fft_free(rx); free(rr);
            free(d); free(e); free(e2); free(V);
            return false;
        }
        for (int64_t j = 0; j < Mx; j++) {
            double x = 2.0 * W * (double)j;
            rr[j] = j == 0 ? 2.0 * W : 4.0 * W * sin(M_PI * x) / (M_PI * x);
        }
        for (int64_t k = 0; k < K; k++) {
            memcpy(in, V + k * Mx, (size_t)Mx * sizeof(double));
            memset(in + Mx, 0, (size_t)(Lf - Mx) * sizeof(double));
            sig_fft_r2c(in, X, Lf);
            for (int64_t q = 0; q < nb; q++) {
                X[2*q] = X[2*q] * X[2*q] + X[2*q+1] * X[2*q+1];
                X[2*q+1] = 0.0;
            }
            sig_fft_c2r(X, rx, Lf);
            double acc = 0.0;
            for (int64_t j = 0; j < Mx; j++) acc += rx[j] / (double)Lf * rr[j];
            ratios[k] = acc;
        }
        sig_fft_free(in); sig_fft_free(X); sig_fft_free(rx); free(rr);
    }
    if (!l2norm) {
        /* scipy norm='approximate': max 1, and M^2/(M^2 + NW) for even M */
        for (int64_t k = 0; k < K; k++) {
            double* v = V + k * Mx;
            double mx = -INFINITY;
            for (int64_t i = 0; i < Mx; i++) if (v[i] > mx) mx = v[i];
            double corr = (Mx % 2 == 0) ? (double)Mx * (double)Mx / ((double)Mx * (double)Mx + NW) : 1.0;
            for (int64_t i = 0; i < Mx; i++) v[i] = v[i] / mx * corr;
        }
    }
    for (int64_t k = 0; k < K; k++) memcpy(win + k * M, V + k * Mx, (size_t)M * sizeof(double));
    free(d); free(e); free(e2); free(V);
    return true;
}
