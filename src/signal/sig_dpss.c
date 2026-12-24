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

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* number of eigenvalues of the tridiagonal (d, e) below x */
static int64_t sturm(const double* d, const double* e2, int64_t n, double x, double pivmin) {
    int64_t c = 0;
    double q = d[0] - x;
    if (fabs(q) < pivmin) q = -pivmin;
    if (q < 0) c++;
    for (int64_t i = 1; i < n; i++) {
        q = d[i] - x - e2[i - 1] / q;
        if (fabs(q) < pivmin) q = -pivmin;
        if (q < 0) c++;
    }
    return c;
}

/* solve (T - lam I) x = b in place (b -> x): Gaussian elimination with
 * partial pivoting on the tridiagonal (LINPACK dgtsl), which fills one
 * second superdiagonal */
static void tri_solve(const double* d, const double* e, int64_t n, double lam, double* b, double tiny) {
    double* D = malloc((size_t)n * sizeof(double));
    double* U1 = calloc((size_t)n + 1, sizeof(double));
    double* U2 = calloc((size_t)n + 2, sizeof(double));
    double* L = calloc((size_t)n, sizeof(double));
    for (int64_t i = 0; i < n; i++) D[i] = d[i] - lam;
    for (int64_t i = 0; i + 1 < n; i++) { U1[i] = e[i]; L[i] = e[i]; }
    for (int64_t i = 0; i + 1 < n; i++) {
        if (fabs(L[i]) > fabs(D[i])) {
            double tD = D[i], tU1 = U1[i];
            D[i] = L[i]; U1[i] = D[i + 1]; U2[i] = U1[i + 1];
            L[i] = tD; D[i + 1] = tU1; U1[i + 1] = 0.0;
            double tb = b[i]; b[i] = b[i + 1]; b[i + 1] = tb;
        }
        if (D[i] == 0.0) D[i] = tiny;
        double m = L[i] / D[i];
        D[i + 1] -= m * U1[i];
        U1[i + 1] -= m * U2[i];
        b[i + 1] -= m * b[i];
    }
    for (int64_t i = n - 1; i >= 0; i--) {
        double s = b[i];
        if (i + 1 < n) s -= U1[i] * b[i + 1];
        if (i + 2 < n) s -= U2[i] * b[i + 2];
        b[i] = s / (D[i] == 0.0 ? tiny : D[i]);
    }
    free(D); free(U1); free(U2); free(L);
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
    for (int64_t k = 0; k < K; k++) {
        /* the (Mx - 1 - k)-th smallest eigenvalue: count(x) <= idx < count(hi) */
        int64_t idx = Mx - 1 - k;
        double a = lo, b = hi;
        for (int it = 0; it < 200 && b - a > 2.2e-16 * fmax(fabs(a), fabs(b)) + 1e-300; it++) {
            double mid = 0.5 * (a + b);
            if (sturm(d, e2, Mx, mid, pivmin) <= idx) a = mid; else b = mid;
        }
        double lam = 0.5 * (a + b);
        /* inverse iteration from a deterministic start, re-orthogonalised */
        double* v = V + k * Mx;
        for (int64_t i = 0; i < Mx; i++) v[i] = 1.0 + 0.001 * (double)((i * 7919 + k * 104729) % 1000) / 1000.0;
        double tiny = nrm * 2.2e-16;
        for (int pass = 0; pass < 4; pass++) {
            tri_solve(d, e, Mx, lam, v, tiny);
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
    if (ratios) {
        /* ratios_k = sum_j rxx_k[j] r[j], r = 4 W sinc(2 W j), r[0] = 2 W */
        for (int64_t k = 0; k < K; k++) {
            const double* v = V + k * Mx;
            double acc = 0.0;
            for (int64_t j = 0; j < Mx; j++) {
                double rxx = 0.0;
                for (int64_t i = 0; i + j < Mx; i++) rxx += v[i] * v[i + j];
                double x = 2.0 * W * (double)j;
                double r = j == 0 ? 2.0 * W : 4.0 * W * sin(M_PI * x) / (M_PI * x);
                acc += rxx * r;
            }
            ratios[k] = acc;
        }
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
