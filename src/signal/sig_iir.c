/* sig_iir.c — the recursive (IIR) filtering engine (see sig_iir.h). */
#include "sig_iir.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

static inline void cmul(double ar, double ai, double br, double bi, double* r, double* i) {
    *r = ar * br - ai * bi; *i = ar * bi + ai * br;
}
static inline void cdiv(double ar, double ai, double br, double bi, double* r, double* i) {
    if (fabs(br) >= fabs(bi)) {
        double t = bi / br, d = br + bi * t;
        *r = (ar + ai * t) / d; *i = (ai - ar * t) / d;
    } else {
        double t = br / bi, d = br * t + bi;
        *r = (ar * t + ai) / d; *i = (ai * t - ar) / d;
    }
}

bool sig_lfilter_init(SigLFilter* f, const double* b, int64_t nb,
                      const double* a, int64_t na, bool cplx) {
    memset(f, 0, sizeof *f);
    if (nb < 1 || na < 1) return false;
    double a0r = a[0], a0i = cplx ? a[1] : 0.0;
    if (a0r == 0.0 && a0i == 0.0) return false;
    int64_t len = (na > nb ? na : nb);
    f->m = len - 1;
    f->cplx = cplx;
    size_t w = cplx ? 2 : 1;
    f->b = calloc((size_t)len * w, sizeof(double));
    f->a = calloc((size_t)len * w, sizeof(double));
    if (!f->b || !f->a) { sig_lfilter_free(f); return false; }
    /* Divide by a0 exactly as scipy does (b / a[0], a / a[0]); a0 == 1 is
     * the common case and leaves the coefficients bit-unchanged. */
    for (int64_t k = 0; k < nb; k++) {
        if (cplx) cdiv(b[2*k], b[2*k+1], a0r, a0i, &f->b[2*k], &f->b[2*k+1]);
        else f->b[k] = b[k] / a0r;
    }
    for (int64_t k = 0; k < na; k++) {
        if (cplx) cdiv(a[2*k], a[2*k+1], a0r, a0i, &f->a[2*k], &f->a[2*k+1]);
        else f->a[k] = a[k] / a0r;
    }
    return true;
}

void sig_lfilter_free(SigLFilter* f) {
    if (!f) return;
    free(f->b); free(f->a);
    f->b = f->a = NULL;
}

/* Orders 3..8 with the state and the coefficients in locals: M is a
 * compile-time constant, so the update loop unrolls and nothing is stored to
 * memory per sample. The same updates as the general loop, in the same order. */
#define RUN_REAL_ORDER(M)                                                          \
static void run_real_##M(const double* b, const double* a,                         \
                         const double* x, ptrdiff_t sx, double* y, ptrdiff_t sy,   \
                         int64_t n, double* z, ptrdiff_t sz) {                     \
    double bb[M + 1], aa[M + 1], zz[M];                                            \
    for (int i = 0; i <= M; i++) { bb[i] = b[i]; aa[i] = a[i]; }                   \
    for (int i = 0; i < M; i++) zz[i] = z[i * sz];                                 \
    for (int64_t k = 0; k < n; k++) {                                              \
        double xk = x[k * sx];                                                     \
        double yk = zz[0] + bb[0] * xk;                                            \
        for (int i = 0; i < M - 1; i++)                                            \
            zz[i] = zz[i + 1] + xk * bb[i + 1] - yk * aa[i + 1];                   \
        zz[M - 1] = xk * bb[M] - yk * aa[M];                                       \
        y[k * sy] = yk;                                                            \
    }                                                                              \
    for (int i = 0; i < M; i++) z[i * sz] = zz[i];                                 \
}
RUN_REAL_ORDER(3)
RUN_REAL_ORDER(4)
RUN_REAL_ORDER(5)
RUN_REAL_ORDER(6)
RUN_REAL_ORDER(7)
RUN_REAL_ORDER(8)
#undef RUN_REAL_ORDER

/* Real coefficients over one real line (strided, in doubles). Orders 0, 1, 2
 * are unrolled; the general loop is scipy's. */
static void run_real(const double* b, const double* a, int64_t m,
                     const double* x, ptrdiff_t sx, double* y, ptrdiff_t sy,
                     int64_t n, double* z, ptrdiff_t sz) {
    if (m == 0) {
        double b0 = b[0];
        for (int64_t k = 0; k < n; k++) y[k * sy] = x[k * sx] * b0;
        return;
    }
    if (m == 1) {
        double b0 = b[0], b1 = b[1], a1 = a[1], z0 = z[0];
        for (int64_t k = 0; k < n; k++) {
            double xk = x[k * sx];
            double yk = z0 + b0 * xk;
            z0 = xk * b1 - yk * a1;
            y[k * sy] = yk;
        }
        z[0] = z0;
        return;
    }
    if (m == 2) {
        double b0 = b[0], b1 = b[1], b2 = b[2], a1 = a[1], a2 = a[2];
        double z0 = z[0], z1 = z[sz];
        for (int64_t k = 0; k < n; k++) {
            double xk = x[k * sx];
            double yk = z0 + b0 * xk;
            z0 = z1 + xk * b1 - yk * a1;
            z1 = xk * b2 - yk * a2;
            y[k * sy] = yk;
        }
        z[0] = z0; z[sz] = z1;
        return;
    }
    switch (m) {
        case 3: run_real_3(b, a, x, sx, y, sy, n, z, sz); return;
        case 4: run_real_4(b, a, x, sx, y, sy, n, z, sz); return;
        case 5: run_real_5(b, a, x, sx, y, sy, n, z, sz); return;
        case 6: run_real_6(b, a, x, sx, y, sy, n, z, sz); return;
        case 7: run_real_7(b, a, x, sx, y, sy, n, z, sz); return;
        case 8: run_real_8(b, a, x, sx, y, sy, n, z, sz); return;
        default: break;
    }
    /* Higher orders: a contiguous local copy of the state (the strided state
     * blocks vectorising the update). The same updates in the same order. */
    double* zz = malloc((size_t)m * sizeof(double));
    if (!zz) {
        for (int64_t k = 0; k < n; k++) {
            double xk = x[k * sx];
            double yk = z[0] + b[0] * xk;
            for (int64_t i = 0; i < m - 1; i++)
                z[i * sz] = z[(i + 1) * sz] + xk * b[i + 1] - yk * a[i + 1];
            z[(m - 1) * sz] = xk * b[m] - yk * a[m];
            y[k * sy] = yk;
        }
        return;
    }
    for (int64_t i = 0; i < m; i++) zz[i] = z[i * sz];
    const double* b1 = b + 1;
    const double* a1 = a + 1;
    for (int64_t k = 0; k < n; k++) {
        double xk = x[k * sx];
        double yk = zz[0] + b[0] * xk;
        for (int64_t i = 0; i < m - 1; i++)
            zz[i] = zz[i + 1] + xk * b1[i] - yk * a1[i];
        zz[m - 1] = xk * b[m] - yk * a[m];
        y[k * sy] = yk;
    }
    for (int64_t i = 0; i < m; i++) z[i * sz] = zz[i];
    free(zz);
}

/* Complex coefficients over complex data (both interleaved). */
static void run_cplx(const double* b, const double* a, int64_t m,
                     const double* x, ptrdiff_t sx, double* y, ptrdiff_t sy,
                     int64_t n, double* z) {
    for (int64_t k = 0; k < n; k++) {
        double xr = x[2 * k * sx], xi = x[2 * k * sx + 1];
        double tr, ti;
        cmul(b[0], b[1], xr, xi, &tr, &ti);
        double yr = (m > 0 ? z[0] : 0.0) + tr, yi = (m > 0 ? z[1] : 0.0) + ti;
        for (int64_t i = 0; i < m; i++) {
            double pr, pi, qr, qi;
            cmul(xr, xi, b[2*(i+1)], b[2*(i+1)+1], &pr, &pi);
            cmul(yr, yi, a[2*(i+1)], a[2*(i+1)+1], &qr, &qi);
            double nr = (i < m - 1) ? z[2*(i+1)] : 0.0, ni = (i < m - 1) ? z[2*(i+1)+1] : 0.0;
            if (i < m - 1) { z[2*i] = nr + pr - qr; z[2*i+1] = ni + pi - qi; }
            else           { z[2*i] = pr - qr;      z[2*i+1] = pi - qi; }
        }
        y[2 * k * sy] = yr; y[2 * k * sy + 1] = yi;
    }
}

void sig_lfilter_run(const SigLFilter* f, const double* x, double* y, int64_t n,
                     ptrdiff_t stride, bool data_cplx, double* z) {
    sig_lfilter_run2(f, x, stride, y, stride, n, data_cplx, z);
}

void sig_lfilter_run2(const SigLFilter* f, const double* x, ptrdiff_t sx, double* y, ptrdiff_t sy,
                      int64_t n, bool data_cplx, double* z) {
    if (n <= 0) return;
    if (!f->cplx && !data_cplx) {
        run_real(f->b, f->a, f->m, x, sx, y, sy, n, z, 1);
        return;
    }
    if (!f->cplx) {
        /* Real coefficients on complex data: the filter is linear with real
         * coefficients, so the real and imaginary parts are filtered
         * independently -- two real passes over the interleaved halves, with
         * the interleaved state's halves as their states. */
        run_real(f->b, f->a, f->m, x, 2 * sx, y, 2 * sy, n, z, 2);
        run_real(f->b, f->a, f->m, x + 1, 2 * sx, y + 1, 2 * sy, n, z + 1, 2);
        return;
    }
    if (!data_cplx) {
        /* Complex coefficients on real data: the caller always hands complex
         * data here (the output is complex); treat a real input as such. */
        return;
    }
    run_cplx(f->b, f->a, f->m, x, sx, y, sy, n, z);
}

void sig_lfiltic(const SigLFilter* f, const double* ypast, int64_t ny,
                 const double* xpast, int64_t nx, bool cplx, double* z) {
    int64_t m = f->m;
    size_t w = cplx ? 2 : 1;
    for (int64_t k = 0; k < m * (int64_t)w; k++) z[k] = 0.0;
    /* z[k] = sum_{i=k+1}^{m} b[i] x[k-i] - a[i] y[k-i], x[-j] = xpast[j-1]. */
    for (int64_t k = 0; k < m; k++) {
        double sr = 0.0, si = 0.0;
        for (int64_t i = k + 1; i <= m; i++) {
            int64_t j = i - k;                  /* the lag: x[k-i] = x[-j] */
            if (j <= nx) {
                double xr = cplx ? xpast[2*(j-1)] : xpast[j-1];
                double xi = cplx ? xpast[2*(j-1)+1] : 0.0;
                double br = f->cplx ? f->b[2*i] : f->b[i], bi = f->cplx ? f->b[2*i+1] : 0.0;
                double pr, pi;
                cmul(br, bi, xr, xi, &pr, &pi);
                sr += pr; si += pi;
            }
            if (j <= ny) {
                double yr = cplx ? ypast[2*(j-1)] : ypast[j-1];
                double yi = cplx ? ypast[2*(j-1)+1] : 0.0;
                double ar = f->cplx ? f->a[2*i] : f->a[i], ai = f->cplx ? f->a[2*i+1] : 0.0;
                double pr, pi;
                cmul(ar, ai, yr, yi, &pr, &pi);
                sr -= pr; si -= pi;
            }
        }
        if (cplx) { z[2*k] = sr; z[2*k+1] = si; } else z[k] = sr;
    }
}

bool sig_solve_cplx(int64_t n, double* M, double* r) {
    for (int64_t c = 0; c < n; c++) {
        int64_t p = c;
        double best = hypot(M[2*(c*n+c)], M[2*(c*n+c)+1]);
        for (int64_t i = c + 1; i < n; i++) {
            double v = hypot(M[2*(i*n+c)], M[2*(i*n+c)+1]);
            if (v > best) { best = v; p = i; }
        }
        if (best == 0.0) return false;
        if (p != c) {
            for (int64_t j = 0; j < n; j++)
                for (int t = 0; t < 2; t++) {
                    double tmp = M[2*(c*n+j)+t]; M[2*(c*n+j)+t] = M[2*(p*n+j)+t]; M[2*(p*n+j)+t] = tmp;
                }
            for (int t = 0; t < 2; t++) { double tmp = r[2*c+t]; r[2*c+t] = r[2*p+t]; r[2*p+t] = tmp; }
        }
        for (int64_t i = c + 1; i < n; i++) {
            double lr, li;
            cdiv(M[2*(i*n+c)], M[2*(i*n+c)+1], M[2*(c*n+c)], M[2*(c*n+c)+1], &lr, &li);
            if (lr == 0.0 && li == 0.0) continue;
            for (int64_t j = c; j < n; j++) {
                double pr, pi;
                cmul(lr, li, M[2*(c*n+j)], M[2*(c*n+j)+1], &pr, &pi);
                M[2*(i*n+j)] -= pr; M[2*(i*n+j)+1] -= pi;
            }
            double pr, pi;
            cmul(lr, li, r[2*c], r[2*c+1], &pr, &pi);
            r[2*i] -= pr; r[2*i+1] -= pi;
        }
    }
    for (int64_t i = n - 1; i >= 0; i--) {
        double sr = r[2*i], si = r[2*i+1];
        for (int64_t j = i + 1; j < n; j++) {
            double pr, pi;
            cmul(M[2*(i*n+j)], M[2*(i*n+j)+1], r[2*j], r[2*j+1], &pr, &pi);
            sr -= pr; si -= pi;
        }
        cdiv(sr, si, M[2*(i*n+i)], M[2*(i*n+i)+1], &r[2*i], &r[2*i+1]);
        if (!isfinite(r[2*i]) || !isfinite(r[2*i+1])) return false;
    }
    return true;
}

bool sig_lstsq(int64_t m, int64_t k, double* M, double* d) {
    if (m < k) return false;
    for (int64_t j = 0; j < k; j++) {
        /* Householder vector for column j, rows j..m-1. */
        double nrm = 0.0;
        for (int64_t i = j; i < m; i++) nrm = hypot(nrm, M[i*k+j]);
        if (nrm == 0.0) return false;
        double alpha = (M[j*k+j] > 0.0) ? -nrm : nrm;
        double v0 = M[j*k+j] - alpha;
        /* v = (v0, M[j+1..m-1, j]); beta = 2 / (v . v) */
        double vv = v0 * v0;
        for (int64_t i = j + 1; i < m; i++) vv += M[i*k+j] * M[i*k+j];
        if (vv == 0.0) { M[j*k+j] = alpha; continue; }
        double beta = 2.0 / vv;
        for (int64_t c = j + 1; c < k; c++) {
            double s = v0 * M[j*k+c];
            for (int64_t i = j + 1; i < m; i++) s += M[i*k+j] * M[i*k+c];
            s *= beta;
            M[j*k+c] -= s * v0;
            for (int64_t i = j + 1; i < m; i++) M[i*k+c] -= s * M[i*k+j];
        }
        double s = v0 * d[j];
        for (int64_t i = j + 1; i < m; i++) s += M[i*k+j] * d[i];
        s *= beta;
        d[j] -= s * v0;
        for (int64_t i = j + 1; i < m; i++) d[i] -= s * M[i*k+j];
        M[j*k+j] = alpha;
    }
    /* R x = (Q^T d)[0..k) */
    double rmax = 0.0;
    for (int64_t j = 0; j < k; j++) if (fabs(M[j*k+j]) > rmax) rmax = fabs(M[j*k+j]);
    for (int64_t j = k - 1; j >= 0; j--) {
        if (fabs(M[j*k+j]) <= 1e-14 * rmax) return false;
        double s = d[j];
        for (int64_t c = j + 1; c < k; c++) s -= M[j*k+c] * d[c];
        d[j] = s / M[j*k+j];
    }
    return true;
}

bool sig_lfilter_zi(const SigLFilter* f, double* z) {
    int64_t m = f->m;
    if (m == 0) return true;
    /* (I - C^T) zi = b[1:] - a[1:] b[0], C the companion matrix of a: the
     * matrix is I with a[1:] added to its first column and -1 on the
     * superdiagonal. */
    double* M = calloc((size_t)(m * m) * 2, sizeof(double));
    double* r = calloc((size_t)m * 2, sizeof(double));
    if (!M || !r) { free(M); free(r); return false; }
    for (int64_t i = 0; i < m; i++) {
        double ar = f->cplx ? f->a[2*(i+1)] : f->a[i+1], ai = f->cplx ? f->a[2*(i+1)+1] : 0.0;
        double br = f->cplx ? f->b[2*(i+1)] : f->b[i+1], bi = f->cplx ? f->b[2*(i+1)+1] : 0.0;
        double b0r = f->cplx ? f->b[0] : f->b[0], b0i = f->cplx ? f->b[1] : 0.0;
        M[2*(i*m+i)] = 1.0;
        M[2*(i*m)] += ar; M[2*(i*m)+1] += ai;
        if (i + 1 < m) M[2*(i*m+i+1)] = -1.0;
        double pr, pi;
        cmul(ar, ai, b0r, b0i, &pr, &pi);
        r[2*i] = br - pr; r[2*i+1] = bi - pi;
    }
    bool ok = sig_solve_cplx(m, M, r);
    if (ok)
        for (int64_t i = 0; i < m; i++) {
            if (f->cplx) { z[2*i] = r[2*i]; z[2*i+1] = r[2*i+1]; }
            else z[i] = r[2*i];
        }
    free(M); free(r);
    return ok;
}
