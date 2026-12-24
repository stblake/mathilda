/* sig_fft.c — the machine FFT service (see sig_fft.h). */
#include "sig_fft.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef USE_FFTW
#include <fftw3.h>
#endif

/* ------------------------------------------------------------------------- *
 *  Allocation
 * ------------------------------------------------------------------------- */

double* sig_fft_alloc(size_t ndoubles) {
    if (ndoubles == 0) ndoubles = 2;
#ifdef USE_FFTW
    return (double*)fftw_malloc(ndoubles * sizeof(double));
#else
    return (double*)malloc(ndoubles * sizeof(double));
#endif
}

void sig_fft_free(double* p) {
    if (!p) return;
#ifdef USE_FFTW
    fftw_free(p);
#else
    free(p);
#endif
}

int64_t sig_fft_good_size(int64_t n) {
    if (n <= 1) return 1;
    for (int64_t m = n;; m++) {
        int64_t r = m;
        while (r % 2 == 0) r /= 2;
        while (r % 3 == 0) r /= 3;
        while (r % 5 == 0) r /= 5;
        while (r % 7 == 0) r /= 7;
        if (r == 1) return m;
    }
}

/* ------------------------------------------------------------------------- *
 *  Portable O(n log n) fallback: radix-2 + Bluestein.
 *
 *  Used for every transform when FFTW is absent. Twiddles are computed
 *  directly from cos/sin of the exact angle (one table per call), never by
 *  recurrence, so the error stays O(eps log n) like FFTW's.
 * ------------------------------------------------------------------------- */

static bool is_pow2(int64_t n) { return n > 0 && (n & (n - 1)) == 0; }

static void fft_pow2(double* a, int64_t n, int sign) {
    if (n <= 1) return;
    /* bit reversal */
    for (int64_t i = 1, j = 0; i < n; i++) {
        int64_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            double tr = a[2*i], ti = a[2*i+1];
            a[2*i] = a[2*j]; a[2*i+1] = a[2*j+1];
            a[2*j] = tr; a[2*j+1] = ti;
        }
    }
    int64_t half = n / 2;
    double* tw = malloc((size_t)half * 2 * sizeof(double));
    if (!tw) return;
    for (int64_t k = 0; k < half; k++) {
        double ang = 2.0 * M_PI * (double)k / (double)n;
        tw[2*k] = cos(ang); tw[2*k+1] = (double)sign * sin(ang);
    }
    for (int64_t len = 2; len <= n; len <<= 1) {
        int64_t h = len / 2, stride = n / len;
        for (int64_t s = 0; s < n; s += len) {
            for (int64_t k = 0; k < h; k++) {
                double wr = tw[2*(k*stride)], wi = tw[2*(k*stride)+1];
                double* u = a + 2*(s + k);
                double* v = a + 2*(s + k + h);
                double vr = v[0]*wr - v[1]*wi, vi = v[0]*wi + v[1]*wr;
                v[0] = u[0] - vr; v[1] = u[1] - vi;
                u[0] += vr;       u[1] += vi;
            }
        }
    }
    free(tw);
}

/* Bluestein: X_k = c_k sum_j (x_j c_j) conj(c_{k-j}), c_j = e^{s pi i j^2 / n},
 * evaluated as one power-of-two circular convolution. j^2 is reduced mod 2n
 * before the angle is formed, so the chirp is exact to the last bit for any n
 * below 2^31. */
static void fft_bluestein(double* a, int64_t n, int sign) {
    if (n < 2) return;
    int64_t m = 1;
    while (m < 2 * n - 1) m <<= 1;
    double* c  = malloc((size_t)n * 2 * sizeof(double));
    double* A  = calloc((size_t)m * 2, sizeof(double));
    double* B  = calloc((size_t)m * 2, sizeof(double));
    if (!c || !A || !B) { free(c); free(A); free(B); return; }
    int64_t twon = 2 * n;
    for (int64_t j = 0; j < n; j++) {
        int64_t q = (int64_t)(((uint64_t)j * (uint64_t)j) % (uint64_t)twon);
        double ang = M_PI * (double)q / (double)n;
        c[2*j] = cos(ang); c[2*j+1] = (double)sign * sin(ang);
    }
    for (int64_t j = 0; j < n; j++) {
        double xr = a[2*j], xi = a[2*j+1], cr = c[2*j], ci = c[2*j+1];
        A[2*j] = xr*cr - xi*ci; A[2*j+1] = xr*ci + xi*cr;
    }
    B[0] = c[0]; B[1] = -c[1];
    for (int64_t j = 1; j < n; j++) {
        B[2*j] = c[2*j];        B[2*j+1] = -c[2*j+1];
        B[2*(m-j)] = c[2*j];    B[2*(m-j)+1] = -c[2*j+1];
    }
    fft_pow2(A, m, -1);
    fft_pow2(B, m, -1);
    for (int64_t k = 0; k < m; k++) {
        double ar = A[2*k], ai = A[2*k+1], br = B[2*k], bi = B[2*k+1];
        A[2*k] = ar*br - ai*bi; A[2*k+1] = ar*bi + ai*br;
    }
    fft_pow2(A, m, +1);
    double inv = 1.0 / (double)m;
    for (int64_t k = 0; k < n; k++) {
        double yr = A[2*k] * inv, yi = A[2*k+1] * inv, cr = c[2*k], ci = c[2*k+1];
        a[2*k] = yr*cr - yi*ci; a[2*k+1] = yr*ci + yi*cr;
    }
    free(c); free(A); free(B);
}

void sig_fft_fallback_c2c(double* a, int64_t n, int sign) {
    if (n <= 1) return;
    if (is_pow2(n)) fft_pow2(a, n, sign);
    else fft_bluestein(a, n, sign);
}

/* ------------------------------------------------------------------------- *
 *  FFTW plan cache
 *
 *  Plans are keyed by everything FFTW's new-array execute requires to match:
 *  kind, sizes, strides, in-place-ness and the SIMD alignment of both arrays.
 *  FFTW_ESTIMATE never reads or writes the arrays while planning, so a plan is
 *  built on the caller's own buffers. A small round-robin cache: the signal
 *  heads use few distinct shapes per call, and a miss only costs a planning
 *  step that the uncached code paid every time.
 * ------------------------------------------------------------------------- */
#ifdef USE_FFTW
enum { PK_C2C, PK_R2C, PK_C2R, PK_R2C2, PK_C2R2 };   /* the 2D kinds: n = n1, howmany = n2 */
typedef struct {
    int used, kind, sign, inplace, ia, oa;
    int64_t n, howmany, idist, odist;
    fftw_plan p;
} PlanEnt;
#define SIG_PLAN_CACHE 32
static PlanEnt g_plans[SIG_PLAN_CACHE];
static int g_plan_next = 0;
static bool g_plan_atexit = false;

void sig_fft_cache_clear(void) {
    for (int i = 0; i < SIG_PLAN_CACHE; i++) {
        if (g_plans[i].used) fftw_destroy_plan(g_plans[i].p);
        g_plans[i].used = 0;
    }
    g_plan_next = 0;
}

static fftw_plan plan_get(int kind, int sign, int64_t n, int64_t howmany,
                          int64_t idist, int64_t odist, double* in, double* out) {
    int inplace = (in == out);
    int ia = fftw_alignment_of(in), oa = fftw_alignment_of(out);
    for (int i = 0; i < SIG_PLAN_CACHE; i++) {
        PlanEnt* e = &g_plans[i];
        if (e->used && e->kind == kind && e->sign == sign && e->n == n
            && e->howmany == howmany && e->idist == idist && e->odist == odist
            && e->inplace == inplace && e->ia == ia && e->oa == oa)
            return e->p;
    }
    int nn = (int)n;
    fftw_plan p = NULL;
    unsigned fl = FFTW_ESTIMATE;
    if (kind == PK_R2C2)
        p = fftw_plan_dft_r2c_2d(nn, (int)howmany, in, (fftw_complex*)out, fl);
    else if (kind == PK_C2R2)
        p = fftw_plan_dft_c2r_2d(nn, (int)howmany, (fftw_complex*)in, out, fl);
    else if (kind == PK_C2C)
        p = fftw_plan_many_dft(1, &nn, (int)howmany, (fftw_complex*)in, NULL, 1, (int)idist,
                               (fftw_complex*)out, NULL, 1, (int)odist,
                               sign > 0 ? FFTW_BACKWARD : FFTW_FORWARD, fl);
    else if (kind == PK_R2C)
        p = fftw_plan_many_dft_r2c(1, &nn, (int)howmany, in, NULL, 1, (int)idist,
                                   (fftw_complex*)out, NULL, 1, (int)odist, fl);
    else
        p = fftw_plan_many_dft_c2r(1, &nn, (int)howmany, (fftw_complex*)in, NULL, 1, (int)idist,
                                   out, NULL, 1, (int)odist, fl);
    if (!p) return NULL;
    if (!g_plan_atexit) { atexit(sig_fft_cache_clear); g_plan_atexit = true; }
    PlanEnt* e = &g_plans[g_plan_next];
    if (e->used) fftw_destroy_plan(e->p);
    g_plan_next = (g_plan_next + 1) % SIG_PLAN_CACHE;
    e->used = 1; e->kind = kind; e->sign = sign; e->n = n; e->howmany = howmany;
    e->idist = idist; e->odist = odist; e->inplace = inplace; e->ia = ia; e->oa = oa;
    e->p = p;
    return p;
}
#else
void sig_fft_cache_clear(void) {}
#endif

/* ------------------------------------------------------------------------- *
 *  Public transforms
 * ------------------------------------------------------------------------- */

void sig_fft_c2c_many(double* buf, int64_t n, int64_t howmany, int64_t dist, int sign) {
    if (n <= 1 || howmany <= 0) return;
#ifdef USE_FFTW
    fftw_plan p = plan_get(PK_C2C, sign, n, howmany, dist, dist, buf, buf);
    if (p) { fftw_execute_dft(p, (fftw_complex*)buf, (fftw_complex*)buf); return; }
#endif
    for (int64_t j = 0; j < howmany; j++) sig_fft_fallback_c2c(buf + 2 * j * dist, n, sign);
}

void sig_fft_c2c(double* buf, int64_t n, int sign) {
    sig_fft_c2c_many(buf, n, 1, n, sign);
}

void sig_fft_r2c_many(const double* in, int64_t n, int64_t howmany, int64_t idist,
                      double* out, int64_t odist) {
    if (howmany <= 0 || n <= 0) return;
    int64_t nb = n / 2 + 1;
#ifdef USE_FFTW
    if (n > 1) {
        fftw_plan p = plan_get(PK_R2C, -1, n, howmany, idist, odist, (double*)in, out);
        if (p) { fftw_execute_dft_r2c(p, (double*)in, (fftw_complex*)out); return; }
    }
#endif
    double* t = malloc((size_t)n * 2 * sizeof(double));
    if (!t) return;
    for (int64_t j = 0; j < howmany; j++) {
        const double* x = in + j * idist;
        for (int64_t k = 0; k < n; k++) { t[2*k] = x[k]; t[2*k+1] = 0.0; }
        sig_fft_fallback_c2c(t, n, -1);
        memcpy(out + 2 * j * odist, t, (size_t)nb * 2 * sizeof(double));
    }
    free(t);
}

void sig_fft_r2c(const double* in, double* out, int64_t n) {
    sig_fft_r2c_many(in, n, 1, n, out, n / 2 + 1);
}

void sig_fft_c2r(const double* in, double* out, int64_t n) {
    if (n <= 0) return;
    int64_t nb = n / 2 + 1;
#ifdef USE_FFTW
    if (n > 1) {
        /* FFTW's c2r overwrites its input; transform a scratch copy. */
        double* s = sig_fft_alloc((size_t)nb * 2);
        if (s) {
            memcpy(s, in, (size_t)nb * 2 * sizeof(double));
            fftw_plan p = plan_get(PK_C2R, +1, n, 1, nb, n, s, out);
            if (p) { fftw_execute_dft_c2r(p, (fftw_complex*)s, out); sig_fft_free(s); return; }
            sig_fft_free(s);
        }
    }
#endif
    double* t = malloc((size_t)n * 2 * sizeof(double));
    if (!t) return;
    for (int64_t k = 0; k < nb; k++) { t[2*k] = in[2*k]; t[2*k+1] = in[2*k+1]; }
    for (int64_t k = nb; k < n; k++) {      /* Hermitian completion */
        t[2*k] = in[2*(n-k)]; t[2*k+1] = -in[2*(n-k)+1];
    }
    sig_fft_fallback_c2c(t, n, +1);
    for (int64_t k = 0; k < n; k++) out[k] = t[2*k];
    free(t);
}

/* The 2D real transforms (row-major n1 x n2 reals <-> n1 x (n2/2+1) bins).
 * The fallback runs the rows as real transforms and the columns of bins as
 * complex ones, which is what a 2D real transform is. */
static void cols_c2c(double* b, int64_t n1, int64_t nb, int sign) {
    double* col = malloc((size_t)n1 * 2 * sizeof(double));
    if (!col) return;
    for (int64_t j = 0; j < nb; j++) {
        for (int64_t i = 0; i < n1; i++) { col[2*i] = b[2*(i*nb + j)]; col[2*i+1] = b[2*(i*nb + j)+1]; }
        sig_fft_fallback_c2c(col, n1, sign);
        for (int64_t i = 0; i < n1; i++) { b[2*(i*nb + j)] = col[2*i]; b[2*(i*nb + j)+1] = col[2*i+1]; }
    }
    free(col);
}

void sig_fft_r2c_2d(const double* in, double* out, int64_t n1, int64_t n2) {
    if (n1 <= 0 || n2 <= 0) return;
    int64_t nb = n2 / 2 + 1;
#ifdef USE_FFTW
    if (n1 > 1 && n2 > 1) {
        fftw_plan p = plan_get(PK_R2C2, -1, n1, n2, 0, 0, (double*)in, out);
        if (p) { fftw_execute_dft_r2c(p, (double*)in, (fftw_complex*)out); return; }
    }
#endif
    sig_fft_r2c_many(in, n2, n1, n2, out, nb);
    if (n1 > 1) cols_c2c(out, n1, nb, -1);
}

void sig_fft_c2r_2d(const double* in, double* out, int64_t n1, int64_t n2) {
    if (n1 <= 0 || n2 <= 0) return;
    int64_t nb = n2 / 2 + 1;
    double* s = sig_fft_alloc((size_t)(n1 * nb) * 2);
    if (!s) return;
    memcpy(s, in, (size_t)(n1 * nb) * 2 * sizeof(double));   /* c2r overwrites its input */
#ifdef USE_FFTW
    if (n1 > 1 && n2 > 1) {
        fftw_plan p = plan_get(PK_C2R2, +1, n1, n2, 0, 0, s, out);
        if (p) { fftw_execute_dft_c2r(p, (fftw_complex*)s, out); sig_fft_free(s); return; }
    }
#endif
    if (n1 > 1) cols_c2c(s, n1, nb, +1);
    for (int64_t i = 0; i < n1; i++) sig_fft_c2r(s + 2 * i * nb, out + i * n2, n2);
    sig_fft_free(s);
}

void sig_fft_c2c_nd(double* buf, const int64_t* dims, int rank, int sign) {
    if (rank <= 0) return;
    if (rank == 1) { sig_fft_c2c(buf, dims[0], sign); return; }
    int64_t total = 1;
    for (int i = 0; i < rank; i++) total *= dims[i];
    if (total <= 1) return;
    int64_t maxd = 1;
    for (int i = 0; i < rank; i++) if (dims[i] > maxd) maxd = dims[i];
    double* line = malloc((size_t)maxd * 2 * sizeof(double));
    if (!line) return;
    int64_t stride = 1;
    for (int ax = rank - 1; ax >= 0; ax--) {
        int64_t d = dims[ax];
        if (d > 1) {
            int64_t outer = total / (d * stride);
            for (int64_t o = 0; o < outer; o++)
                for (int64_t s = 0; s < stride; s++) {
                    int64_t base = o * d * stride + s;
                    for (int64_t k = 0; k < d; k++) {
                        line[2*k] = buf[2*(base + k*stride)];
                        line[2*k+1] = buf[2*(base + k*stride)+1];
                    }
                    sig_fft_c2c(line, d, sign);
                    for (int64_t k = 0; k < d; k++) {
                        buf[2*(base + k*stride)] = line[2*k];
                        buf[2*(base + k*stride)+1] = line[2*k+1];
                    }
                }
        }
        stride *= d;
    }
    free(line);
}
