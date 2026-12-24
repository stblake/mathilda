/* sig_fir.c — the FIR (convolution) engine (see sig_fir.h). */
#include "sig_fir.h"
#include "sig_fft.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

static int g_force = 0;
void sig_fir_force_engine(int which) { g_force = which; }

/* Direct cost: ny * nh multiply-adds. FFT cost per block of length L: two
 * real transforms (~2.5 L log2 L flops each), a spectrum product (6 L/2) and
 * the copies; ny / (L - nh + 1) blocks. The weight in sig_fir_prefers_fft is
 * measured against the vectorised direct sum: a 1e6-sample signal switches at
 * a kernel of ~40 taps. */
static int64_t ols_block(int64_t nh) {
    int64_t L = 8 * nh;
    if (L < 1024) L = 1024;
    return sig_fft_good_size(L);
}

bool sig_fir_prefers_fft(int64_t nh, int64_t ny) {
    if (g_force == 1) return false;
    if (g_force == 2) return nh >= 1 && ny >= 1;
    if (nh < 12 || ny < 64) return false;
    int64_t L = ols_block(nh);
    double step = (double)(L - nh + 1);
    double blocks = ceil((double)ny / step);
    double fft = blocks * (5.0 * (double)L * log2((double)L) + 4.0 * (double)L);
    double direct = (double)ny * (double)nh;
    /* measured on 10^6 samples (the direct sum vectorised, tap-major): the
     * transform wins from ~12-16 taps; the model charges it ~4.5x its flops */
    return 0.22 * fft < direct;
}

static void direct_valid(const double* h, int64_t nh, const double* x, ptrdiff_t sx,
                         int64_t ny, double* y, ptrdiff_t sy) {
    if (sx == 1 && sy == 1) {
        /* Tap-major over a block of outputs: each output still adds its
         * products in ascending k from 0.0 (the same bits as the loop below),
         * but the inner loop runs over contiguous outputs and vectorises,
         * where one accumulator per output was latency-bound. */
        enum { B = 1024 };
        for (int64_t j0 = 0; j0 < ny; j0 += B) {
            int64_t len = ny - j0 < B ? ny - j0 : B;
            double* yb = y + j0;
            for (int64_t t = 0; t < len; t++) yb[t] = 0.0;
            for (int64_t k = 0; k < nh; k++) {
                const double hk = h[k];
                const double* xs = x + j0 + nh - 1 - k;
                for (int64_t t = 0; t < len; t++) yb[t] += hk * xs[t];
            }
        }
        return;
    }
    for (int64_t j = 0; j < ny; j++) {
        const double* xp = x + (j + nh - 1) * sx;
        double acc = 0.0;
        for (int64_t k = 0; k < nh; k++) acc += h[k] * xp[-k * sx];
        y[j * sy] = acc;
    }
}

bool sig_fir_valid(const double* h, int64_t nh, const double* x, int64_t nx, ptrdiff_t sx,
                   double* y, ptrdiff_t sy) {
    if (nh < 1 || nx < nh) return true;
    int64_t ny = nx - nh + 1;
    if (!sig_fir_prefers_fft(nh, ny)) {
        direct_valid(h, nh, x, sx, ny, y, sy);
        return true;
    }
    /* Overlap-save. A block of L inputs starting at s gives, after the
     * circular convolution with h, the valid outputs s .. s + L - nh. */
    int64_t L = ols_block(nh);
    if (L < nh) L = sig_fft_good_size(2 * nh);
    int64_t step = L - nh + 1, nb = L / 2 + 1;
    double* H = sig_fft_alloc((size_t)nb * 2);
    double* buf = sig_fft_alloc((size_t)L);
    double* spec = sig_fft_alloc((size_t)nb * 2);
    double* out = sig_fft_alloc((size_t)L);
    if (!H || !buf || !spec || !out) {
        sig_fft_free(H); sig_fft_free(buf); sig_fft_free(spec); sig_fft_free(out);
        return false;
    }
    memset(buf, 0, (size_t)L * sizeof(double));
    memcpy(buf, h, (size_t)nh * sizeof(double));
    sig_fft_r2c(buf, H, L);
    double scale = 1.0 / (double)L;
    for (int64_t s = 0; s < ny; s += step) {
        int64_t cnt = L;
        if (s + cnt > nx) cnt = nx - s;
        for (int64_t k = 0; k < cnt; k++) buf[k] = x[(s + k) * sx];
        for (int64_t k = cnt; k < L; k++) buf[k] = 0.0;
        sig_fft_r2c(buf, spec, L);
        for (int64_t k = 0; k < nb; k++) {
            double ar = spec[2*k], ai = spec[2*k+1], br = H[2*k], bi = H[2*k+1];
            spec[2*k] = ar * br - ai * bi;
            spec[2*k+1] = ar * bi + ai * br;
        }
        sig_fft_c2r(spec, out, L);
        int64_t take = step;
        if (s + take > ny) take = ny - s;
        for (int64_t k = 0; k < take; k++) y[(s + k) * sy] = out[nh - 1 + k] * scale;
    }
    sig_fft_free(H); sig_fft_free(buf); sig_fft_free(spec); sig_fft_free(out);
    return true;
}
