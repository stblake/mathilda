/* sig_fft.h — the machine FFT service of the signal-processing subsystem.
 *
 * One place that every spectral head (Welch, STFT, resampling, FFT convolution,
 * cepstra, analytic signal, frequency sampling, ...) transforms through, so a
 * performance decision — real-to-complex transforms, plan caching, batching,
 * transform-friendly padding — is made once.
 *
 * Conventions: buffers are interleaved (re, im) doubles; every transform is
 * UNNORMALISED; `sign` is the sign of the exponent (-1: e^{-2 pi i jk/n}, the
 * forward transform of scipy/MATLAB; +1: the inverse direction). An r2c
 * transform of length n produces n/2+1 complex bins; a c2r transform reads
 * n/2+1 bins and writes n reals, scaled by n (no 1/n).
 *
 * With USE_FFTW the work is FFTW's (FFTW_ESTIMATE plans, cached by shape and
 * alignment, executed through the new-array interface). Without it, an
 * O(n log n) fallback — iterative radix-2 for powers of two, Bluestein's
 * chirp-z for every other length — so a build without FFTW is slower by a
 * constant, never quadratic.
 */
#ifndef MATHILDA_SIG_FFT_H
#define MATHILDA_SIG_FFT_H

#include <stdbool.h>
#include <stdint.h>
#include <stddef.h>

/* Scratch buffers for transforms: SIMD-aligned (fftw_malloc when available).
 * `ndoubles` counts doubles, not complex values. Free with sig_fft_free. */
double* sig_fft_alloc(size_t ndoubles);
void    sig_fft_free(double* p);

/* In-place complex transform of length n. */
void sig_fft_c2c(double* buf, int64_t n, int sign);

/* `howmany` complex transforms of length n, transform j at buf + 2*j*dist. */
void sig_fft_c2c_many(double* buf, int64_t n, int64_t howmany, int64_t dist, int sign);

/* Real-to-complex forward (sign -1) transform: n reals in -> n/2+1 bins out.
 * `in` and `out` must not overlap. */
void sig_fft_r2c(const double* in, double* out, int64_t n);

/* `howmany` r2c transforms: input j at in + j*idist (reals), output j at
 * out + 2*j*odist (complex bins). */
void sig_fft_r2c_many(const double* in, int64_t n, int64_t howmany, int64_t idist,
                      double* out, int64_t odist);

/* Complex-to-real inverse (sign +1) transform: n/2+1 bins in -> n reals out,
 * unnormalised (scaled by n). The input is not modified. */
void sig_fft_c2r(const double* in, double* out, int64_t n);

/* 2D real-to-complex (forward) and complex-to-real (inverse, unnormalised,
 * input preserved) transforms of a row-major n1 x n2 real array: the bins are
 * n1 x (n2/2 + 1), row-major. */
void sig_fft_r2c_2d(const double* in, double* out, int64_t n1, int64_t n2);
void sig_fft_c2r_2d(const double* in, double* out, int64_t n1, int64_t n2);

/* Unnormalised nD complex transform in place, row-major dims (the separable
 * fallback used by fourier_fft_machine when FFTW is absent). */
void sig_fft_c2c_nd(double* buf, const int64_t* dims, int rank, int sign);

/* Smallest m >= n whose prime factors are all in {2, 3, 5, 7}: a length FFTW
 * (and the fallback's Bluestein) transforms fastest. */
int64_t sig_fft_good_size(int64_t n);

/* The portable radix-2 / Bluestein transform itself, whatever the build (the
 * FFTW build never calls it; exported so the unit suite can test it there). */
void sig_fft_fallback_c2c(double* buf, int64_t n, int sign);

/* Release every cached plan (registered with atexit on first use). */
void sig_fft_cache_clear(void);

#endif /* MATHILDA_SIG_FFT_H */
