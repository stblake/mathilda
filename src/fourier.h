#ifndef MATHILDA_FOURIER_H
#define MATHILDA_FOURIER_H

/* ---------------------------------------------------------------------------
 * Fourier / InverseFourier — the discrete Fourier transform.
 *
 * Fourier[list] and InverseFourier[list] compute the (inverse) discrete
 * Fourier transform of a 1-D list or a rectangular nested array. Three numeric
 * regimes are handled:
 *
 *   - machine precision  : O(n log n) via FFTW (when built with USE_FFTW),
 *                          else an O(n log n) radix-2/Bluestein fallback;
 *   - arbitrary precision: a hand-rolled MPFR-complex FFT — radix-2 for
 *                          power-of-two lengths, Bluestein (chirp-z) otherwise;
 *   - symbolic           : the exact transform built from roots of unity,
 *                          left for the evaluator to simplify.
 *
 * Both accept the FourierParameters -> {a, b} option (default {0, 1}) and the
 * position form Fourier[list, {p1, p2, ...}]. See docs/spec for the conventions.
 * -------------------------------------------------------------------------- */

#include <stdint.h>
#include "expr.h"

Expr* builtin_fourier(Expr* res);
Expr* builtin_inverse_fourier(Expr* res);
Expr* builtin_fourier_dct(Expr* res);
Expr* builtin_fourier_dst(Expr* res);

/* Compile[] delegation entry points (COMPILE_MISSING.md §4). Given a rebuilt
 * `Fourier[ndarray]` / `InverseFourier[ndarray]` call, transform the packed
 * machine buffer and return a fresh NDT_COMPLEX64 NDArray, or NULL to decline.
 * They always build a complex result (see fourier.c) so the answer matches the
 * compiler's statically-typed CT_COMPLEX result register. FourierDCT/FourierDST
 * are delegated to their builtins directly (real->real for real input). */
Expr* fourier_compile(Expr* call);
Expr* inverse_fourier_compile(Expr* call);

void fourier_init(void);

/* ---------------------------------------------------------------------------
 * Reusable FFT primitives (shared with ListConvolve / ListCorrelate).
 * ------------------------------------------------------------------------- */

/* Pure standard unnormalised nD DFT, in place on an interleaved (re, im) double
 * buffer of length 2*prod(dims). `sign` is the exponent sign (+1 => +2πi,
 * -1 => -2πi). Uses FFTW when built with USE_FFTW, else the O(n log n)
 * radix-2 + Bluestein fallback (src/signal/sig_fft.c). */
void fourier_fft_machine(double* buf, const int64_t* dims, int rank, int sign);

#ifdef USE_MPFR
#include "numeric_complex.h"
#include <mpfr.h>
/* In-place MPFR-complex 1-D FFT of length n at working precision wp: radix-2
 * for powers of two, Bluestein (chirp-z) otherwise. `sign` is the exponent
 * sign of the unnormalised transform. */
void fourier_fft_mpfr(ncpx* a, size_t n, int sign, mpfr_prec_t wp);
#endif

#endif /* MATHILDA_FOURIER_H */
