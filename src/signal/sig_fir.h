/* sig_fir.h — the FIR (convolution) engine of the signal subsystem.
 *
 * One primitive: the VALID part of a real convolution,
 *     y[j] = sum_{k=0}^{nh-1} h[k] x[j + nh - 1 - k],   j = 0 .. nx - nh,
 * i.e. every output whose window lies wholly inside x. Every other FIR
 * operation (a causal filter with a padded history, "full"/"same" modes,
 * polyphase resampling) is this primitive on a suitably extended input.
 *
 * Two engines, chosen by a cost comparison: the direct sum (no allocation,
 * exact summation order, best for short kernels) and overlap-save with
 * real-to-complex FFTs of a 2/3/5/7-smooth block length (best when the
 * kernel is long). Both run on strided data so a line of a larger array is
 * filtered in place.
 */
#ifndef MATHILDA_SIG_FIR_H
#define MATHILDA_SIG_FIR_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* Valid convolution of the real kernel h[0..nh) with the real signal x (nx
 * samples at stride sx), writing nx - nh + 1 outputs to y at stride sy.
 * Requires nx >= nh >= 1. Returns false only on allocation failure. */
bool sig_fir_valid(const double* h, int64_t nh, const double* x, int64_t nx, ptrdiff_t sx,
                   double* y, ptrdiff_t sy);

/* Would sig_fir_valid use the FFT engine for this shape? (Exposed so tests
 * can exercise both engines deliberately.) */
bool sig_fir_prefers_fft(int64_t nh, int64_t ny);

/* Force an engine: 0 = automatic (default), 1 = direct, 2 = FFT. For tests. */
void sig_fir_force_engine(int which);

#endif /* MATHILDA_SIG_FIR_H */
