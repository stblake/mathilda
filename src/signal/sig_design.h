/* sig_design.h — machine filter-design primitives shared by the signal heads:
 * windows, the windowed-sinc FIR core of scipy.signal.firwin, and sinc. The
 * user-facing design heads (WindowedFilterKernel, LowpassFilter, the IIR
 * models) and the resamplers (RationalResample) build on these. */
#ifndef MATHILDA_SIG_DESIGN_H
#define MATHILDA_SIG_DESIGN_H

#include <stdbool.h>
#include <stdint.h>

/* sin(pi x)/(pi x), 1 at 0 (numpy.sinc). */
double sig_sinc(double x);

/* Modified Bessel I0 (the Kaiser window's kernel). */
double sig_i0(double x);

/* A Kaiser window of n points, shape beta: symmetric (the filter-design
 * convention, scipy sym=True) or periodic (the spectral convention). */
void sig_kaiser(int64_t n, double beta, bool symmetric, double* w);

/* The windowed-sinc FIR of scipy.signal.firwin: `nbands` pass bands
 * [lo, hi] (frequencies relative to Nyquist, 0..1) in `bands` (2*nbands
 * values), multiplied by the window `win` (n values), and -- when `scale`
 * -- normalised to unit gain at the centre of the first pass band (0 for a
 * low-pass, 1 (Nyquist) for a high-pass, else the band centre). h has n
 * taps. */
void sig_firwin_core(int64_t n, const double* bands, int nbands, const double* win,
                     bool scale, double* h);

#endif /* MATHILDA_SIG_DESIGN_H */
