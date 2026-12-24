/* signal_init.c — registration hub for the signal-processing builtins.
 *
 * Each builtin (or tight family) lives in its own translation unit under
 * src/signal/; this file registers them, their attributes, docstrings and
 * Options[] defaults, mirroring src/stats/stats.c. */
#include "sigproc.h"
#include "signal_internal.h"
#include "attr.h"

void signal_init(void) {
    sig_register("RecurrenceFilter", builtin_recurrence_filter, 0,
        "RecurrenceFilter[{alpha, beta}, x] filters x with the linear recurrence "
        "alpha0 y[n] + ... + alphap y[n-p] == beta0 x[n] + ... + betaq x[n-q] "
        "(scipy.signal.lfilter, MATLAB filter). RecurrenceFilter[{alpha, beta}, x, yinit] "
        "starts from the past outputs yinit = {y[-1], y[-2], ...}. Option Padding "
        "(default 0) gives the input history x[-1], x[-2], ...: a number, \"Fixed\", "
        "\"Periodic\", \"Reflected\", \"Reversed\", or None to drop the first q outputs. "
        "An array is filtered along each of its levels. Machine precision.",
        "{Padding -> 0}");
    sig_register("ZeroPhaseFilter", builtin_zero_phase_filter, 0,
        "ZeroPhaseFilter[{alpha, beta}, x] filters x forward and then backward with the "
        "recurrence filter {alpha, beta}, giving zero phase and the squared magnitude "
        "response (scipy.signal.filtfilt, MATLAB filtfilt). Options: Padding -> \"Odd\" "
        "(default), \"Reflected\", \"Fixed\" or None for the end extension; PaddingSize "
        "-> n (default 3 Max[Length[alpha], Length[beta]]); Method -> \"Gustafsson\" for "
        "Gustafsson's optimal initial conditions, with ImpulseResponseLength -> n. A matrix "
        "is time x channels. Machine precision.",
        "{Padding -> \"Odd\", PaddingSize -> Automatic, Method -> Automatic, "
        "ImpulseResponseLength -> Automatic}");
    sig_register("Downsample", builtin_downsample, 0,
        "Downsample[array, n] keeps every n-th element of array, starting with the first; "
        "Downsample[array, n, k] starts with the k-th. n and k may be lists, one per level; "
        "a single n applies to every level of a rectangular array.", NULL);
    sig_register("Upsample", builtin_upsample, 0,
        "Upsample[array, n] inserts n - 1 zeros after each element of array; "
        "Upsample[array, n, k] puts each element at position k of its block of n. "
        "n and k may be lists, one per level.", NULL);
    sig_register("PolyphaseFilter", builtin_polyphase_filter, 0,
        "PolyphaseFilter[h, x, {p, q}] upsamples x by p, filters it with the FIR kernel h "
        "and downsamples by q, in one polyphase pass (scipy.signal.upfirdn, MATLAB "
        "upfirdn). The result has Floor[((Length[x] - 1) p + Length[h] - 1)/q] + 1 samples. "
        "A matrix x is time x channels. Machine precision.", NULL);
    sig_register("RationalResample", builtin_rational_resample, 0,
        "RationalResample[x, {p, q}] resamples x by the rational factor p/q with a "
        "Kaiser-windowed (beta 5) anti-aliasing FIR, as scipy.signal.resample_poly: the "
        "result has Ceiling[Length[x] p/q] samples. A matrix x is time x channels. "
        "Machine precision.", NULL);
    sig_register("FourierResample", builtin_fourier_resample, 0,
        "FourierResample[x, n] resamples x to n samples by zero-padding or truncating its "
        "discrete Fourier transform (scipy.signal.resample, MATLAB interpft). The signal "
        "is treated as periodic. A matrix x is time x channels. Machine precision.", NULL);
    sig_register("WienerFilter", builtin_wiener_filter, 0,
        "WienerFilter[data, r] applies an adaptive Wiener filter over windows of radius r: "
        "with the local mean mu and variance s2 (border replicated) and the noise power nu "
        "(default: the mean local variance), each value becomes mu + Max[s2 - nu, 0]/s2 (x - mu). "
        "WienerFilter[data, r, nu] gives the noise power. r may be a list, one per level. "
        "Machine precision.", NULL);
}
