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
}
