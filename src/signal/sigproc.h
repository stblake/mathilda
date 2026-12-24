/* sigproc.h — the signal-processing subsystem (NOT named signal.h: src/signal
 * is on the include path, and that name would shadow the system <signal.h>) (src/signal/).
 *
 * The routines common to scipy.signal and MATLAB's Signal Processing Toolbox,
 * under Wolfram Language names where WL has the function and WL-style names in
 * System` otherwise. Machine precision only: exact input is numericalised,
 * symbolic input stays unevaluated. Each head is three layers -- an adapter
 * (here), a kernel on raw machine buffers (sig_*.c) and a result builder
 * (sig_buf.c) -- so plain Lists, packed Lists, visible NDArrays, Compile[] and
 * auto-compiled bodies all reach the same kernel. See
 * docs/design/signal_processing.md.
 */
#ifndef MATHILDA_SIGPROC_H
#define MATHILDA_SIGPROC_H

#include <stdbool.h>
#include "expr.h"

/* Registers every signal-processing builtin; called from core_init. */
void signal_init(void);

/* MedianFilter[data, r] / MeanFilter[data, r] on a data array (a List or an
 * NDArray, not an Image), with WL's shrinking window at the edges: the
 * answer, or NULL to leave the call unevaluated. Called from imagefilter.c's
 * data dispatch. */
Expr* sig_data_window_filter(Expr* res, bool median);

#endif /* MATHILDA_SIGPROC_H */
