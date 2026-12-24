/* signal_init.c — registration hub for the signal-processing builtins.
 *
 * Each builtin (or tight family) lives in its own translation unit under
 * src/signal/; this file registers them, their attributes, docstrings and
 * Options[] defaults, mirroring src/stats/stats.c. */
#include "sigproc.h"
#include "signal_internal.h"
#include "symtab.h"
#include "attr.h"

void signal_init(void) {
}
