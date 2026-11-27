---
source:
  - src/frontend.c
  - src/term/term_progress.h
---
**Algorithm.** `builtin_monitor` (`HoldAll`) pushes a copy of `mon` onto a small stack (`g_mon`, at most 16 deep), marks the monitor active (`mth_monitor_set_active`), evaluates `expr`, then pops back to the depth it saw on entry and returns the value of `expr` unchanged. The `mon` expression is evaluated only by `mth_monitor_tick`. The interactive status line requests a tick about ten times a second once an evaluation has run for 200 ms, and the main thread services it at a loop step or at the evaluator's periodic check. The tick evaluates the innermost `mon` with messages suppressed, flattens newlines and tabs, and publishes the text to the status line.

**Data structures.** A fixed array of 16 `Expr*` monitor expressions, a depth counter and a re-entrancy guard, both registered with the TimeConstrained unwind so a timeout cannot leave them raised.

**Complexity / limits.** The overhead is one copy of `mon` per call. Where nothing requests a tick (pipe mode, `-file` scripts, an embedding host, or an evaluation shorter than 200 ms), `mon` is never evaluated, so `Monitor[expr, mon]` is just `expr`. A wrong argument count is `Monitor::argrx`. `Monitor` does not lower in `Compile[]`.
