---
source:
  - src/quit.c
  - src/repl.c
---
**Algorithm.** `builtin_quit` records a quit request and always returns `NULL`, so `Quit[...]` stays unevaluated and acts as a control-flow sentinel: `CompoundExpression`, the loops and the other constructs that stop at `Abort[]` stop at it too, and nothing after it in the current input runs. `Quit[]` sets status 0, and `Quit[n]` with a machine integer sets status `n`. Any other single argument emits `Quit::intm` and records nothing. The top-level drivers in `src/repl.c` poll `mth_quit_requested()` after each evaluation, run `$Epilog`, and exit with `mth_quit_status()`. A `Get`'d file that quits ends the outer script as well.

**Data structures.** Two globals in `src/quit.c`: the request flag and the exit status.

**Complexity / limits.** O(1). The NDJSON pipe (notebook) mode ignores the request, so a cell cannot kill its kernel. A bare `Quit` symbol does nothing. More than one argument is `Quit::argt` and does not quit. `Protected`.
