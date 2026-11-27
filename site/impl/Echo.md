---
source:
  - src/core.c
  - src/print.c
---
**Algorithm.** `builtin_echo` (`src/print.c`) checks for 1 to 3 arguments (otherwise it calls `builtin_arg_error`, which emits `Echo::argb`). With a third argument it evaluates `f[expr]` through `eval_and_free` for display only. It then calls `echo_print_line(label, shown)`. That helper builds `Print[">> ", label, " ", value]` and runs `builtin_print`, so rendering, flushing and output redirection are all `Print`'s. It returns a copy of the unmodified `expr`.

**Data structures.** A temporary `Print` call expression. The returned value is an `expr_copy`, which is a refcount bump.

**Complexity / limits.** The cost of evaluating `f[expr]` plus printing. The argument has already been evaluated by the time `Echo` runs, because `Echo` has no hold attributes. `echo_print_line` is shared with `EchoTiming`.
