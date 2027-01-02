---
source: src/eval.c
---
**What it is.** A symbol with the OwnValue 4096, set when the evaluator is initialised. It shows the compile-time constant `MAX_ITERATIONS`. The evaluator never reads the symbol, so a new value has no effect on the limit, and the symbol is not `Protected`.

**Effect.** `evaluate` in `eval.c` calls `evaluate_step` in a loop until the expression does not change. When the loop has run `MAX_ITERATIONS` times it issues `$IterationLimit::itlim` through `mth_message`, so `Quiet` and `Check` work on it, and wraps the unfinished expression in `Hold`. Without the `Hold` the enclosing evaluation would continue with the expression and reach the limit again.

The count belongs to one expression. Arguments are evaluated by their own calls of `evaluate`, each with a new count, and nesting is limited by `$RecursionLimit` instead.
