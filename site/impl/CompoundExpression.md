---
source: src/core.c
---
**Algorithm.** `builtin_compoundexpression` receives its arguments held and calls `evaluate` on each in order. It frees the previous value before it computes the next, so only the last one survives. An empty `CompoundExpression[]` gives `Null`.

After each step the head of the value is inspected. `Return`, `Break`, `Continue`, `Throw`, `Abort` and an accepted `Quit` are control-flow sentinels: the loop stops and returns the sentinel unchanged, for the enclosing function, loop or `Catch` to consume. For `Goto[tag]` the function scans its own held arguments for a literal `Label[tag]`, compared with `expr_eq`, and continues with the statement after it. The jump may go forwards or backwards. If there is no such label the `Goto` is returned, and an enclosing `CompoundExpression` repeats the search.

**Data structures.** None beyond one pointer to the current value. The labels are read from the held argument list, so a `Label` produced by evaluation is not found.

**Complexity / limits.** O(n) dispatch over n statements, plus one scan of the list for each `Goto`. Attributes: `HoldAll`, `Protected`.
