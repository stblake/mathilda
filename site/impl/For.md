---
source: src/iter.c
---
**Algorithm.** `builtin_for` calls `for_core` with three or four held arguments. It evaluates `start` once and then repeats: evaluate `test` and stop unless the result is exactly `True`; evaluate `body`; evaluate `incr`. Each result is examined by `iter_flow_classify`. A `Break` in any part ends the loop with the value `Null`. A `Continue` in the body goes on with `incr`. `Return[v, For]` is consumed here and supplies the value, while a plain `Return[v]` is passed on to the enclosing definition. `Throw`, `Abort` and `Quit` are passed on as well.

Before the general loop, `numloop_for` tries the loop on machine numbers. It takes loops whose test, step and body are simple numeric updates of variables with machine values, and declines everything else.

**Data structures.** None of its own. The variables are those of the session, and no value is saved or restored.

**Complexity / limits.** One evaluation of the test, the body and the step per pass. There is no limit on the number of passes; `TimeConstrained` can stop a loop that does not end. Attributes: `HoldAll`, `Protected`.
