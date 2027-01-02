---
source: src/calculus/minimize.c
---
**Algorithm.** `builtin_argmax` calls `mz_wrapper`, which evaluates `Maximize` with the same arguments, options included. From the result `{value, rules}` it applies the rules to the second argument, so a single variable gives a value and a list of variables gives a list. `Maximize` minimizes `-f` with exact methods: critical points, the Karush-Kuhn-Tucker equations, and proofs by `Reduce`. Inexact input is solved by `NMaximize`.

**Data structures.** Nothing beyond the result of `Maximize`.

**Complexity / limits.** The cost is that of `Maximize`. If `Maximize` stays unevaluated, so does `ArgMax`. An unbounded or infeasible problem gives `Indeterminate`, with a message from `Maximize`. The attribute is `Protected`.
