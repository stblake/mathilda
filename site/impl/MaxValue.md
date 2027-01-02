---
source: src/calculus/minimize.c
---
**Algorithm.** `builtin_maxvalue` calls `mz_wrapper`, which evaluates `Maximize` with the same arguments, options included, and returns the first part of the result. `Maximize` minimizes `-f` with exact methods: critical points, the Karush-Kuhn-Tucker equations, and proofs by `Reduce`. Inexact input is solved by `NMaximize`.

**Data structures.** Nothing beyond the result of `Maximize`.

**Complexity / limits.** The cost is that of `Maximize`: the point is always computed too. If `Maximize` stays unevaluated, so does `MaxValue`. An unbounded problem gives `Infinity` and an infeasible one `-Infinity`, each with a message from `Maximize`. The attribute is `Protected`.
