---
source: src/calculus/minimize.c
---
**Algorithm.** `builtin_minvalue` calls `mz_wrapper`, which evaluates `Minimize` with the same arguments, options included, and returns the first part of the result. `Minimize` works with exact methods: critical points, the Karush-Kuhn-Tucker equations, and proofs by `Reduce`. Inexact input is solved by `NMinimize`.

**Data structures.** Nothing beyond the result of `Minimize`.

**Complexity / limits.** The cost is that of `Minimize`: the point is always computed too. If `Minimize` stays unevaluated, so does `MinValue`. An unbounded problem gives `-Infinity` and an infeasible one `Infinity`, each with a message from `Minimize`. The attribute is `Protected`.
