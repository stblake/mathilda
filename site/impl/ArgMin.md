---
source: src/calculus/minimize.c
---
**Algorithm.** `builtin_argmin` calls `mz_wrapper`, which evaluates `Minimize` with the same arguments, options included. From the result `{value, rules}` it applies the rules to the second argument, so a single variable gives a value and a list of variables gives a list. `Minimize` works with exact methods: critical points, the Karush-Kuhn-Tucker equations, and proofs by `Reduce`. Inexact input is solved by `NMinimize`.

**Data structures.** Nothing beyond the result of `Minimize`.

**Complexity / limits.** The cost is that of `Minimize`. If `Minimize` stays unevaluated, so does `ArgMin`. An unbounded or infeasible problem gives `Indeterminate`, with a message from `Minimize`. The attribute is `Protected`.
