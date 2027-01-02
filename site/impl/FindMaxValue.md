---
source: src/numerical_calculus/findmin_argvalue.c
---
**Algorithm.** `builtin_findmaxvalue` calls `av_find`, which runs `findmax_driver_named` on a copy of the call under the name `FindMaxValue`, and `av_extract` returns the first part of the result. The driver minimizes the negated function: Brent's method for one free variable, BFGS for several, and the constrained methods of `FindMinimum` otherwise.

**Data structures.** Nothing beyond the result `{value, rules}` of the driver.

**Complexity / limits.** The cost is that of `FindMaximum`, since the position is computed too and then dropped. Above machine precision the search runs at the working precision. A failed search leaves the input unevaluated. All its options and methods apply. Messages carry the name `FindMaxValue`. The attributes are `HoldAll` and `Protected`.
