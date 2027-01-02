---
source: src/numerical_calculus/findmin_argvalue.c
---
**Algorithm.** `builtin_findminvalue` calls `av_find`, which runs `findmin_driver_named` on a copy of the call under the name `FindMinValue`, and `av_extract` returns the first part of the result. The driver uses Brent's method for one free variable, BFGS for several, Levenberg-Marquardt for a sum of squares, and the constrained methods of `FindMinimum` otherwise.

**Data structures.** Nothing beyond the result `{value, rules}` of the driver.

**Complexity / limits.** The cost is that of `FindMinimum`, since the position is computed too and then dropped. Above machine precision the search runs at the working precision. A failed search leaves the input unevaluated. All its options and methods apply. Messages carry the name `FindMinValue`. The attributes are `HoldAll` and `Protected`.
