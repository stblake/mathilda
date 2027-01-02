---
source: src/numerical_calculus/findmin_argvalue.c
---
**Algorithm.** `builtin_nminvalue` calls `av_nopt`. The form with three arguments is rewritten as `{f, cons}`. Then `nm_minimize_driver` runs the global search of `NMinimize`, by default several runs of differential evolution, and refines the best point with BFGS or an augmented Lagrangian. `av_extract` returns the first part of the result.

**Data structures.** Nothing beyond the result `{value, rules}` of the driver.

**Complexity / limits.** The cost is that of `NMinimize`. Above machine precision the search runs in doubles and only the final refinement uses the working precision. The random numbers have a fixed seed. Messages carry the name `NMinValue`. The attribute is `Protected`.
