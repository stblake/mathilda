---
source: src/numerical_calculus/findmin_argvalue.c
---
**Algorithm.** `builtin_findargmax` calls `av_find`, which runs `findmax_driver_named` on a copy of the call under the name `FindArgMax`. The driver minimizes the negated function: Brent's method for one free variable, BFGS for several, and the constrained methods of `FindMinimum` otherwise. `av_rule_values` then collects the right-hand sides of the rules into a list, in the order of the variables.

**Data structures.** Nothing beyond the result `{value, rules}` of the driver.

**Complexity / limits.** The cost is that of `FindMaximum`: the function value is computed and dropped. All its options and methods apply. Messages carry the name `FindArgMax`. The attributes are `HoldAll` and `Protected`.
