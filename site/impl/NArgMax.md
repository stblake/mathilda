---
source: src/numerical_calculus/findmin_argvalue.c
references:
  - "R. Storn, K. Price, Differential Evolution - a simple and efficient heuristic for global optimization over continuous spaces, J. Global Optim. 11 (1997) 341-359."
---
**Algorithm.** `builtin_nargmax` calls `av_nopt`. The form with three arguments is rewritten as `{f, cons}`. Then `nm_maximize_driver` minimizes the negated function with the global search of `NMinimize`, by default several runs of differential evolution, and refines the best point with BFGS or an augmented Lagrangian. `av_rule_values` extracts the values from the rules. A single variable outside a list gives the bare value.

**Data structures.** Nothing beyond the result `{value, rules}` of the driver.

**Complexity / limits.** The cost is that of `NMaximize`. Above machine precision the search runs in doubles and only the final refinement uses the working precision. The random numbers have a fixed seed. Messages carry the name `NArgMax`. The attribute is `Protected`.
