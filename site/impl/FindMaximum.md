---
source: src/numerical_calculus/findmin_driver.c
references:
  - "J. Nocedal, S. J. Wright, *Numerical Optimization*, 2nd ed. (Springer, 2006)."
---
**Algorithm.** `findmax_driver_named` negates the function, runs the `FindMinimum` driver on it, and changes the sign of the reported value. For `{f, cons}` only `f` is negated. Method choice is that of `FindMinimum`: Brent's method for one free variable, BFGS with a strong-Wolfe line search for several, Levenberg-Marquardt when the negated function is a sum of squares, Powell's method for two starts for each variable, and sequential quadratic programming or an augmented Lagrangian for general constraints.

**Data structures.** As for `FindMinimum`: arrays of doubles or MPFR numbers, and compiled programs for the function, its gradient and the constraints.

**Complexity / limits.** As for `FindMinimum`. The search is local. Messages carry the name `FindMaximum`. The attributes are `HoldAll` and `Protected`.
