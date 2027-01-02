---
source: src/numerical_calculus/findmin_driver.c
references:
  - "J. Nocedal, S. J. Wright, *Numerical Optimization*, 2nd ed. (Springer, 2006)."
  - "R. P. Brent, *Algorithms for Minimization without Derivatives* (Prentice-Hall, 1973)."
  - "M. J. D. Powell, A direct search optimization method that models the objective and constraint functions by linear interpolation (1994)."
---
**Algorithm.** `findmin_driver_named` parses the variables and options and picks the method. One variable without constraints uses Brent's method. Several variables use BFGS with a strong-Wolfe line search. An unconstrained sum of squares goes to Levenberg-Marquardt first (`fm_sum_of_squares`), and two starts for each variable select Powell's method. Gradients come from `D`, or from central differences. Bounds on single variables are kept by projection. Other constraints go to sequential quadratic programming when they are linear, and otherwise to an augmented Lagrangian around BFGS. Alternatives (`||`) are split into branches, at most 32, and the best feasible one wins.

**Data structures.** Arrays of doubles, or of MPFR numbers above machine precision. Function, gradient and constraints are compiled when possible. Each method has its own file `findmin_*.c`.

**Complexity / limits.** BFGS stores an `n` by `n` matrix. `"LBFGSB"` stores 10 pairs of vectors. Above machine precision Brent, BFGS and Powell run at the working precision, and most other methods fall back to BFGS. The attributes are `HoldAll` and `Protected`.
