---
source: src/numerical_roots/findroot.c
references:
  - "W. H. Press et al., *Numerical Recipes*, 3rd ed. (Cambridge, 2007), chapter 9."
  - "P. Deuflhard, *Newton Methods for Nonlinear Problems* (Springer, 2004)."
  - "R. P. Brent, *Algorithms for Minimization without Derivatives* (Prentice-Hall, 1973)."
---
**Algorithm.** The variable specification chooses the method. One start runs Newton's method with the derivative from `D` (`fr_compute_derivative`). Each step is at most `10 (|x| + 1)` long and is shortened by interpolation until the residual falls. Two starts run the secant method, which hands over to Brent's method when a sign change appears. Four entries run Brent's method. A system runs Newton with the matrix of derivatives and Gaussian elimination with partial pivoting. A row without a symbolic derivative is differenced, and a singular but consistent step uses `LeastSquares`. Far from the root of a steep exponential, a fitted exponential model lengthens the step. Equations `a == b` become `a - b`.

**Data structures.** Real and complex doubles, or MPFR numbers above machine precision. The function and its derivatives are compiled when possible. The variables are bound locally and restored on every exit.

**Complexity / limits.** Newton converges quadratically near a simple root. A system costs `O(n^3)` for each step. Above machine precision the whole iteration runs at the working precision. The attributes are `HoldAll` and `Protected`.
