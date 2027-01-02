---
source: src/numerical_calculus/funcinterp.c
---
**Algorithm.** Each variable starts with an evenly spaced grid. The expression is evaluated at every grid point with the variables bound to numbers. A refinement pass then estimates the error in each interval without new evaluations: the divided difference of order `k + 1` over the nearest `k + 2` points, times the product of the distances from the middle of the interval to `k + 1` of them. An interval is halved if the estimate exceeds the larger of `10^-AccuracyGoal` and `10^-PrecisionGoal Abs[f]`. Passes repeat until every interval meets the goals or `MaxRecursion` is reached. The table is handed to `Interpolation` with `InterpolationOrder -> k`.

**Data structures.** A tensor-product grid of samples, as doubles or as MPFR numbers, and the resulting `InterpolatingFunction`.

**Complexity / limits.** A halved interval adds a whole grid line in several dimensions, so the number of points grows fast with the number of variables. Goals are estimates, not bounds. The attributes are `HoldAll` and `Protected`.
