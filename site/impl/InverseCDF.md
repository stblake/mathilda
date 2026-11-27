---
source:
  - src/ml/dist.c
  - src/ml/dist_formula.c
---
**Algorithm.** `builtin_inverse_cdf` takes exactly two arguments and returns `ml_dist_property(ML_PROP_QUANTILE, dist, q)`. For the continuous univariate distributions supported here, the inverse CDF is the quantile function. `ml_dist_closed_form` handles the specified families. `fd_prob_ok` requires `q` to be a number in `[0, 1]`, and a list of probabilities threads. `fd_point` returns:
- **Normal.** `m - Sqrt[2] s InverseErfc[2 q]`.
- **Uniform.** `a + (b - a) q`.
- **Exponential.** `-Log[1 - q]/lambda`.

The result is evaluated, so exact `q` gives exact values (`InverseErfc[1]` is `0`) and arbitrary-precision `q` keeps its precision. For a one-dimensional `SmoothKernelDistribution`, `kde_property` bisects `kde1_cdf_at(x) = q` on `[min x_i - 40h, max x_i + 40h]`. It stops after 200 steps or when the bracket shrinks to a few ulps.

**Data structures.** `Expr` closed forms. The kernel path reads the sample and bandwidth through a borrowed `MlDist` view.

**Complexity / limits.** Closed forms are O(1) per probability. The kernel inverse is O(n log(1/ε)) for a sample of size n. A symbolic `q`, or a numeric `q` outside `[0, 1]`, leaves the call unevaluated. Unsupported distributions also stay unevaluated.
