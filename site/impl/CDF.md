---
source:
  - src/ml/dist.c
  - src/ml/dist_formula.c
---
**Algorithm.** `builtin_cdf` takes exactly two arguments. It first asks `ml_dist_closed_form(ML_PROP_CDF, dist, x)` for a formula, and if there is none it falls back to `kde_cdf` for a one-dimensional `SmoothKernelDistribution`. `fd_read` recognises the specified families and checks their parameters. A numeric `s <= 0`, a decreasing bound or a non-positive rate raises `::posprm` or `::ordr` and declines. `fd_point` then builds the formula:
- **Normal.** `Erfc[(m - x)/(Sqrt[2] s)]/2`.
- **Uniform.** The ramp `Piecewise[{{(x - a)/(b - a), a <= x <= b}, {1, x > b}}, 0]`.
- **Exponential.** `Piecewise[{{1 - E^(-lambda x), x >= 0}}, 0]`.
- **Uniform on a box.** `fd_box` returns the product of the per-coordinate ramps.

The formula is then evaluated, so exact input gives exact values, machine input gives machine numbers, arbitrary-precision input keeps its precision, and a symbolic `x` gives the formula itself. A list of points threads element by element. The kernel estimate `kde1_cdf_at` is the mean of `erfc(-(x - x_i)/(h Sqrt[2]))/2` over the sample. `opform_register("CDF", ...)` adds the operator form `CDF[dist][x]`.

**Data structures.** The closed forms are built as `Expr` trees with the `mk1`/`mk2`/`mk3` helpers and evaluated once. The kernel path reads the `LearnedDistribution` payload into a borrowed `MlDist` view of the sample and bandwidth arrays.

**Complexity / limits.** Closed forms cost O(1) per point plus one evaluation. The kernel CDF is O(n) per point for a sample of size n. Only `NormalDistribution`, `UniformDistribution` (interval or box), `ExponentialDistribution` and a univariate `SmoothKernelDistribution` are supported. Other distributions stay unevaluated. `CDF` has no packed or `Compile[]` kernel of its own. It is a distribution query, not an element-wise numeric head.
