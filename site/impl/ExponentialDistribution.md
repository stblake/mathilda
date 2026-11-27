---
source:
  - src/ml/dist.c
  - src/ml/dist_formula.c
---
**Algorithm.** `ExponentialDistribution[lambda]` has no evaluator of its own. It is an inert parameter object that the distribution functions read. `fd_read` in `src/ml/dist_formula.c` accepts exactly one argument. A numeric rate that is not `Positive` raises `ExponentialDistribution::posprm` through `mth_message` and declines. `fd_point` builds the formulas:
- **PDF.** `Piecewise[{{lambda E^(-lambda x), x >= 0}}, 0]`.
- **CDF.** `Piecewise[{{1 - E^(-lambda x), x >= 0}}, 0]`.
- **Quantile and InverseCDF.** `-Log[1 - q]/lambda`.

`ml_dist_closed_form` returns `1/lambda`, `Log[2]/lambda` and `lambda^-2` for `Mean`, `Median` and `Variance`. For machine input, `ml_read_dist` in `src/ml/dist.c` reads the rate into `MlDist.a` (kind `ML_D_EXPONENTIAL`). `ml_pdf_at` evaluates `a exp(-a x)` for the machine density, and `ml_draw` samples by inversion as `-log1p(-u)/a` with `u` from `random_uniform_01`.

**Data structures.** The head with its single parameter. On the machine path it becomes an `MlDist` struct with `kind = ML_D_EXPONENTIAL` and `a = lambda`.

**Complexity / limits.** Every property is O(1). Sampling costs one uniform draw and one `log1p` per variate. The rate must be a positive real, and a symbolic rate is taken as given. Only the one-parameter rate form exists. There is no location or scale variant.
