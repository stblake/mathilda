---
source: src/ml/dist_formula.c
---
**Algorithm.** `NormalDistribution` is an inert head with no evaluation rule. The property functions call `ml_dist_closed_form`, where `fd_read` checks the parameters and `fd_point` builds the formula as an expression: the density `E^(-(x-m)^2/(2 s^2))/(Sqrt[2 Pi] s)`, the CDF `Erfc[(m-x)/(Sqrt[2] s)]/2` and the quantile `m - Sqrt[2] s InverseErfc[2 q]`. Mean and median are `m` and the variance is `s^2`. `Erfc` rather than `Erf` keeps the lower tail accurate. `StandardDeviation` is the square root of the variance.

`PDF` with machine-number input takes a shorter path in `src/ml/dist.c`: `ml_read_dist` reads the parameters into an `MlDist` record and `ml_pdf_at` computes the density in `double`. Exact, symbolic and arbitrary-precision input use the closed form.

`RandomVariate` computes `m + s z`, where `ml_normal_deviate` produces the standard normal value `z` in pairs and keeps the second value of each pair for the next call.

**Data structures.** Expressions for closed forms, the `MlDist` record for machine work.

**Complexity / limits.** Constant work per point. A list of points threads. A nonpositive numeric `s` gives `NormalDistribution::posprm`, and a probability that is not a number in `[0, 1]` leaves `Quantile` unevaluated. `Protected`.
