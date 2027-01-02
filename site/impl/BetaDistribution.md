---
source: src/ml/dist_betagamma.c
---
**Algorithm.** `BetaDistribution` is an inert head. The property functions (`PDF`, `CDF`, `Quantile`, `Mean`, `Variance`, `Median`) call `ml_dist_closed_form` in `dist_formula.c`, which passes this head to `ml_dist_betagamma`. That function finds the head's row in the table `BG` and applies the formula stored there to the parameters and the point. The row holds the density `x^(a-1) (1-x)^(b-1)/Beta[a, b]`, the CDF `BetaRegularized[x, a, b]`, the quantile `InverseBetaRegularized[q, a, b]`, the mean `a/(a+b)` and the variance `a b/((a+b)^2 (1+a+b))`.

A numeric point takes the plain formula. A symbolic point takes a second version that returns a `Piecewise`, and a symbolic probability gives a `ConditionalExpression`. Precision follows from the special function called: machine input uses its machine kernel, higher precision its arbitrary-precision path.

`RandomVariate` samples by inversion (`bg_randomvariate` in `dist.c`): uniform draws are passed to the quantile.

**Data structures.** Each table row is a set of pure functions stored as text and parsed when used. A list of probabilities is sent to the inverse function in one call, as a packed vector when possible.

**Complexity / limits.** One evaluation of the incomplete beta function or its inverse per point. `bg_params_ok` rejects nonpositive numeric parameters with `BetaDistribution::posprm`. A probability outside `[0, 1]` leaves `Quantile` unevaluated. `Protected`.
