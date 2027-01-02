---
source: src/ml/dist_betagamma.c
---
**Algorithm.** `ErlangDistribution` is an inert head read by the distribution functions. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_betagamma`, which applies the formulas in its row of the table `BG`: density `l^k x^(k-1)/(E^(l x) Gamma[k])` for `x > 0`, CDF `GammaRegularized[k, 0, l x]`, quantile `InverseGammaRegularized[k, 0, q]/l`, mean `k/l` and variance `k/l^2`.

A numeric point takes the plain formula, a symbolic point a `Piecewise`, and a symbolic probability a `ConditionalExpression`. `RandomVariate` samples by inversion through the quantile (`bg_randomvariate` in `dist.c`).

**Data structures.** The row has the flag `int_first`, which makes `bg_params_ok` require that a numeric `k` is a positive integer. The formulas are pure functions stored as text. A list of probabilities is passed to the inverse gamma function in one call, packed when it can be.

**Complexity / limits.** One incomplete gamma evaluation or inversion per point. A `k` that is not a positive integer gives `ErlangDistribution::posint`, and a nonpositive rate `ErlangDistribution::posprm`; the call then stays unevaluated. Symbolic parameters are accepted without a check. `Protected`.
