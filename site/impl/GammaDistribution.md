---
source: src/ml/dist_betagamma.c
---
**Algorithm.** `GammaDistribution` is an inert head. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_betagamma`, which applies the formulas in its row of the table `BG`. The density is `x^(a-1)/(b^a E^(x/b) Gamma[a])` for `x > 0`, the CDF is `GammaRegularized[a, 0, x/b]`, the quantile is `b InverseGammaRegularized[a, 0, q]`, the mean is `a b`, the variance is `a b^2`, and the median is the quantile at 1/2.

A numeric point is substituted into the plain formula. A symbolic point gives a `Piecewise`, and a symbolic probability a `ConditionalExpression` valid on `0 <= q <= 1`. Exact probabilities stay as exact inverse functions. Approximate ones are evaluated by the inverse function's machine or arbitrary-precision kernel.

`RandomVariate` uses inversion: `bg_randomvariate` in `dist.c` draws uniforms from the stream set by `SeedRandom` and maps them through the quantile.

**Data structures.** The formulas are pure functions stored as text, parsed when used. A list of probabilities goes to the inverse in one call and stays a packed vector.

**Complexity / limits.** One incomplete gamma evaluation or inversion per point. Nonpositive numeric parameters give `GammaDistribution::posprm`. A probability outside `[0, 1]` leaves `Quantile` unevaluated. `Protected`.
