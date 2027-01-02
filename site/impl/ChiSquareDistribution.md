---
source: src/ml/dist_extra.c
---
**Algorithm.** `ChiSquareDistribution` is an inert head. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_extra`, where `xread` checks the parameter and `chi_point` builds the formula. The density is `x^(nu/2-1) E^(-x/2)/(2^(nu/2) Gamma[nu/2])`, the CDF `GammaRegularized[nu/2, 0, x/2]` and the quantile `2 InverseGammaRegularized[nu/2, 0, q]`. The mean is `nu` and the variance `2 nu`.

A numeric point at or below zero gives 0. A symbolic point gives a `Piecewise`, and a symbolic probability a `ConditionalExpression`. The formula is built as an expression and evaluated, so exact input stays exact, and approximate input takes the machine or arbitrary-precision kernel of the incomplete gamma function. `inexact_contagion` rounds the result to the least precision of the inputs.

**Data structures.** Plain expressions. A list of points is handled one element at a time.

**Complexity / limits.** One incomplete gamma evaluation or inversion per point. A nonpositive parameter gives `ChiSquareDistribution::posprm` and a probability outside `[0, 1]` leaves `Quantile` unevaluated. The sampler in `dist.c` has no case for this head, so `RandomVariate` stays unevaluated. `Protected`.
