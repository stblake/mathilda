---
source: src/ml/dist_betagamma.c
---
**Algorithm.** `FRatioDistribution` is an inert head. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_betagamma`, which applies the formulas in its row of the table `BG`. The density is `m^(m/2) n^(n/2) x^(n/2-1) (m+n x)^(-(m+n)/2)/Beta[n/2, m/2]` for `x > 0`. The CDF is `BetaRegularized[n x/(m+n x), n/2, m/2]`. The quantile is `m (-1 + 1/InverseBetaRegularized[1, -q, m/2, n/2])/n`, where the four-argument inverse is taken from the upper end.

The mean and variance are `Piecewise` conditions on `m`; they are `Indeterminate` for `m <= 2` and `m <= 4`. `RandomVariate` samples by inversion (`bg_randomvariate` in `dist.c`).

**Data structures.** Pure functions stored as text and parsed when used. A list of points is mapped element by element.

**Complexity / limits.** One incomplete beta evaluation or inversion per point. Exact input gives exact output, and approximate input keeps its precision. A nonpositive numeric parameter gives `FRatioDistribution::posprm`; a probability outside `[0, 1]` leaves `Quantile` unevaluated. `Protected`.
