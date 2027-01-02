---
source: src/ml/dist_betagamma.c
---
**Algorithm.** `StudentTDistribution` is an inert head. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_betagamma`, which applies the formulas in its row of the table `BG`. The density is `(n/(n+x^2))^((1+n)/2)/(Sqrt[n] Beta[n/2, 1/2])`.

The CDF uses a different incomplete beta function on each side: `BetaRegularized[n/(n+x^2), n/2, 1/2]/2` for `x <= 0`, and `(1 + BetaRegularized[x^2/(n+x^2), 1/2, n/2])/2` for `x > 0`. The quantile inverts the lower tail, `-Sqrt[n] Sqrt[-1 + 1/InverseBetaRegularized[2q, n/2, 1/2]]` for `q < 1/2`, and uses the symmetry for `q > 1/2`. The values at `q = 0`, `1/2` and `1` are `-Infinity`, `0` and `Infinity`. The mean and variance are `Piecewise` conditions on `n`.

`RandomVariate` samples by inversion (`bg_randomvariate` in `dist.c`).

**Data structures.** Pure functions stored as text and parsed when used. Lists of points are mapped element by element, because the quantile is a case distinction.

**Complexity / limits.** One incomplete beta evaluation or inversion per point, at the precision of the input. A nonpositive numeric `n` gives `StudentTDistribution::posprm`. `Protected`.
