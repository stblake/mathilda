---
source: src/ml/dist_extra.c
references:
  - "C. Loader, *Fast and Accurate Computation of Binomial Probabilities* (2000)."
---
**Algorithm.** `PoissonDistribution` is an inert head. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_extra`, and `pois_point` answers one point at a time.

- `PDF`: exact input gives `E^-mu mu^k/k!`. Machine input calls `pois_pmf_d`, Loader's saddle-point form, which takes constant time for any `k` and does not overflow.
- `CDF`: the sum `E^-mu Sum[mu^j/j!]` up to `Floor[x]` when that is at most 200, otherwise `GammaRegularized[k+1, mu]`.
- `Quantile`: for exact input the partial sums are compared with `q E^mu` exactly. For machine input `disc_quantile` scans the probabilities in a window around the mean, from the lower end for `q <= 1/2` and from the upper end otherwise, so that a `q` very close to 1 keeps its digits. A relative tolerance of `1e-12` keeps ties from rounding up.

Mean and variance are both `mu`. A symbolic point gives a `Piecewise`.

**Data structures.** Expressions for exact work, `double` for the machine path. A list of points is mapped element by element.

**Complexity / limits.** The exact quantile search stops after 5000 terms and then leaves the call unevaluated. `RandomVariate` has no case for this head. A negative `mu` gives `PoissonDistribution::posprm`. `Protected`.
