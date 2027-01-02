---
source: src/ml/dist_extra.c
references:
  - "C. Loader, *Fast and Accurate Computation of Binomial Probabilities* (2000)."
---
**Algorithm.** `BinomialDistribution` is an inert head. `ml_dist_closed_form` (`dist_formula.c`) passes it to `ml_dist_extra`, and `bin_point` answers one point at a time.

- `PDF`: exact input gives `Binomial[n, k] p^k (1-p)^(n-k)`. Machine input calls `bin_pmf_d`, which uses the product directly for `n <= 40` and Loader's saddle-point form above that, in constant time for any `n`.
- `CDF`: the sum of the probabilities up to `Floor[x]` when that is at most 200, otherwise `BetaRegularized[1-p, n-k, k+1]`.
- `Quantile`: for exact input the partial sums are compared with `q` exactly. For machine input `disc_quantile` scans a window around the mean, from the lower end for `q <= 1/2` and from the upper end otherwise. A relative tolerance of `1e-12` keeps ties from rounding up.

The mean is `n p` and the variance `n p (1-p)`. A symbolic point gives a `Piecewise`.

**Data structures.** Expressions for exact work, `double` for the machine path. A list of points is mapped element by element.

**Complexity / limits.** The exact quantile search is used for `n` up to 5000; above that an exact call stays unevaluated. A symbolic `n` stays unevaluated. `RandomVariate` has no case for this head. Invalid parameters give `BinomialDistribution::intnm` or `BinomialDistribution::prbrng`. `Protected`.
