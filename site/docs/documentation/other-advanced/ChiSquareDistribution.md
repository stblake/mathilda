# ChiSquareDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ChiSquareDistribution[nu]`**

represents the chi-square distribution with nu \> 0 degrees of freedom: PDF x^(nu/2-1) E^(-x/2)/(2^(nu/2) Gamma\[nu/2\]) for x \> 0, CDF GammaRegularized\[nu/2, 0, x/2\], Mean nu, Variance 2 nu. Quantile and InverseCDF give 2 InverseGammaRegularized\[nu/2, 0, q\].

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/ml/dist.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist.c)
- Specification index: [`Mathilda_spec.md`](https://github.com/stblake/mathilda/blob/main/Mathilda_spec.md)
- Tests: [`tests/test_incgamma_beta_family.c`](https://github.com/stblake/mathilda/blob/main/tests/test_incgamma_beta_family.c)
- Tests: [`tests/test_ml_dist_extra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist_extra.c)
