# PoissonDistribution

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PoissonDistribution[mu]`**

represents the Poisson distribution with mean mu \> 0: PDF E^-mu mu^k/k!, Mean and Variance mu. Supported by PDF, CDF (a step function), Quantile (least k with CDF \>= q) and InverseCDF.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/ml/dist.c`](https://github.com/stblake/mathilda/blob/main/src/ml/dist.c)
- Specification index: [`Mathilda_spec.md`](https://github.com/stblake/mathilda/blob/main/Mathilda_spec.md)
- Tests: [`tests/test_ml_dist_extra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ml_dist_extra.c)
