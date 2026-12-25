# GeometricMean

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GeometricMean[list]`**

gives the geometric mean (Times @@ list)^(1/n) of the n elements of list; inexact data uses Exp\[Mean\[Log\[list\]\]\]. A matrix gives the column-wise means.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [HarmonicMean](../../statistics/HarmonicMean/), [Mean](../../data-structures/Mean/), [Log](../../elementary-functions/Log/), [Power](../../arithmetic/Power/), [Total](../../arithmetic/Total/), [NDArray](../../linear-algebra/NDArray/)

- Source: [`src/stats/means_extra.c`](https://github.com/stblake/mathilda/blob/main/src/stats/means_extra.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
