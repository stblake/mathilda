# ComposeSeries

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ComposeSeries[s1, s2, ...]`**

composes the power series s1, s2, ...: the variable of s1 is replaced by s2, whose variable is replaced by s3, and so on. Each inner series must vanish at, or tend to, the expansion point of the one it is substituted into.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [SeriesData](../../power-series/SeriesData/)

- Source: [`src/calculus/series.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/series.c)
- Specification: [`docs/spec/builtins/power-series.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/power-series.md)
- Tests: [`tests/test_series.c`](https://github.com/stblake/mathilda/blob/main/tests/test_series.c)
- Tests: [`tests/test_seriesdata_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_seriesdata_calculus.c)
