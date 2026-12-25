# BinCounts

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BinCounts[data]`**

counts the elements of data in unit bins \[k, k+1) covering the data.

**`BinCounts[data, dx]`**

uses width-dx bins at multiples of dx covering the data.

**`BinCounts[data, {min, max, dx}]`**

counts in the bins \[min + k dx, min + (k+1) dx); {min, max} has dx = 1.

**`BinCounts[data, {{b1, b2, ...}}]`**

uses the bins \[b\_i, b\_{i+1}).

**`BinCounts[{{x1, y1, ...}, ...}, xspec, yspec, ...]`**

gives the array of counts of multidimensional data. Elements outside the bins and non-real elements are not counted.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [Floor](../../arithmetic/Floor/), [SparseArray](../../data-structures/SparseArray/)

- Source: [`src/stats/means_extra.c`](https://github.com/stblake/mathilda/blob/main/src/stats/means_extra.c)
- Specification: [`docs/spec/builtins/statistics.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/statistics.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
