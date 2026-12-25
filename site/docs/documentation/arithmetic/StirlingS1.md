# StirlingS1

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StirlingS1[n, k]`**

gives the signed Stirling number of the first kind s(n, k): the coefficient of x^k in x (x - 1) ... (x - n + 1). Nonnegative integers n, k. Listable.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Listable`, `Protected`.

## References

**See also:** [StirlingS2](../../arithmetic/StirlingS2/), [NDArray](../../linear-algebra/NDArray/)

- Source: [`src/numbertheory/combinatorial.c`](https://github.com/stblake/mathilda/blob/main/src/numbertheory/combinatorial.c)
- Specification: [`docs/spec/builtins/arithmetic.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/arithmetic.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
