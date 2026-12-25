# HypergeometricPFQRegularized

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HypergeometricPFQRegularized[{a1, ...}, {b1, ...}, z]`**

is the regularized generalized hypergeometric function

<details>
<summary>Notes</summary>

pFq(a; b; z)/(Gamma\[b1\] ... Gamma\[bq\]), entire in the b's: at b\_j a non-positive integer it is the limit, the series restarted past the pole.

</details>

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `NumericFunction`, `Protected`.

## References

- Source: [`src/special_functions/hypergeopfq.c`](https://github.com/stblake/mathilda/blob/main/src/special_functions/hypergeopfq.c)
- Specification: [`docs/spec/builtins/special-functions.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/special-functions.md)
- Tests: [`tests/test_compile_coverage.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_coverage.c)
- Tests: [`tests/test_hypergeopfq.c`](https://github.com/stblake/mathilda/blob/main/tests/test_hypergeopfq.c)
