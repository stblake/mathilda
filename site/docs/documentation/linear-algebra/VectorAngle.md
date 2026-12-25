# VectorAngle

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`VectorAngle[u, v]`**

gives the angle ArcCos\[u . v/(Norm\[u\] Norm\[v\])\] between the nonzero vectors u and v.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

- Source: [`src/stats/means_extra.c`](https://github.com/stblake/mathilda/blob/main/src/stats/means_extra.c)
- Specification: [`docs/spec/builtins/linear-algebra.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/linear-algebra.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
