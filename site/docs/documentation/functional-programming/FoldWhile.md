# FoldWhile

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FoldWhile[f, x, {a1, a2, ...}, test]`**

folds f from x, f\[f\[x, a1\], a2\] ..., while test of the current value gives True, and returns the first value for which it does not (or the last value when the list runs out).

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [FoldWhileList](../../functional-programming/FoldWhileList/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
