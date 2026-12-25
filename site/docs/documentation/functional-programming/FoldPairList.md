# FoldPairList

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FoldPairList[f, y0, {a1, ..., an}]`**

gives {x1, ..., xn}, where each step evaluates f\[y\_{i-1}, a\_i\] = {x\_i, y\_i}: x\_i is the output and y\_i the state passed on.

**`FoldPairList[f, y0, list, g]`**

gives g\[{x\_i, y\_i}\] at each step.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [FoldPair](../../functional-programming/FoldPair/)

- Source: [`src/funcutil.c`](https://github.com/stblake/mathilda/blob/main/src/funcutil.c)
- Specification: [`docs/spec/builtins/functional-programming.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/functional-programming.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
