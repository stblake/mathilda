# SatisfiableQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SatisfiableQ[bf]`**

gives True if some assignment of True/False to the Boolean variables of bf makes it True, and False otherwise.

**`SatisfiableQ[bf, {a1, a2, ...}]`**

uses the variables ai. Up to 28 variables.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [TautologyQ](../../control-flow/TautologyQ/)

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
