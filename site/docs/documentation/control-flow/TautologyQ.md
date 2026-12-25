# TautologyQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TautologyQ[bf]`**

gives True if the Boolean expression bf is True for every assignment of True/False to its Boolean variables, and False otherwise.

**`TautologyQ[bf, {a1, a2, ...}]`**

uses the variables ai; any other part makes the answer False. Decided by a bit-parallel truth table (up to 28 variables).

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [SatisfiableQ](../../control-flow/SatisfiableQ/)

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
