# BooleanTable

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BooleanTable[expr, {a1, ..., an}]`**

gives the list of values of expr for the 2^n assignments of True/False to the ai, in the order of Tuples\[{True, False}, n\].

**`BooleanTable[expr]`**

uses the Boolean variables of expr in canonical order. HoldAll.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [And](../../control-flow/And/), [Or](../../control-flow/Or/), [Not](../../control-flow/Not/), [Xor](../../control-flow/Xor/), [Nand](../../control-flow/Nand/), [Nor](../../control-flow/Nor/), [Xnor](../../control-flow/Xnor/), [Implies](../../control-flow/Implies/)

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
