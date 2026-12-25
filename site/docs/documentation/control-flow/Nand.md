# Nand

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Nand[e1, e2, ...]`**

is the logical NAND function, Not\[And\[e1, e2, ...\]\]: True if any ei is False, False if all are True. True arguments drop; Nand\[e\] is !e; Nand\[\] is False.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Orderless`, `Protected`.

## References

**See also:** [Nor](../../control-flow/Nor/), [Xnor](../../control-flow/Xnor/), [Orderless](../../expression-information/Orderless/)

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_solutions_of_equations.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_solutions_of_equations.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
