# Xnor

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Xnor[e1, e2, ...]`**

is the logical XNOR function, Not\[Xor\[e1, e2, ...\]\]: True when an even number of the ei are True. Literals fold; Xnor\[e\] is !e; Xnor\[\] is True.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Orderless`, `Protected`.

## References

**See also:** [Nand](../../control-flow/Nand/), [Nor](../../control-flow/Nor/), [Orderless](../../expression-information/Orderless/)

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_solutions_of_equations.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_solutions_of_equations.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
