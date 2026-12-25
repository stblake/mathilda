# Nor

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Nor[e1, e2, ...]`**

is the logical NOR function, Not\[Or\[e1, e2, ...\]\]: False if any ei is True, True if all are False. False arguments drop; Nor\[e\] is !e; Nor\[\] is True.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Orderless`, `Protected`.

## References

**See also:** [Nand](../../control-flow/Nand/), [Xnor](../../control-flow/Xnor/), [Orderless](../../expression-information/Orderless/)

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_solutions_of_equations.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_solutions_of_equations.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
