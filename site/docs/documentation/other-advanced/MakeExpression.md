# MakeExpression

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MakeExpression[boxes, form]`**

reads boxes into HoldComplete\[expr\]. The default is StandardForm. TraditionalForm is also supported.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Listable`.

## References

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification index: [`Mathilda_spec.md`](https://github.com/stblake/mathilda/blob/main/Mathilda_spec.md)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
