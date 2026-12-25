# TemplateObject

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`TemplateObject[{part, ...}, opts]`**

a template: literal strings, TemplateSlot\[...\] and TemplateExpression\[...\] parts, filled by TemplateObject\[...\]\[args...\] or TemplateApply.

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [StringTemplate](../../string-operations/StringTemplate/), [TemplateApply](../../string-operations/TemplateApply/), [TemplateSlot](../../other-advanced/TemplateSlot/), [TemplateExpression](../../other-advanced/TemplateExpression/), [HoldAll](../../expression-information/HoldAll/), [InsertionFunction](../../other-advanced/InsertionFunction/), [TextString](../../string-operations/TextString/), [CombinerFunction](../../other-advanced/CombinerFunction/)

- Source: [`src/strings/stringtemplate.c`](https://github.com/stblake/mathilda/blob/main/src/strings/stringtemplate.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
