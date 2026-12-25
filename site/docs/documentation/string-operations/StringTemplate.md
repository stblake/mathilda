# StringTemplate

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`StringTemplate["text"]`**

gives a TemplateObject whose slots are filled when it is applied, StringTemplate\[s\]\[args...\] or TemplateApply\[StringTemplate\[s\], args\]: \`name\` is the value at key "name" of an Association argument, \`n\` the n-th argument, \`\` the next one, and \<\* expr \*\> the value of expr with #, #n and #name standing for those arguments. Options: InsertionFunction (TextString), CombinerFunction (StringJoin).

## Examples

_No verified examples yet for this function._

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [TemplateApply](../../string-operations/TemplateApply/), [TemplateObject](../../string-operations/TemplateObject/), [TemplateSlot](../../other-advanced/TemplateSlot/), [TemplateExpression](../../other-advanced/TemplateExpression/), [HoldAll](../../expression-information/HoldAll/), [InsertionFunction](../../other-advanced/InsertionFunction/), [TextString](../../string-operations/TextString/), [CombinerFunction](../../other-advanced/CombinerFunction/)

- Source: [`src/strings/stringtemplate.c`](https://github.com/stblake/mathilda/blob/main/src/strings/stringtemplate.c)
- Specification: [`docs/spec/builtins/string-operations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/string-operations.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
