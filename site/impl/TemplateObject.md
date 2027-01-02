---
source: src/strings/stringtemplate.c
---
**Algorithm.** `TemplateObject` is an inert, `Protected` head. When an expression of the form
`TemplateObject[...][args]` is evaluated, the evaluator (`src/eval.c`) recognises the head and calls
`stringtemplate_apply`, which hands over to `st_fill`.

`st_fill` needs a `List` as the first element and goes through it once. A `TemplateSlot` is replaced
by the argument found by `st_slot_value`: for an integer `n` the n-th argument, for a string the
value at that key when the first argument is an association. A `TemplateExpression` is evaluated
after its slots have been replaced. Both results go through the `InsertionFunction`, if there is
one. Every other part is copied. The list is then given to the `CombinerFunction`, if there is
one, and is the result otherwise.

**Data structures.** An ordinary expression: the list of parts and the option rules.

**Complexity / limits.** Linear in the number of parts, apart from the evaluations. Only slots that
are direct elements of the list are filled. If the first element is not a list the application
stays unevaluated.
