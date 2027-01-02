---
source: src/strings/stringtemplate.c
---
**Algorithm.** `builtin_templateapply` accepts a `TemplateObject`, or a string, for which it makes one
with `st_make`. It turns the second argument into an argument vector, the elements of a `List` or
else the value alone, and calls `st_fill`, the function that also runs when a template is applied as
a head.

`st_fill` goes through the parts. A string is copied. For a `TemplateSlot` the value is found by
`st_slot_value` and passed through the `InsertionFunction`; a missing value becomes `""`. In a
`TemplateExpression` the slots are replaced by their values (`st_subst`), the expression is
evaluated, and the result is inserted in the same way. The list of pieces goes to the
`CombinerFunction`. If that is `StringJoin` and all pieces are strings, they are joined directly.

**Data structures.** One array of pieces and a byte buffer for the result.

**Complexity / limits.** Linear in the number of parts and the size of the inserted text, apart
from the evaluations. Arguments after the second are ignored. `Protected`.
