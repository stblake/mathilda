---
source: src/strings/stringtemplate.c
---
**Algorithm.** `builtin_stringtemplate` needs a string as its first argument and passes it to
`st_make`. `st_parse` walks the text once. At a backquote it looks for the next one: digits
between them make `TemplateSlot[n]`, nothing makes `TemplateSlot[k]` with a running count `k`, and
anything else `TemplateSlot["name"]`. At `<*` it takes the text up to `*>` and parses it with
`parse_expression`. `st_slots_to_template` then replaces each `#`, `#n` and `#name` that is not
inside an inner pure function by a `TemplateSlot`, and the result is kept in a held
`TemplateExpression`. Text that does not fit either form is kept as it stands.

The result is `TemplateObject[{parts}, CombinerFunction -> ..., InsertionFunction -> ...,
MetaInformation -> ...]`, with defaults for the options that are not given. Filling is done when
the object is applied; see `TemplateObject`.

**Data structures.** A growing list of parts and a byte buffer for the literal text.

**Complexity / limits.** Linear in the length of the text, apart from the parsing of the embedded
expressions. Numbers and empty slots can be mixed; an empty slot counts only the empty ones before
it. Options that are not known are dropped without a message. `Protected`.
