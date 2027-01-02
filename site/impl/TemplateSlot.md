---
source: src/strings/stringtemplate.c
---
**What it is.** An inert, `Protected` head. `st_parse` creates it from the backquoted slots of a
template string, and `st_slots_to_template` from `#`, `#n` and `#name` inside `<* ... *>`.

**Who reads it.** `st_fill` and `st_subst`, both through `st_slot_value`. A key that is an integer
from 1 to the number of arguments gives that argument. A string key is looked up with
`assoc_lookup_value` in the first argument when that is an association. Anything else has no value.

**Missing values.** As a part of a template a slot without a value gives `""`. Inside a
`TemplateExpression` it is replaced by `Missing["TemplateSlotAbsent", key]`; if the whole expression
then evaluates to a `Missing` object, that part is `""` too.
