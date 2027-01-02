---
source: src/strings/stringtemplate.c
---
**What it is.** An inert head with the attributes `HoldAll` and `Protected`; the hold keeps its
argument unevaluated while the template is stored. `st_parse` creates it from the text between `<*`
and `*>`.

**Who reads it.** `st_fill`, when a template is applied. `st_subst` copies the held expression with
every `TemplateSlot` replaced by its value, and `evaluate` runs on the copy. The result goes through
the `InsertionFunction` of the template. A result with the head `Missing` inserts an empty
string.

**Limits.** A slot without a value is replaced by `Missing["TemplateSlotAbsent", key]`, which then
takes part in the computation. Text between the marks that cannot be parsed is left in the
template as literal text. Outside a template the head does nothing.
