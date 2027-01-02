---
source:
  - src/attr.c
  - src/sym_names.c
---
**What it is.** `$Failed` is an inert symbol, interned as `SYM_DollarFailed`, with no value and no handler. The evaluator attaches no meaning to it: it does not propagate, and an expression that contains it is evaluated as usual.

**Who produces it.** Builtins whose work depends on something outside the expression return it after they have issued a message through `mth_message`: reading and opening files (`Get`, `Import`, `OpenRead`, `ReadList`), `ToExpression` on text that does not parse, and the process and URL functions, among others. About forty source files use it.

**Who reads it.** Mostly user code, with `=== $Failed`. Some C callers compare a result with the interned pointer to detect the failure of a step. The attribute table in `attr.c` gives it `Protected`, so it cannot be assigned.
