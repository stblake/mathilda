---
source:
  - src/attr.c
  - src/repl.c
---
**What it is.** `Null` is an ordinary symbol with no value and no C handler, interned as `SYM_Null`. The table in `attr.c` gives it `Protected`.

**Who produces it.** The parser puts it after a trailing `;` and into empty places between commas. Builtins that work by side effect return `expr_new_symbol(SYM_Null)`: `Do`, `For` and `While` in `iter.c`, `Print`, `Clear`, `Label`, `If` without a matching branch, and an empty `CompoundExpression`. Inside the C code a returned `NULL` pointer is something else: it means that the builtin could not evaluate the call.

**Who reads it.** The session loop in `repl.c` stores the value in `Out[n]` and then checks for the symbol; if it is there, nothing is printed. `Function[Null, body, attributes]` uses it in the place of the parameter list to say that the body uses slots.
