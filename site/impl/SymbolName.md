---
source: src/core.c
---
**Algorithm.** `builtin_symbolname` takes one argument. If it is a symbol, the function finds the last backquote in the
symbol's full name with `strrchr` and returns the text after it as a string. Names without a backquote, as the symbols of the `System` and
`Global` contexts are stored, are returned whole.

An argument that is not a symbol gives the message `SymbolName::sym` and the call stays unevaluated. A wrong number of arguments is
reported by `builtin_arg_error`.

**Data structures.** Symbol names are interned strings in the symbol table. The result is a new string.

**Complexity / limits.** Linear in the length of the name. The argument is evaluated in the normal way, because the function has no hold
attribute. Attribute: `Protected`.
