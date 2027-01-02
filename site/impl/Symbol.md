---
source: src/core.c
---
**Algorithm.** `builtin_symbol` accepts one string. `symbol_name_is_valid` checks it: each part between backquotes
must start with a letter or `$` and continue with letters, digits or `$`. Characters outside ASCII count as
letters. A leading backquote makes the name relative to the current context, and a name that ends in a backquote is
rejected. An invalid name gives the message `Symbol::symname`.

A valid name is passed to `context_resolve_name`, which applies `$Context` and `$ContextPath` in the same way as the parser
does. The function returns a symbol node, and the evaluator then replaces it by its value if it has one.

**Head.** `Head` returns `Symbol` for every symbol node, and the matcher compares that head for the pattern `_Symbol`.

**Complexity / limits.** Linear in the length of the name, plus one table lookup for each context. Attributes:
`Locked`, `Protected`.
