---
source: src/core.c
---
**Algorithm.** `builtin_information` takes a symbol or a string.

- If the name contains `*` or `@`, the call is passed to `Names`, and the list of matches is returned. No
  match gives the message `Information::nomatch`.
- Otherwise the documentation string is looked up with `symtab_get_docstring`. In the long form, the text of
  `render_definitions` follows: attributes, rules and options. In the short form the definitions
  are used only if there is no documentation string.
- If both are missing, the result is a sentence saying that no information is available.

A name in the context of a library package that is loaded on demand causes the package to be loaded first
(`mathilda_lazy_context_touch`). Internal values of system constants are not shown as definitions.

**Complexity / limits.** One hash lookup, or a scan of all names for a pattern. The input `?name` uses the same function. Attributes
are `HoldAll` and `Protected`, so a symbol with a value can be asked about directly.
