---
source:
  - src/core.c
  - src/eval.c
---
**Algorithm.** `builtin_n_values` reads `symtab_get_n_values(name)` for a symbol (or the `SymbolDef` of a string naming one) and lists the chain through `rules_to_list`. The rules are installed by `install_n_value` in `eval.c` when an assignment has an `N[...]` left-hand side (directly, or tagged with `/:`): a one-argument `N[x]` is stored as `N[x, {MachinePrecision, MachinePrecision}]`, the form `N` asks for at machine precision; an explicit precision argument is stored as written.

**Data structures.** A `Rule` linked list in `SymbolDef.n_values`, consulted only by the numericaliser.

**Complexity / limits.** O(number of rules) to list. Ordinary evaluation never consults these rules; only `N` does.
