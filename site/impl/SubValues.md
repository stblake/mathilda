---
source:
  - src/core.c
  - src/symtab.c
  - src/eval.c
---
**Algorithm.** `builtin_sub_values` (`src/core.c`) takes a symbol, or a string looked up through `symtab_lookup`. It converts the symbol's `sub_values` rule list to `{HoldPattern[lhs] :> rhs, ...}` with `rules_to_list`. When a call's head is compound, `apply_assignment` (`src/eval.c`) files the rule under the innermost head symbol. During evaluation such a call has its head evaluated first, then the UpValues of its arguments are tried, then `apply_sub_values` (`src/symtab.c`) on the innermost symbol's `SymbolDef`. `SubValues[f] = {...}` is handled in `apply_assignment` by `symtab_set_sub_values`.

**Data structures.** A linked list of `Rule` on the `SymbolDef` (`sub_values`), separate from `own_values` and `down_values`. More specific rules come first.

**Complexity / limits.** A lookup is linear in the number of rules on the symbol, with a pattern match per rule. A DownValue of the inner call `f[1]` is applied first, so `f[1][y]` only reaches SubValues when `f[1]` does not rewrite. `HoldAll` keeps the symbol argument from evaluating.
