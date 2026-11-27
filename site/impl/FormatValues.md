---
source: src/core.c
---
**Algorithm.** `builtin_format_values` reads `symtab_get_format_values(name)` for a symbol (or `symtab_lookup` for a string naming an existing symbol) and hands the rule chain to `rules_to_list`, which builds `HoldPattern[lhs] :> rhs` for each rule through `symtab_rule_display_parts`. The `HoldPattern` and `RuleDelayed` keep the listing inert. Assigning `FormatValues[s] = {...}` replaces the chain.

**Data structures.** The rules are the `SymbolDef.format_values` linked list populated by `install_format_rules` (in `eval.c`) and by tagged `s /: MakeBoxes[...] := ...` assignments.

**Complexity / limits.** O(number of rules). An unknown string leaves the call unevaluated; a symbol without rules gives `{}`.
