---
source:
  - src/core.c
  - src/symtab.c
---
**Algorithm.** `builtin_clear` walks its held arguments in order. A symbol is checked for `ATTR_PROTECTED`: if it is set, `Clear::wrsym` is issued and the symbol is skipped, otherwise `symtab_clear_symbol` removes its rules. A string is a name pattern: `core_apply_one_spec` runs `core_clear_values_one` on every matching symbol, and protected ones are skipped silently. Any other argument issues `Clear::ssym`. The result is always `Null`.

**Data structures.** `symtab_clear_symbol` frees the `own_values`, `down_values`, `sub_values` and `up_values` lists of the symbol's `SymbolDef` and drops the index that finds rules with literal arguments. It does not touch the attribute bits, the options, the docstring or a builtin C handler.

**Complexity / limits.** Linear in the number of rules removed; a string pattern also scans the symbol table once. Each cleared symbol advances the evaluator's rule epoch, so results that were cached while the old rules held are not reused. Attributes: `HoldAll`, `Protected`.
