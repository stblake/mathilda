---
source: src/attr.c
---
**Algorithm.** `builtin_clear_attributes` uses the same driver as `SetAttributes`,
`attr_set_or_clear`: all targets and all attribute names are checked before anything changes.
`clear_attributes_for_symbol` looks the symbol up without creating it, refuses a `Locked` one
with `Attributes::locked`, and calls `remove_single_attribute` for each name.

`HoldAll` and `NHoldAll` are stored as two bits each but count as one attribute. Clearing
`HoldAll` needs both bits to be present, and clearing `HoldFirst` from a symbol that has
`HoldAll` changes nothing.

**Data structures.** Bits in the attribute field of the symbol's `SymbolDef`. Each real change
moves the rule epoch forward, which discards cached evaluations.

**Complexity / limits.** Proportional to the number of symbols times the number of attributes.
Unknown names give `ClearAttributes::attnf`. Attributes: `HoldFirst`, `Protected`.
