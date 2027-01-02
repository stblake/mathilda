---
source: src/attr.c
---
**Algorithm.** `builtin_set_attributes` and `builtin_clear_attributes` share the driver
`attr_set_or_clear`. It first checks every target (a symbol or a string) and then every
attribute name (`attr_spec_valid`), so a call with one bad name changes nothing. The messages
are `SetAttributes::sym` and `SetAttributes::attnf`; the call then stays unevaluated. For each
target `set_attributes_for_symbol` refuses a `Locked` symbol with `Attributes::locked`, and
otherwise `add_single_attribute` sets the bits that are missing.

**Data structures.** Names are converted to bits by `string_to_attribute` and stored in the
attribute field of the symbol's `SymbolDef`. `HoldAll` is the pair of bits for `HoldFirst` and
`HoldRest`. A real change moves the rule epoch forward, so cached evaluations that used the
symbol are discarded.

**Complexity / limits.** Proportional to the number of symbols times the number of attributes.
Attributes: `HoldFirst`, `Protected`.
