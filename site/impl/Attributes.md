---
source: src/attr.c
---
**Algorithm.** `builtin_attributes` accepts a symbol, a string, `HoldPattern[s]` or a list of
these. `attributes_of` reads the flag word with `get_attributes` and builds the list of names by
testing the bits in alphabetical order. `HoldFirst` and `HoldRest` together are reported as
`HoldAll`, and the same is done for `NHoldAll`. An argument that names no symbol gives the
message `Attributes::ssle` and stays unevaluated.

The assignment `Attributes[s] = spec` is handled by `attr_assign`: it checks every name first,
then replaces the whole flag word.

**Data structures.** The attributes of a symbol are bits of a 32-bit field in its `SymbolDef`.
The table `builtin_attrs` seeds part of them at startup and the modules set the others. A
change moves the evaluator's rule epoch forward, so that cached results are discarded.

**Complexity / limits.** Constant time for a symbol. Attributes: `HoldAll`, `Listable`,
`Protected`.
