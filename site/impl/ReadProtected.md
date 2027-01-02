---
source: src/attr.c
---
**What it is.** An attribute name that `string_to_attribute` in `src/attr.c` maps to the flag
`ATTR_READPROTECTED`.

**Where it is read.** In one place: `print_definition_body` in `src/print.c`, which writes the text of
`Definition[s]` and the long form of `Information[s]`. If the flag is set, the own-, down-, up-,
sub-, N- and format values are left out. Attributes, default values and options are
printed as usual.

The evaluator and the functions that return rules as expressions, such as `DownValues` and
`OwnValues`, do not test the flag. `DumpSave` saves the definitions of such a symbol like any
other.
