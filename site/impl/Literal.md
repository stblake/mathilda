---
source:
  - src/sym_names.h
  - src/match.c
  - src/attr.c
---
**Algorithm.** There is no builtin function: `Literal` is a held, protected symbol whose behaviour comes from the matcher. `SYM_IS_HOLDPATTERN(h)` in `sym_names.h` is true for both `SYM_HoldPattern` and `SYM_Literal`, and `match_internal_impl` in `match.c` uses it to look through a one-argument wrapper to its content; `symtab.c`'s rule-generality comparison (`pat_unname`) does the same. The attributes `HoldAll` and `Protected` are set in the `attr.c` startup table.

**Data structures.** The interned name `SYM_Literal` (defined in `sym_names.c`); no storage of its own.

**Complexity / limits.** Same cost as `HoldPattern`, a single pointer comparison per pattern node. It is not removed by `ReleaseHold` and is not `SameQ` to `HoldPattern`, because only the matcher treats the two heads as the same.
