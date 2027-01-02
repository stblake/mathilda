---
source: src/modular.c
---
**Algorithm.** `builtin_block` checks the list of variables; something that is not a list gives `Block::lvlist`, and a name that occurs twice `Block::dup`. `mth_block_enter` then saves and clears the state of each symbol: its OwnValues, DownValues, UpValues, attributes and the C handler of a builtin. That is why `Block[{Plus = Times}, ...]` works. The initial values are evaluated in order, each after the earlier variables have been set, and become OwnValues of the same global symbols.

The body is then evaluated as it stands; nothing is substituted. Any function called from it sees the temporary values. `mth_block_leave` discards what was defined inside and puts the saved state back. This also happens after `Throw`, `Abort` and `Return`, which reach this function as ordinary result expressions. `Return[v, Block]` is consumed here, while a plain `Return[v]` is passed on.

**Data structures.** An array with one record of saved values per variable.

**Complexity / limits.** The saved rule lists are moved and not copied, so the cost is small and does not depend on the number of definitions. Results cached by the evaluator are invalidated on entering and leaving. Attributes: `HoldAll`, `Protected`.
