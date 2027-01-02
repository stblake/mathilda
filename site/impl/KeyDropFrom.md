---
source: src/assoc.c
---
**Algorithm.** `builtin_key_drop_from` calls `assoc_drop_keys_from_symbol`. That checks that the first argument is a symbol with a value, and gives the message `rvalue` if it has none. It evaluates the symbol, makes sure the value is an association, and evaluates `KeyDrop[value, keys]`. The result is stored as the new value of the symbol and returned. Which keys match, and how a list of keys is read, is therefore decided by `KeyDrop`.

The same function is the engine of `s[key] =.` for a symbol that holds an association; `Unset` in `src/core.c` calls it.

**Data structures.** An association is an expression with a key index. The one in the variable is not edited in place: `KeyDrop` builds a new one from the entries that remain, in their old order, and the variable is pointed at it. Other variables that hold the old association keep it.

**Complexity / limits.** Time proportional to the length of the association for each call, whatever the number of keys. To remove many keys give them in one list rather than in a loop. Attributes: `HoldFirst`, `Protected`.
