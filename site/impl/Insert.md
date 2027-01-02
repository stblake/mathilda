---
source: src/part.c
---
**Algorithm.** `builtin_insert` checks the position first. It must be an integer, a list of integers (a path into nested parts) or a list of such lists (several positions); anything else gives the message `Insert::psl`. `positions_reachable` then tests that every position exists, and gives a message if not.

`expr_insert` does the insertion. `insert_path` follows a path down, and rebuilds the expressions along it with one argument more at the last level. A negative index counts from the end, with -1 after the last element. For several positions, `normalize_path` first turns the negative indices into positive ones, and the positions are sorted in descending order. Each insertion then leaves the remaining positions valid, so all positions refer to the original expression.

An association has a separate routine, `assoc_insert`. It takes rules, and accepts a key as position. An entry with the same key is removed, so the new one wins.

**Data structures.** New argument arrays along the path; the untouched parts are shared with the original.

**Complexity / limits.** Linear in the length of the expressions along the path, for each position. An atom as first argument gives `Insert::normal`. Attribute: `Protected`.
