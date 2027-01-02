---
source: src/notation.c
---
**Algorithm.** `change_notation` in `src/notation.c` recognises the call by its name. `compile_infix` checks that the token is a named infix character and
builds the rule that the declaration would have made. Every entry of the list `notation_rules` with the same token and the same head is then removed;
an infix rule always covers reading and writing, so both end together.

The evaluation clock is advanced after a change, so that results cached with the old notation are not reused. If no entry
matches, the function emits `RemoveInfixNotation::notdef` and returns `$Failed`.

**Data structures.** The linked list `notation_rules`, shared with `Notation`. The builtin operator table of the parser is never modified, which is why the original meaning is
there again at once.

**Complexity / limits.** Linear in the number of declarations. Attributes: `HoldAllComplete`, `Protected`.
