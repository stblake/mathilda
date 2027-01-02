---
source: src/notation.c
---
**Algorithm.** `change_notation` in `src/notation.c` serves `Notation` and `RemoveNotation`; the name of the function that was called decides which. The
argument is compiled by `compile_pair`, exactly as for a declaration. The list of rules is then searched for entries with the same head, the same
token and the same fixed variables. For each match, the reading or writing flag named by the arrow is cleared. A rule with neither
flag left is unlinked and freed.

After a change the evaluation clock is advanced (`eval_clock_bump`), so that cached results do not keep the old form. If nothing matched, the
function emits `RemoveNotation::notdef` and returns `$Failed`.

**Data structures.** The linked list `notation_rules`, shared with `Notation` and `InfixNotation`.

**Complexity / limits.** Linear in the number of declarations. Only the shapes that `Notation` supports are accepted. Attributes: `HoldAllComplete`,
`Protected`.
