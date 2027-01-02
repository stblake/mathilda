---
source: src/logic.c
---
**Algorithm.** `builtin_booleanminimize` uses the Quine-McCluskey method followed by a set cover.

1. `collect_vars` finds the variables and `bp_table` computes the truth table, 64 rows at a time. All rows false gives `False`, all true gives `True`.
2. The true rows (minterms) are the first implicants. Two implicants that mention the same variables and differ in the value of one are merged, and the merging is repeated until nothing merges. The implicants that were never merged are the prime implicants.
3. A greedy cover, always taking the prime that covers most of the open minterms, gives a first solution. `cover_search`, a branch and bound search, then looks for a cover with fewer terms, or with equally many terms and fewer literals.

**Data structures.** An implicant is a pair of 32-bit masks: which variables it mentions and their values. The truth table is a byte array of 2^n entries.

**Complexity / limits.** Exponential in the number of variables, which is limited to 16. The exact search stops after 200000 nodes; past that the best cover found so far is returned, which may not be minimal. Attributes: `Protected`.
