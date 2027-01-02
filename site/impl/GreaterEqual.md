---
source: src/comparisons.c
---
**Algorithm.** `builtin_greaterequal` calls `evaluate_inequality` with the accepted signs +1 and 0; this set of signs is its only difference from `Greater`, `Less` and `LessEqual`. Each neighbouring pair is ordered by `compare_numeric_ex`: integers and rationals exactly, infinities by sign, inexact numbers with a relative tolerance (2^-46 at machine precision), and exact constants from their machine values when these are clearly apart, else at increasing MPFR precision.

Equality matters here. Two exact constants that no precision separates are passed to the exact zero test `numeric_pair_zero_test`; if it proves that they are equal the pair holds, and if not the pair stays undecided. Two intervals are decided when every point of one is at least every point of the other (`cmp_interval_all_le`).

A pair that certainly fails makes the chain `False`. Pairs that certainly hold are dropped from a chain that remains symbolic.

**Data structures.** One verdict per pair, on the stack for up to 16 pairs.

**Complexity / limits.** Linear in the number of arguments. The head is not `Listable`. `Compile` lowers the two-argument form. Attributes: `Protected`.
