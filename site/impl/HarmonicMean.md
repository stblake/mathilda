---
source: src/stats/means_extra.c
---
**Algorithm.** `builtin_harmonicmean` rewrites the call as `n Total[list^-1]^-1` and lets the evaluator compute it, so exact data gives an exact rational, symbolic data a formula, and approximate data a number at the precision of the input. A rectangular matrix (`mx_is_matrix`) is transposed and the function mapped over its columns (`mx_columnwise`).

**Data structures.** A rank-1 real packed array or `NDArray` is rewritten as `Mean[x^-1]^-1`, which stays on the numeric buffer. Arrays of other types or ranks are converted to a nested list first.

**Complexity / limits.** One pass for the reciprocals and one for the total. Exact data needs a common denominator, which grows with the number of different elements. An empty list, or an argument that is not a list, stays unevaluated. There is no weighted form and there are no options. `Protected`.
