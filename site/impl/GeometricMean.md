---
source: src/stats/means_extra.c
---
**Algorithm.** `builtin_geometricmean` rewrites the call in terms of other functions and leaves the rest to the evaluator. Exact or symbolic data becomes `(Times @@ list)^(1/n)`. If any leaf is an approximate number (`mx_has_inexact`), it becomes `Exp[Mean[Log[list]]]`, which cannot overflow or underflow in the product. A rectangular matrix (`mx_is_matrix`) is transposed and the function mapped over the columns.

The precision of an approximate result is that of `Log`, `Mean` and `Exp` on the input, so arbitrary-precision data keeps its precision.

**Data structures.** A rank-1 real packed array or `NDArray` stays on its buffer through `Log` and `Mean`. Any other numeric array is converted to a nested list first.

**Complexity / limits.** One pass over approximate data. For exact data the product is formed in full, so integers grow with the length of the list. An empty list, or an argument that is not a list, stays unevaluated. There are no options. `Protected`.
