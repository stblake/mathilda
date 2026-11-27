---
source: src/list/matrixq.c
---
**Algorithm.** `builtin_lower_triangular_matrix_q` first applies `ND_MATRIXQ_DELIST`: an `NDArray` argument is converted to a List and the call is evaluated again. It then calls `triangular_matrix_q(res, "LowerTriangularMatrixQ", true)`, shared with `UpperTriangularMatrixQ`. That routine parses the optional diagonal offset `k` (`::nmint` for a non-integer) and `Tolerance -> t` (`::nonopt` for a stray third positional argument). It requires a rectangular List of Lists whose entries are not themselves Lists. It then scans every entry with `j − i > k` and returns `False` at the first one that is not zero. Without a tolerance, `diag_entry_is_exact_zero` decides zero, which accepts `0` and a machine `0.`. With a tolerance, `diag_entry_under_tolerance` compares the magnitude with `t`.

**Data structures.** None beyond the input: a single pass over the rows of the boxed matrix with early exit.

**Complexity / limits.** `O(rows × cols)` worst case, and stops at the first nonzero entry above the band. A non-matrix (vector, ragged list, atom) gives `False`. Symbolic entries count as nonzero unless they are literally zero. A SparseArray is answered in `O(nnz)` by `src/sparse/sparse_la_pred.c`. As a predicate it returns a Boolean and is not lowered by `Compile[]`.
