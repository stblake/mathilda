---
source:
  - src/linalg/triangularize.c
  - src/sparse/sparse_struct.c
---
**Algorithm.** `builtin_lowertriangularize` calls `triangularize(res, false)`, the routine shared with `UpperTriangularize`. It validates the matrix (`::matrix`) and the optional machine-integer `k` (`::intm`), clamps `k` to `±(rows + cols + 1)`, and keeps the entries with `column − row ≤ k`, zeroing everything above. Buffers go through `tri_buffer` and boxed Lists through `tri_list`. A matrix containing any machine number gets the machine zero `0.`, and every other matrix gets exact `0`. A SparseArray is handled first by the native sparse kernel.

**Data structures.** Each output row is a `memcpy` of the kept prefix followed by a zero fill, into a fresh buffer of the input's dtype and presentation. Boxed matrices are rebuilt row by row.

**Complexity / limits.** `O(rows × cols)` copies. Rectangular input is allowed and rank ≥ 3 is left unevaluated. `LowerTriangularize[m, k] + UpperTriangularize[m, k + 1] == m` for every `k`. `Compile[]` lowers it for rank-2 machine operands.
