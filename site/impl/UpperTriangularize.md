---
source:
  - src/linalg/triangularize.c
  - src/sparse/sparse_struct.c
---
**Algorithm.** `builtin_uppertriangularize` calls the shared `triangularize(res, true)`. It checks that the argument is a matrix (`::matrix`) and that the optional `k` is a machine integer (`::intm`). It clamps `k` to `±(rows + cols + 1)` so that `r + k` cannot overflow, then keeps the entries with `column − row ≥ k` and zeroes the rest. A buffer operand goes to `tri_buffer`, a boxed List to `tri_list`. The zero is `0.` when the matrix holds any machine number (`has_machine`) and exact `0` otherwise, including for an arbitrary-precision matrix. A SparseArray is handled first by the native sparse kernel in `src/sparse/sparse_struct.c`.

**Data structures.** `tri_buffer` writes a fresh buffer of the operand's dtype one row at a time: a `memcpy` of the kept run and a zero fill of the rest, with the operand's presentation (packed List or visible `NDArray`). `tri_list` builds boxed rows.

**Complexity / limits.** `O(rows × cols)` with no arithmetic. Rectangular matrices are allowed. An array of rank 3 or more stays unevaluated. `Compile[]` lowers it for rank-2 machine operands.
