---
source:
  - src/linalg/lubacksub.c
  - src/linalg/ludecomp_mpfr.c
---
**Algorithm.** `builtin_lubacksubstitution` solves `m . x == b` from the triple `{lu, p, c}` that `LUDecomposition[m]` returns. `lu` packs the unit lower `L` strictly below the diagonal and `U` on and above it, and `p` is the row permutation with `m[[p]] == L . U`. So the solve is one forward substitution through `L` on `b[[p]]`, then one back substitution through `U`. `lub_read_perm` validates `p`, and `lub_rhs_shape` accepts a vector `b` or a matrix `b` (one solution column per column). The kernel is chosen by the combined precision of `lu` and `b`. At machine precision, `lub_machine` / `lub_solve_double` read doubles (real or interleaved complex) directly from packed, `NDArray` or boxed input. Above 53 bits, an `MpfrLU` from `ludecomp_mpfr.c` works at the minimum operand precision. For exact or symbolic input, `lub_exact` runs the substitutions through the evaluator (`lub_axpy_sum`), so entries stay exact. Errors: `::matsq` (bad `lu`), `::lslc` (wrong number of rows in `b`), `::singlu` (a zero on `U`'s diagonal). Each leaves the call unevaluated.

**Data structures.** The permutation is read into an `int` array. The machine path keeps a column-major `n x n` factor and an `n x w` right-hand-side buffer and returns a packed result in `b`'s presentation.

**Complexity / limits.** `O(n^2)` per right-hand side, against `O(n^3)` for a new elimination. There is no `Compile[]` lowering, because the triple `{matrix, permutation, condition number}` is heterogeneous and no compiled register holds it.
