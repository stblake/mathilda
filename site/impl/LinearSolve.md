---
references:
  - "Erwin H. Bareiss, \"Sylvester's Identity and Multistep Integer-Preserving Gaussian Elimination\", Mathematics of Computation 22 (1968)."
source: src/linalg/linsolve.c
---
**Algorithm.** `builtin_linearsolve` tries the following in order.

- `LinearSolve[m]` builds a `LinearSolveFunction` (`linsolvefn_make`).
- `Modulus -> p`: `linalg_mod_linearsolve` reduces `[m | b]` over the integers modulo `p`, with FLINT's `nmod_mat_rref` when `p` is prime and a Gauss-Jordan loop that looks for invertible pivots otherwise.
- `Method` naming `"Krylov"`, `"Multifrontal"` or `"Cholesky"`: the sparse solver `spla_linearsolve_call`, which also takes dense machine matrices.
- Machine numbers: `ndla_linearsolve` on the packed matrix, using an LU factorisation.
- Arbitrary precision numbers: one `mpfr_lu_factor` and two triangular solves for a square nonsingular matrix, otherwise the Gauss-Jordan elimination `rref_numeric_linearsolve`.
- Algebraic numbers: `flint_qqbar_alg_mat_solve` over the number field they generate.
- Everything else: `linearsolve_divfree` (fraction-free Gauss-Jordan in the style of Bareiss), `linearsolve_onestep`, or `linearsolve_cofactor`, as `Method` asks. `Automatic` takes the fraction-free one for exact entries and the one-step one when any entry is inexact.

**Data structures.** The exact eliminators use a flat row-major `Expr**` augmented matrix of `r` rows and `c + k` columns, with an array of pivot columns per row. A matrix of rank above 2 is read as a system whose leading dimensions together index the rows, and the trailing dimensions of `b` become trailing dimensions of the answer.

**Complexity / limits.** `O(r c (c + k))` arithmetic operations for elimination. In the symbolic eliminators a pivot that is zero only by a trigonometric or similar identity is not recognised as zero; simplify the matrix first. `Protected`.
