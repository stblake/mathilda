---
source: src/linalg/minors.c
references:
  - "G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed. (Johns Hopkins, 2013), ch. 2.4 (SVD) and ch. 3 (LU)."
---
**Algorithm.** `builtin_adjugate` calls `adjugate_run`, which checks for a non-empty square matrix (otherwise `::matsq`) and routes by precision. Machine input (boxed List, packed List or `NDArray`) goes to `adjugate_machine`. Its fast path `adjugate_lu` forms `adj(A) = det(A) A^-1` from one LAPACK `getrf`/`getri` factorisation. The determinant is the product of the diagonal of `U` with the sign of the row swaps. That path declines when the 1-norm reciprocal condition estimate (`nd_lu_rcond`) is below `sqrt(u)`, or when a product is not finite. The fallback is the SVD identity `adj(U S V^H) = det(U) det(V^H) V adj(S) U^H` through `gesdd`, where `adj(S)_k` is the product of the other singular values. That identity stays exact for a singular matrix. Exact input goes to `adjugate_generic`. A rational nonsingular matrix of order `n >= 4` uses `Det[m] Inverse[m]` (FLINT `fmpq`). Every other exact, symbolic or MPFR matrix uses cofactors: `adj[i][j] = (-1)^(i+j) Det[minor(j, i)]`, through the evaluator.

**Data structures.** The machine kernels read a row-major `double` buffer (interleaved re/im for complex) from `mn_load`, copy it column-major for LAPACK, and return a packed result. The generic path builds an `Expr**` cell array and wraps it with `la_matrix_from`. `la_adjugate_machine` is the shared entry used by the packed/`NDArray` surface and by `Compile[]`.

**Complexity / limits.** The machine path costs `O(n^3)`: one LU plus inversion, or one SVD with an `n^3` reconstruction near singularity. The cofactor path evaluates `n^2` determinants of order `n - 1`, so for symbolic matrices it is practical only for small `n`. A 1×1 matrix gives `{{1}}`.
