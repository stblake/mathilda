---
source:
  - src/linalg/matfunc.c
  - src/linalg/matfunc_machine.c
  - src/linalg/matfunc_mpfr.c
  - src/linalg/matfunc_exact.c
references:
  - "P. I. Davies and N. J. Higham, A Schur–Parlett algorithm for computing matrix functions, *SIAM J. Matrix Anal. Appl.* 25 (2003) 464–485."
  - "N. J. Higham, *Functions of Matrices: Theory and Computation* (SIAM, 2008)."
---
**Algorithm.** `builtin_matrixfunction` → `matrixfunction_impl` requires exactly two positional arguments (`::argr`) and classifies the matrix operand. `Exp` goes to the `MatrixExp` engine (`expm_any`). `Log` on inexact input goes to the `MatrixLog` engine (`logm_any`). `Sqrt` at machine precision uses `powm_machine` (the Björck–Hammarling triangular recurrence). Any other `f` at machine precision runs Schur–Parlett (`schur_machine` with `MF_KIND_FUNC`). The eigenvalues of the Schur form are clustered (`δ = 0.1`) and reordered into contiguous blocks. Each diagonal block is evaluated by a Taylor series about its mean, with derivatives from `fn_symbolic`, and the off-diagonal blocks come from the block Parlett recurrence. When `f` itself is not numeric there, `mf_eigen_apply` applies it symbolically through the eigen-decomposition. A non-numeric derivative gives `::drvnnum`, and a singular point gives `::nosol`. MPFR input uses `mf_mpfr_sqrtm` or `mf_mpfr_function`, with `via_exact_numeric` as fallback. Exact input uses `mf_exact_apply` (`MFX_FUNCTION`), the Hermite form of Sylvester interpolation over the Jordan form. Its `f^(k)` comes from `Derivative[k][f]` (`mf_derivative_function`), so an undefined `f` keeps `f'[λ]`.

**Data structures.** Machine kernels use column-major `double` buffers. The function context `SymFnCtx` holds `f` and the first derivative order that failed. The exact engine simplifies each interpolation coefficient on its own, so the answer reads `f(λ1) c1 + f(λ2) c2 + …`.

**Complexity / limits.** Schur–Parlett costs `O(n^3)` plus the Taylor work per cluster. Close but distinct eigenvalues need high-order derivatives of `f`. The exact path depends on finding the Jordan form. `Compile[]` does not lower `MatrixFunction` for a general `f`.
