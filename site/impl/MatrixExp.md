---
source:
  - src/linalg/matfunc.c
  - src/linalg/matfunc_machine.c
  - src/linalg/matfunc_mpfr.c
  - src/linalg/matfunc_exact.c
references:
  - "A. H. Al-Mohy and N. J. Higham, A new scaling and squaring algorithm for the matrix exponential, *SIAM J. Matrix Anal. Appl.* 31 (2009) 970–989."
  - "A. H. Al-Mohy and N. J. Higham, Computing the action of the matrix exponential, *SIAM J. Sci. Comput.* 33 (2011) 488–511."
---
**Algorithm.** `builtin_matrixexp` → `matrixexp_impl` checks the argument (`::matsq`, and `::vector` / `::lslc` for the optional second argument). `operand_get` / `operand_classify` then assign the input to a precision class through `common_scan_inexact`. `expm_any` routes the three classes. At machine precision, `expm_machine` calls `mf_expm`, a Padé scaling-and-squaring method of degree 3/5/7/9/13 chosen by the Al-Mohy–Higham (2009) backward-error bounds, with the `ell(A, m)` correction against overscaling. If that kernel fails, it retries at 53-bit MPFR. Above 53 bits, `mf_mpfr_expm` works at the input precision and keeps a real input real. When that declines, `via_exact_numeric` rationalises the input, runs the exact engine and numericalises the result. Exact input goes to `mf_exact_apply` with `MFX_EXP`. That engine sums `f^(k)(λ)/k! C_{λ,k}` over the Jordan form, so `{{1, 1}, {0, 1}}` gives `{{E, E}, {0, E}}`. For a real exact matrix with complex eigenvalues, it applies `ComplexExpand` to get a real answer. `MatrixExp[m, v]` with a machine `v` uses `mf_expmv`, the truncated Taylor action of Al-Mohy–Higham (2011), and never forms `exp(m)`. Other cases use `exp(m) . v`.

**Data structures.** Machine kernels use column-major `double` buffers (interleaved re/im). `load_machine` reads a packed or visible `NDArray` directly through `na_load_matrix`, and `build_machine` returns the result in the input's presentation. MPFR kernels use `MfMat` (separate `re`/`im` `mpfr_t` arrays). The exact engine works on `Expr` trees.

**Complexity / limits.** About `O(n^3)` times `(degree + number of squarings)` at machine precision. `expmv` costs a handful of matrix–vector products per step. The exact path needs the Jordan form, so it depends on solving the characteristic polynomial and can give large expressions for symbolic entries. `ndla_matrixexp` is the same routine, and `Compile[]` delegates to it.
