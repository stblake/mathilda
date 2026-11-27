---
source: src/linalg/cholesky.c
references:
  - "N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed. (SIAM, 2002), ch. 10."
---
**Algorithm.** `builtin_choleskydecomposition` checks the options (`chol_check_options`: only `TargetStructure`) and the order (`chol_order`, `::matsq`). It then dispatches on the precision class from `la_prec_class`. A machine matrix goes to `chol_machine`, which runs `chol_is_hermitian` and then LAPACK `dpotrf` / `zpotrf` on the upper triangle. Without LAPACK, the in-house column Cholesky `chol_fallback` is used. MPFR and exact or symbolic matrices go to `chol_generic`, which checks symmetry (`chol_generic_hermitian`) and builds the upper factor entry by entry with the classical recurrence `c[i][i] = Sqrt[m[i][i] - Σ c[k][i] Conjugate[c[k][i]]]`, `c[i][j] = (m[i][j] - Σ Conjugate[c[k][i]] c[k][j]) / c[i][i]`. `chol_pivot_bad` rejects a numeric pivot that is not positive. `chol_report` emits `::herm`, `::npdef` (exact) or `::posdef` (inexact). A symbolic matrix whose numeric pivot is not positive is left unevaluated without a message.

**Data structures.** The machine kernel works on a column-major `double` buffer (interleaved for complex) and returns a packed float64/complex matrix whose entries below the diagonal are exact zero bits. The generic path fills an `Expr*` matrix. `la_cholesky_machine` and `ndla_choleskydecomposition` expose the one machine helper to the packed/`NDArray` surfaces and to `Compile[]`.

**Complexity / limits.** `n^3/3` flops at machine precision. The exact and symbolic recurrence is `O(n^3)` expression operations, and nested radicals grow quickly with `n`. Only Hermitian (real symmetric) positive-definite input succeeds. There is no pivoted or semidefinite variant.
