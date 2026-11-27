---
source: src/linalg/singularvaluelist.c
references:
  - "G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed. (Johns Hopkins, 2013), §8.6."
---
**Algorithm.** `builtin_singularvaluelist` → `svl_run` parses the call with `svl_parse`. That covers the matrix (or a pair `{m, a}` for the generalised problem), an optional sequence spec (`k`, `-k`, `{k}`, `{i, j}`, `{i, j, s}`, `UpTo[k]`, handled by `svl_parse_seq`), and the options `Tolerance`, `Method`, `Cubics` and `Quartics`. The precision class picks the kernel. At machine precision, `svl_machine_values` calls LAPACK `gesdd` with `jobz = 'N'`, which gives values only and never forms `U` or `V`. Above 53 bits, `svd_mpfr_values` uses Householder bidiagonalisation plus bidiagonal QR for a real matrix and one-sided Jacobi for a complex one. For exact or symbolic input, `svl_exact` takes `Sqrt` of the `Eigenvalues` of the smaller Gram matrix (`ConjugateTranspose[m] . m` or `m . ConjugateTranspose[m]`), applies `Together` to each radical eigenvalue and sorts in decreasing order. Without a spec, `svl_nonzero` drops values below `tol * s_max`. The default `tol` is `max(rows, cols) ε` for a machine matrix and `0` for an exact one. An all-zero matrix keeps its zeros. With a spec, `svl_select` chooses from all `min(rows, cols)` values, zeros included. Asking for more than exist gives `::take`. The generalised pair (`svl_generalized`) is machine-only.

**Data structures.** A `SvlArgs` record holds the parsed call. The machine values are one `double` array of length `min(rows, cols)`, and the result is a packed vector. `la_singularvaluelist_machine` is the one helper behind List, packed, `NDArray` and `Compile[]`.

**Complexity / limits.** `O(mn·min(m, n))` for the values-only SVD. The exact path needs the eigenvalues of an `n × n` Gram matrix in closed form, so it is practical only for small `n`. Above degree 4 it gives `Root` objects unless `Cubics`/`Quartics` are set.
