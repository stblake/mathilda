---
source: src/linalg/orthogonalize.c
references:
  - "Å. Björck, Numerics of Gram–Schmidt orthogonalization, *Linear Algebra Appl.* 197–198 (1994) 297–316."
---
**Algorithm.** `builtin_orthogonalize` → `orth_run` parses the vector list, an optional inner product `f`, `Method` (`Automatic`, `"GramSchmidt"`, `"ModifiedGramSchmidt"`, `"Householder"`, `"Reorthogonalization"`) and `Tolerance`. Machine vectors under the default inner product go to `orth_machine`. `om_gram_schmidt` provides classical GS, modified GS, and modified GS with one full reorthogonalisation pass (the `Automatic` and `"Reorthogonalization"` choice). `om_householder` uses LAPACK `geqrf` + `orgqr`. A residual whose norm (`om_norm`) is below `tol * Norm[v_k]` becomes a zero vector. Exact, symbolic, MPFR input, or any user `f`, goes to `orth_generic`. It uses the classical formula `w_k = v_k − Σ_j (<v_k, w_j>/<w_j, w_j>) w_j`, `e_k = w_k / Sqrt[<w_k, w_k>]`, with the inner product `og_ip` (`u . Conjugate[v]` by default, else `f[u, v]`). `og_is_zero` decides dependence, and `og_primitive` keeps Gaussian-rational intermediates small.

**Data structures.** The machine path keeps a row-major `double` buffer of the `k` input vectors and writes the `k` outputs in place of a second buffer (interleaved for complex). `la_orthogonalize_machine` is the one helper behind List, packed, `NDArray` and `Compile[]`. The generic path keeps the orthogonal `w_j` and their squared norms as `Expr`s.

**Complexity / limits.** `O(k^2 n)` for `k` vectors of length `n`, about twice that with reorthogonalisation. There are always as many outputs as inputs, and a dependent vector gives a zero vector. `Method` affects only the machine computation: exact and symbolic input always take the classical form.
