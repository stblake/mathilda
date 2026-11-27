---
source:
  - src/linalg/eigen.c
  - src/linalg/eigen_direct.c
  - src/linalg/eigen_banded.c
  - src/linalg/eigen_arnoldi.c
  - src/linalg/eigen_feast.c
---
**Algorithm.** `builtin_eigensystem` validates the call with `eigensystem_check`: square matrix or a `{m, a}` pencil (`::matsq`), a count spec `k`, `-k` or `UpTo[k]` (`::seqs`), and `|k| <= n` (`::take`). A call holding an `NDArray` goes to `ndla_eigensystem`. Otherwise `eigen_parse_args` and `eigen_extract_matrix_pair` read the matrix (and the optional `a` of the generalised problem). For inexact input, `eigen_numeric_dispatch` tries, in order, `banded_dispatch`, `arnoldi_dispatch` and `feast_dispatch`, each when the `Method` asks for it or `Automatic` prefers it for the shape. It falls back to `direct_dispatch`, which uses LAPACK `dsyev*` for real symmetric, `zheevd` for Hermitian, `dgeev`/`zgeev` for general and `dggev` for pencils, or an MPFR kernel above 53 bits. All of these run with `MATEIGEN_WANT_BOTH`, so values and vectors come from one decomposition and are sorted and k-selected with one permutation. Exact and symbolic input takes `eigen_vectors_symbolic`. It finds the roots of the characteristic polynomial, sorts them by descending `|λ|` and runs one null-space computation of `m - λ a` per distinct value. That path returns the eigenvalue list in the same order, and a defective eigenvalue gets zero vectors.

**Data structures.** The numerical kernels work on column-major `double` buffers and return packed lists. The symbolic path keeps `Expr**` arrays of values and vectors, trimmed by `eigen_apply_k_spec`. An inexact matrix that reaches the symbolic path is rationalised first and numericalised back with `common_numericalize_result`.

**Complexity / limits.** Dense direct methods cost `O(n^3)`. Arnoldi and FEAST target a few eigenpairs of large matrices. The symbolic path depends on solving the characteristic polynomial, so a degree above 4 gives `Root` objects, and radical eigenvalues can make the vectors bulky. Eigensystem is not lowered by `Compile[]`.
