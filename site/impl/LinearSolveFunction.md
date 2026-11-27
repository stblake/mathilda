---
source:
  - src/linalg/linsolvefn.c
  - src/sparse/sparse_la_factor.c
  - src/linalg/ludecomp_mpfr.c
---
**Algorithm.** `LinearSolve[m]` (one argument plus options) calls `linsolvefn_make`, which returns the object `LinearSolveFunction[{rows, cols}, {key, m, {opts}}]`. A square machine matrix, dense or SparseArray, is factored once by `factor_of` into an `SpFactor` (UMFPACK, CHOLMOD, LAPACK or the band solver). A square arbitrary-precision matrix gets an MPFR LU (`mp_factor_of`) at its own precision. A singular symbolic matrix keeps its `LUDecomposition` (`symbolic_lu`). The factor is stored in an 8-entry LRU cache (`cache_put`) under a fresh `key`. Exact numeric, singular (`::sing1`) and rectangular (`::sqmat1`) matrices get `key = 0` and no factor. Applying the object calls `linsolvefn_apply`. It looks up the factor (`cache_get`) and, if the entry was evicted, recomputes it from the `m` the object carries. It then checks the right-hand side length (`LinearSolveFunction::lslc`) and solves. A machine factor loads `b` (vector or matrix, possibly complex) and runs `spf_solve`, with modes `"T"`/`"C"` as transposed solves and `"C"`/`"J"` by conjugating `b`. An MPFR factor runs `mpfr_lu_solve`. A symbolic one runs `symbolic_lu_solve`. Every other case goes through `solve_afresh`, which is `LinearSolve[m', b, opts]`. String arguments are properties (`property`): `"MatrixDimensions"`, `"Properties"`, and `"ConditionNumber"` (`1/rcond` of the factor, otherwise `Missing["NotAvailable"]`, as for `"getL"`, `"getU"` and `"getPermutations"`).

**Data structures.** `CacheEnt { key, SpFactor* f, MpfrLU* mp, Expr* lu, Expr* m, used }`. The entry records the matrix it factored, so an object whose `m` was replaced cannot reuse a stale factor. The object itself is an ordinary expression with `Protected` set by `linsolvefn_init`.

**Complexity / limits.** One `O(n^3)` factorisation (or the sparse equivalent) at construction, then `O(n^2)` (or `O(nnz(L+U))`) per application. A machine result is packed. The cache holds 8 factors, and older ones are refactored on demand. The `key` in the printed form is a session counter, not a stable identifier.
