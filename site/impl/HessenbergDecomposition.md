---
source: src/linalg/hessenberg.c
references:
  - "E. Anderson et al., *LAPACK Users' Guide*, 3rd ed. (SIAM, 1999): xGEHRD, xORGHR/xUNGHR, xGEBAL."
---
**Algorithm.** `builtin_hessenbergdecomposition` → `hess_run` validates the matrix and the options (`Pivoting`, `TargetStructure`; anything else is `::optx`). An exact matrix is refused with `::schurf` and a symbolic one with `::schurn`, both left unevaluated. `hess_dispatch` then routes by precision. At machine precision, `hess_machine` / `hess_machine_raw` call LAPACK `dgehrd` + `dorghr` (or `zgehrd` + `zunghr` for complex input) to get `{p, h}` with `m == p . h . ConjugateTranspose[p]`. With `Pivoting -> True`, `gebal` (job `'B'`) first gives the balancing matrix `d`, and the result is `{p, h, d}` with `m . d == d . p . h . ConjugateTranspose[p]`. Above 53 bits, `hess_mpfr` runs a Householder reduction at the input precision. It follows LAPACK's reflector convention (a real `beta` whose sign is opposite to `Re x0`), so its signs agree with the machine factors. Entries a reduction never touches are exact `0`.

**Data structures.** The machine path uses column-major `double` buffers (interleaved for complex) for `P`, `H` and `D`, and returns packed factors in the input's presentation. The MPFR path uses `mpfr_t` matrices that `hm_value` converts to `Expr`. `la_hessenberg_machine` is the shared helper. `Compile[]` lowers the machine case as a rank-3 `2 x n x n` array.

**Complexity / limits.** `10 n^3 / 3` flops for the reduction plus `4 n^3 / 3` to form `p`. The function is numerical only: exact or symbolic input stays unevaluated. Pivoting at arbitrary precision is computed at machine precision.
