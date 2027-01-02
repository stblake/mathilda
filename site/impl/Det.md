---
source: src/linalg/det.c
---
**Algorithm.** `builtin_det` picks the first method that fits the entries.

- `Modulus -> p`: `linalg_mod_det` checks every entry modulo `p`, takes the exact determinant and reduces it.
- Machine numbers: an `NDArray` or packed matrix goes to `ndla_det`, an LU factorisation; `nd_det_small_list` does the same in place for a small list.
- Integers and rationals: `flint_mat_det`, FLINT's exact `fmpq_mat_det`.
- Algebraic numbers such as `Sqrt[3]`, `I` or `Root` objects: `flint_qqbar_alg_mat_det`, Gaussian elimination over the number field they generate.
- Arbitrary precision reals and complexes: `mpfr_det_dispatch`, an LU factorisation.
- Polynomial entries: `linalg_det_mpoly`, FLINT multivariate arithmetic, giving the expanded determinant.
- Anything else: `laplace_det`, cofactor expansion along the rows, followed by `Expand` unless an entry has a sum in a denominator.

**Data structures.** The exact paths work on a flat row-major `Expr**` of `n*n` entries. `laplace_det` carries the list of remaining columns and, up to 32 columns, remembers each minor by the set of columns it keeps, so no minor is computed twice. `Cross` uses the same routine.

**Complexity / limits.** `O(n^3)` field operations for every numeric case. The symbolic cases are exponential: with the memo a dense `n` by `n` matrix costs about `n 2^n` products, and a zero entry skips its whole minor.
