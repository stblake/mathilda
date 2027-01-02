---
source: src/special_functions/jacobi_elliptic.c
references:
  - "NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20."
---
**Algorithm.** `builtin_inv_jacobi_dn` calls `jac_builtin`. For real machine arguments with `0 < m < 1` there are two cases in `sf_machine_jacobi`:

- `Sqrt[1 - m] <= v <= 1`: `jac_inverse` computes `EllipticF` at `asin(sqrt((1 - v)(1 + v)/m))`. The factored form keeps the digits when `v` is near 1.
- `0 <= v < Sqrt[1 - m]`: the value is `K(m) + i y`, where `y` is `EllipticF` with parameter `1 - m` at the angle whose squared sine is `(1 - m - v^2)/((1 - m)(1 - v^2))`.

The exact rules are: `v = 1` gives 0 and `m = 1` gives `ArcSech[v]`. At `m = 0` only `v = 1` has an inverse, and other `v` stay unevaluated.

Other inexact calls evaluate the same two formulas as expressions in `EllipticF` and `EllipticK`, which supplies arbitrary precision and complex arguments.

**Data structures.** Doubles on the machine path, ordinary expressions otherwise. Packed lists and `Compile[]` share the machine helper.

**Complexity / limits.** At most two elliptic integrals. `D` in `v` gives `-cs(u | m)/(-1 + m + v^2)` at the inverse `u`, which equals `-1/(m sn cn)`. Attributes: `Listable`, `NumericFunction`, `Protected`.
