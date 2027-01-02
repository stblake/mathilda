---
source: src/special_functions/jacobi_elliptic.c
references:
  - "NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20."
---
**Algorithm.** `builtin_inv_jacobi_cn` calls `jac_builtin`. Real machine arguments with `|v| <= 1` and `0 <= m <= 1` go to `jac_inverse`, which computes `EllipticF` at `acos(v)` with the machine Carlson kernel `elliptic_machine_f`. For negative `v` the angle is above `Pi/2` and that kernel adds `2K`.

The exact rules are: `v = 1` gives 0, `v = 0` gives `EllipticK[m]`, `m = 0` gives `ArcCos[v]`, `m = 1` gives `ArcSech[v]`. Other exact calls stay symbolic.

All other inexact calls evaluate the expression `EllipticF[ArcCos[v], m]`. Complex results have the branches of those two functions. An inexact `m = 1` uses `ArcSech`, with `ComplexInfinity` at `v = 0`.

**Data structures.** Doubles on the machine path, ordinary expressions otherwise. Packed lists and `Compile[]` share the machine helper.

**Complexity / limits.** One incomplete elliptic integral. `D` in `v` gives `-ds(u | m)/(1 - m + m v^2)` at the inverse `u`, which equals `-1/(sn dn)`. The parameter derivative is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.
