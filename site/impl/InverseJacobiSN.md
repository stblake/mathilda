---
source: src/special_functions/jacobi_elliptic.c
references:
  - "NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20."
---
**Algorithm.** `builtin_inv_jacobi_sn` calls `jac_builtin`. Real machine arguments with `|v| <= 1` and `0 <= m <= 1` go to `jac_inverse`, which computes `EllipticF` at `asin(v)` with the machine Carlson kernel `elliptic_machine_f`.

The exact rules are: `v = 0` gives 0, `v = 1` gives `EllipticK[m]`, `m = 0` gives `ArcSin[v]`, `m = 1` gives `ArcTanh[v]`. Other exact calls stay symbolic.

All other inexact calls evaluate the expression `EllipticF[ArcSin[v], m]`. Complex results therefore have the branches of `ArcSin` and `EllipticF`, and arbitrary precision comes from `EllipticF`. An inexact `m = 1` uses `ArcTanh`, with `ComplexInfinity` at `v = 1`.

**Data structures.** Doubles on the machine path, ordinary expressions otherwise. Packed lists and `Compile[]` share the machine helper.

**Complexity / limits.** One incomplete elliptic integral. `D` in `v` gives `cd(u | m)/(1 - v^2)` at the inverse `u`, which equals `1/(cn dn)`. The parameter derivative is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.
