---
source: src/special_functions/sf_extra.c
references:
  - "NIST DLMF, §22.2 (the nome and the theta quotients)."
---
**Algorithm.** `builtin_ellipticnomeq` returns 0 and 1 at the exact arguments 0 and 1, then uses the evaluation scheme `sx_unary`:

1. A machine real with `0 <= m < 1` goes to `sfx_nome_r`. It evaluates `elliptic_machine_k` at `m` and at `1 - m`, the same kernel as `EllipticK`, and returns `exp(-Pi K(1-m)/K(m))`. A machine complex number goes to `sfx_nome_c`, which does the same with the complex kernel `sf_machine_ellk_k_c`.
2. Any other inexact number, including a real outside that interval, is given to the template `Exp[-Pi EllipticK[1 - m]/EllipticK[m]]`.
3. An exact number is given to the same template. The result is kept only when no `EllipticK` is left in it. At `1/2` the two integrals cancel and the value is `E^(-Pi)`.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** Two complete elliptic integrals per value. The argument is the parameter `m`. There is no derivative rule, so `D` leaves an inert `Derivative`. Attributes: `Listable`, `NumericFunction`, `Protected`.
