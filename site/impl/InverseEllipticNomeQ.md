---
source: src/special_functions/sf_extra.c
references:
  - "NIST DLMF, §22.2 (the theta quotients for k)."
---
**Algorithm.** `builtin_inverseellipticnomeq` returns 0 at the exact argument 0, then uses the evaluation scheme `sx_unary`.

Machine numbers, real or complex, go to `sfx_inverse_nome_c`. It sums two theta series together, `1 + q^2 + q^6 + ...` with exponents `n(n+1)`, and `1 + 2 q + 2 q^4 + ...` with exponents `n^2`. Each power comes from the one before by a multiplication. The result is `16 q (s2/s3)^4`. The factor `16 q` is taken out of the first series, so small `q` keeps full relative accuracy.

Any other number is given to the template `(EllipticTheta[2, 0, q]/EllipticTheta[3, 0, q])^4`. For exact input the result is kept only when no `EllipticTheta` is left in it.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** The exponents grow quadratically, so a few terms are enough unless `|q|` is close to 1. The helper declines for `|q| >= 1` and where 20000 terms would not be enough. An inexact `q` outside the disc falls through to the template, which cannot evaluate there. Attributes: `Listable`, `NumericFunction`, `Protected`.
