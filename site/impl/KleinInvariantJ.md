---
source: src/special_functions/sf_extra.c
references:
  - "NIST DLMF, §23.15 (modular functions: lambda, J and eta)."
---
**Algorithm.** `builtin_kleininvariantj` returns 1 at the exact point `I` and leaves every other exact argument unevaluated. Inexact arguments use the evaluation scheme `sx_unary`:

1. Machine numbers with `Im tau > 0` go to `sfx_klein_j_c`. It forms `q = exp(i Pi tau)`, calls `sfx_inverse_nome_c` for the modular lambda function, and evaluates `4/27 (1 - l + l^2)^3/(l^2 (1 - l)^2)` in real (re, im) arithmetic.
2. Arbitrary-precision numbers are given to a template with the same formula written through `InverseEllipticNomeQ`.

No reduction to the fundamental domain is made. Convergence is fast when `Im tau` is not small, and slows as `tau` nears the real axis.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** The cost is that of the theta series in `q`. The helper declines for `Im tau <= 0`, where the function does not exist; the template then returns an expression in `EllipticTheta` with no value. A machine result is always built as a complex number. Attributes: `Listable`, `NumericFunction`, `Protected`.
