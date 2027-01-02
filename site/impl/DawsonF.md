---
source: src/special_functions/sf_extra.c
references:
  - "NIST DLMF, §7.2(ii) (definition of Dawson's integral)."
---
**Algorithm.** `builtin_dawsonf` answers `Infinity` with 0, then uses the evaluation scheme `sx_unary`.

A machine real goes to `sfx_dawson_r`, which has two ranges:

- For `|x| < 26` it multiplies `Sqrt[Pi]/2 Exp[-x^2]` by the machine `Erfi` kernel. The square `x^2` is split exactly into a double and its rounding error, and both parts enter the exponential, so the exponential does not lose digits for large `x`.
- For `|x| >= 26`, where `Erfi` would overflow, it sums the asymptotic series `1/(2x) Sum[(2k-1)!!/(2x^2)^k]`.

A machine complex number goes to `sfx_dawson_c`, the same product with the complex `Erfi` kernel. Any other number is given to the template `Sqrt[Pi]/2 Exp[-x^2] Erfi[x]`. For exact input the result is kept only when no `Erfi` is left in it. The derivative rule is `1 - 2 z DawsonF[z]`.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** Constant time at machine precision. The complex helper declines when `Erfi` overflows, and the template then decides. Attributes: `Listable`, `NumericFunction`, `Protected`.
