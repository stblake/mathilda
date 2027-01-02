---
source: src/special_functions/sf_extra.c
references:
  - "NIST DLMF, §4.23(viii) (the Gudermannian function)."
---
**Algorithm.** `builtin_gudermannian` first answers `Infinity` with `Pi/2`, then uses the evaluation scheme `sx_unary`:

1. A machine real goes to `sfx_gudermannian_r`, which computes `2 atan(tanh(x/2))`. This form cannot overflow, unlike `atan(sinh(x))`.
2. Every other inexact number, including a machine complex number, is given to the template `2 ArcTan[Tanh[x/2]]` and takes its precision and branches from those heads.
3. An exact number is given to the same template. The result is kept only when neither `ArcTan` nor `Tanh` is left in it. In practice this closes `Gudermannian[0] = 0`.

The derivative rule is `Sech[z]`.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** Constant time at machine precision. There is no complex machine kernel, so a complex array is evaluated element by element. Attributes: `Listable`, `NumericFunction`, `Protected`.
