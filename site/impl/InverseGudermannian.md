---
source: src/special_functions/sf_extra.c
references:
  - "NIST DLMF, §4.23(viii) (the Gudermannian function)."
---
**Algorithm.** `builtin_inversegudermannian` uses the evaluation scheme `sx_unary`:

1. A machine real with `|x| < Pi/2` goes to `sfx_inverse_gudermannian_r`, which computes `2 atanh(tan(x/2))`. Outside that interval the helper declines.
2. Every other inexact number is given to the template `2 ArcTanh[Tan[x/2]]`. The branch and the arbitrary-precision digits are those of `ArcTanh` and `Tan`.
3. An exact number is given to the same template. The result is kept only when neither `ArcTanh` nor `Tan` is left in it. That closes `0` and `Pi/2` (where the value is `Infinity`) and leaves `Pi/4` unevaluated.

The derivative rule is `Sec[z]`.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** Constant time at machine precision. An array with an element outside the real interval is evaluated element by element. Attributes: `Listable`, `NumericFunction`, `Protected`.
