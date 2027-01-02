---
source: src/special_functions/sf_extra.c
---
**Algorithm.** `builtin_inversehaversine` uses the evaluation scheme `sx_unary`:

1. A machine real in `[0, 1]` goes to `sfx_inverse_haversine_r`, which computes `2 asin(sqrt(x))`. Outside that interval the helper declines. There is no complex machine helper.
2. Every other inexact number, including a machine complex number and a real outside `[0, 1]`, is given to the template `2 ArcSin[Sqrt[x]]`. The branch is therefore that of `ArcSin` and `Sqrt`, and arbitrary precision comes from them.
3. An exact number is given to the same template. The result is kept only when no `ArcSin` is left in it, so `1/4` gives `Pi/3` and `1/3` stays unevaluated.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** Constant time at machine precision. An array with an element outside `[0, 1]` cannot use the real kernel and is evaluated element by element. Attributes: `Listable`, `NumericFunction`, `Protected`.
