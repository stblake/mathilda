---
source: src/special_functions/sf_extra.c
---
**Algorithm.** `builtin_haversine` uses the evaluation scheme `sx_unary`, which tries three routes in order:

1. A machine real goes to `sfx_haversine_r`, which squares `sin(x/2)`. The form `(1 - cos x)/2` is avoided because it cancels near 0. A machine complex number goes to `sfx_haversine_c`, which squares `sin(x/2) cosh(y/2) + i cos(x/2) sinh(y/2)`.
2. Any other inexact number is given to the template `Sin[x/2]^2`, so an arbitrary-precision argument is evaluated by `Sin` at its own precision.
3. An exact number is given to the same template. The result is kept only when no `Sin` or `Cos` is left in it; otherwise the call stays unevaluated.

A symbolic argument is returned unevaluated. The derivative rule, `Sin[z]/2`, is in the derivative code.

**Data structures.** The machine helper works on plain doubles, with complex numbers held as (re, im) pairs. The same helper is the element kernel for packed lists and `NDArray`s and the `Compile[]` lowering, so the scalar, array and compiled values are bit for bit the same. The other arguments go through `sx_template`, which evaluates a pure function written with existing heads.

**Complexity / limits.** Constant time at machine precision. Very large imaginary parts overflow the machine helper, which then declines to the template. Attributes: `Listable`, `NumericFunction`, `Protected`.
