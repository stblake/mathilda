---
source: src/special_functions/mathieu_exponent.c
references:
  - "NIST DLMF, §28.2 (Mathieu's equation; the characteristic exponent is in §28.2(iii))."
---
**Algorithm.** `builtin_mathieucharacteristicexponent` gives `Sqrt[a]` for an exact `q = 0` and leaves other exact calls symbolic.

Machine arguments go to `sf_mathieu_exponent`. It integrates the even solution `y1` and the odd solution `y2` over half a period by Taylor steps and forms the products `y1(Pi/2) y2'(Pi/2) = cos^2(Pi nu/2)` and `-y1'(Pi/2) y2(Pi/2) = sin^2(Pi nu/2)`. Using both avoids the loss of digits near integer `nu`. For real `a` and `q` the region is found by counting the characteristic values below `a`, which fixes the integer part of `nu`. In an unstable region the real part is an integer and only the imaginary part is computed. For complex arguments the representative nearest to `Sqrt[a]` is taken.

Arbitrary precision uses `me_fast_acb`, Newton's method from the machine value, and `me_eval_acb`, which computes at two working precisions and compares.

**Data structures.** Doubles in (re, im) pairs; Arb balls above machine precision. Scalar calls compile in `Compile[]`.

**Complexity / limits.** The number of Taylor steps grows with `Sqrt[|a| + |q|]`. Attributes: `Listable`, `NumericFunction`, `Protected`.
