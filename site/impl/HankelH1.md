---
source: src/special_functions/hankel_spherical.c
references:
  - "NIST DLMF, Chapter 10 (Bessel functions), §10.27.8, §10.47 and §10.49."
---
**Algorithm.** `builtin_hankelh1` calls `hs_builtin`. Machine numbers go to `sf_machine_hankel_sph`, which has two ways to compute the value:

- For `Im z > 0`, where the function is small and `J + I Y` would cancel, it uses `H1(n, z) = (2/(Pi i)) Exp[-n Pi i/2] K(n, -i z)` with the machine kernel for `BesselK`.
- Otherwise it forms `J + I Y` from the two machine Bessel kernels. For real order and real positive `z` the two parts are the real and imaginary parts, so nothing cancels.

A point where these kernels decline is evaluated by Arb at 53 bits (`flint_hankel_sph_d`). Arbitrary precision goes to `flint_num_hankel_sph`, which raises the working precision until the requested digits are certain. The only exact value is `ComplexInfinity` at `z = 0`.

**Data structures.** Doubles in (re, im) pairs. Packed lists, `NDArray`s and `Compile[]` call the same kernel; the result is complex.

**Complexity / limits.** The cost of one or two Bessel functions. `D` in `z` gives `(H(n-1) - H(n+1))/2`; the derivative in the order is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.
