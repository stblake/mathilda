---
source: src/special_functions/hankel_spherical.c
references:
  - "NIST DLMF, Chapter 10 (Bessel functions), §10.27.8, §10.47 and §10.49."
---
**Algorithm.** `builtin_sphericalhankelh2` calls `hs_builtin`. Machine numbers go to `sf_machine_hankel_sph`:

- Integer order, real argument: `j - i y`, each from its own routine. They give the real and imaginary parts separately, so nothing cancels.
- Integer order up to 20, complex argument: the finite closed sum `Exp[-i z]/z` times a polynomial in `-i/z`.
- Any other case: `Sqrt[Pi]/Sqrt[2 z]` times the `HankelH2` kernel at order `n + 1/2`. That kernel uses `BesselK` in the lower half plane, where `J - i Y` would cancel.

A point where the kernels decline is evaluated by Arb at 53 bits. Arbitrary precision goes to `flint_num_hankel_sph`. The only exact value is `ComplexInfinity` at `z = 0`.

**Data structures.** Doubles in (re, im) pairs. Packed lists, `NDArray`s and `Compile[]` call the same kernel; the result is complex.

**Complexity / limits.** `O(n)` operations for integer order, otherwise one or two Bessel functions. `D` in `z` gives `-f(n)/(2z) + (f(n-1) - f(n+1))/2`; the derivative in the order is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.
