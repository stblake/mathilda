---
source: src/special_functions/hankel_spherical.c
references:
  - "NIST DLMF, Chapter 10 (Bessel functions), §10.27.8, §10.47 and §10.49."
---
**Algorithm.** `builtin_sphericalbessely` calls `hs_builtin`. Machine numbers go to `sf_machine_hankel_sph`:

- Integer order, real argument: upward recurrence from `-cos(x)/x` and `-cos(x)/x^2 - sin(x)/x` (`hs_sph_int`). `y` is the growing solution of the recurrence, so this is stable for every order.
- Any other case: `Sqrt[Pi]/Sqrt[2 z]` times the machine `BesselY` kernel at order `n + 1/2`.
- A negative real argument with integer order is folded by parity first.

A point where the kernels decline, for example through overflow, is evaluated by Arb at 53 bits. Arbitrary precision goes to `flint_num_hankel_sph`. The only exact value is `ComplexInfinity` at `z = 0`.

**Data structures.** Doubles in (re, im) pairs. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

**Complexity / limits.** `O(n)` operations for the recurrence, otherwise one Bessel function. `D` in `z` gives `-f(n)/(2z) + (f(n-1) - f(n+1))/2`; the derivative in the order is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.
