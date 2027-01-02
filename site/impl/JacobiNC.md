---
source: src/special_functions/jacobi_elliptic.c
references:
  - "NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20."
---
**Algorithm.** `builtin_jacobi_nc` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives `Sec[u]`, `m = 1` gives `Cosh[u]`, and `u = 0` gives 1. An argument with a visible minus sign loses it, since the function is even. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

The value is the reciprocal of `cn`. Near a zero of `cn` the kernel works with the small distance from the odd multiple of `K`, so values close to the pole keep their relative accuracy.

**Calculus.** `D` gives `sc dc` for the derivative in `u`, and `Series` gives the Taylor series. The parameter derivative is left inert.

**Complexity / limits.** Constant time at machine precision. Attributes: `Listable`, `NumericFunction`, `Protected`.
