---
source: src/special_functions/jacobi_elliptic.c
references:
  - "NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20."
---
**Algorithm.** `builtin_jacobi_nd` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives 1, `m = 1` gives `Cosh[u]`, and `u = 0` gives 1. An argument with a visible minus sign loses it, since the function is even. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

The value is the reciprocal of `dn`. The transformation for negative parameters is itself written with this function: `dn(u | m) = nd(u sqrt(1 - m) | -m/(1 - m))` for `m < 0`.

**Calculus.** `D` gives `m sd cd` for the derivative in `u`. The parameter derivative is left inert.

**Complexity / limits.** Constant time at machine precision. Attributes: `Listable`, `NumericFunction`, `Protected`.
