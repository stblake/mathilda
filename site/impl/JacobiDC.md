---
source: src/special_functions/jacobi_elliptic.c
references:
  - "NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20."
---
**Algorithm.** `builtin_jacobi_dc` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives `Sec[u]`, `m = 1` gives 1, and `u = 0` gives 1. An argument with a visible minus sign loses it, since the function is even. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

The quotient is formed from `dn` and `cn`. Near the pole at `K` the reduced argument is the small distance from `K`, so `cn` in the denominator keeps its relative accuracy. An exact hit on the pole gives a non-finite value, which the kernel declines.

**Calculus.** `D` gives `(1 - m) sc nc` for the derivative in `u`. The parameter derivative is left inert.

**Complexity / limits.** Constant time at machine precision. Attributes: `Listable`, `NumericFunction`, `Protected`.
