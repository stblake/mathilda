---
source: src/special_functions/jacobi_elliptic.c
references:
  - "NIST DLMF, Chapter 22 (Jacobian elliptic functions), §22.2, §22.13 and §22.20."
---
**Algorithm.** `builtin_jacobi_cs` calls `jac_builtin`. Machine numbers go to the kernel first. Then the exact rules are tried: `m = 0` gives `Cot[u]`, `m = 1` gives `Csch[u]`, and `u = 0` gives `ComplexInfinity`, also for a machine zero. An argument with a visible minus sign is folded by oddness. Everything else exact stays symbolic.

**Numerics.** All twelve functions share the kernel `sf_machine_jacobi`. For real `u` and `0 <= m < 1`, `jac_real` computes the period `4K` in double-double arithmetic, reduces `u` to the nearest quarter period, and applies the arithmetic-geometric mean method. A complex `u` uses the addition formulas, `m > 1` the reciprocal-parameter transformation, and `m < 0` the imaginary-modulus transformation. A complex `m`, and any point the kernel declines, goes to Arb at 53 bits. Arbitrary precision uses `flint_num_jacobi`. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

The quotient is formed from `cn` and `sn` of the reduced argument. Because the period is carried in double-double arithmetic, the value stays accurate near the poles at multiples of `2K`, where a small error in `u` would be magnified.

**Calculus.** `D` gives `-ds ns` for the derivative in `u`. The parameter derivative is left inert.

**Complexity / limits.** Constant time at machine precision. Attributes: `Listable`, `NumericFunction`, `Protected`.
