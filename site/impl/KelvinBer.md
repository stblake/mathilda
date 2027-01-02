---
source: src/special_functions/kelvin.c
references:
  - "NIST DLMF, §10.61 to §10.68 (Kelvin functions)."
---
**Algorithm.** `builtin_kelvinber` calls `kelvin`, which adds order 0 when it is missing. Machine numbers go to `sf_machine_kelvin`, which chooses between three methods:

- the ascending power series (`kv_ber_series`) for small arguments;
- the asymptotic Hankel sums (`kv_asymptotic`) for large ones;
- the Bessel function at the rotated argument `x Exp[3 Pi I/4]` (`kv_rotated`) in between.

Accuracy is measured against the modulus `|ber + I bei|`, because each part has zeros of its own. Where the error bound is not met the kernel declines, and Arb evaluates the definition at a higher working precision (`flint_num_kelvin`). The same routine gives arbitrary precision.

The exact rules are the values at `z = 0` (1 for order 0, 0 for other integer orders) and the reflection `ber(-n, z) = (-1)^n ber(n, z)`.

**Data structures.** Doubles in (re, im) pairs. The kernel computes the pair (`ber`, `bei`) or (`ker`, `kei`) together and returns one member. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

**Complexity / limits.** Constant time at machine precision for moderate orders. `D` in `z` gives a combination of `ber` and `bei` of orders `n - 1` and `n + 1`; the derivative in the order is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.
