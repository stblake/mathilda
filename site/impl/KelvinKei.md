---
source: src/special_functions/kelvin.c
references:
  - "NIST DLMF, §10.61 to §10.68 (Kelvin functions)."
---
**Algorithm.** `builtin_kelvinkei` calls `kelvin`, which adds order 0 when it is missing. Machine numbers go to `sf_machine_kelvin`, which chooses between three methods:

- the ascending series for small arguments, with the logarithmic form for integer order (`kv_ker_series_int`) and the reflection form for other orders (`kv_ker_series_frac`);
- the asymptotic Hankel sums (`kv_asymptotic`) for large ones;
- the Macdonald function at the rotated argument `x Exp[Pi I/4]` (`kv_rotated`) in between.

Accuracy is measured against the modulus `|ker + I kei|`, because each part has zeros of its own. Where the error bound is not met the kernel declines, and Arb evaluates the definition at a higher working precision (`flint_num_kelvin`). The same routine gives arbitrary precision.

The exact rules are the values at `z = 0` (`kelvin_at_zero`) and the reflection `kei(-n, z) = (-1)^n kei(n, z)`.

**Data structures.** Doubles in (re, im) pairs. The kernel computes the pair (`ber`, `bei`) or (`ker`, `kei`) together and returns one member. Packed lists, `NDArray`s and `Compile[]` call the same kernel.

**Complexity / limits.** Constant time at machine precision for moderate orders. `D` in `z` gives a combination of `ker` and `kei` of orders `n - 1` and `n + 1`; the derivative in the order is inert. Attributes: `Listable`, `NumericFunction`, `Protected`.
