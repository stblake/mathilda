---
source: src/special_functions/airyzero.c
references:
  - "NIST DLMF, §9.9 (zeros of the Airy functions)."
---
**Algorithm.** `builtin_airyzero` is shared by the four Airy zero heads and always leaves the exact call as it is. Nothing is evaluated without `N`. The numeric value is computed by `az_numeric`, which `N` calls with the requested precision:

1. Machine precision uses Arb's Airy zero routine, `flint_num_airy_zero`.
2. Up to 512 bits and for `k <= 64`, a cached table of zeros (`az_table_zero`).
3. Up to 512 bits and larger `k`, Newton's method on the phase function of the Airy pair (`az_phase_zero`). Its starting point is the asymptotic expansion in `3 Pi (4 k - c)/8`, and the result is certified with error bounds.
4. Higher precision uses Arb again. An index of `2^62` or more uses the asymptotic expansion alone (`az_asymptotic`), up to about 740 bits.

With a second argument `x0`, `az_below_x0` finds how many zeros lie above `x0` and adds that number to `k`.

For the derivative the phase function is that of the pair `Ai'`, `Bi'`, and the constant `c` is 3 where `AiryAi` has 1.

**Data structures.** Arb balls with `mpfr` results. Exact calls are plain expressions.

**Complexity / limits.** The cost does not grow with the index, since no zeros are counted one by one. `NHoldFirst` keeps `N` from turning the index into `1.`. There is no compiled kernel for arrays or `Compile[]`; a list of indices is threaded over. Attributes: `Listable`, `NHoldFirst`, `NumericFunction`, `Protected`.
