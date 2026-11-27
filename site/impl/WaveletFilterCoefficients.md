---
references:
  - "I. Daubechies, *Ten Lectures on Wavelets* (SIAM, 1992), ch. 6."
source: src/wavelets.c
---
**Algorithm.** `builtin_waveletfiltercoefficients` reads the family with `wv_family`, an optional filter name (`"PrimalLowpass"`/`"DualLowpass"` for lowpass, `"PrimalHighpass"`/`"DualHighpass"` for highpass; lowpass when none is given) and `WorkingPrecision`. The Daubechies filter (`wv_daubechies_filter`) is a spectral factorisation: the roots of `P(y) = Sum_(k<n) Binomial[n-1+k, k] y^k` are found by Durand-Kerner in MPFR complex arithmetic, mapped through `z + 1/z = 2 - 4y`, and the root with `|z| < 1` is kept. `h` is the reversed coefficient list of `(1 + z)^n Prod (z - z_j)`, normalised to `Sum h = 1`. Haar is `h = {1/2, 1/2}`. Lowpass rows are `{k, h_k}` for `k = 0 .. 2n-1`. Highpass rows are `{k, (-1)^k h_(1-k)}` for `k = 2 - 2n .. 1`.

**Data structures.** A temporary `mpfr_t` array of `2n` taps at the working precision plus 32 guard bits (the root finder itself runs at `p + 64 + 4n` bits). The result is a `List` of `{Integer, Real}` pairs, machine Reals by default or MPFR numbers at the requested precision.

**Complexity / limits.** Durand-Kerner on the degree-`n - 1` polynomial costs `O(n^2)` per iteration, and the product expansion `O(n^2)`. `n` is limited to 512. An unknown filter name or option leaves the call unevaluated.
