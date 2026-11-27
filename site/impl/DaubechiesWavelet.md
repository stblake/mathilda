---
references:
  - "I. Daubechies, *Ten Lectures on Wavelets* (SIAM, 1992), ch. 6."
source: src/wavelets.c
---
**Algorithm.** `builtin_daubechieswavelet` only rewrites `DaubechiesWavelet[]` to `DaubechiesWavelet[2]`; `DaubechiesWavelet[n]` is otherwise an inert object. The consumers `WaveletPhi`, `WaveletPsi` and `WaveletFilterCoefficients` recognise it through `wv_family` (integer `1 <= n <= 512`) and compute the `2n`-tap filter by spectral factorisation (`wv_daubechies_filter`) and the cascade grid (`wv_grid_build`).

**Data structures.** None of its own: the object is an ordinary `Expr`, `DaubechiesWavelet[n]`. The consumers memoise the last cascade grid.

**Complexity / limits.** Constant time. An `n` outside `1 .. 512` or a non-integer `n` is not recognised as a wavelet by the consumers, which then stay unevaluated.
