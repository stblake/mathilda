---
references:
  - "A. Haar, Zur Theorie der orthogonalen Funktionensysteme, *Math. Ann.* 69 (1910) 331-371."
source: src/wavelets.c
---
**Algorithm.** `HaarWavelet` has no evaluation rule of its own. `HaarWavelet[]` is an inert object, given the `Protected` attribute and a docstring in `wavelets_init`. `wv_family` recognises it as the `n = 1` family with the Haar flag set, so `WaveletPhi`/`WaveletPsi` return the exact step functions (`wv_haar_value`; a symbolic `x` gives a `Piecewise`), and `WaveletFilterCoefficients` returns `h = {1/2, 1/2}`.

**Data structures.** None: the object is the plain expression `HaarWavelet[]`.

**Complexity / limits.** Constant time. Only the zero-argument form `HaarWavelet[]` is recognised by the consumers.
