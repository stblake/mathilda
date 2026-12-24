---
references:
  - "B. P. Bogert, M. J. R. Healy and J. W. Tukey, *The quefrency alanysis of time series for echoes: cepstrum, pseudo-autocovariance, cross-cepstrum and saphe cracking*, in M. Rosenblatt (ed.), *Time Series Analysis* (Wiley, 1963) 209-243."
  - "D. G. Childers, D. P. Skinner and R. C. Kemerait, *The cepstrum: a guide to processing*, Proc. IEEE **65** (1977) 1428-1443."
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010)."
source: src/signal/spectrum.c, src/signal/sig_fft.c
---
**Algorithm.** `builtin_cepstrum_array` takes the signal through `sig_buf_ingest` and an optional `FourierParameters` (default `{1, -1}`). It transforms the whole signal with `dft_b`, scales by `n^(-(1 - a)/2)`, replaces each bin by `Log[Abs[X]^2]` (with zero imaginary part), transforms back with the opposite sign, scales by `n^(-(1 + a)/2)` and returns the squared magnitudes.

**Data structures.** One interleaved complex buffer of `2n` doubles transformed in place twice, plus a scratch buffer for the `b`-gather; the real result is emitted by `sig_emit_vec` in the input's presentation.

**Complexity / limits.** Two FFTs: `O(n log n)`. A bin with zero power has no logarithm, so the builtin issues `CepstrumArray::zero` and returns unevaluated. Machine precision only; compiled through the `A_NDFNV` row `CepstrumArray` / `v`.
