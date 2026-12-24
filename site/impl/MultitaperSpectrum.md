---
references:
  - "D. J. Thomson, *Spectrum estimation and harmonic analysis*, Proc. IEEE **70** (1982) 1055-1096."
  - "D. B. Percival and A. T. Walden, *Spectral Analysis for Physical Applications: Multitaper and Conventional Univariate Techniques* (Cambridge University Press, 1993)."
  - "D. Slepian, *Prolate spheroidal wave functions, Fourier analysis, and uncertainty. V: The discrete case*, Bell Syst. Tech. J. **57** (1978) 1371-1430."
source: src/signal/spectral2.c, src/signal/sig_dpss.c, src/signal/sig_fft.c
---
**Algorithm.** `builtin_multitaper_spectrum` follows MATLAB `pmtm`. It reads `Method`, `Tapers` (default `Floor[2 nw] - 1`), `SamplingFrequency` and `FFTLength` (default the signal length), validates them (`MultitaperSpectrum::args`), and obtains the unit-energy tapers and their concentration ratios from `sig_dpss`. Each tapered signal is zero-padded to the FFT length and transformed with `sig_fft_c2c`, giving the eigenspectra `S_k = Abs[FFT[E_k x]]^2`. `"Unity"` averages them, `"Eigenvalue"` weights them by the ratios `lambda_k`; `"Adaptive"` runs Thomson's iteration as `pmtm` does: start from the mean of the first two eigenspectra, then repeat `S = Sum[b_k^2 lambda_k S_k]/Sum[b_k^2 lambda_k]` with `b_k = S/(lambda_k S + sigma^2 (1 - lambda_k))` until the mean absolute change drops below `0.0005 sigma^2/N` (at most 1000 iterations), `sigma^2` the signal's mean square. Real data are folded one-sided (interior bins doubled) and the density divided by `fs`.

**Data structures.** A `K x n` taper buffer, a `K x N` eigenspectrum array, two length-`N` estimates swapped between iterations, and one reused FFT buffer; `{f, P}` is one `2 x m` real buffer emitted by `sig_emit` in the input's presentation.

**Complexity / limits.** `O(K N log N)` for the eigenspectra plus `O(I K N)` for `I` adaptive iterations, on top of the taper construction. Machine precision only. Compiled through the `A_NDFNV` rows `vr`, `vrk`, `vrkk`.
