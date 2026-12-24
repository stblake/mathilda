---
references:
  - "N. R. Lomb, *Least-squares frequency analysis of unequally spaced data*, Astrophys. Space Sci. **39** (1976) 447-462."
  - "J. D. Scargle, *Studies in astronomical time series analysis. II. Statistical aspects of spectral analysis of unevenly spaced data*, Astrophys. J. **263** (1982) 835-853."
  - "M. Zechmeister and M. Kürster, *The generalised Lomb-Scargle periodogram*, Astron. Astrophys. **496** (2009) 577-584."
  - "P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272."
source: src/signal/spectral2.c
---
**Algorithm.** `builtin_lomb_scargle_periodogram` is a port of the generalised periodogram of `scipy.signal.lombscargle` (1.17). After `options_extract` (`Normalization`, `Weights`, `FloatingMean`) it ingests `t`, `y` and the angular frequencies with `sig_buf_ingest`, normalises the weights to sum 1 (`LombScarglePeriodogram::wts` for negative weights or a zero sum), and forms the weighted mean `Y` and mean square `YY`. For each frequency it accumulates the weighted sums `CC`, `CS`, `C`, `S` of `Cos[w t]`, `Sin[w t]` (centred by `C`, `S` when `FloatingMean -> True`), sets the time offset `tau = ArcTan[CC - SS, 2 CS]/2`, and in a second pass over `w t - tau` accumulates `YC`, `YS` and the shifted `CC`, `SS` (floored at `2^-53`). The fit coefficients are `a = YC/CC`, `b = YS/SS`; the output is `N/4 2 (a YC + b YS)` (`"Power"`), the same power over the weighted variance (`"Normalize"`) or the complex amplitude `(a + I b) E^(I tau)` (`"Amplitude"`).

**Data structures.** Three borrowed or ingested machine buffers and one weight array; the result is one real (or interleaved complex) vector emitted by `sig_emit_vec` in the presentation of the frequency argument.

**Complexity / limits.** Two passes of `N` cosines and sines per frequency: `O(N M)` for `N` samples and `M` frequencies, with no FFT (the samples are irregular). Machine precision only. Compiled through the `A_NDFNV` rows `aaa` and `aaak`.
