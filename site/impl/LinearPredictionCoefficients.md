---
references:
  - "J. Makhoul, *Linear prediction: A tutorial review*, Proc. IEEE **63** (1975) 561-580."
  - "J. P. Burg, *Maximum Entropy Spectral Analysis*, PhD thesis, Stanford University (1975)."
  - "S. M. Kay, *Modern Spectral Estimation: Theory and Application* (Prentice Hall, 1988)."
source: src/signal/sysid.c, src/signal/signal_common.c, src/signal/sig_iir.c
---
**Algorithm.** `builtin_linear_prediction_coefficients` strips `Method` with `options_extract` and reads the signal through `sig_buf_ingest(..., SIG_RANK1 | SIG_NONEMPTY)`. Then, by method:

1. **Autocorrelation** (default; MATLAB `lpc`/`aryule`): `sig_autocorr` forms the unnormalised lags `0..p`. It works in cache blocks of 4096 samples with BLAS-style dot products (`sig_dot`), one pass over memory for every lag. The lags are divided by `N` (the biased estimate), and the same `levinson` routine as `LevinsonDurbin` solves them.
2. **Burg** (MATLAB `arburg`): forward and backward error vectors start as the signal, with `E = |x|^2/N`. For each order the reflection coefficient `km = -2 <eb, ef'>/(|ef'|^2 + |eb|^2)` comes from the lagged pair, and both error vectors are updated in place and shrink by one sample. `a` is updated by the Levinson step and `E` by `(1 - km^2)`.
3. **Covariance** (MATLAB `arcov`): the `(N-p) x p` data matrix `X[i,j] = x[p+i-1-j]/Sqrt[N-p]` against `d[i] = x[p+i]/Sqrt[N-p]` is solved by Householder-QR least squares (`sig_lstsq`). Then `a = {1, -sol}` and `e = |d . (X a)|`.

**Data structures.** The borrowed or ingested signal buffer, plus `p + 1` lags for the autocorrelation method, two `N`-double error vectors for Burg, or the dense row-major `(N-p) x p` matrix (and a copy for the destructive QR) for the covariance method. The result `{a, e}` is a packed vector and a machine real.

**Complexity / limits.** Autocorrelation costs `O(N p + p^2)`, Burg `O(N p)`, and covariance `O((N-p) p^2)`. The signal must be longer than `p` (than `2 p` for `"Covariance"`), else `::len`. A rank-deficient covariance system declines, and an unknown `Method` gives `::optx`. Real machine-precision signals only. The `{vector, scalar}` result is recorded as not compilable in `tools/compile_coverage.py`.
