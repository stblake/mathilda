---
references:
  - "G. E. P. Box, G. M. Jenkins, G. C. Reinsel and G. M. Ljung, *Time Series Analysis: Forecasting and Control*, 5th ed. (Wiley, 2015), §2.1 (the sample autocovariance and autocorrelation functions)."
  - "D. B. Percival and A. T. Walden, *Spectral Analysis for Physical Applications* (Cambridge University Press, 1993), §6.3 (the biased autocovariance estimator and its computation by FFT)."
source:
  - src/signal/corrfn.c
  - src/signal/signal_common.c
  - src/signal/sig_fft.c
---
**Algorithm.** `builtin_correlation_function` calls the shared `corr_impl` with kind `CF_CORR`: the mean is subtracted as for `CovarianceFunction`, and each lag is divided by `acov[0]`. `parse_lags` turns the lag spec (`h`, `{hmax}`, `{hmin, hmax}` or `{hmin, hmax, dh}`) into a list, remembering whether it was a single lag. The data is ingested as a real vector and copied into a (centred, where the kind requires) buffer `d`. Only lags `0 … hmax` are computed, with `hmax` the largest `|lag|` capped at `n - 1`: a negative lag reads its positive twin, and a lag of `n` or more reads 0. The routine then chooses by cost. With fewer than 32 lags, or when `(hmax + 1) n` is below a weighted FFT cost, it uses direct inner products: `sig_autocorr` blocks the samples in 4096-element tiles so each tile is reused for every lag, and sums with the four-accumulator `sig_dot`. Otherwise it takes the Wiener–Khinchin route: zero-pad to `sig_fft_good_size(2n - 1)` (which avoids circular wrap-around), `sig_fft_r2c`, form `|X|^2`, `sig_fft_c2r`, and scale by `1/(nfft · n)`. Both routes divide by `n`, the biased estimator. Constant data (`acov[0] == 0`) gives `::const` and the call stays unevaluated.

**Data structures.** The centred copy `d`, an `acov` array of `hmax + 1` doubles, and FFT scratch from `sig_fft_alloc` on the transform route. A single lag returns one `Real`; a lag list goes through `sig_emit_vec` in the data's presentation (`NDArray` in, `NDArray` out). `Compile[]` row `ak` (result type `'R'`, rank 1) covers the lag-list form only, since a scalar answer is not an array.

**Complexity / limits.** `O(n · hmax)` direct, or `O(n log n)` by FFT, whichever is predicted cheaper. Real vectors in machine precision only. A complex or symbolic element leaves the call unevaluated, and a malformed lag spec gives `::lag`. Only the data forms are implemented; the random-process forms are not.
