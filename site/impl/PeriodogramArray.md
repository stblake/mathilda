---
references:
  - "M. S. Bartlett, *Smoothing periodograms from time series with continuous spectra*, Nature **161** (1948) 686-687."
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010)."
  - "M. Frigo and S. G. Johnson, *The Design and Implementation of FFTW3*, Proc. IEEE **93** (2005) 216-231."
source: src/signal/spectrum.c, src/signal/sig_fft.c
---
**Algorithm.** `builtin_periodogram_array` strips `FourierParameters` with `options_extract` and `parse_fp` (integers `{a, b}`, `b != 0`), reads the signal with `sig_buf_ingest` (rank 1, real or complex, non-empty), and resolves `n` (default the length) and `d` (default `n`). `window_weights` turns the fourth argument into `n` doubles: a list or `NDArray` of exactly `n` weights, a known window head evaluated by `sig_window_eval` at `-1/2 + k/(n - 1)`, or any other function applied to those points through the evaluator. For each of the `(L - n)/d + 1` complete partitions the windowed segment is transformed by `dft_b`, which runs `sig_fft_c2c` (FFTW with cached `FFTW_ESTIMATE` plans when built with `USE_FFTW`, otherwise the in-tree radix-2 + Bluestein fallback in `src/signal/sig_fft.c`) with the sign of `b` and, for `|b| > 1`, gathers bin `(|b| s) mod n`; the squared magnitudes are accumulated. The mean is finally scaled by `n^(a - 1) n / Total[w^2]`, so `{0, 1}` with no window satisfies Parseval.

**Data structures.** One interleaved `(re, im)` FFT buffer and a scratch buffer of `2n` doubles, reused across partitions, and an `n`-double accumulator. A float64 or complex128 `NDArray` is borrowed without a copy; `sig_emit_vec` builds the result in the presentation of the input (an `NDArray` for an `NDArray`, a packed List otherwise).

**Complexity / limits.** `O(S n log n)` for `S` partitions. Machine precision only; a symbolic element makes the ingest fail and the call stays unevaluated, and a partition longer than the data issues `PeriodogramArray::part`. Lowered in `Compile[]` through the `A_NDFNV` delegate rows in `src/signal/signal_compile_rows.h` (shapes `v`, `vi`, `vii`, `viik`, `viia`), which call the same builtin on the compiled buffers.
