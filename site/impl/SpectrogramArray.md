---
references:
  - "J. B. Allen and L. R. Rabiner, *A unified approach to short-time Fourier analysis and synthesis*, Proc. IEEE **65** (1977) 1558-1564."
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010)."
  - "M. Frigo and S. G. Johnson, *The Design and Implementation of FFTW3*, Proc. IEEE **93** (2005) 216-231."
source: src/signal/spectrum.c, src/signal/sig_fft.c
---
**Algorithm.** `builtin_spectrogram_array` parses `FourierParameters` (default `{1, -1}`), ingests the signal with `sig_buf_ingest`, and computes the defaults `n = 2^round_even(Log2[L]/2 + 1)` and `d = round_even(n/3)` (`round_even` rounds half to even). The window comes from the same `window_weights` helper as `PeriodogramArray`. There are `Ceiling[L/d]` rows; row `r` copies samples `r d .. r d + n - 1`, clamping an index past the end to the final sample, multiplies by the window, transforms with `dft_b` (`sig_fft_c2c` (FFTW with cached `FFTW_ESTIMATE` plans when built with `USE_FFTW`, otherwise the in-tree radix-2 + Bluestein fallback in `src/signal/sig_fft.c`), gathered for `|b| > 1`) and scales by `n^(-(1 - a)/2)`.

**Data structures.** A `rows x n` interleaved complex output buffer filled row by row from one reused `2n`-double FFT buffer; `sig_emit` returns it as a packed complex matrix, or an `NDArray` when the signal was one. The element type is always complex, independent of the data.

**Complexity / limits.** `O(rows n log n)`, about `O((L/d) n log n)`. Machine precision only. Lowered in `Compile[]` via the `A_NDFNV` rows of `signal_compile_rows.h` (result type `'C'`, rank 2). `ShortTimeFourier` obtains its data by evaluating this head on the same arguments.
