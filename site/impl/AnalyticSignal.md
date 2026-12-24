---
references:
  - "S. L. Marple, *Computing the discrete-time \"analytic\" signal via FFT*, IEEE Trans. Signal Processing **47** (1999) 2600-2603."
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010), ch. 12 (discrete Hilbert transforms)."
source:
  - src/signal/spectral_util.c
  - src/signal/sig_fft.c
---
**Algorithm.** `builtin_analytic_signal` ingests a rank-1 or rank-2 signal, rejects complex data (`::real`), and takes the transform length `N` from the optional second argument (default `Length[x]`). For each channel it copies the samples into a length-`N` buffer, zero-padded or truncated, and transforms with `sig_fft_r2c`. It writes the one-sided spectrum into a full-length complex buffer with Marple's weights: 1 at DC (and at Nyquist for even `N`), 2 for the positive frequencies, 0 for the negative ones. It inverts with `sig_fft_c2c(+1)` and scales by `1/N`. This is `scipy.signal.hilbert`'s construction, so values agree with scipy's.

**Data structures.** SIMD-aligned scratch from `sig_fft_alloc` (the real line, `N/2 + 1` bins, and the `N`-point complex buffer), reused across channels. With `USE_FFTW` the transforms are cached FFTW plans; without it, the `O(n log n)` radix-2/Bluestein fallback runs. The result is always built complex (`sig_emit(…, cplx = true)`): an `NDT_COMPLEX64` `NDArray` for an `NDArray` input, a packed List when large. `Compile[]` rows `v`, `vi` with result type `'C'`.

**Complexity / limits.** `O(N log N)` per channel. The discrete transform is circular, so the ends of a non-periodic signal carry edge effects. Machine precision; a non-positive length gives `::len`. A result small enough to be returned as a plain List carries boxed numbers, and an element whose imaginary part is exactly `0.` is boxed as a `Real`.
