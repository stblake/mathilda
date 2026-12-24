---
references:
  - "L. R. Rabiner, R. W. Schafer and C. M. Rader, *The chirp z-transform algorithm*, IEEE Trans. Audio Electroacoust. **17** (1969) 86-92."
  - "L. I. Bluestein, *A linear filtering approach to the computation of discrete Fourier transform*, IEEE Trans. Audio Electroacoust. **18** (1970) 451-455."
source:
  - src/signal/spectral_util.c
  - src/signal/sig_fft.c
---
**Algorithm.** `builtin_chirp_z_transform` ingests the signal as interleaved complex (`SIG_FORCE_CPLX`), rank 1 or rank 2 (time x channels). It reads `m` (default `Length[x]`), and `w` and `a` through `cplx_arg`, which accepts any real or complex number; both must be nonzero (`::zero`). It then follows `scipy.signal.CZT`. The FFT length is `nfft = sig_fft_good_size(n + m - 1)`, the smallest 2/3/5/7-smooth length. The chirp `wk2[k] = w^(k^2/2)` is tabulated for `k = -(n-1) … Max[m, n] - 1`. For the default `w = Exp[-2πI/m]`, `k^2` is reduced modulo `2m` in exact 64-bit arithmetic before the angle `-π (k^2 mod 2m)/m` is formed, which keeps large indices accurate, as scipy does. Otherwise `cpow_real` evaluates `exp(p log w)`, numpy's complex power. The kernel `F = fft(1/wk2[-(n-1) … m-1])` is transformed once. Each channel computes `x·a^-k·wk2`, transforms it, multiplies by `F`, inverts, takes the slice `[n-1, n+m-1)` and multiplies by `wk2[0 … m-1]`.

**Data structures.** The chirp table, the premultiplier `awk2`, the transformed kernel `F` and one `nfft` work buffer (all interleaved complex, from `sig_fft_alloc`), shared by every channel. With `USE_FFTW` the transforms are cached FFTW plans; without it, the radix-2/Bluestein fallback runs. The result is built complex (`sig_emit(…, cplx = true)`). `Compile[]` rows `v`, `vi`, `vik`, `vikk` with result type `'C'`.

**Complexity / limits.** `O(nfft log nfft)` per channel, plus `O(n + m)` for the tables: the same order as an FFT for any `m` and any spiral. Machine precision. With `|w| != 1` the chirp grows or decays like `|w|^(k^2/2)`, so long transforms off the unit circle lose accuracy, as with scipy. A result small enough to be returned as a plain List has boxed elements, and one whose imaginary part is exactly `0.` comes back as a `Real`.
