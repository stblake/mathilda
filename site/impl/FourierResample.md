---
references:
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Prentice Hall, 2010), ch. 8 (the discrete Fourier transform)."
  - "M. Frigo and S. G. Johnson, *The Design and Implementation of FFTW3*, Proc. IEEE **93** (2005) 216-231."
source:
  - src/signal/resample.c
  - src/signal/sig_fft.c
---
**Algorithm.** `builtin_fourier_resample` is a port of `scipy.signal.resample(x, num)`. With `N = Min[Length[x], num]` and `nyq = N/2 + 1`, each channel is handled as follows. A **real** signal is transformed by `sig_fft_r2c` (`Length[x]/2 + 1` bins). The first `nyq` bins are copied into a zeroed spectrum of `num/2 + 1` bins. When `N` is even, its Nyquist bin is doubled (downsampling: the negative twin folds onto it) or halved (upsampling: it is split between `±N/2`). The spectrum is inverted by `sig_fft_c2r` and scaled by `num/Length[x]` and `1/num`. A **complex** signal uses `sig_fft_c2c`: it copies the positive and the negative frequencies to the two ends of the new spectrum, adds the folded `-N/2` bin when downsampling, and mirrors the halved Nyquist bin when upsampling. The rules are scipy's, so values agree.

**Data structures.** SIMD-aligned scratch from `sig_fft_alloc` for the line, its spectrum and the output. With `USE_FFTW` the transforms are FFTW plans cached by shape and alignment; without it, `sig_fft.c`'s `O(n log n)` radix-2/Bluestein fallback runs. The input is a `SigBuf` (time x channels). The output is emitted by `sig_emit` (`NDArray` in, `NDArray` out). `Compile[]` row `vi`.

**Complexity / limits.** `O(Length[x] log Length[x] + num log num)` per channel. The method assumes periodicity, so a non-periodic signal rings near its ends. Machine precision. A non-positive target length gives `::len`.
