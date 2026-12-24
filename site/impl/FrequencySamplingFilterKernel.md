---
references:
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), ch. 7 (FIR filter design)."
  - "T. W. Parks and C. S. Burrus, *Digital Filter Design* (Wiley, 1987)."
source: src/signal/firdesign.c, src/signal/sig_fft.c
---
**Algorithm.** `builtin_frequency_sampling_filter_kernel` is a port of scipy's `firwin2`. The `{{f...}, {g...}}` pair is read with `sig_list_view` and `sig_vector_real`, and the frequencies are divided by `Pi`. They must start at 0, end at Nyquist (within `1e-12`), and be non-decreasing, with neither end repeated. An even `n` with nonzero gain at Nyquist gives `::nyq`. A repeated interior frequency marks a step, and the two copies are nudged apart by one machine epsilon as scipy does. The gain is then linearly interpolated (the `np.interp` rule) onto `nfreqs = 2^Ceiling[Log2[n]] + 1` equispaced points from 0 to Nyquist, and each sample is multiplied by the linear-phase factor `Exp[-I (n-1)/2 Pi x]`. `sig_fft_c2r` inverts it to a real sequence of length `2 (nfreqs - 1)`. The first `n` samples, divided by that length, are multiplied by the window from `WindowSequence[w, n, "Symmetric"]` (default `"Hamming"`, 0.54/0.46; `None` gives all ones).

**Data structures.** An SIMD-aligned interleaved complex half-spectrum of `nfreqs` bins (`sig_fft_alloc`), a real output buffer of `2 (nfreqs - 1)` doubles, and `n`-double window and kernel buffers. The result is a packed machine-real list.

**Complexity / limits.** `O(nfreqs * k)` for the interpolation (a linear scan per point over the `k` breakpoints) and `O(n log n)` for the inverse real FFT, on FFTW when built with it and the in-tree radix-2 fallback otherwise. Machine precision only. A malformed specification gives `::spec`. It has no data surface, so no packed or `Compile[]` path.
