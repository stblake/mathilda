---
references:
  - "A. Savitzky and M. J. E. Golay, *Smoothing and differentiation of data by simplified least squares procedures*, Anal. Chem. **36** (1964) 1627-1639."
  - "G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed. (Johns Hopkins University Press, 2013), §5.2 (Householder QR)."
source: src/signal/savgol.c
---
**Algorithm.** `builtin_savitzky_golay_filter` reads `x, r, n(, d)`, `Padding` and `SamplingPeriod`, and requires `0 <= d <= n < 2r + 1` (`::deg`). The centre kernel comes from `sg_kernel(r, n, d, 0)`, shared with `SavitzkyGolayMatrix`: one Householder QR of the window's Vandermonde matrix. With `Padding -> Automatic` (scipy `mode='interp'`), `2r` more kernels are built with the same routine evaluated off-centre. Positions `p - r` give the first `r` outputs from the first window, and positions `p + 1` give the last `r` outputs from the last window. These reproduce scipy's fit of a polynomial to each end window. The interior is a direct correlation with the centre kernel, in tap order and without bounds checks. With a padding rule instead (`"Reflected"`, `"Fixed"`, `"Periodic"` or a constant: scipy's `'mirror'`, `'nearest'`, `'wrap'`, `'constant'`), out-of-range taps read the extended signal through `sig_pad_index`. Every output is multiplied by `1/h^d` (`SamplingPeriod -> h`, scipy's `delta`).

**Data structures.** The centre kernel (`W` doubles), the `2r x W` table of end kernels, and an `N x nch` output written channel by channel at stride `nch` (time x channels). The result is emitted by `sig_emit` in the input's presentation. `Compile[]` rows `vii`, `viii`, `viik`, `viiik`.

**Complexity / limits.** `O(N W)` per channel for the filter, plus `O(r W k^2)` once for the end kernels (`W = 2r + 1`, `k = n + 1`). There is no FFT path. The default mode needs at least `2r + 1` samples (`::len`). Real data only; `Padding -> None` and `"Reversed"` are rejected (`::optx`).
