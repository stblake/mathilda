---
references:
  - "J. B. Allen and L. R. Rabiner, *A unified approach to short-time Fourier analysis and synthesis*, Proc. IEEE **65** (1977) 1558-1564."
  - "A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010)."
source: src/signal/stft.c, src/signal/sig_fft.c
---
**Algorithm.** `builtin_inverse_short_time_fourier` reads `"Data"`, `"PartitionSize"` and `"PartitionOffset"` from the object (`stfd_get`, a `Lookup` on the Association), ingests the data as a rank-2 complex buffer, and for each row applies the inverse of the `{1, -1}` transform (`sig_fft_c2c` with sign `+1`, divided by `n`), adding it into an accumulator at offset `q d`. The output has `(rows - 1) d + n` samples. There is no division by the overlapped window (scipy's `istft` divides by the summed squared window). If every imaginary part is within `1000 eps max(1, max|re|)`, the real parts are returned.

**Data structures.** One accumulator of `2((rows - 1) d + n)` doubles and one reused row buffer; the packed data matrix is read in place through the nested-packing path; the result is a packed real or complex vector.

**Complexity / limits.** `O(rows n log n)`. An argument that is not a `ShortTimeFourierData` object with those keys leaves the call unevaluated. It takes an object, so it does not lower in `Compile[]`.
