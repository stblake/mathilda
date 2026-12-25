---
references:
  - "R. E. Crochiere and L. R. Rabiner, *Multirate Digital Signal Processing* (Prentice Hall, 1983), ch. 3 (polyphase structures)."
  - "P. P. Vaidyanathan, *Multirate Systems and Filter Banks* (Prentice Hall, 1993), ch. 4."
source: src/signal/resample.c
---
**Algorithm.** `builtin_polyphase_filter` reads `{p, q}` with `parse_pq`, which also accepts the pair as a packed int64 vector. It reads the kernel with `sig_vector_cplx` and ingests the signal as rank 1 or rank 2 (time x channels). `upfirdn_run` computes `y[j] = Sum[h[k] u[j q - k]]`, where `u` is `x` upsampled by `p`. Only the taps of one polyphase branch meet nonzero samples, so `upfirdn_real` first stores the `p` branches `g_r[m] = h[r + m p]` contiguously. For each output it advances the phase `r = (j q) mod p` and the base index `i0 = (j q) div p` incrementally, with no division per output. It then evaluates one branch-free dot product over the clamped tap range. The summation order is that of the strided textbook loop, so the values do not depend on this rewrite. Each real channel is read and written in place at stride `nch`. Complex kernels or data go through `upfirdn_cplx` on a copied line. The output length is `upfirdn_len = ((nx - 1) p + nh - 1)/q + 1`, scipy's `upfirdn`. A `keep_from`/`keep_n` window lets `RationalResample` and `Decimate` take only the outputs they need.

**Data structures.** A contiguous branch table `g` with per-branch offsets and lengths. Results are emitted by `sig_emit` in the signal's presentation (`NDArray` in, `NDArray` out). `Compile[]` rows `avk` (kernel and signal as array registers, `{p, q}` as a literal) and `kvk` (a literal kernel that is no compiled vector, such as `{0.5, 1, 0.5}`, passed as the interpreter sees it).

**Complexity / limits.** About `nh/p` multiply-adds per output, so `O(ny · nh/p)` per channel. The direct sum is used throughout; there is no FFT path. Machine precision; exact input is numericalised. A bad rate pair gives `::rate`, an empty kernel `::kern`.
