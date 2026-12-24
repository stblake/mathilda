---
references:
  - "J. S. Lim, *Two-Dimensional Signal and Image Processing* (Prentice Hall, 1990), §9.2 (adaptive Wiener filtering from local statistics)."
  - "J.-S. Lee, *Digital image enhancement and noise filtering by use of local statistics*, IEEE Trans. Pattern Anal. Mach. Intell. **2** (1980) 165-168."
source: src/signal/windowfilter.c
---
**Algorithm.** `builtin_wiener_filter` declines non-array arguments (images are not handled here) and ingests a real array of any rank. `parse_radius` reads one radius for every level or a list with one per level. Two copies of the data, `x` and `x^2`, are passed to `box_sum_nd` with `fixed = true`. That routine forms separable box sums one axis at a time, clamping indices to the array (a replicated border), so every window holds `Π(2 r_i + 1)` values. Dividing by that count gives the local mean `mu` and the local second moment. The local variance `s2 = E[x^2] - mu^2` is clamped at 0. The noise power `nu` is the given third argument, or else the mean of `s2` over the whole array. Each output is `mu + (s2 - nu)/s2 (x - mu)` where `s2 > nu`, and `mu` otherwise. This is the local-statistics estimator of scipy's `wiener` and MATLAB's `wiener2`, except for the border.

**Data structures.** Three `total`-length double buffers (`mu`, the variance, the output) and one scratch line inside `box_sum_nd`. The result is emitted by `sig_emit` in the input's presentation. `Compile[]` rows `vi`, `vir`, with real or integer data.

**Complexity / limits.** `box_sum_nd` sums each window directly, axis by axis: `O(total · Σ (2 r_i + 1))`. Real data only; an invalid radius gives `::bdrad`, a negative noise power `::noise`. Because the border is replicated, edge values differ from scipy's zero-padded ones. The default `nu` therefore differs too, since it averages over every window.
