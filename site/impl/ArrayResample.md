---
references:
  - "M. Unser, A. Aldroubi and M. Eden, *B-spline signal processing: Part I - Theory*, IEEE Trans. Signal Processing **41** (1993) 821-833; *Part II - Efficient design and applications*, ibid. 834-848."
  - "M. Unser, *Splines: a perfect fit for signal and image processing*, IEEE Signal Processing Magazine **16**(6) (1999) 22-38."
source: src/signal/arrayresample.c
---
**Algorithm.** `builtin_array_resample` reads `Resampling`, `Padding` (via `sig_pad_parse`; `None` and complex constants are rejected), `Antialiasing` (only `False`) and `DataRange` (only `Automatic`). `parse_len` turns each level's `n` or `Scaled[s]` into a length (`llround((N - 1) s) + 1`, at least 2). The array is resampled one level at a time by `resample_line`, at corner-aligned positions `t = k (N - 1)/(n - 1)`; the last output is pinned to `N - 1`.

- **Linear / Nearest** — the bracketing pair `floor(t)`, `floor(t) + 1`. Linear interpolates; Nearest takes the closer sample and averages at an exact tie.
- **Quadratic / Cubic** — the line is extended to `K = N + 2·AR_EXT` (40 samples a side) by the padding rule. `bspline_coeffs` then runs Unser's interpolating prefilter: gain 6 (cubic) or 8 (quadratic), and one causal and one anticausal first-order recursion with pole `√3 - 2` or `√8 - 3`, mirror-started at the far ends of the extension. The output sums `deg + 1` B-spline basis values (`bspline`) times the coefficients around `t + AR_EXT`. The far-end boundary reaches the data only through `|z|^40`, about `10^-23` for the cubic pole.

**Data structures.** Each level reads the current buffer and writes a fresh one of the new shape. Complex data is two interleaved real lines (stride `2·inner`). One scratch line of `N + 80` doubles holds the spline coefficients. The ingest accepts any rank; exact data is numericalised under every method. The result is emitted by `sig_emit` (`NDArray` in, `NDArray` out). `Compile[]` rows `vi`, `vik`, `vk`, `vkk`.

**Complexity / limits.** Linear and nearest cost `O(n)` per output line. The splines add `O(N + 80)` for the prefilter and `deg + 1` terms per output. The total is the sum over levels of (number of lines x line cost). Every input and output length must be at least 2 (`::dims`). There is no antialiasing, so downsampling by a large factor aliases.
