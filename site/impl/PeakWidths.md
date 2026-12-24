---
references:
  - "P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272."
source: src/signal/peaks.c
---
**Algorithm.** `builtin_peak_widths` ports `scipy.signal.peak_widths`. After `peak_positions` validates the 1-based positions (`PeakWidths::pos` otherwise), each peak's prominence and bases come from `prominence1` over the whole signal (no window). `width1` sets the level `x[p] - rel prominence` (`rel` default 0.5), walks from the peak towards each base while the signal is above the level, and interpolates linearly between the last two samples to the crossing; the width is the distance between the crossings.

**Data structures.** A `4 x m` real buffer `{widths, heights, left, right}` with the crossings shifted to 1-based positions, emitted by `sig_emit` as a packed matrix (an empty peak list gives four empty Lists).

**Complexity / limits.** `O(P L)` worst case. Matches scipy exactly. Compiled through the `A_NDFNV` rows `aa` and `aar`.
