---
references:
  - "P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272."
source: src/signal/peaks.c
---
**Algorithm.** `builtin_peak_prominences` ports `scipy.signal.peak_prominences`. `peak_positions` converts the 1-based peak positions (integers inside the signal, else `PeakProminences::pos`) to 0-based indices. For each peak `prominence1` walks left and right while the signal stays at or below the peak height, within `[peak - wlen/2, peak + wlen/2]` when a window `wlen >= 2` is given, recording the lowest sample on each side as the base; the prominence is the peak height minus the higher base.

**Data structures.** Three output arrays: the prominences as a packed real vector (`sig_emit_vec`) and the 1-based bases as packed integer vectors (`sig_emit_int_vec`), returned as a List that keeps all three buffers.

**Complexity / limits.** `O(P L)` worst case, `O(P wlen)` with a window. Matches scipy exactly. The real and integer vectors are not one tensor, so the head is in the `EXEMPT` table of `tools/compile_coverage.py`.
