---
references:
  - "P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272."
source: src/signal/peaks.c
---
**Algorithm.** `builtin_signal_peaks` ports `scipy.signal.find_peaks`. `scipy_maxima` (scipy's `_local_maxima_1d`) scans for interior local maxima, a plateau recorded by its edges and middle `Floor[(left + right)/2]`. The options are parsed by `range_opt` (a minimum or `{min, max}`, `None` open) and filtered in scipy's order, compacting after each stage: `PlateauSize`, `Height`, `Threshold` (the rise over both neighbours), `Distance` (peaks visited from the tallest down, in a stable bottom-up merge sort by height, `height_sort_stable`, each removing the kept-flag of neighbours closer than `Ceiling[Distance]`), then `Prominence` and `Width`, both from `prominence1` (scipy `_peak_prominences`, optionally windowed by `WindowLength`) and `width1` (scipy `_peak_widths` at `RelativeHeight`, default 0.5). Positions are reported 1-based beside the data value.

**Data structures.** Parallel `int64` arrays of peak middles and plateau edges with a keep mask, compacted in place; the `{{position, value}, ...}` pairs share one `List` head node and are stamped with `eval_stamp_list_literal` so the evaluator does not re-walk them (that walk once dominated on `10^6` samples).

**Complexity / limits.** `O(L)` for the maxima, `O(P log P)` for the distance sort, and `O(P L)` worst case for prominences (usually far less). Matches scipy exactly. The pairs mix integers with reals, so the head is in the `EXEMPT` table of `tools/compile_coverage.py`; an invalid option issues `SignalPeaks::optx`.
