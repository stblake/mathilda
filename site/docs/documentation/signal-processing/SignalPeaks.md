# SignalPeaks

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SignalPeaks[x]`**

gives {{position, value}, ...} for the interior local maxima of x, a plateau at its middle sample (scipy.signal.find\_peaks). Options Height, Threshold, Distance, Prominence, Width, PlateauSize (each a minimum or {min, max}), WindowLength (for prominences) and RelativeHeight (the level of a width, 0.5). PeakProminences and PeakWidths measure given peaks; FindPeaks is the scale-space peak finder.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

A 16-sample test signal

```mathematica
In[1]:= x = {0., 2., 1., 3., 0., 1., 7., 1., 0., 2., 2., 0., 4., 3.5, 5., 0.};
```

Every interior local maximum as {position, value}; the plateau at 10-11 reports its left-middle sample

```mathematica
In[2]:= SignalPeaks[x]
Out[2]= {{2, 2.0}, {4, 3.0}, {7, 7.0}, {10, 2.0}, {13, 4.0}, {15, 5.0}}
```

Peaks at least 3 high

```mathematica
In[3]:= SignalPeaks[x, Height -> 3]
Out[3]= {{4, 3.0}, {7, 7.0}, {13, 4.0}, {15, 5.0}}
```

A {min, max} range: heights from 2 to 4

```mathematica
In[4]:= SignalPeaks[x, Height -> {2, 4}]
Out[4]= {{2, 2.0}, {4, 3.0}, {10, 2.0}, {13, 4.0}}
```

Peaks rising at least 1.5 above both neighbours

```mathematica
In[5]:= SignalPeaks[x, Threshold -> 1.5]
Out[5]= {{4, 3.0}, {7, 7.0}, {15, 5.0}}
```

Peaks at least 4 samples apart, the taller winning

```mathematica
In[6]:= SignalPeaks[x, Distance -> 4]
Out[6]= {{2, 2.0}, {7, 7.0}, {15, 5.0}}
```

Peaks standing at least 2.5 above the higher of their two bases

```mathematica
In[7]:= SignalPeaks[x, Prominence -> 2.5]
Out[7]= {{4, 3.0}, {7, 7.0}, {15, 5.0}}
```

Prominence searched only within a 3-sample window

```mathematica
In[8]:= SignalPeaks[x, Prominence -> 1, WindowLength -> 3]
Out[8]= {{2, 2.0}, {4, 3.0}, {7, 7.0}, {15, 5.0}}
```

Peaks at least 1.5 samples wide at half prominence

```mathematica
In[9]:= SignalPeaks[x, Width -> 1.5]
Out[9]= {{10, 2.0}, {15, 5.0}}
```

Widths measured at the full prominence, at most 1.2

```mathematica
In[10]:= SignalPeaks[x, Width -> {None, 1.2}, RelativeHeight -> 1]
Out[10]= {{13, 4.0}}
```

Flat tops of at least 2 samples

```mathematica
In[11]:= SignalPeaks[x, PlateauSize -> 2]
Out[11]= {{10, 2.0}}
```

Conditions combine, applied in scipy's order

```mathematica
In[12]:= SignalPeaks[x, Height -> 2, Distance -> 3, Prominence -> 1]
Out[12]= {{4, 3.0}, {7, 7.0}, {10, 2.0}, {15, 5.0}}
```

## Implementation notes

**Algorithm.** `builtin_signal_peaks` ports `scipy.signal.find_peaks`. `scipy_maxima` (scipy's `_local_maxima_1d`) scans for interior local maxima, a plateau recorded by its edges and middle `Floor[(left + right)/2]`. The options are parsed by `range_opt` (a minimum or `{min, max}`, `None` open) and filtered in scipy's order, compacting after each stage: `PlateauSize`, `Height`, `Threshold` (the rise over both neighbours), `Distance` (peaks visited from the tallest down, in a stable bottom-up merge sort by height, `height_sort_stable`, each removing the kept-flag of neighbours closer than `Ceiling[Distance]`), then `Prominence` and `Width`, both from `prominence1` (scipy `_peak_prominences`, optionally windowed by `WindowLength`) and `width1` (scipy `_peak_widths` at `RelativeHeight`, default 0.5). Positions are reported 1-based beside the data value.

**Data structures.** Parallel `int64` arrays of peak middles and plateau edges with a keep mask, compacted in place; the `{{position, value}, ...}` pairs share one `List` head node and are stamped with `eval_stamp_list_literal` so the evaluator does not re-walk them (that walk once dominated on `10^6` samples).

**Complexity / limits.** `O(L)` for the maxima, `O(P log P)` for the distance sort, and `O(P L)` worst case for prominences (usually far less). Matches scipy exactly. The pairs mix integers with reals, so the head is in the `EXEMPT` table of `tools/compile_coverage.py`; an invalid option issues `SignalPeaks::optx`.

**Attributes:** `Protected`.

## References

**See also:** [PeakProminences](../../signal-processing/PeakProminences/), [PeakWidths](../../signal-processing/PeakWidths/), [FindPeaks](../../signal-processing/FindPeaks/)

- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/peaks.c`](https://github.com/stblake/mathilda/blob/main/src/signal/peaks.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_peaks.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_peaks.c)

## Notes & additional examples

### Notes

- `SignalPeaks` is `scipy.signal.find_peaks` and matches it exactly, with 1-based positions. It finds the interior local maxima (the first and last samples are never peaks; a plateau reports `Floor[(left + right)/2]`) and filters them in scipy's order: `PlateauSize`, `Height`, `Threshold`, `Distance`, `Prominence`, `Width`.
- Each of `Height`, `Threshold`, `Prominence`, `Width` and `PlateauSize` takes a minimum or `{min, max}`, with `None` for an open end. `Distance` keeps the tallest peak and removes its neighbours closer than `Distance` samples. `WindowLength` limits the prominence search (scipy `wlen`); `RelativeHeight` (default 0.5) is the fraction of the prominence at which `Width` is measured (scipy `rel_height`).
- It answers only the `{{position, value}, ...}` pairs; for the properties scipy returns alongside, pass the positions to `PeakProminences` and `PeakWidths`.
- `SignalPeaks` is a different algorithm from **`FindPeaks`/`PeakDetect`**, the scale-space peak finder that blurs the data with a Gaussian and takes a scale `sigma`, a sharpness and a value, and that counts the ends.
- Machine precision; plain, packed and `NDArray` inputs agree. The pairs mix integer positions with real values, so the head is exempt from `Compile[]`. An invalid option setting issues `SignalPeaks::optx`.
