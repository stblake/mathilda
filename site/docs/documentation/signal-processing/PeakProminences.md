# PeakProminences

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PeakProminences[x, peaks]`**

gives {prominences, leftBases, rightBases} of the peaks at the given positions (scipy.signal.peak\_prominences); PeakProminences\[x, peaks, wlen\] searches a window of wlen samples.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

A 16-sample test signal

```mathematica
In[1]:= x = {0., 2., 1., 3., 0., 1., 7., 1., 0., 2., 2., 0., 4., 3.5, 5., 0.};
```

The positions of its peaks

```mathematica
In[2]:= p = First /@ SignalPeaks[x]
Out[2]= {2, 4, 7, 10, 13, 15}
```

{prominences, left bases, right bases}, positions 1-based

```mathematica
In[3]:= PeakProminences[x, p]
Out[3]= {{1.0, 3.0, 7.0, 2.0, 0.5, 5.0}, {1, 1, 5, 9, 12, 12}, {3, 5, 9, 12, 14, 16}}
```

The peak of height 7 stands 7 above its higher base

```mathematica
In[4]:= PeakProminences[x, {7}]
Out[4]= {{7.0}, {5}, {9}}
```

A window of 3 samples stops the base search at 3.5, so the prominence drops from 5 to 1.5

```mathematica
In[5]:= {PeakProminences[x, {15}], PeakProminences[x, {15}, 3]}
Out[5]= {{{5.0}, {12}, {16}}, {{1.5}, {14}, {16}}}
```

Selecting by prominence, as SignalPeaks[x, Prominence -> 2.5] does

```mathematica
In[6]:= Pick[p, UnitStep[First[PeakProminences[x, p]] - 2.5], 1]
Out[6]= {4, 7, 15}
```

An NDArray signal is read in place

```mathematica
In[7]:= PeakProminences[NDArray[x], {4, 7}]
Out[7]= {{3.0, 7.0}, {1, 5}, {5, 9}}
```

## Implementation notes

**Algorithm.** `builtin_peak_prominences` ports `scipy.signal.peak_prominences`. `peak_positions` converts the 1-based peak positions (integers inside the signal, else `PeakProminences::pos`) to 0-based indices. For each peak `prominence1` walks left and right while the signal stays at or below the peak height, within `[peak - wlen/2, peak + wlen/2]` when a window `wlen >= 2` is given, recording the lowest sample on each side as the base; the prominence is the peak height minus the higher base.

**Data structures.** Three output arrays: the prominences as a packed real vector (`sig_emit_vec`) and the 1-based bases as packed integer vectors (`sig_emit_int_vec`), returned as a List that keeps all three buffers.

**Complexity / limits.** `O(P L)` worst case, `O(P wlen)` with a window. Matches scipy exactly. The real and integer vectors are not one tensor, so the head is in the `EXEMPT` table of `tools/compile_coverage.py`.

**Attributes:** `Protected`.

## References

**See also:** [SignalPeaks](../../signal-processing/SignalPeaks/), [PeakWidths](../../signal-processing/PeakWidths/), [FindPeaks](../../signal-processing/FindPeaks/)

- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/peaks.c`](https://github.com/stblake/mathilda/blob/main/src/signal/peaks.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_peaks.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_peaks.c)

## Notes & additional examples

### Notes

- `scipy.signal.peak_prominences` with 1-based positions: from each peak the search runs left and right until the signal rises above the peak (or the window or signal ends); the base on each side is the lowest point found, and the prominence is the peak height minus the higher of the two bases.
- `PeakProminences[x, peaks, wlen]` restricts the search to `wlen` samples centred on the peak (scipy `wlen`).
- The peaks must be integer positions inside the signal, otherwise `PeakProminences::pos` is issued and the call stays unevaluated. A position that is not a local maximum gives a prominence of 0 (scipy warns in that case).
- The answer is a list of three packed vectors (prominences real, bases integer); because the three differ in type the head is exempt from `Compile[]`.
- See also: `SignalPeaks` (whose `Prominence` and `WindowLength` options use this measure), `PeakWidths`, `FindPeaks`.
