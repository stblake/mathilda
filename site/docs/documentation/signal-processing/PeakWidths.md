# PeakWidths

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PeakWidths[x, peaks]`**

gives {widths, heights, leftPositions, rightPositions} of the peaks at the given positions, measured at half their prominence (scipy.signal.peak\_widths); PeakWidths\[x, peaks, rel\] at the fraction rel.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

A 16-sample test signal

```mathematica
In[1]:= x = {0., 2., 1., 3., 0., 1., 7., 1., 0., 2., 2., 0., 4., 3.5, 5., 0.};
```

The positions of its peaks

```mathematica
In[2]:= p = First /@ SignalPeaks[x];
```

{widths, heights, left crossings, right crossings} at half the prominence

```mathematica
In[3]:= PeakWidths[x, p]
Out[3]= {{0.75, 1.25, 1.16667, 2.0, 0.5625, 2.875}, {1.5, 1.5, 3.5, 1.0, 3.75, 2.5}, {1.75, 3.25, 6.41667, 9.5, 12.9375, 12.625}, {2.5, 4.5, 7.58333, 11.5, 13.5, 15.5}}
```

The tall peak is 7/6 samples wide at height 3.5

```mathematica
In[4]:= PeakWidths[x, {7}]
Out[4]= {{1.16667}, {3.5}, {6.41667}, {7.58333}}
```

Measured at the base of the prominence instead

```mathematica
In[5]:= PeakWidths[x, {7}, 1]
Out[5]= {{4.0}, {0.0}, {5.0}, {9.0}}
```

Selecting by width, as SignalPeaks[x, Width -> 1.5] does

```mathematica
In[6]:= Pick[p, UnitStep[First[PeakWidths[x, p]] - 1.5], 1]
Out[6]= {10, 15}
```

An NDArray signal is read in place

```mathematica
In[7]:= PeakWidths[NDArray[x], {4, 7}]
Out[7]= NDArray[{{1.25, 1.16667}, {1.5, 3.5}, {3.25, 6.41667}, {4.5, 7.58333}}]
```

## Implementation notes

**Algorithm.** `builtin_peak_widths` ports `scipy.signal.peak_widths`. After `peak_positions` validates the 1-based positions (`PeakWidths::pos` otherwise), each peak's prominence and bases come from `prominence1` over the whole signal (no window). `width1` sets the level `x[p] - rel prominence` (`rel` default 0.5), walks from the peak towards each base while the signal is above the level, and interpolates linearly between the last two samples to the crossing; the width is the distance between the crossings.

**Data structures.** A `4 x m` real buffer `{widths, heights, left, right}` with the crossings shifted to 1-based positions, emitted by `sig_emit` as a packed matrix (an empty peak list gives four empty Lists).

**Complexity / limits.** `O(P L)` worst case. Matches scipy exactly. Compiled through the `A_NDFNV` rows `aa` and `aar`.

**Attributes:** `Protected`.

## References

**See also:** [SignalPeaks](../../signal-processing/SignalPeaks/), [PeakProminences](../../signal-processing/PeakProminences/), [FindPeaks](../../signal-processing/FindPeaks/)

- P. Virtanen et al., *SciPy 1.0: fundamental algorithms for scientific computing in Python*, Nature Methods **17** (2020) 261-272.
- Source: [`src/signal/peaks.c`](https://github.com/stblake/mathilda/blob/main/src/signal/peaks.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_peaks.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_peaks.c)

## Notes & additional examples

### Notes

- `scipy.signal.peak_widths` with 1-based positions: the evaluation height is `x[[p]] - rel prominence` (default `rel = 0.5`), and the left and right crossings of that level are found by linear interpolation between samples, within the peak's prominence bases.
- The result is a 4 x m real matrix; the crossings are fractional positions on the 1-based sample axis.
- The prominence is computed over the whole signal (no window). The peaks must be integer positions inside the signal (otherwise `PeakWidths::pos`).
- Machine precision; plain, packed and `NDArray` inputs agree, and `PeakWidths` compiles in `Compile[]`.
- See also: `SignalPeaks` (whose `Width` and `RelativeHeight` options use this measure), `PeakProminences`.
