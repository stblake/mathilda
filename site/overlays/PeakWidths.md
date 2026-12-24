### Worked examples

```mathematica
In[1]:= x = {0., 2., 1., 3., 0., 1., 7., 1., 0., 2., 2., 0., 4., 3.5, 5., 0.};  (* a 16-sample test signal *)
```

```mathematica
In[1]:= p = First /@ SignalPeaks[x];  (* the positions of its peaks *)
```

```mathematica
In[1]:= PeakWidths[x, p]  (* {widths, heights, left crossings, right crossings} at half the prominence *)
```

```mathematica
In[1]:= PeakWidths[x, {7}]  (* the tall peak is 7/6 samples wide at height 3.5 *)
```

```mathematica
In[1]:= PeakWidths[x, {7}, 1]  (* measured at the base of the prominence instead *)
```

```mathematica
In[1]:= Pick[p, UnitStep[First[PeakWidths[x, p]] - 1.5], 1]  (* selecting by width, as SignalPeaks[x, Width -> 1.5] does *)
```

```mathematica
In[1]:= PeakWidths[NDArray[x], {4, 7}]  (* an NDArray signal is read in place *)
```

### Notes

- `scipy.signal.peak_widths` with 1-based positions: the evaluation height is `x[[p]] - rel prominence` (default `rel = 0.5`), and the left and right crossings of that level are found by linear interpolation between samples, within the peak's prominence bases.
- The result is a 4 x m real matrix; the crossings are fractional positions on the 1-based sample axis.
- The prominence is computed over the whole signal (no window). The peaks must be integer positions inside the signal (otherwise `PeakWidths::pos`).
- Machine precision; plain, packed and `NDArray` inputs agree, and `PeakWidths` compiles in `Compile[]`.
- See also: `SignalPeaks` (whose `Width` and `RelativeHeight` options use this measure), `PeakProminences`.
