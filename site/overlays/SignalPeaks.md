### Worked examples

```mathematica
In[1]:= x = {0., 2., 1., 3., 0., 1., 7., 1., 0., 2., 2., 0., 4., 3.5, 5., 0.};  (* a 16-sample test signal *)
```

```mathematica
In[1]:= SignalPeaks[x]  (* every interior local maximum as {position, value}; the plateau at 10-11 reports its left-middle sample *)
```

```mathematica
In[1]:= SignalPeaks[x, Height -> 3]  (* peaks at least 3 high *)
```

```mathematica
In[1]:= SignalPeaks[x, Height -> {2, 4}]  (* a {min, max} range: heights from 2 to 4 *)
```

```mathematica
In[1]:= SignalPeaks[x, Threshold -> 1.5]  (* peaks rising at least 1.5 above both neighbours *)
```

```mathematica
In[1]:= SignalPeaks[x, Distance -> 4]  (* peaks at least 4 samples apart, the taller winning *)
```

```mathematica
In[1]:= SignalPeaks[x, Prominence -> 2.5]  (* peaks standing at least 2.5 above the higher of their two bases *)
```

```mathematica
In[1]:= SignalPeaks[x, Prominence -> 1, WindowLength -> 3]  (* prominence searched only within a 3-sample window *)
```

```mathematica
In[1]:= SignalPeaks[x, Width -> 1.5]  (* peaks at least 1.5 samples wide at half prominence *)
```

```mathematica
In[1]:= SignalPeaks[x, Width -> {None, 1.2}, RelativeHeight -> 1]  (* widths measured at the full prominence, at most 1.2 *)
```

```mathematica
In[1]:= SignalPeaks[x, PlateauSize -> 2]  (* flat tops of at least 2 samples *)
```

```mathematica
In[1]:= SignalPeaks[x, Height -> 2, Distance -> 3, Prominence -> 1]  (* conditions combine, applied in scipy's order *)
```

### Notes

- `SignalPeaks` is `scipy.signal.find_peaks` and matches it exactly, with 1-based positions. It finds the interior local maxima (the first and last samples are never peaks; a plateau reports `Floor[(left + right)/2]`) and filters them in scipy's order: `PlateauSize`, `Height`, `Threshold`, `Distance`, `Prominence`, `Width`.
- Each of `Height`, `Threshold`, `Prominence`, `Width` and `PlateauSize` takes a minimum or `{min, max}`, with `None` for an open end. `Distance` keeps the tallest peak and removes its neighbours closer than `Distance` samples. `WindowLength` limits the prominence search (scipy `wlen`); `RelativeHeight` (default 0.5) is the fraction of the prominence at which `Width` is measured (scipy `rel_height`).
- It answers only the `{{position, value}, ...}` pairs; for the properties scipy returns alongside, pass the positions to `PeakProminences` and `PeakWidths`.
- `SignalPeaks` is a different algorithm from **`FindPeaks`/`PeakDetect`**, the scale-space peak finder that blurs the data with a Gaussian and takes a scale `sigma`, a sharpness and a value, and that counts the ends.
- Machine precision; plain, packed and `NDArray` inputs agree. The pairs mix integer positions with real values, so the head is exempt from `Compile[]`. An invalid option setting issues `SignalPeaks::optx`.
