### Worked examples

```mathematica
In[1]:= PeriodogramArray[{1, 2, 3, 4}]  (* the squared magnitude of the unitary transform; bin 1 is zero frequency *)
```

```mathematica
In[1]:= Total[PeriodogramArray[{1, 2, 3, 4}]] == Total[{1, 2, 3, 4}^2]  (* with the default FourierParameters -> {0, 1} the periodogram sums to the signal energy (Parseval) *)
```

```mathematica
In[1]:= x = N[Table[Sin[2 Pi 2 k/16] + Sin[2 Pi 5 k/16]/2, {k, 0, 15}]];  (* two tones, at 2 and 5 cycles per 16 samples *)
```

```mathematica
In[1]:= Round[PeriodogramArray[x], 0.001]  (* the power appears at bins 3 and 6 and their mirror images 12 and 15 *)
```

```mathematica
In[1]:= PeriodogramArray[{1., 2., 3., 4., 3., 2.}, 4, 2]  (* the mean over the partitions of length 4 with offset 2 *)
```

```mathematica
In[1]:= PeriodogramArray[{1, 2, 3, 4, 5, 6}, 4, 2, {1., .5, .5, 1.}]  (* a list of weights windows each partition; the result is rescaled by n/Total[w^2] *)
```

```mathematica
In[1]:= Round[PeriodogramArray[x, 8, 4, HannWindow], 0.001]  (* a window function is sampled at -1/2 + k/(n - 1) *)
```

```mathematica
In[1]:= PeriodogramArray[{1, 2, 3, 4}, FourierParameters -> {1, -1}]  (* the unnormalised signal-processing convention *)
```

```mathematica
In[1]:= PeriodogramArray[NDArray[{1., 2., 3., 4.}]]  (* an NDArray argument gives an NDArray result *)
```

### Notes

- `PeriodogramArray[x, n, d, w]` is the mean over `Partition[x, n, d]` (incomplete partitions dropped) of `Abs[Fourier[w seg, FourierParameters -> {a, b}]]^2 n/Total[w^2]`; the defaults are `n = Length[x]`, `d = n`, no window and `FourierParameters -> {0, 1}`.
- Positions are FFT bins: position `k` is the frequency `(k - 1)/n` cycles per sample, and the upper half mirrors the lower half for real data. For a frequency axis, scipy-style scaling and a one-sided spectrum use `WelchSpectrum` (`SegmentLength -> All, Window -> "Boxcar"` is `scipy.signal.periodogram`).
- Bartlett's method is the rectangular-window, `d = n` case; overlapping windowed partitions give Welch's method without detrending.
- Machine precision only: exact input is numericalised; a symbolic element, or a partition longer than the data (`PeriodogramArray::part`), leaves the call unevaluated.
- Plain, packed and `NDArray` inputs give the same bits; the head compiles in `Compile[]` (all four argument shapes, a window list or a literal window head).
- See also: `SpectrogramArray`, `WelchSpectrum`, `MultitaperSpectrum`, `CepstrumArray`.
