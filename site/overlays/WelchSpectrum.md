### Worked examples

```mathematica
In[1]:= WelchSpectrum[{1., 2., 3., 4., 3., 2., 1., 0.}, SegmentLength -> 4]  (* {frequencies, density}: Hann-windowed segments of 4 with half overlap, mean removed *)
```

```mathematica
In[1]:= WelchSpectrum[{1., 2., 3., 4., 3., 2., 1., 0.}, SegmentLength -> All, Window -> "Boxcar"]  (* one rectangular segment is scipy.signal.periodogram *)
```

```mathematica
In[1]:= Round[WelchSpectrum[{1., 2., 3., 4., 3., 2., 1., 0.}, SegmentLength -> 4, Scaling -> "Spectrum"], 0.0001]  (* the power spectrum (squared amplitude per bin) instead of a density *)
```

```mathematica
In[1]:= x = N[Table[Sin[2 Pi 0.125 k] + 0.5 Cos[2 Pi 0.3 k], {k, 0, 1023}]];  (* two tones, at 0.125 and 0.3 cycles per sample *)
```

```mathematica
In[1]:= {f, p} = WelchSpectrum[x]; f[[Ordering[p, -1]]]  (* the default 256-sample segments locate the strongest tone *)
```

```mathematica
In[1]:= Round[Total[p] (f[[2]] - f[[1]]), 0.001]  (* integrating the density over frequency recovers the variance 1/2 + 1/8 *)
```

```mathematica
In[1]:= Take[First[WelchSpectrum[x, SamplingFrequency -> 1000]], 4]  (* with a sampling frequency the axis is in hertz *)
```

```mathematica
In[1]:= Dimensions[WelchSpectrum[x, SegmentLength -> 128, Overlap -> 96, FFTLength -> 256]]  (* shorter, more overlapped segments zero-padded to 256 points *)
```

```mathematica
In[1]:= WelchSpectrum[{1., 2. I, 3., 4.}, SegmentLength -> 4, Detrend -> None]  (* complex data gives a two-sided spectrum in fftfreq order *)
```

```mathematica
In[1]:= Head[WelchSpectrum[NDArray[x]]]  (* an NDArray signal gives an NDArray {f, P} *)
```

```mathematica
In[1]:= cf = Compile[{{v, _Real, 1}}, WelchSpectrum[v, SegmentLength -> 64]]; cf[x] == WelchSpectrum[x, SegmentLength -> 64]  (* the head compiles, with the same answer *)
```

### Notes

- This is `scipy.signal.welch` (MATLAB `pwelch`) with scipy's defaults and scaling, matching it to about 1e-12: `Window -> "Hann"` (periodic), `SegmentLength -> Automatic` (256, or the whole signal when shorter), `Overlap` half a segment, `FFTLength` the segment length, `Detrend -> "Constant"`, `Scaling -> "Density"`, `OneSided` for real data, `Average -> "Mean"`.
- `Window` takes any `WindowSequence` specification (`"Hamming"`, `{"Kaiser", 8}`, `{"DPSS", 3}`, ...). `Detrend` is `"Constant"`, `"Linear"` or `None`. `Average -> "Median"` divides the median by scipy's bias factor, so for a steady tone it exceeds the mean.
- The result is a 2 x m real matrix `{f, P}`: `f` runs from 0 to `fs/2` (one-sided) and `P` is the density per hertz, doubled except at 0 and Nyquist. An invalid option setting issues `WelchSpectrum::optx` and leaves the call unevaluated.
- Plain, packed and `NDArray` signals give the same bits; `WelchSpectrum` compiles in `Compile[]` with up to three option rules.
- See also: `PeriodogramArray`, `CrossSpectralDensity`, `SpectralCoherence`, `MultitaperSpectrum`, `LombScarglePeriodogram`.
