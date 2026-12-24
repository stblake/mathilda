### Worked examples

```mathematica
In[1]:= CrossSpectralDensity[{1., 2., 3., 4.}, {1., 0., -1., 0.}, SegmentLength -> 4, Detrend -> None]  (* {f, Pxy}: a real frequency vector and the cross density *)
```

```mathematica
In[1]:= CrossSpectralDensity[{1., 2., 3., 4.}, {1., 0.}, SegmentLength -> 4, Window -> "Boxcar", Detrend -> None]  (* the shorter signal is zero-padded to the longer one, as in scipy *)
```

```mathematica
In[1]:= x = N[Table[Sin[2 Pi 0.125 k], {k, 0, 1023}]]; y = N[Table[Sin[2 Pi 0.125 (k - 2)], {k, 0, 1023}]];  (* a tone and a copy delayed by 2 samples *)
```

```mathematica
In[1]:= {f, pxy} = CrossSpectralDensity[x, y]; k = Ordering[Abs[pxy], -1][[1]]; {f[[k]], Arg[pxy[[k]]]}  (* the phase of Pxy at the tone is -2 Pi f times the delay: -Pi/2 *)
```

```mathematica
In[1]:= Max[Abs[Last[CrossSpectralDensity[x, x]] - Last[WelchSpectrum[x]]]]  (* the cross density of a signal with itself is its Welch spectrum *)
```

```mathematica
In[1]:= Take[First[CrossSpectralDensity[x, y, SegmentLength -> 64, SamplingFrequency -> 8]], 4]  (* the WelchSpectrum options set the segments and the frequency axis *)
```

```mathematica
In[1]:= Dimensions[CrossSpectralDensity[NDArray[x], NDArray[y]]]  (* NDArray signals are read in place *)
```

### Notes

- `CrossSpectralDensity[x, y]` is `scipy.signal.csd` (MATLAB `cpsd`): over Welch's windowed, detrended segments it averages `Conjugate[X] Y` with the same scaling as `WelchSpectrum`, so `Arg[Pxy]` is the phase by which `y` leads `x`.
- Every `WelchSpectrum` option applies: `SamplingFrequency`, `Window`, `SegmentLength`, `Overlap`, `FFTLength`, `Detrend`, `Scaling`, `OneSided`, `Average` (`"Median"` takes the medians of the real and imaginary parts separately).
- The answer is a pair of unlike vectors (real `f`, complex `Pxy`), so it is always returned as a List, even for `NDArray` input, and the head is exempt from `Compile[]`.
- Machine precision; a symbolic element leaves the call unevaluated. See also `SpectralCoherence`, `WelchSpectrum`.
