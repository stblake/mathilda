### Worked examples

```mathematica
In[1]:= x = N[Table[Sin[2 Pi 0.125 k] + Sin[2 Pi 0.31 k + k^2/50.], {k, 0, 1023}]];  (* a tone at 0.125 plus an unrelated component *)
```

```mathematica
In[1]:= y = N[Table[Sin[2 Pi 0.125 (k - 3)] + Cos[2 Pi 0.27 k + k^2/37.], {k, 0, 1023}]];  (* the same tone, delayed, plus a different unrelated component *)
```

```mathematica
In[1]:= {f, c} = SpectralCoherence[x, y]; {f[[33]], Round[c[[33]], 0.001]}  (* the two signals are almost perfectly coherent at the shared tone *)
```

```mathematica
In[1]:= Round[Median[c], 0.01]  (* and weakly coherent elsewhere *)
```

```mathematica
In[1]:= SpectralCoherence[x, x][[2, 1 ;; 5]]  (* a signal is fully coherent with itself *)
```

```mathematica
In[1]:= Round[SpectralCoherence[x, y, SegmentLength -> 64, Window -> "Hamming", SamplingFrequency -> 8][[All, 9]], 0.001]  (* Welch options: shorter Hamming segments and a frequency axis in hertz *)
```

```mathematica
In[1]:= Head[SpectralCoherence[NDArray[x], NDArray[y]]]  (* NDArray signals give an NDArray {f, C} *)
```

```mathematica
In[8]:= Dimensions[SpectralCoherence[x, y, SegmentLength -> 64, FFTLength -> 256]]  (* zero-padding each segment to 256 points gives a finer frequency grid, 129 bins instead of 33 *)
In[9]:= Table[Round[SpectralCoherence[x, y, SegmentLength -> 64, Overlap -> v][[2, 20]], 0.001], {v, {0, 32, 48}}]  (* the overlap of neighbouring segments changes how many segments are averaged *)
In[10]:= Table[Round[SpectralCoherence[x + 5, y + 5, SegmentLength -> 64, Detrend -> v][[2, 1]], 0.001], {v, {None, "Constant", "Linear"}}]  (* a common offset looks like perfect coherence at frequency 0 unless the mean is removed *)
```

### Notes

- The magnitude-squared coherence `Abs[Pxy]^2/(Pxx Pyy)`, every term a Welch estimate over the same segments: `scipy.signal.coherence`, MATLAB `mscohere`. It lies in `[0, 1]`.
- Takes the `WelchSpectrum` options except `Scaling`, `OneSided` and `Average` (the ratio does not depend on the scaling, and it is always one-sided for real data and two-sided for complex data).
- With a single segment (`SegmentLength -> All`) the estimate is identically 1; coherence needs several segments to mean anything.
- Machine precision; plain, packed and `NDArray` inputs agree, and the head compiles in `Compile[]` (a 2 x m real result). See also `CrossSpectralDensity`.

### Options

| Option | Default | Meaning |
|---|---|---|
| `SamplingFrequency` | `1` | Samples per unit time, a positive number; it scales the frequency row. |
| `Window` | `"Hann"` | The window applied to each segment: any specification `WindowSequence` accepts. |
| `SegmentLength` | `Automatic` | Samples per segment: a positive integer, or `All` for one segment. `Automatic` is the smaller of 256 and the signal length. |
| `Overlap` | `Automatic` | Samples shared by neighbouring segments: an integer from 0 to one less than the segment length. `Automatic` is half a segment. |
| `FFTLength` | `Automatic` | Length of each transform: an integer not smaller than the segment length, the segments being padded with zeros. `Automatic` is the segment length. |
| `Detrend` | `"Constant"` | What is removed from each segment before windowing: `"Constant"` the mean, `"Linear"` the least-squares line, `None` nothing. |

An invalid setting gives `SpectralCoherence::optx` and leaves the call unevaluated.
