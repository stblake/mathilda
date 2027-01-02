### Worked examples

```mathematica
In[1]:= d = {0, 2, 1, 3, 0, 1, 7, 1, 0, 2, 2, 0};  (* a short signal with four local maxima, one of them a plateau *)
```

```mathematica
In[1]:= FindPeaks[d]  (* {position, value} pairs at the default scale 2/3; the plateau reports its midpoint 21/2 *)
```

```mathematica
In[1]:= FindPeaks[d, 0]  (* scale 0 means no blurring: every local maximum, exactly *)
```

```mathematica
In[1]:= Table[Length[FindPeaks[d, s]], {s, 0, 2, 0.5}]  (* the larger the blur scale, the fewer peaks survive *)
```

```mathematica
In[1]:= FindPeaks[d, 2]  (* at scale 2 only the dominant peak is left; its position and value are those of the unblurred data *)
```

```mathematica
In[1]:= FindPeaks[d, 0, 5]  (* a sharpness threshold: minus the second difference must be at least 5 *)
```

```mathematica
In[1]:= FindPeaks[d, 0, 0, 3]  (* a value threshold: peaks of height at least 3 *)
```

```mathematica
In[1]:= FindPeaks[d, 0, 0, {2, 1}]  (* the value threshold measured on the data blurred at scale 1 *)
```

```mathematica
In[1]:= FindPeaks[N[Table[Sin[k/2] + Sin[3 k]/4, {k, 0, 40}]], 2]  (* blurring suppresses the fast ripple and keeps the crests of the slow sine, the ends included *)
```

```mathematica
In[1]:= FindPeaks[NDArray[N[d]]]  (* machine-real data report machine values *)
```

```mathematica
In[11]:= FindPeaks[d, 0, Padding -> "Reflected", InterpolationOrder -> 1]  (* the two options at their defaults; only these values describe what is computed *)
```

### Notes

- `FindPeaks` is a **scale-space** peak finder: the data are blurred with Lindeberg's discrete Gaussian kernel `Exp[-tau] BesselI[n, tau]` (`tau = sigma^2`), each local maximum is tracked up the scales, and only those still standing at `sigma` are kept. Its arguments are the blur scale `sigma` (default 2/3), a sharpness minimum `s` and a value minimum `t`; `s` may be `{s, sigma_s}` and `t` may be `{t, sigma_t}` to measure each on the data blurred at another scale.
- For `scipy.signal.find_peaks` and its selection options (`Height`, `Threshold`, `Distance`, `Prominence`, `Width`, `PlateauSize`, `WindowLength`, `RelativeHeight`) use **`SignalPeaks`**, which applies no blur and never counts the end samples.
- Positions are 1-based; a plateau reports its midpoint, which may be a half-integer such as `21/2`. Values are the data's own elements, so exact input gives exact values. The ends can be peaks: the data are reflected about the first and last samples.
- At `sigma = 0` everything is exact. At `sigma > 0` positions are tracked on the sample grid, so a sharpness cut close to its threshold is good to about 1%.
- Plain, packed and `NDArray` inputs agree. The `{{position, value}, ...}` answer mixes exact positions with data values, so `FindPeaks` is exempt from `Compile[]`; the indicator form `PeakDetect` compiles.
- See also: `PeakDetect`, `SignalPeaks`, `PeakProminences`, `PeakWidths`.

### Options

| Option | Default | Meaning |
|---|---|---|
| `Padding` | `"Reflected"` | The extension of the data past its ends. The data are always reflected about the first and last samples. Other values are accepted but have no effect. |
| `InterpolationOrder` | `1` | Accepted for compatibility. Positions are always sample positions, or the midpoint of a plateau, so the value has no effect. |
