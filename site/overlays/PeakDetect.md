### Worked examples

```mathematica
In[1]:= d = {0, 2, 1, 3, 0, 1, 7, 1, 0, 2, 2, 0};  (* a short signal with four local maxima *)
```

```mathematica
In[1]:= PeakDetect[d, 0]  (* 1 at every local maximum, including both samples of the plateau *)
```

```mathematica
In[1]:= PeakDetect[d, 2]  (* after blurring at scale 2 only the dominant peak is marked *)
```

```mathematica
In[1]:= PeakDetect[d, 0, 5]  (* with a sharpness minimum of 5 *)
```

```mathematica
In[1]:= PeakDetect[d, 0, 0, 3]  (* with a value minimum of 3 *)
```

```mathematica
In[1]:= Pick[Range[Length[d]], PeakDetect[d], 1]  (* the marked positions; compare FindPeaks[d], which reports a plateau by its midpoint *)
```

```mathematica
In[1]:= PeakDetect[{1, 3, 3, 1, 5, 5, 5, 1}, 0]  (* every sample of a plateau is marked *)
```

```mathematica
In[1]:= PeakDetect[NDArray[N[d]], 0]  (* an NDArray signal gives an int64 NDArray *)
```

```mathematica
In[1]:= pd = Compile[{{v, _Real, 1}}, Total[PeakDetect[v, 2.]]]; pd[N[d]]  (* inside Compile, counting the peaks that survive scale 2 *)
```

```mathematica
In[10]:= PeakDetect[{5, 1, 2, 4}, 0, Padding -> "Reflected"]  (* reflection at the ends lets the first and last samples be peaks *)
```

### Notes

- `PeakDetect[list, sigma, s, t]` marks exactly the peaks `FindPeaks[list, sigma, s, t]` reports, with the same scale-space construction (default `sigma = 2/3`), sharpness and value thresholds, and reflected ends.
- The result is a 0/1 integer list of the length of `list`, convenient for `Pick` and for masking; `FindPeaks` gives the positions and values instead.
- For scipy-style selection by height, prominence, distance or width use `SignalPeaks`; it is a different algorithm with no blurring.
- Plain, packed and `NDArray` inputs agree, and `PeakDetect` compiles in `Compile[]` (an integer vector) with up to three scalar arguments.

### Options

| Option | Default | Meaning |
|---|---|---|
| `Padding` | `"Reflected"` | The extension of the data past its ends. The data are always reflected about the first and last samples. Other values are accepted but have no effect. |
