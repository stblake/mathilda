# PeakDetect

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PeakDetect[list, sigma, s, t]`**

gives 1 at the samples of the peaks FindPeaks\[list, sigma, s, t\] finds and 0 elsewhere.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

A short signal with four local maxima

```mathematica
In[1]:= d = {0, 2, 1, 3, 0, 1, 7, 1, 0, 2, 2, 0};
```

1 at every local maximum, including both samples of the plateau

```mathematica
In[2]:= PeakDetect[d, 0]
Out[2]= {0, 1, 0, 1, 0, 0, 1, 0, 0, 1, 1, 0}
```

After blurring at scale 2 only the dominant peak is marked

```mathematica
In[3]:= PeakDetect[d, 2]
Out[3]= {0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0}
```

With a sharpness minimum of 5

```mathematica
In[4]:= PeakDetect[d, 0, 5]
Out[4]= {0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0, 0}
```

With a value minimum of 3

```mathematica
In[5]:= PeakDetect[d, 0, 0, 3]
Out[5]= {0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0, 0}
```

The marked positions; compare FindPeaks[d], which reports a plateau by its midpoint

```mathematica
In[6]:= Pick[Range[Length[d]], PeakDetect[d], 1]
Out[6]= {2, 4, 7, 10, 11}
```

Every sample of a plateau is marked

```mathematica
In[7]:= PeakDetect[{1, 3, 3, 1, 5, 5, 5, 1}, 0]
Out[7]= {0, 1, 1, 0, 1, 1, 1, 0}
```

An NDArray signal gives an int64 NDArray

```mathematica
In[8]:= PeakDetect[NDArray[N[d]], 0]
Out[8]= NDArray[{0, 1, 0, 1, 0, 0, 1, 0, 0, 1, 1, 0}]
```

Inside Compile, counting the peaks that survive scale 2

```mathematica
In[9]:= pd = Compile[{{v, _Real, 1}}, Total[PeakDetect[v, 2.]]]; pd[N[d]]
Out[9]= 1
```

Reflection at the ends lets the first and last samples be peaks

```mathematica
In[10]:= PeakDetect[{5, 1, 2, 4}, 0, Padding -> "Reflected"]
Out[10]= {1, 0, 0, 1}
```

## Implementation notes

**Algorithm.** `builtin_peak_detect` shares `fp_common` with `FindPeaks` and so runs the same scale-space engine of `peaks.c`: `local_maxima` lists every local maximum of the data (a plateau as a run, ends reflected so the first and last samples can qualify). The data are then blurred up to the largest scale needed (`sigma`, and the measurement scales `sigma_s`, `sigma_t`) in `48 sigma_max + 16` uniform steps in `sigma`, landing exactly on the measurement scales. Each step convolves with Lindeberg's discrete Gaussian `T(n; dt) = Exp[-dt] BesselI[n, dt]` for the increment `dt = sigma_i^2 - sigma_{i-1}^2` (`dgauss`, the Bessel values by Miller's backward recurrence, normalised to sum 1), with reflected ends (`conv_reflect`); the semigroup property makes the composed steps equal one blur. While the scale is at most `sigma` each surviving peak hill-climbs (`climb`) to the local maximum of the blurred data; two peaks reaching the same maximum leave the one whose starting position is nearer. The sharpness, minus the second difference, is recorded at `sigma_s` (at scale 0 a plateau uses its outer neighbours) and the blurred value at `sigma_t`; survivors with sharpness `>= s` and value `>= t` are kept. Instead of pairs it writes 1 at every sample of each surviving plateau and 0 elsewhere.

**Data structures.** The same blur buffers as `FindPeaks`; the indicator is an `int64` array, returned as an `NDT_INT64` `NDArray` (`expr_new_ndarray_like`) for an `NDArray` signal and a List of machine integers otherwise.

**Complexity / limits.** As `FindPeaks`: about `48 sigma` blur steps of `O(L R)`. Compiled through the `A_NDFNV` rows `v`, `vr`, `vrr`, `vrrr` (result type `'I'`), so a compiled body can mask or count peaks.

**Attributes:** `Protected`.

## References

**See also:** [FindPeaks](../../signal-processing/FindPeaks/), [SignalPeaks](../../signal-processing/SignalPeaks/)

- T. Lindeberg, *Scale-space for discrete signals*, IEEE Trans. Pattern Anal. Mach. Intell. **12** (1990) 234-254.
- W. Gautschi, *Computational aspects of three-term recurrence relations*, SIAM Review **9** (1967) 24-82.
- Source: [`src/signal/peaks.c`](https://github.com/stblake/mathilda/blob/main/src/signal/peaks.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_peaks.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_peaks.c)

## Notes & additional examples

### Notes

- `PeakDetect[list, sigma, s, t]` marks exactly the peaks `FindPeaks[list, sigma, s, t]` reports, with the same scale-space construction (default `sigma = 2/3`), sharpness and value thresholds, and reflected ends.
- The result is a 0/1 integer list of the length of `list`, convenient for `Pick` and for masking; `FindPeaks` gives the positions and values instead.
- For scipy-style selection by height, prominence, distance or width use `SignalPeaks`; it is a different algorithm with no blurring.
- Plain, packed and `NDArray` inputs agree, and `PeakDetect` compiles in `Compile[]` (an integer vector) with up to three scalar arguments.

### Options

| Option | Default | Meaning |
|---|---|---|
| `Padding` | `"Reflected"` | The extension of the data past its ends. The data are always reflected about the first and last samples. Other values are accepted but have no effect. |
