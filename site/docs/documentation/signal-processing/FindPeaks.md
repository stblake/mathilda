# FindPeaks

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FindPeaks[list]`**

gives {{position, value}, ...} for the peaks of list that survive Gaussian blurring (scale space). FindPeaks\[list, sigma, s, t\] blurs at scale sigma (default 2/3), keeps peaks of sharpness (minus the second difference) at least s and of value at least t. A plateau reports its midpoint; the ends count (reflected). For scipy.signal.find\_peaks and its selection options (Height, Threshold, Distance, Prominence, Width, PlateauSize) see SignalPeaks.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

A short signal with four local maxima, one of them a plateau

```mathematica
In[1]:= d = {0, 2, 1, 3, 0, 1, 7, 1, 0, 2, 2, 0};
```

{position, value} pairs at the default scale 2/3; the plateau reports its midpoint 21/2

```mathematica
In[2]:= FindPeaks[d]
Out[2]= {{2, 2}, {4, 3}, {7, 7}, {21/2, 2}}
```

Scale 0 means no blurring: every local maximum, exactly

```mathematica
In[3]:= FindPeaks[d, 0]
Out[3]= {{2, 2}, {4, 3}, {7, 7}, {21/2, 2}}
```

The larger the blur scale, the fewer peaks survive

```mathematica
In[4]:= Table[Length[FindPeaks[d, s]], {s, 0, 2, 0.5}]
Out[4]= {4, 4, 3, 1, 1}
```

At scale 2 only the dominant peak is left; its position and value are those of the unblurred data

```mathematica
In[5]:= FindPeaks[d, 2]
Out[5]= {{7, 7}}
```

A sharpness threshold: minus the second difference must be at least 5

```mathematica
In[6]:= FindPeaks[d, 0, 5]
Out[6]= {{4, 3}, {7, 7}}
```

A value threshold: peaks of height at least 3

```mathematica
In[7]:= FindPeaks[d, 0, 0, 3]
Out[7]= {{4, 3}, {7, 7}}
```

The value threshold measured on the data blurred at scale 1

```mathematica
In[8]:= FindPeaks[d, 0, 0, {2, 1}]
Out[8]= {{7, 7}}
```

Blurring suppresses the fast ripple and keeps the crests of the slow sine, the ends included

```mathematica
In[9]:= FindPeaks[N[Table[Sin[k/2] + Sin[3 k]/4, {k, 0, 40}]], 2]
Out[9]= {{4, 1.10052}, {16, 1.15073}, {29, 1.1739}, {41, 1.0581}}
```

Machine-real data report machine values

```mathematica
In[10]:= FindPeaks[NDArray[N[d]]]
Out[10]= {{2, 2.0}, {4, 3.0}, {7, 7.0}, {21/2, 2.0}}
```

The two options at their defaults; only these values describe what is computed

```mathematica
In[11]:= FindPeaks[d, 0, Padding -> "Reflected", InterpolationOrder -> 1]
Out[11]= {{2, 2}, {4, 3}, {7, 7}, {21/2, 2}}
```

## Implementation notes

**Algorithm.** `builtin_find_peaks` (`fp_common`) parses `sigma` (default 2/3), `s` or `{s, sigma_s}` and `t` or `{t, sigma_t}` (`parse_fp_args`, `num_or_pair`), ingests the data with `sig_buf_ingest`, and runs the scale-space engine of `peaks.c`: `local_maxima` lists every local maximum of the data (a plateau as a run, ends reflected so the first and last samples can qualify). The data are then blurred up to the largest scale needed (`sigma`, and the measurement scales `sigma_s`, `sigma_t`) in `48 sigma_max + 16` uniform steps in `sigma`, landing exactly on the measurement scales. Each step convolves with Lindeberg's discrete Gaussian `T(n; dt) = Exp[-dt] BesselI[n, dt]` for the increment `dt = sigma_i^2 - sigma_{i-1}^2` (`dgauss`, the Bessel values by Miller's backward recurrence, normalised to sum 1), with reflected ends (`conv_reflect`); the semigroup property makes the composed steps equal one blur. While the scale is at most `sigma` each surviving peak hill-climbs (`climb`) to the local maximum of the blurred data; two peaks reaching the same maximum leave the one whose starting position is nearer. The sharpness, minus the second difference, is recorded at `sigma_s` (at scale 0 a plateau uses its outer neighbours) and the blurred value at `sigma_t`; survivors with sharpness `>= s` and value `>= t` are kept. Each survivor is reported by its plateau in the unblurred data: position `(lo + hi)/2 + 1` (an exact half-integer when needed) and the data's own element at `lo`, so exact input keeps exact values.

**Data structures.** A copy of the data blurred in place step by step (one scratch buffer), small kernels of radius about `t + 12 Sqrt[t] + 40` truncated where they fall below `1e-17`, and per-peak arrays of current position, alive flag, sharpness and value. The pairs are built directly and stamped with `eval_stamp_list_literal` so the evaluator does not re-walk them.

**Complexity / limits.** About `48 sigma` blur steps, each `O(L R)` for kernel radius `R`, plus `O(P)` climbing per step for `P` peaks; at `sigma = 0` no blur is done and the result is exact. Positions move on the sample grid, so a sharpness cut near its threshold is good to about 1% at `sigma > 0`. The `{{position, value}, ...}` answer is not one tensor, so the head is in the `EXEMPT` table of `tools/compile_coverage.py`.

**Attributes:** `Protected`.

## References

**See also:** [PeakDetect](../../signal-processing/PeakDetect/), [SignalPeaks](../../signal-processing/SignalPeaks/)

- T. Lindeberg, *Scale-space for discrete signals*, IEEE Trans. Pattern Anal. Mach. Intell. **12** (1990) 234-254.
- W. Gautschi, *Computational aspects of three-term recurrence relations*, SIAM Review **9** (1967) 24-82.
- Source: [`src/signal/peaks.c`](https://github.com/stblake/mathilda/blob/main/src/signal/peaks.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_peaks.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_peaks.c)

## Notes & additional examples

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
