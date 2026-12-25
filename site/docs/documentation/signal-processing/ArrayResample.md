# ArrayResample

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArrayResample[array, n]`**

resamples a vector to n values by interpolation; ArrayResample\[array, {n1, n2, ...}\] resamples each level (n or Scaled\[s\], which gives Round\[(N - 1) s\] + 1 values). The first and last samples are kept. Resampling -\> "Linear" (default), "Nearest", "Quadratic" or "Cubic" (interpolating B-splines of the signal extended by Padding, default "Fixed"). Machine precision.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

Linear interpolation on corner-aligned samples: the ends are kept

```mathematica
In[1]:= ArrayResample[{1., 2., 3., 4.}, 7]
Out[1]= {1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0}
```

Nearest-neighbour resampling

```mathematica
In[2]:= ArrayResample[{1., 2., 3., 4.}, 10, Resampling -> "Nearest"]
Out[2]= {1.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 4.0, 4.0}
```

An exact tie averages the two neighbours; exact data is numericalised

```mathematica
In[3]:= ArrayResample[{1, 2, 3, 4}, 7, Resampling -> "Nearest"]
Out[3]= {1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0}
```

An interpolating cubic B-spline of the signal extended by its edge values

```mathematica
In[4]:= Round[ArrayResample[{1., 2., 3., 4.}, 7, Resampling -> "Cubic"], 0.00001]
Out[4]= {1.0, 1.42644, 2.0, 2.5, 3.0, 3.57356, 4.0}
```

The same spline with a zero extension

```mathematica
In[5]:= Round[ArrayResample[{1., 2., 3., 4.}, 7, Resampling -> "Cubic", Padding -> 0], 0.00001]
Out[5]= {1.0, 1.55578, 2.0, 2.36538, 3.0, 3.9827, 4.0}
```

An interpolating quadratic B-spline

```mathematica
In[6]:= Round[ArrayResample[{1., 4., 9., 16.}, 7, Resampling -> "Quadratic"], 0.0001]
Out[6]= {1.0, 2.1741, 4.0, 6.1569, 9.0, 12.8848, 16.0}
```

One length per level: separable bilinear resampling

```mathematica
In[7]:= ArrayResample[{{1., 2.}, {3., 4.}}, {3, 3}]
Out[7]= {{1.0, 1.5, 2.0}, {2.0, 2.5, 3.0}, {3.0, 3.5, 4.0}}
```

A scale factor s gives Round[(N - 1) s] + 1 samples

```mathematica
In[8]:= ArrayResample[Range[10.], Scaled[1/3]]
Out[8]= {1.0, 4.0, 7.0, 10.0}
```

Complex data is resampled part by part; an NDArray stays an NDArray

```mathematica
In[9]:= ArrayResample[NDArray[{0., 1. + I}], 3]
Out[9]= NDArray[{0.0 + 0.0*I, 0.5 + 0.5*I, 1.0 + 1.0*I}]
```

## Algorithm

arrayresample.c — ArrayResample[array, dspec]: resample an array to new dimensions by interpolation, separably along each level.

```text
  dspec    n | Scaled[s] (n = Round[(N - 1) s] + 1) | a list, one per level
  Resampling -> "Linear" (default) | "Nearest" | "Quadratic" | "Cubic"
  Padding    -> "Fixed" (default) | c | "Reflected" | "Periodic" | "Reversed"
```

The samples are corner-aligned: output k of n sits at input coordinate k (N - 1)/(n - 1), so the first and last samples are kept. "Nearest" averages the two neighbours at an exact tie. "Quadratic" and "Cubic" are INTERPOLATING B-splines (degree 2 and 3) of the signal extended without end by Padding: ArrayResample[{1., 2., 3., 4.}, 7, Resampling -> "Cubic"] is 1.42644... at 0.5 under "Fixed", 1.5558 with Padding -> 0. The infinite extension is truncated at 40 samples a side; the spline's influence decays as (2 - Sqrt[3])^k, below 1e-22 there.

Machine precision (exact data is numericalised, under "Linear" too). Antialiasing -> False and DataRange -> Automatic only.

## Implementation notes

**Algorithm.** `builtin_array_resample` reads `Resampling`, `Padding` (via `sig_pad_parse`; `None` and complex constants are rejected), `Antialiasing` (only `False`) and `DataRange` (only `Automatic`). `parse_len` turns each level's `n` or `Scaled[s]` into a length (`llround((N - 1) s) + 1`, at least 2). The array is resampled one level at a time by `resample_line`, at corner-aligned positions `t = k (N - 1)/(n - 1)`; the last output is pinned to `N - 1`.

- **Linear / Nearest** — the bracketing pair `floor(t)`, `floor(t) + 1`. Linear interpolates; Nearest takes the closer sample and averages at an exact tie.
- **Quadratic / Cubic** — the line is extended to `K = N + 2·AR_EXT` (40 samples a side) by the padding rule. `bspline_coeffs` then runs Unser's interpolating prefilter: gain 6 (cubic) or 8 (quadratic), and one causal and one anticausal first-order recursion with pole `√3 - 2` or `√8 - 3`, mirror-started at the far ends of the extension. The output sums `deg + 1` B-spline basis values (`bspline`) times the coefficients around `t + AR_EXT`. The far-end boundary reaches the data only through `|z|^40`, about `10^-23` for the cubic pole.

**Data structures.** Each level reads the current buffer and writes a fresh one of the new shape. Complex data is two interleaved real lines (stride `2·inner`). One scratch line of `N + 80` doubles holds the spline coefficients. The ingest accepts any rank; exact data is numericalised under every method. The result is emitted by `sig_emit` (`NDArray` in, `NDArray` out). `Compile[]` rows `vi`, `vik`, `vk`, `vkk`.

**Complexity / limits.** Linear and nearest cost `O(n)` per output line. The splines add `O(N + 80)` for the prefilter and `deg + 1` terms per output. The total is the sum over levels of (number of lines x line cost). Every input and output length must be at least 2 (`::dims`). There is no antialiasing, so downsampling by a large factor aliases.

**Attributes:** `Protected`.

## References

- M. Unser, A. Aldroubi and M. Eden, *B-spline signal processing: Part I - Theory*, IEEE Trans. Signal Processing **41** (1993) 821-833; *Part II - Efficient design and applications*, ibid. 834-848.
- M. Unser, *Splines: a perfect fit for signal and image processing*, IEEE Signal Processing Magazine **16**(6) (1999) 22-38.
- Source: [`src/signal/arrayresample.c`](https://github.com/stblake/mathilda/blob/main/src/signal/arrayresample.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_resample.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_resample.c)

## Notes & additional examples

### Notes

- Sample positions are **corner-aligned**: output `k` of `n` (0-based) lies at input coordinate
  `k (N - 1)/(n - 1)`, so the first and last samples are reproduced exactly. Every input and
  output length must be at least 2 (`::dims`).
- `Resampling -> "Linear"` (default), `"Nearest"`, `"Quadratic"` or `"Cubic"`. The spline
  methods are *interpolating* B-splines (they pass through the data) of the signal extended
  without end by `Padding`: `"Fixed"` (default), a number, `"Reflected"`, `"Periodic"` or
  `"Reversed"`. This is the prefilter-then-evaluate scheme of `scipy.ndimage.zoom` with
  `grid_mode=False`, but with this head's own boundary extension.
- Only `Antialiasing -> False` and `DataRange -> Automatic` are supported; other values give
  a message.
- Machine precision: exact data is numericalised under every method, `"Linear"` included.
  Any rank is accepted, one level at a time.
- Surfaces: plain, packed and `NDArray` input; compiles as `ArrayResample[v, n]` with or
  without option rules.
