# WienerFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`WienerFilter[data, r]`**

applies an adaptive Wiener filter over windows of radius r: with the local mean mu and variance s2 (border replicated) and the noise power nu (default: the mean local variance), each value becomes mu + Max\[s2 - nu, 0\]/s2 (x - mu). WienerFilter\[data, r, nu\] gives the noise power. r may be a list, one per level. Machine precision.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A 3-sample window; the noise power defaults to the mean local variance

```mathematica
In[1]:= Round[WienerFilter[{1., 2., 9., 2., 1., 2., 1.}, 1], 0.0001]
Out[1]= {1.3333, 2.8371, 6.7279, 2.8371, 1.6667, 1.3333, 1.3333}
```

Zero noise power leaves the data unchanged

```mathematica
In[2]:= WienerFilter[{1., 2., 9., 2., 1., 2., 1.}, 1, 0]
Out[2]= {1.0, 2.0, 9.0, 2.0, 1.0, 2.0, 1.0}
```

A noise power above every local variance gives the local mean

```mathematica
In[3]:= Round[WienerFilter[{1., 2., 9., 2., 1., 2., 1.}, 1, 100], 0.0001]
Out[3]= {1.3333, 4.0, 4.3333, 4.0, 1.6667, 1.3333, 1.3333}
```

Constant data has zero local variance and returns its mean; exact input is numericalised

```mathematica
In[4]:= WienerFilter[{1, 1, 1, 1}, 1]
Out[4]= {1.0, 1.0, 1.0, 1.0}
```

A 3 x 3 window over a matrix, with the border replicated

```mathematica
In[5]:= Round[WienerFilter[{{1., 2., 3.}, {4., 50., 6.}, {7., 8., 9.}}, 1], 0.01]
Out[5]= {{6.64, 7.49, 8.36}, {9.1, 10.57, 10.67}, {11.33, 12.0, 12.67}}
```

One radius per level: here a window along the rows only

```mathematica
In[6]:= Round[WienerFilter[{{1., 2., 3.}, {4., 50., 6.}, {7., 8., 9.}}, {0, 1}], 0.01]
Out[6]= {{1.33, 2.0, 2.67}, {8.9, 39.99, 11.13}, {7.33, 8.0, 8.67}}
```

An NDArray in gives an NDArray out

```mathematica
In[7]:= Round[WienerFilter[NDArray[{1., 2., 9., 2., 1.}], 1], 0.0001]
Out[7]= NDArray[{1.3333, 3.1579, 5.8571, 3.1579, 1.3333}]
```

The head lowers inside Compile

```mathematica
In[8]:= cw = Compile[{{v, _Real, 1}}, WienerFilter[v, 1]]; Round[cw[{1., 2., 9., 2., 1.}], 0.0001]
Out[8]= {1.3333, 3.1579, 5.8571, 3.1579, 1.3333}
```

## Algorithm

windowfilter.c — MedianFilter and MeanFilter on DATA arrays (Lists and NDArrays; images keep their own operators in imagefilter.c), and WienerFilter.

At each position the window is the box of radius r intersected with the array -- it SHRINKS at the edges rather than padding -- so MedianFilter[{1, 5, 2, 8, 3, 9, 4}, 1] is {3, 2, 5, 3, 8, 4, 6.5}: the first window is {1, 5}. The radius is a nonnegative integer or a list, one per level. Any rank.

Exact data gives exact answers (a median of an even window is the exact midpoint; a mean is a Rational); machine data runs on buffers: a sorted sliding window for the 1-D median (O(log r + r) per sample, the r a memmove), quickselect for higher ranks, and separable box sums for the mean.

WienerFilter[data, r] (the adaptive Wiener filter of scipy.signal.wiener and MATLAB wiener2, but with a replicated border): local mean mu and variance s2 over the window of radius r with the border REPLICATED ("Fixed" padding), noise power nu = the mean of the local variances (or the third argument), and

```text
    y = mu + max(s2 - nu, 0) / s2 (x - mu)        (y = mu where s2 <= nu).
```

## Implementation notes

**Algorithm.** `builtin_wiener_filter` declines non-array arguments (images are not handled here) and ingests a real array of any rank. `parse_radius` reads one radius for every level or a list with one per level. Two copies of the data, `x` and `x^2`, are passed to `box_sum_nd` with `fixed = true`. That routine forms separable box sums one axis at a time, clamping indices to the array (a replicated border), so every window holds `Π(2 r_i + 1)` values. Dividing by that count gives the local mean `mu` and the local second moment. The local variance `s2 = E[x^2] - mu^2` is clamped at 0. The noise power `nu` is the given third argument, or else the mean of `s2` over the whole array. Each output is `mu + (s2 - nu)/s2 (x - mu)` where `s2 > nu`, and `mu` otherwise. This is the local-statistics estimator of scipy's `wiener` and MATLAB's `wiener2`, except for the border.

**Data structures.** Three `total`-length double buffers (`mu`, the variance, the output) and one scratch line inside `box_sum_nd`. The result is emitted by `sig_emit` in the input's presentation. `Compile[]` rows `vi`, `vir`, with real or integer data.

**Complexity / limits.** `box_sum_nd` sums each window directly, axis by axis: `O(total · Σ (2 r_i + 1))`. Real data only; an invalid radius gives `::bdrad`, a negative noise power `::noise`. Because the border is replicated, edge values differ from scipy's zero-padded ones. The default `nu` therefore differs too, since it averages over every window.

**Attributes:** `Protected`.

## References

- J. S. Lim, *Two-Dimensional Signal and Image Processing* (Prentice Hall, 1990), §9.2 (adaptive Wiener filtering from local statistics).
- J.-S. Lee, *Digital image enhancement and noise filtering by use of local statistics*, IEEE Trans. Pattern Anal. Mach. Intell. **2** (1980) 165-168.
- Source: [`src/signal/windowfilter.c`](https://github.com/stblake/mathilda/blob/main/src/signal/windowfilter.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_filter.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_filter.c)

## Notes & additional examples

### Notes

- This is the adaptive Wiener filter of `scipy.signal.wiener` and MATLAB's `wiener2`. Over the
  window of radius `r` (`2r + 1` samples per level), `mu` is the local mean and `s2` the local
  variance. Each value becomes `mu + Max[s2 - nu, 0]/s2 (x - mu)`, which is `mu` where
  `s2 <= nu`. The noise power `nu` defaults to the mean of the local variances.
- The border is **replicated** (`"Fixed"` padding), whereas scipy zero-pads. With an explicit
  noise power the values agree with scipy's except within `r` of an edge. The default noise
  power, being a mean over every window, edge windows included, differs from scipy's, and so
  does every value that depends on it.
- The radius is a nonnegative integer or a list with one radius per level, and data of any
  rank is accepted. Real data only, machine precision. An `Image` argument is not handled by
  this head.
- Surfaces: plain, packed and `NDArray` input; `WienerFilter[v, r]` and `[v, r, nu]` compile.
- See also: `MeanFilter`, `MedianFilter`, `SavitzkyGolayFilter`.
