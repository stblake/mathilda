# LowpassFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`LowpassFilter[data, wc]`**

applies a lowpass filter to data with a windowed-sinc kernel, frequencies in radians per sample (divided by SampleRate); LowpassFilter\[data, wc, n\] uses n taps and LowpassFilter\[data, wc, n, wfun\] the window wfun (a window function or n values; default HammingWindow). Padding -\> "Fixed" (default), "Reflected", "Periodic", a constant or None. An array is filtered along every level.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

A slow sine plus an alternation at the Nyquist frequency

```mathematica
In[1]:= data = Table[Sin[0.3 k] + 0.5 (-1)^k, {k, 0, 11}];
```

The default kernel (9 taps here) removes the alternation and keeps the sine

```mathematica
In[2]:= Round[LowpassFilter[data, 1.0], 0.001]
Out[2]= {0.367, 0.385, 0.537, 0.742, 0.885, 0.954, 0.925, 0.826, 0.645, 0.405, 0.075, -0.286}
```

A third argument fixes the kernel length

```mathematica
In[3]:= LowpassFilter[{1, 2, 3, 4, 5, 4, 3, 2, 1, 0}, 1.0, 5]
Out[3]= {1.26904, 2.01983, 3.0, 3.96034, 4.46192, 3.96034, 3.0, 2.0, 1.01983, 0.269041}
```

An impulse with zero padding shows the kernel itself: a Hamming-windowed sinc that sums to 1

```mathematica
In[4]:= LowpassFilter[UnitVector[9, 5], 1.0, 5, Padding -> 0]
Out[4]= {0.0, 0.0, 0.0198297, 0.229382, 0.501577, 0.229382, 0.0198297, 0.0, 0.0}
```

A fourth argument replaces the window

```mathematica
In[5]:= Chop[LowpassFilter[UnitVector[9, 5], 1.0, 5, BlackmanWindow, Padding -> 0]]
Out[5]= {0, 0, 0, 0.181974, 0.636051, 0.181974, 0, 0, 0}
```

The Padding option decides what the kernel sees beyond each end

```mathematica
In[6]:= Table[LowpassFilter[{1, 2, 3, 4, 5}, 1.0, 3, Padding -> p], {p, {"Fixed", "Reflected", "Periodic", 0}}]
Out[6]= {{1.06383, 2.0, 3.0, 4.0, 4.93617}, {1.12766, 2.0, 3.0, 4.0, 4.87234}, {1.31915, 2.0, 3.0, 4.0, 4.68085}, {1.0, 2.0, 3.0, 4.0, 4.61702}}
```

With no padding only the n - 4 fully overlapped outputs remain

```mathematica
In[7]:= LowpassFilter[{1, 2, 3, 4, 5, 4, 3, 2, 1, 0}, 1.0, 5, Padding -> None]
Out[7]= {3.0, 3.96034, 4.46192, 3.96034, 3.0, 2.0}
```

A matrix is filtered separably, along both levels

```mathematica
In[8]:= Round[LowpassFilter[{{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}, 1.0, 3], 0.0001]
Out[8]= {{1.2553, 2.1915, 3.1277}, {4.0638, 5.0, 5.9362}, {6.8723, 7.8085, 8.7447}}
```

A packed two-tone signal

```mathematica
In[9]:= sig = Table[Sin[0.2 k] + Sin[2.5 k], {k, 0, 199}];
```

A 41-tap kernel recovers the slow tone to within a few thousandths

```mathematica
In[10]:= Round[Max[Abs[Take[LowpassFilter[sig, 0.6, 41], {50, 150}] - Table[Sin[0.2 k], {k, 49, 149}]]], 0.001]
Out[10]= 0.006
```

With SampleRate the cutoff is given in radians per second

```mathematica
In[11]:= LowpassFilter[{1, 2, 3, 4, 5}, 10.0, 3, SampleRate -> 10] == LowpassFilter[{1, 2, 3, 4, 5}, 1.0, 3]
Out[11]= True
```

An NDArray is filtered on its buffer and stays an NDArray

```mathematica
In[12]:= LowpassFilter[NDArray[{1., 2., 3., 4., 5.}], 1.0, 3]
Out[12]= NDArray[{1.06383, 2.0, 3.0, 4.0, 4.93617}]
```

## Implementation notes

**Algorithm.** `builtin_lowpass_filter` calls the shared `band_filter(res, B_LOW, ...)` in `firdesign.c`. `options_extract` strips `Padding` and `SampleRate`, the frequencies are read with `sig_scalar_real` and divided by the sample rate, and the data go through `sig_buf_ingest(..., SIG_ANYRANK | SIG_COMPLEX | SIG_NONEMPTY)`. The kernel length `n` is the third argument or, for `Automatic`, `default_length`: `2 h + 1` with `h = Round[Pi/d]` (one more when `h` is odd and `Pi/d >= h`), where `d` is the distance of `wc` from 0 and from `Pi`, capped at the data length. Tap `k` is the ideal response `ideal()`, `sin(wc t)/(Pi t)` (centre tap `wc/Pi`), at `t = k - (n-1)/2`, times the window value at `x = k/(n-1) - 1/2`. `window_values` gets that value from a known window head through `sig_window_eval` (the default is `HammingWindow`), from an explicit list of `n` numbers, or by evaluating an arbitrary function `wfun[x]`. After windowing, a lowpass kernel is divided by its sum (unit DC gain); a zero sum declines. A cutoff `>= Pi` is the identity: the kernel is the single tap 1. The filter is then separable: for each axis in turn, every line is padded by `c = Floor[n/2]` samples before and `n - 1 - c` after. The padding is edge replication (`"Fixed"`), `mirror_index` reflection that does not repeat the edge (`"Reflected"`), modular wrap (`"Periodic"`), a constant (applied to the real part only of complex data), or nothing (`None`, which shortens the axis by `n - 1`). The padded line goes to `sig_fir_valid`, the valid-mode convolution engine, which writes the output line in place at its stride. An even kernel therefore sits half a sample late.

**Data structures.** The ingested `SigBuf` is a row-major `double` buffer (interleaved `(re, im)` for complex data). A float64 `NDArray` is borrowed without a copy, and a packed `List` is read the same way. Two full-size work buffers ping-pong between axes (`cur`, `nxt`), alongside one padded line of `L + n - 1` doubles and the `n`-tap kernel `h` and window `w`. `sig_emit(xb.like, ...)` builds the result in the input's form: a packed `List`, or an `NDArray` when the input was one. The head is on the `AWARE` list in `src/pack.c`, and `Compile[]` lowers it through rows in `src/signal/signal_compile_rows.h` (shapes `vr`, `vri`, `vrk`, `vrik`, dtype class `'W'`), which call this same builtin on the register's buffer.

**Complexity / limits.** For `N` elements of a rank-`r` array there are `r` passes. In each, `sig_fir_valid` either runs the direct sum, `O(N n)` (vectorised tap-major over blocks of 1024 contiguous outputs, with the same summation order and so the same bits), or overlap-save with real FFTs of a 2/3/5/7-smooth block of about `max(8 n, 1024)` points, `O(N log n)`. The choice comes from a measured cost model (`sig_fir_prefers_fft`: never below 12 taps or 64 outputs, crossover at roughly 12-16 taps on long signals). Machine precision only. Exact input is numericalised, and a symbolic leaf, a non-numeric window, or `Padding -> None` with a kernel longer than an axis leaves the call unevaluated. Diagnostics `::freq`, `::win` and `::optx` go through `mth_message`.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), §7.5 (FIR design by windowing) and §8.7 (overlap-save block convolution).
- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/firdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/firdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_firdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_firdesign.c)

## Notes & additional examples

### Notes

- Frequencies are in radians per sample (`0 < wc`, Nyquist at `Pi`), or in radians per unit time divided by `SampleRate` when that option is set. A cutoff of `Pi` or more returns the data unchanged.
- The kernel is the ideal response `Sin[wc t]/(Pi t)` at `t = k - (n-1)/2`, times the window sampled at `k/(n-1) - 1/2` (default `HammingWindow`, the 25/46 Hamming), then scaled to unit DC gain. The window may be a window head, any function of one argument, or a list of `n` values. The default length is about `2 Pi/d` (`d` the distance of `wc` from 0 and `Pi`), capped at the data length.
- Output has the length of the data. `Padding` is `"Fixed"` (edge replication, the default), `"Reflected"` (mirror without repeating the edge), `"Periodic"`, a constant, or `None`. An even kernel sits half a sample late.
- The nearest scipy equivalent is `firwin` followed by `convolve(..., mode='same')`; note `firwin`'s Hamming is 0.54/0.46 (use `WindowedFilterKernel` for that kernel exactly).
- Real or complex arrays of any rank; packed and `NDArray` input run on the buffer, and the call compiles (`Compile[{{v, _Real, 1}}, LowpassFilter[v, wc, n]]`). Machine precision only; non-numeric data leaves the call unevaluated.
