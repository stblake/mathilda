# BandstopFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BandstopFilter[data, {w1, w2}]`**

applies a bandstop filter to data with a windowed-sinc kernel, frequencies in radians per sample (divided by SampleRate); BandstopFilter\[data, {w1, w2}, n\] uses n taps and BandstopFilter\[data, {w1, w2}, n, wfun\] the window wfun (a window function or n values; default HammingWindow). Padding -\> "Fixed" (default), "Reflected", "Periodic", a constant or None. An array is filtered along every level.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

Three tones: slow, middle and fast

```mathematica
In[1]:= data = Table[Sin[0.2 k] + Sin[1.0 k] + Sin[2.5 k], {k, 0, 15}];
```

The default kernel suppresses the middle tone

```mathematica
In[2]:= Round[BandstopFilter[data, {0.6, 1.5}], 0.01]
Out[2]= {-0.01, 1.2, -0.24, 1.48, -0.12, 0.42, 1.38, 0.0, 1.99, 0.43, 0.51, 1.15, -0.56, 1.5, 0.42, 0.45}
```

With a kernel length of 5 an impulse shows the kernel: an impulse minus the bandpass kernel

```mathematica
In[3]:= BandstopFilter[UnitVector[7, 4], {0.6, 1.5}, 5, Padding -> 0]
Out[3]= {0.0, 0.010946, -0.0748811, 0.713521, -0.0748811, 0.010946, 0.0}
```

A window head as the fourth argument

```mathematica
In[4]:= Round[BandstopFilter[data, {0.6, 1.5}, 9, KaiserWindow], 0.01]
Out[4]= {-0.03, 1.22, -0.23, 1.47, -0.19, 0.34, 1.33, 0.0, 2.02, 0.42, 0.45, 1.07, -0.6, 1.5, 0.43, 0.45}
```

Mirrored ends instead of the default edge replication

```mathematica
In[5]:= Round[BandstopFilter[data, {0.6, 1.5}, 9, Padding -> "Reflected"], 0.01]
Out[5]= {-0.2, 1.35, -0.11, 1.38, -0.35, 0.11, 1.15, 0.02, 1.99, 0.38, 0.27, 0.8, -0.71, 1.44, 0.46, 0.39}
```

Without padding every level loses n - 1 samples

```mathematica
In[6]:= Dimensions[BandstopFilter[ConstantArray[1., {4, 5, 6}], {1.0, 2.0}, 3, Padding -> None]]
Out[6]= {2, 3, 4}
```

A matrix is filtered separably, along both levels

```mathematica
In[7]:= Round[BandstopFilter[{{1, 2}, {3, 4}}, {1.0, 2.0}, 3], 0.001]
Out[7]= {{0.456, 0.918}, {1.38, 1.842}}
```

A longer packed version of the three tones

```mathematica
In[8]:= sig = Table[Sin[0.2 k] + Sin[1.0 k] + Sin[2.5 k], {k, 0, 199}];
```

A 41-tap kernel removes the middle tone and passes the other two

```mathematica
In[9]:= Round[Max[Abs[Take[BandstopFilter[sig, {0.6, 1.5}, 41], {50, 150}] - Table[Sin[0.2 k] + Sin[2.5 k], {k, 49, 149}]]], 0.001]
Out[9]= 0.004
```

An NDArray is filtered on its buffer and stays an NDArray

```mathematica
In[10]:= BandstopFilter[NDArray[{1., 2., 3., 4.}], {1.0, 2.0}, 3]
Out[10]= NDArray[{0.676058, 1.35587, 2.03381, 2.71362}]
```

## Implementation notes

**Algorithm.** `builtin_bandstop_filter` calls the shared `band_filter(res, B_BS, ...)` in `firdesign.c`. `options_extract` strips `Padding` and `SampleRate`, the frequencies are read with `sig_scalar_real` and divided by the sample rate, and the data go through `sig_buf_ingest(..., SIG_ANYRANK | SIG_COMPLEX | SIG_NONEMPTY)`. The kernel length `n` is the third argument or, for `Automatic`, `default_length`: `2 h + 1` with `h = Round[Pi/d]` (one more when `h` is odd and `Pi/d >= h`), where `d` is the smallest of `w1`, `Pi - w2` and `w2 - w1`, capped at the data length. Tap `k` is the ideal response `ideal()`, `(sin(Pi t) - sin(w2 t) + sin(w1 t))/(Pi t)` (centre tap `1 - (w2 - w1)/Pi`), where `sinpi_half` gives `sin(Pi t)` exactly, at `t = k - (n-1)/2`, times the window value at `x = k/(n-1) - 1/2`. `window_values` gets that value from a known window head through `sig_window_eval` (the default is `HammingWindow`), from an explicit list of `n` numbers, or by evaluating an arbitrary function `wfun[x]`. The kernel is not rescaled after windowing. The edges must satisfy `0 < w1 < w2 < Pi`, else `::freq`. The filter is then separable: for each axis in turn, every line is padded by `c = Floor[n/2]` samples before and `n - 1 - c` after. The padding is edge replication (`"Fixed"`), `mirror_index` reflection that does not repeat the edge (`"Reflected"`), modular wrap (`"Periodic"`), a constant (applied to the real part only of complex data), or nothing (`None`, which shortens the axis by `n - 1`). The padded line goes to `sig_fir_valid`, the valid-mode convolution engine, which writes the output line in place at its stride. An even kernel therefore sits half a sample late.

**Data structures.** The ingested `SigBuf` is a row-major `double` buffer (interleaved `(re, im)` for complex data). A float64 `NDArray` is borrowed without a copy, and a packed `List` is read the same way. Two full-size work buffers ping-pong between axes (`cur`, `nxt`), alongside one padded line of `L + n - 1` doubles and the `n`-tap kernel `h` and window `w`. `sig_emit(xb.like, ...)` builds the result in the input's form: a packed `List`, or an `NDArray` when the input was one. The head is on the `AWARE` list in `src/pack.c`, and `Compile[]` lowers it through rows in `src/signal/signal_compile_rows.h` (shapes `vk`, `vki`, `vkk`, `vkik`, dtype class `'W'`), which call this same builtin on the register's buffer.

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

- Band edges `{w1, w2}` are in radians per sample with `0 < w1 < w2 < Pi` (else `::freq`), or divided by `SampleRate` when that option is set.
- The kernel is `(Sin[Pi t] - Sin[w2 t] + Sin[w1 t])/(Pi t)` at `t = k - (n-1)/2` (an impulse minus the bandpass kernel for odd `n`), times the window (default `HammingWindow`, the 25/46 Hamming; a window head, a function, or `n` values). It is not rescaled, so a short kernel can have a DC gain well below 1 (about 0.59 for the 5-tap kernel above).
- The default length is about `2 Pi/d`, `d` the smallest of `w1`, `Pi - w2` and `w2 - w1`, capped at the data length.
- Output has the length of the data. `Padding`: `"Fixed"` (default), `"Reflected"`, `"Periodic"`, a constant, or `None` (each level shortened by `n - 1`).
- scipy: `firwin(n, [w1, w2]/Pi)` (a band stop, `pass_zero=True`) with `convolve(..., mode='same')`; `WindowedFilterKernel[{"Bandstop", {w1, w2}}, n]` gives that kernel, scaled to unit DC gain.
- Real or complex arrays of any rank, packed and `NDArray` input on the buffer, and `Compile[]` support. Machine precision only.
