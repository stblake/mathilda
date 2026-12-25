# BandpassFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`BandpassFilter[data, {w1, w2}]`**

applies a bandpass filter to data with a windowed-sinc kernel, frequencies in radians per sample (divided by SampleRate); BandpassFilter\[data, {w1, w2}, n\] uses n taps and BandpassFilter\[data, {w1, w2}, n, wfun\] the window wfun (a window function or n values; default HammingWindow). Padding -\> "Fixed" (default), "Reflected", "Periodic", a constant or None. An array is filtered along every level.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

Three tones: slow, middle and fast

```mathematica
In[1]:= data = Table[Sin[0.2 k] + Sin[1.0 k] + Sin[2.5 k], {k, 0, 15}];
```

The default kernel keeps mostly the middle tone

```mathematica
In[2]:= Round[BandpassFilter[data, {0.6, 1.5}], 0.01]
Out[2]= {0.01, 0.44, 0.58, 0.16, -0.46, -0.61, -0.08, 0.66, 0.91, 0.47, -0.28, -0.64, -0.29, 0.32, 0.48, 0.14}
```

With a kernel length of 5 an impulse shows the kernel: centre tap (w2 - w1)/Pi

```mathematica
In[3]:= BandpassFilter[UnitVector[7, 4], {0.6, 1.5}, 5, Padding -> 0]
Out[3]= {0.0, -0.010946, 0.0748811, 0.286479, 0.0748811, -0.010946, 0.0}
```

A list of n window values; all ones is the plain truncated ideal response

```mathematica
In[4]:= BandpassFilter[UnitVector[7, 4], {0.6, 1.5}, 5, {1, 1, 1, 1, 1}, Padding -> 0]
Out[4]= {0.0, -0.125879, 0.137781, 0.286479, 0.137781, -0.125879, 0.0}
```

A window head as the fourth argument

```mathematica
In[5]:= Round[BandpassFilter[data, {0.6, 1.5}, 9, BlackmanWindow], 0.01]
Out[5]= {0.14, 0.44, 0.47, 0.36, -0.11, -0.12, 0.29, 0.61, 0.93, 0.54, 0.09, -0.09, -0.06, 0.47, 0.51, 0.23}
```

The Padding option sets how the ends are extended

```mathematica
In[6]:= Round[BandpassFilter[data, {0.6, 1.5}, 9, Padding -> "Periodic"], 0.01]
Out[6]= {0.03, 0.33, 0.5, 0.27, -0.23, -0.29, 0.15, 0.65, 0.91, 0.52, -0.03, -0.3, -0.13, 0.42, 0.5, 0.05}
```

With no padding a 16-sample list and an 11-tap kernel leave 6 outputs

```mathematica
In[7]:= Length[BandpassFilter[data, {0.6, 1.5}, 11, Padding -> None]]
Out[7]= 6
```

A matrix is filtered separably, along both levels

```mathematica
In[8]:= Round[BandpassFilter[{{0, 1, 0, 1}, {1, 0, 1, 0}, {0, 1, 0, 1}, {1, 0, 1, 0}}, {1.0, 2.0}, 3], 0.001]
Out[8]= {{0.001, 0.102, 0.002, 0.103}, {0.102, 0.002, 0.101, 0.002}, {0.002, 0.101, 0.002, 0.102}, {0.103, 0.002, 0.102, 0.001}}
```

A longer packed version of the three tones

```mathematica
In[9]:= sig = Table[Sin[0.2 k] + Sin[1.0 k] + Sin[2.5 k], {k, 0, 199}];
```

A 41-tap kernel isolates the middle tone

```mathematica
In[10]:= Round[Max[Abs[Take[BandpassFilter[sig, {0.6, 1.5}, 41], {50, 150}] - Table[Sin[1.0 k], {k, 49, 149}]]], 0.001]
Out[10]= 0.004
```

With SampleRate the band edges are in radians per second

```mathematica
In[11]:= BandpassFilter[sig, {6., 15.}, 41, SampleRate -> 10] == BandpassFilter[sig, {0.6, 1.5}, 41]
Out[11]= True
```

## Implementation notes

**Algorithm.** `builtin_bandpass_filter` calls the shared `band_filter(res, B_BP, ...)` in `firdesign.c`. `options_extract` strips `Padding` and `SampleRate`, the frequencies are read with `sig_scalar_real` and divided by the sample rate, and the data go through `sig_buf_ingest(..., SIG_ANYRANK | SIG_COMPLEX | SIG_NONEMPTY)`. The kernel length `n` is the third argument or, for `Automatic`, `default_length`: `2 h + 1` with `h = Round[Pi/d]` (one more when `h` is odd and `Pi/d >= h`), where `d` is the smallest of `w1`, `Pi - w2` and `w2 - w1`, capped at the data length. Tap `k` is the ideal response `ideal()`, `(sin(w2 t) - sin(w1 t))/(Pi t)` (centre tap `(w2 - w1)/Pi`), at `t = k - (n-1)/2`, times the window value at `x = k/(n-1) - 1/2`. `window_values` gets that value from a known window head through `sig_window_eval` (the default is `HammingWindow`), from an explicit list of `n` numbers, or by evaluating an arbitrary function `wfun[x]`. The kernel is not rescaled after windowing. The edges must satisfy `0 < w1 < w2 < Pi`, else `::freq`. The filter is then separable: for each axis in turn, every line is padded by `c = Floor[n/2]` samples before and `n - 1 - c` after. The padding is edge replication (`"Fixed"`), `mirror_index` reflection that does not repeat the edge (`"Reflected"`), modular wrap (`"Periodic"`), a constant (applied to the real part only of complex data), or nothing (`None`, which shortens the axis by `n - 1`). The padded line goes to `sig_fir_valid`, the valid-mode convolution engine, which writes the output line in place at its stride. An even kernel therefore sits half a sample late.

**Data structures.** The ingested `SigBuf` is a row-major `double` buffer (interleaved `(re, im)` for complex data). A float64 `NDArray` is borrowed without a copy, and a packed `List` is read the same way. Two full-size work buffers ping-pong between axes (`cur`, `nxt`), alongside one padded line of `L + n - 1` doubles and the `n`-tap kernel `h` and window `w`. `sig_emit(xb.like, ...)` builds the result in the input's form: a packed `List`, or an `NDArray` when the input was one. The head is on the `AWARE` list in `src/pack.c`, and `Compile[]` lowers it through rows in `src/signal/signal_compile_rows.h` (shapes `vk`, `vki`, `vkk`, `vkik`, dtype class `'W'`), which call this same builtin on the register's buffer.

**Complexity / limits.** For `N` elements of a rank-`r` array there are `r` passes. In each, `sig_fir_valid` either runs the direct sum, `O(N n)` (vectorised tap-major over blocks of 1024 contiguous outputs, with the same summation order and so the same bits), or overlap-save with real FFTs of a 2/3/5/7-smooth block of about `max(8 n, 1024)` points, `O(N log n)`. The choice comes from a measured cost model (`sig_fir_prefers_fft`: never below 12 taps or 64 outputs, crossover at roughly 12-16 taps on long signals). Machine precision only. Exact input is numericalised, and a symbolic leaf, a non-numeric window, or `Padding -> None` with a kernel longer than an axis leaves the call unevaluated. Diagnostics `::freq`, `::win` and `::optx` go through `mth_message`.

**Attributes:** `Protected`.

## References

- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010), §7.5 (FIR design by windowing) and §8.7 (overlap-save block convolution).
- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proc. IEEE **66** (1978) 51-83.
- Source: [`src/signal/firdesign.c`](https://github.com/stblake/mathilda/blob/main/src/signal/firdesign.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_eval_timestamps.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval_timestamps.c)
- Tests: [`tests/test_signal_firdesign.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_firdesign.c)

## Notes & additional examples

### Notes

- Band edges `{w1, w2}` are in radians per sample with `0 < w1 < w2 < Pi` (else `::freq`), or divided by `SampleRate` when that option is set.
- The kernel is `(Sin[w2 t] - Sin[w1 t])/(Pi t)` at `t = k - (n-1)/2`, times the window sampled at `k/(n-1) - 1/2` (default `HammingWindow`, the 25/46 Hamming; a window head, a function of one argument, or `n` values). It is not rescaled, so the passband gain is close to, not exactly, 1.
- The default length is about `2 Pi/d` with `d` the smallest of `w1`, `Pi - w2` and `w2 - w1`, capped at the data length: a narrow band needs a long kernel.
- Output has the length of the data. `Padding`: `"Fixed"` (edge replication, default), `"Reflected"`, `"Periodic"`, a constant, or `None`.
- scipy: `firwin(n, [w1, w2]/Pi, pass_zero=False)` with `convolve(..., mode='same')` is the nearest equivalent; `WindowedFilterKernel[{"Bandpass", {w1, w2}}, n]` gives that kernel, scaled to unit gain at the band centre.
- Real or complex arrays of any rank, packed and `NDArray` input on the buffer, and `Compile[]` support. Machine precision only.
