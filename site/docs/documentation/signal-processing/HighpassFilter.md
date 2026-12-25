# HighpassFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`HighpassFilter[data, wc]`**

applies a highpass filter to data with a windowed-sinc kernel, frequencies in radians per sample (divided by SampleRate); HighpassFilter\[data, wc, n\] uses n taps and HighpassFilter\[data, wc, n, wfun\] the window wfun (a window function or n values; default HammingWindow). Padding -\> "Fixed" (default), "Reflected", "Periodic", a constant or None. An array is filtered along every level.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

A slow sine plus an alternation at the Nyquist frequency

```mathematica
In[1]:= data = Table[Sin[0.3 k] + 0.5 (-1)^k, {k, 0, 11}];
```

The default kernel keeps the alternation and removes the sine

```mathematica
In[2]:= Round[HighpassFilter[data, 2.0], 0.001]
Out[2]= {0.177, -0.389, 0.445, -0.439, 0.443, -0.438, 0.443, -0.438, 0.442, -0.441, 0.415, -0.262}
```

With a kernel length of 5 an impulse shows the kernel: centre tap 1 - wc/Pi, times the window

```mathematica
In[3]:= HighpassFilter[UnitVector[7, 4], 2.0, 5, Padding -> 0]
Out[3]= {0.0, 0.0104738, -0.157303, 0.36338, -0.157303, 0.0104738, 0.0}
```

A fourth argument replaces the default Hamming window

```mathematica
In[4]:= Chop[HighpassFilter[UnitVector[7, 4], 2.0, 5, BlackmanWindow, Padding -> 0]]
Out[4]= {0, 0, -0.098409, 0.36338, -0.098409, 0, 0}
```

The Padding option decides what the kernel sees beyond each end

```mathematica
In[5]:= Table[Round[HighpassFilter[{1, 2, 3, 4, 5, 6}, 1.5, 5, Padding -> p], 0.001], {p, {"Fixed", "Reflected", "Periodic", 0}}]
Out[5]= {{-0.003, 0.345, 0.521, 0.694, 0.869, 1.218}, {-0.179, 0.343, 0.521, 0.694, 0.871, 1.394}, {-0.874, 0.335, 0.521, 0.694, 0.879, 2.088}, {0.172, 0.347, 0.521, 0.694, 0.881, 2.265}}
```

With no padding only the n - 8 fully overlapped outputs remain

```mathematica
In[6]:= Round[HighpassFilter[data, 2.0, 9, Padding -> None], 0.001]
Out[6]= {0.48, -0.489, 0.48, -0.488}
```

A matrix is filtered separably, along both levels

```mathematica
In[7]:= Round[HighpassFilter[{{1, 2, 1}, {2, 4, 2}, {1, 2, 1}}, 2.0, 3], 0.0001]
Out[7]= {{0.0829, 0.1947, 0.0829}, {0.1947, 0.4575, 0.1947}, {0.0829, 0.1947, 0.0829}}
```

A packed two-tone signal

```mathematica
In[8]:= sig = Table[Sin[0.2 k] + Sin[2.5 k], {k, 0, 199}];
```

A 41-tap kernel isolates the fast tone

```mathematica
In[9]:= Round[Max[Abs[Take[HighpassFilter[sig, 1.75, 41], {50, 150}] - Table[Sin[2.5 k], {k, 49, 149}]]], 0.001]
Out[9]= 0.002
```

The kernel is not renormalised, so a little DC leaks through a finite window

```mathematica
In[10]:= Round[Total[HighpassFilter[UnitVector[41, 21], 1.75, 41, Padding -> 0]], 0.0001]
Out[10]= -0.0004
```

## Implementation notes

**Algorithm.** `builtin_highpass_filter` calls the shared `band_filter(res, B_HIGH, ...)` in `firdesign.c`. `options_extract` strips `Padding` and `SampleRate`, the frequencies are read with `sig_scalar_real` and divided by the sample rate, and the data go through `sig_buf_ingest(..., SIG_ANYRANK | SIG_COMPLEX | SIG_NONEMPTY)`. The kernel length `n` is the third argument or, for `Automatic`, `default_length`: `2 h + 1` with `h = Round[Pi/d]` (one more when `h` is odd and `Pi/d >= h`), where `d` is the distance of `wc` from 0 and from `Pi`, capped at the data length. Tap `k` is the ideal response `ideal()`, `(sin(Pi t) - sin(wc t))/(Pi t)` (centre tap `1 - wc/Pi`), where `sinpi_half` gives `sin(Pi t)` exactly for the integer and half-integer offsets that occur, at `t = k - (n-1)/2`, times the window value at `x = k/(n-1) - 1/2`. `window_values` gets that value from a known window head through `sig_window_eval` (the default is `HammingWindow`), from an explicit list of `n` numbers, or by evaluating an arbitrary function `wfun[x]`. The kernel is not rescaled after windowing. A cutoff `>= Pi` gives `::freq`. The filter is then separable: for each axis in turn, every line is padded by `c = Floor[n/2]` samples before and `n - 1 - c` after. The padding is edge replication (`"Fixed"`), `mirror_index` reflection that does not repeat the edge (`"Reflected"`), modular wrap (`"Periodic"`), a constant (applied to the real part only of complex data), or nothing (`None`, which shortens the axis by `n - 1`). The padded line goes to `sig_fir_valid`, the valid-mode convolution engine, which writes the output line in place at its stride. An even kernel therefore sits half a sample late.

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

- Frequencies are in radians per sample (`0 < wc < Pi`), or divided by `SampleRate` when that option is set.
- The kernel is the ideal response `(Sin[Pi t] - Sin[wc t])/(Pi t)` at `t = k - (n-1)/2` times the window (default `HammingWindow`, the 25/46 Hamming; also a window head, a function, or `n` values). Unlike `LowpassFilter`'s, it is not rescaled.
- Output has the length of the data; `Padding` is `"Fixed"` (default), `"Reflected"`, `"Periodic"`, a constant, or `None`. The default length is about `2 Pi/d` (`d` the distance of `wc` from 0 and `Pi`), capped at the data length.
- scipy: `firwin(n, wc/Pi, pass_zero=False)` with `convolve(..., mode='same')` is the nearest equivalent (`firwin` scales its kernel to unit gain at Nyquist; `WindowedFilterKernel[{"Highpass", wc}, n]` reproduces it).
- Real or complex arrays of any rank, packed and `NDArray` input on the buffer, and `Compile[]` support. Machine precision only.
