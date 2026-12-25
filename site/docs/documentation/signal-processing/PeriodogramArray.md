# PeriodogramArray

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PeriodogramArray[list]`**

gives the squared magnitude of the Fourier transform of list. PeriodogramArray\[list, n, d, w\] averages it over the partitions of length n with offset d, each multiplied by the window w (a window function or a list of weights), scaled by n/Total\[w^2\]. Option FourierParameters (default {0, 1}). Machine precision.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The squared magnitude of the unitary transform; bin 1 is zero frequency

```mathematica
In[1]:= PeriodogramArray[{1, 2, 3, 4}]
Out[1]= {25.0, 2.0, 1.0, 2.0}
```

With the default FourierParameters -> {0, 1} the periodogram sums to the signal energy (Parseval)

```mathematica
In[2]:= Total[PeriodogramArray[{1, 2, 3, 4}]] == Total[{1, 2, 3, 4}^2]
Out[2]= True
```

Two tones, at 2 and 5 cycles per 16 samples

```mathematica
In[3]:= x = N[Table[Sin[2 Pi 2 k/16] + Sin[2 Pi 5 k/16]/2, {k, 0, 15}]];
```

The power appears at bins 3 and 6 and their mirror images 12 and 15

```mathematica
In[4]:= Round[PeriodogramArray[x], 0.001]
Out[4]= {0.0, 0.0, 4.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 4.0, 0.0}
```

The mean over the partitions of length 4 with offset 2

```mathematica
In[5]:= PeriodogramArray[{1., 2., 3., 4., 3., 2.}, 4, 2]
Out[5]= {30.5, 1.5, 0.5, 1.5}
```

A list of weights windows each partition; the result is rescaled by n/Total[w^2]

```mathematica
In[6]:= PeriodogramArray[{1, 2, 3, 4, 5, 6}, 4, 2, {1., .5, .5, 1.}]
Out[6]= {47.7, 5.1, 2.5, 5.1}
```

A window function is sampled at -1/2 + k/(n - 1)

```mathematica
In[7]:= Round[PeriodogramArray[x, 8, 4, HannWindow], 0.001]
Out[7]= {0.247, 1.004, 0.484, 0.213, 0.055, 0.213, 0.484, 1.004}
```

The unnormalised signal-processing convention

```mathematica
In[8]:= PeriodogramArray[{1, 2, 3, 4}, FourierParameters -> {1, -1}]
Out[8]= {100.0, 8.0, 4.0, 8.0}
```

An NDArray argument gives an NDArray result

```mathematica
In[9]:= PeriodogramArray[NDArray[{1., 2., 3., 4.}]]
Out[9]= NDArray[{25.0, 2.0, 1.0, 2.0}]
```

## Implementation notes

**Algorithm.** `builtin_periodogram_array` strips `FourierParameters` with `options_extract` and `parse_fp` (integers `{a, b}`, `b != 0`), reads the signal with `sig_buf_ingest` (rank 1, real or complex, non-empty), and resolves `n` (default the length) and `d` (default `n`). `window_weights` turns the fourth argument into `n` doubles: a list or `NDArray` of exactly `n` weights, a known window head evaluated by `sig_window_eval` at `-1/2 + k/(n - 1)`, or any other function applied to those points through the evaluator. For each of the `(L - n)/d + 1` complete partitions the windowed segment is transformed by `dft_b`, which runs `sig_fft_c2c` (FFTW with cached `FFTW_ESTIMATE` plans when built with `USE_FFTW`, otherwise the in-tree radix-2 + Bluestein fallback in `src/signal/sig_fft.c`) with the sign of `b` and, for `|b| > 1`, gathers bin `(|b| s) mod n`; the squared magnitudes are accumulated. The mean is finally scaled by `n^(a - 1) n / Total[w^2]`, so `{0, 1}` with no window satisfies Parseval.

**Data structures.** One interleaved `(re, im)` FFT buffer and a scratch buffer of `2n` doubles, reused across partitions, and an `n`-double accumulator. A float64 or complex128 `NDArray` is borrowed without a copy; `sig_emit_vec` builds the result in the presentation of the input (an `NDArray` for an `NDArray`, a packed List otherwise).

**Complexity / limits.** `O(S n log n)` for `S` partitions. Machine precision only; a symbolic element makes the ingest fail and the call stays unevaluated, and a partition longer than the data issues `PeriodogramArray::part`. Lowered in `Compile[]` through the `A_NDFNV` delegate rows in `src/signal/signal_compile_rows.h` (shapes `v`, `vi`, `vii`, `viik`, `viia`), which call the same builtin on the compiled buffers.

**Attributes:** `Protected`.

## References

- M. S. Bartlett, *Smoothing periodograms from time series with continuous spectra*, Nature **161** (1948) 686-687.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010).
- M. Frigo and S. G. Johnson, *The Design and Implementation of FFTW3*, Proc. IEEE **93** (2005) 216-231.
- Source: [`src/signal/spectrum.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectrum.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_psd.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_psd.c)

## Notes & additional examples

### Notes

- `PeriodogramArray[x, n, d, w]` is the mean over `Partition[x, n, d]` (incomplete partitions dropped) of `Abs[Fourier[w seg, FourierParameters -> {a, b}]]^2 n/Total[w^2]`; the defaults are `n = Length[x]`, `d = n`, no window and `FourierParameters -> {0, 1}`.
- Positions are FFT bins: position `k` is the frequency `(k - 1)/n` cycles per sample, and the upper half mirrors the lower half for real data. For a frequency axis, scipy-style scaling and a one-sided spectrum use `WelchSpectrum` (`SegmentLength -> All, Window -> "Boxcar"` is `scipy.signal.periodogram`).
- Bartlett's method is the rectangular-window, `d = n` case; overlapping windowed partitions give Welch's method without detrending.
- Machine precision only: exact input is numericalised; a symbolic element, or a partition longer than the data (`PeriodogramArray::part`), leaves the call unevaluated.
- Plain, packed and `NDArray` inputs give the same bits; the head compiles in `Compile[]` (all four argument shapes, a window list or a literal window head).
- See also: `SpectrogramArray`, `WelchSpectrum`, `MultitaperSpectrum`, `CepstrumArray`.
