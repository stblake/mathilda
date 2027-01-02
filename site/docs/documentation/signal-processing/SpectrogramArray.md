# SpectrogramArray

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SpectrogramArray[list, n, d, w]`**

gives the Fourier transforms of the partitions of length n starting every d samples (Ceiling\[Length\[list\]/d\] of them, the last padded with the final sample), each multiplied by the window w. Defaults: n = 2^Round\[Log2\[Length\[list\]\]/2 + 1\], d = Round\[n/3\], FourierParameters -\> {1, -1}. Machine precision.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

The transforms of the partitions {1, 2} and {3, 4}, one row each; always complex

```mathematica
In[1]:= SpectrogramArray[{1, 2, 3, 4}, 2, 2]
Out[1]= {{3.0 + 0.0*I, -1.0 + 0.0*I}, {7.0 + 0.0*I, -1.0 + 0.0*I}}
```

There are Ceiling[5/2] rows; the last partition is padded with the final sample

```mathematica
In[2]:= SpectrogramArray[{1, 2, 3, 4, 5}, 2, 2]
Out[2]= {{3.0 + 0.0*I, -1.0 + 0.0*I}, {7.0 + 0.0*I, -1.0 + 0.0*I}, {10.0 + 0.0*I, 0.0 + 0.0*I}}
```

A tone that jumps from 1/8 to 1/4 cycles per sample halfway through

```mathematica
In[3]:= x = N[Table[If[k < 64, Sin[2 Pi k/8], Sin[2 Pi k/4]], {k, 0, 127}]];
```

The strongest bin of each 32-sample frame moves from 5 to 9: (k - 1)/32 cycles per sample

```mathematica
In[4]:= Ordering[Abs[#], -1][[1]] & /@ SpectrogramArray[x, 32, 32][[All, 1 ;; 16]]
Out[4]= {5, 5, 9, 9}
```

A linear chirp whose frequency rises from 0 to 1/4

```mathematica
In[5]:= y = N[Table[Sin[2 Pi k^2/2048], {k, 0, 255}]];
```

The spectrogram tracks the chirp frame by frame

```mathematica
In[6]:= Ordering[Abs[#], -1][[1]] & /@ SpectrogramArray[y, 32, 32][[All, 1 ;; 17]]
Out[6]= {1, 2, 3, 4, 5, 6, 7, 8}
```

The defaults: n = 2^Round[Log2[128]/2 + 1] = 16 and offset Round[16/3] = 5, so 26 rows

```mathematica
In[7]:= Dimensions[SpectrogramArray[x]]
Out[7]= {26, 16}
```

A window function tapers each partition and spreads a tone over neighbouring bins

```mathematica
In[8]:= Round[Abs[SpectrogramArray[x, 16, 64, HannWindow]][[All, 1 ;; 9]], 0.01]
Out[8]= {{0.07, 2.08, 3.74, 2.06, 0.09, 0.03, 0.02, 0.01, 0.01}, {0.02, 0.04, 0.1, 2.05, 3.75, 2.05, 0.1, 0.04, 0.02}}
```

The unitary convention instead of the default {1, -1}

```mathematica
In[9]:= SpectrogramArray[{1, 2, 3, 4}, 2, 2, FourierParameters -> {0, 1}]
Out[9]= {{2.12132 + 0.0*I, -0.707107 + 0.0*I}, {4.94975 + 0.0*I, -0.707107 + 0.0*I}}
```

An NDArray signal gives an NDArray matrix

```mathematica
In[10]:= Head[SpectrogramArray[NDArray[x], 32, 16]]
Out[10]= NDArray
```

## Implementation notes

**Algorithm.** `builtin_spectrogram_array` parses `FourierParameters` (default `{1, -1}`), ingests the signal with `sig_buf_ingest`, and computes the defaults `n = 2^round_even(Log2[L]/2 + 1)` and `d = round_even(n/3)` (`round_even` rounds half to even). The window comes from the same `window_weights` helper as `PeriodogramArray`. There are `Ceiling[L/d]` rows; row `r` copies samples `r d .. r d + n - 1`, clamping an index past the end to the final sample, multiplies by the window, transforms with `dft_b` (`sig_fft_c2c` (FFTW with cached `FFTW_ESTIMATE` plans when built with `USE_FFTW`, otherwise the in-tree radix-2 + Bluestein fallback in `src/signal/sig_fft.c`), gathered for `|b| > 1`) and scales by `n^(-(1 - a)/2)`.

**Data structures.** A `rows x n` interleaved complex output buffer filled row by row from one reused `2n`-double FFT buffer; `sig_emit` returns it as a packed complex matrix, or an `NDArray` when the signal was one. The element type is always complex, independent of the data.

**Complexity / limits.** `O(rows n log n)`, about `O((L/d) n log n)`. Machine precision only. Lowered in `Compile[]` via the `A_NDFNV` rows of `signal_compile_rows.h` (result type `'C'`, rank 2). `ShortTimeFourier` obtains its data by evaluating this head on the same arguments.

**Attributes:** `Protected`.

## References

**See also:** [FourierParameters](../../fourier-transforms/FourierParameters/)

- J. B. Allen and L. R. Rabiner, *A unified approach to short-time Fourier analysis and synthesis*, Proc. IEEE **65** (1977) 1558-1564.
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed. (Pearson, 2010).
- M. Frigo and S. G. Johnson, *The Design and Implementation of FFTW3*, Proc. IEEE **93** (2005) 216-231.
- Source: [`src/signal/spectrum.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spectrum.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_psd.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_psd.c)

## Notes & additional examples

### Notes

- Row `r` is `Fourier[w Take[x, {(r - 1) d + 1, (r - 1) d + n}], FourierParameters -> {1, -1}]`, indices past the end reading the final sample. Rows are time and columns frequency: column `k` is `(k - 1)/n` cycles per sample, the upper half mirroring the lower half for real data.
- Defaults: `n = 2^Round[Log2[Length[x]]/2 + 1]` (round half to even), `d = Round[n/3]`, no window. A window is a list of `n` weights or a window function sampled at `-1/2 + k/(n - 1)`.
- The result is a complex matrix even when the imaginary parts vanish; take `Abs[...]^2` for a power spectrogram. `ShortTimeFourier` wraps the same matrix in an object that `InverseShortTimeFourier` can invert.
- Unlike `scipy.signal.spectrogram` / `stft` there is no detrending, scaling by the window or one-sided folding, and the end is padded by repetition rather than zeros.
- Machine precision; plain, packed and `NDArray` inputs agree bit for bit, and the head compiles in `Compile[]` (a rank-2 complex result).
- See also: `ShortTimeFourier`, `PeriodogramArray`, `WelchSpectrum`, `Fourier`.
