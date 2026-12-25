# SavitzkyGolayFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SavitzkyGolayFilter[x, r, n]`**

smooths x with a Savitzky-Golay filter over windows of 2r+1 samples and polynomials of degree n; SavitzkyGolayFilter\[x, r, n, d\] gives the d-th derivative (scipy.signal.savgol\_filter, MATLAB sgolayfilt). Padding -\> Automatic fits the end windows; "Reflected", "Fixed", "Periodic" or a number extend the signal. SamplingPeriod -\> h scales a derivative by 1/h^d. A matrix is time x channels.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A quadratic passes unchanged, ends included

```mathematica
In[1]:= SavitzkyGolayFilter[N[Range[8]^2], 2, 2]
Out[1]= {1.0, 4.0, 9.0, 16.0, 25.0, 36.0, 49.0, 64.0}
```

A fourth argument gives the derivative: 2 t per sample

```mathematica
In[2]:= SavitzkyGolayFilter[N[Range[8]^2], 2, 2, 1]
Out[2]= {2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0}
```

The sample spacing scales a d-th derivative by 1/h^d

```mathematica
In[3]:= SavitzkyGolayFilter[N[Range[8]^2], 2, 2, 1, SamplingPeriod -> 0.5]
Out[3]= {4.0, 8.0, 12.0, 16.0, 20.0, 24.0, 28.0, 32.0}
```

By default the end windows are fitted and evaluated off-centre, as scipy's mode='interp'

```mathematica
In[4]:= Round[SavitzkyGolayFilter[{1., 3., 2., 5., 4., 6., 5., 8.}, 1, 1], 0.0001]
Out[4]= {1.5, 2.0, 3.3333, 3.6667, 5.0, 5.0, 6.3333, 7.3333}
```

A mirror extension changes only the end values

```mathematica
In[5]:= Round[SavitzkyGolayFilter[{1., 3., 2., 5., 4., 6., 5., 8.}, 1, 1, Padding -> "Reflected"], 0.0001]
Out[5]= {2.3333, 2.0, 3.3333, 3.6667, 5.0, 5.0, 6.3333, 6.0}
```

A periodic extension

```mathematica
In[6]:= Round[SavitzkyGolayFilter[{1., 3., 2., 5., 4., 6., 5., 8.}, 1, 1, Padding -> "Periodic"], 0.0001]
Out[6]= {4.0, 2.0, 3.3333, 3.6667, 5.0, 5.0, 6.3333, 4.6667}
```

The interior is a correlation with SavitzkyGolayMatrix

```mathematica
In[7]:= v = N[Range[10]^3]; Max[Abs[SavitzkyGolayFilter[v, 2, 2][[3 ;; -3]] - ListCorrelate[SavitzkyGolayMatrix[{2}, 2], v]]] < 10^-10
Out[7]= True
```

An NDArray in gives an NDArray out

```mathematica
In[8]:= SavitzkyGolayFilter[NDArray[N[Range[6]^2]], 1, 1]
Out[8]= NDArray[{0.666667, 4.66667, 9.66667, 16.6667, 25.6667, 35.6667}]
```

The head lowers inside Compile

```mathematica
In[9]:= csg = Compile[{{v, _Real, 1}}, SavitzkyGolayFilter[v, 2, 2]]; csg[N[Range[6]^2]]
Out[9]= {1.0, 4.0, 9.0, 16.0, 25.0, 36.0}
```

## Algorithm

savgol.c — Savitzky-Golay smoothing and differentiation.

```text
  SavitzkyGolayMatrix[{r}, n(, d)]       the 2r+1 weights that give the d-th
                                         derivative (default 0) at the centre
                                         of the least-squares polynomial of
                                         degree n, in correlation order (use
                                         with ListCorrelate; scipy
                                         savgol_coeffs(..., use='dot'))
  SavitzkyGolayMatrix[{r1, r2, ...}, n(, d)]  the separable k-dimensional
                                         kernel: the outer product of the
                                         1-D kernels (d may be a list, one
                                         per level)
  SavitzkyGolayMatrix[r, n(, d)]         the same as {r, r}: a matrix
  SavitzkyGolayFilter[x, r, n(, d)]      smooth (or differentiate) x with the
                                         window 2r+1 and degree n
                                         (scipy.signal.savgol_filter, MATLAB
                                         sgolayfilt). Padding -> Automatic
                                         fits the end windows (scipy
                                         mode='interp'); "Reflected",
                                         "Fixed", "Periodic" or a constant
                                         extend the signal instead.
                                         SamplingPeriod -> h divides a d-th
                                         derivative by h^d. A matrix is time
                                         x channels.
```

## Implementation notes

**Algorithm.** `builtin_savitzky_golay_filter` reads `x, r, n(, d)`, `Padding` and `SamplingPeriod`, and requires `0 <= d <= n < 2r + 1` (`::deg`). The centre kernel comes from `sg_kernel(r, n, d, 0)`, shared with `SavitzkyGolayMatrix`: one Householder QR of the window's Vandermonde matrix. With `Padding -> Automatic` (scipy `mode='interp'`), `2r` more kernels are built with the same routine evaluated off-centre. Positions `p - r` give the first `r` outputs from the first window, and positions `p + 1` give the last `r` outputs from the last window. These reproduce scipy's fit of a polynomial to each end window. The interior is a direct correlation with the centre kernel, in tap order and without bounds checks. With a padding rule instead (`"Reflected"`, `"Fixed"`, `"Periodic"` or a constant: scipy's `'mirror'`, `'nearest'`, `'wrap'`, `'constant'`), out-of-range taps read the extended signal through `sig_pad_index`. Every output is multiplied by `1/h^d` (`SamplingPeriod -> h`, scipy's `delta`).

**Data structures.** The centre kernel (`W` doubles), the `2r x W` table of end kernels, and an `N x nch` output written channel by channel at stride `nch` (time x channels). The result is emitted by `sig_emit` in the input's presentation. `Compile[]` rows `vii`, `viii`, `viik`, `viiik`.

**Complexity / limits.** `O(N W)` per channel for the filter, plus `O(r W k^2)` once for the end kernels (`W = 2r + 1`, `k = n + 1`). There is no FFT path. The default mode needs at least `2r + 1` samples (`::len`). Real data only; `Padding -> None` and `"Reversed"` are rejected (`::optx`).

**Attributes:** `Protected`.

## References

- A. Savitzky and M. J. E. Golay, *Smoothing and differentiation of data by simplified least squares procedures*, Anal. Chem. **36** (1964) 1627-1639.
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed. (Johns Hopkins University Press, 2013), §5.2 (Householder QR).
- Source: [`src/signal/savgol.c`](https://github.com/stblake/mathilda/blob/main/src/signal/savgol.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral.c)

## Notes & additional examples

### Notes

- `SavitzkyGolayFilter[x, r, n, d]` is `scipy.signal.savgol_filter(x, 2r+1, n, d)` and MATLAB's
  `sgolayfilt`. It uses windows of `2r + 1` samples, polynomials of degree `n`, and derivative
  order `d` (default 0), with `0 <= d <= n < 2r + 1`.
- Ends: `Padding -> Automatic` (default) is scipy's `mode='interp'`, and needs at least
  `2r + 1` samples (`::len`). The other settings extend the signal: `"Reflected"`
  (`'mirror'`), `"Fixed"` (`'nearest'`), `"Periodic"` (`'wrap'`) or a number (`'constant'`).
  Interior values agree with scipy's.
- `SamplingPeriod -> h` is scipy's `delta`. A matrix is time x channels. Real data, machine
  precision.
- Surfaces: plain, packed and `NDArray` input; the three- and four-argument forms compile,
  with or without option rules.
