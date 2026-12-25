# SavitzkyGolayMatrix

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SavitzkyGolayMatrix[{r}, n]`**

gives the 2r+1 Savitzky-Golay weights that evaluate the least-squares polynomial of degree n at the centre of the window; SavitzkyGolayMatrix\[{r}, n, d\] the d-th derivative. {r1, r2, ...} gives the separable multidimensional kernel (the outer product), and a single r means {r, r}. Use with ListCorrelate.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The 5 weights of the quadratic smoother

```mathematica
In[1]:= SavitzkyGolayMatrix[{2}, 2]
Out[1]= {-0.0857143, 0.342857, 0.485714, 0.342857, -0.0857143}
```

First-derivative weights; the zero centre weight is exactly 0.

```mathematica
In[2]:= SavitzkyGolayMatrix[{2}, 2, 1]
Out[2]= {-0.2, -0.1, 0.0, 0.1, 0.2}
```

Second-derivative weights of a cubic fit over 7 points

```mathematica
In[3]:= Round[SavitzkyGolayMatrix[{3}, 3, 2], 0.0001]
Out[3]= {0.119, 0.0, -0.0714, -0.0952, -0.0714, 0.0, 0.119}
```

Applied with ListCorrelate, the weights reproduce a quadratic exactly

```mathematica
In[4]:= ListCorrelate[SavitzkyGolayMatrix[{2}, 2], N[Range[8]^2]]
Out[4]= {9.0, 16.0, 25.0, 36.0}
```

And the derivative weights give its slope 2 t

```mathematica
In[5]:= ListCorrelate[SavitzkyGolayMatrix[{2}, 2, 1], N[Range[8]^2]]
Out[5]= {6.0, 8.0, 10.0, 12.0}
```

Smoothing weights sum to 1

```mathematica
In[6]:= Total[SavitzkyGolayMatrix[{4}, 3]]
Out[6]= 1.0
```

One radius per level gives the separable multidimensional kernel

```mathematica
In[7]:= Dimensions[SavitzkyGolayMatrix[{1, 2}, 1]]
Out[7]= {3, 5}
```

A single radius means {r, r}; the centre of this matrix is (17/35)^2

```mathematica
In[8]:= SavitzkyGolayMatrix[2, 2][[3, 3]]
Out[8]= 0.235918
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

**Algorithm.** `builtin_savitzky_golay_matrix` reads the radius (an integer meaning `{r, r}`, or a list with one radius per level), the degree `n` and the derivative order `d` (a scalar or a per-level list). It checks `n + 1 <= 2r + 1` and `d <= n` (`::deg`). For each level `sg_kernel(r, n, d, 0)` computes the weights `c = V (V^T V)^-1 L`. Here `V` is the `(2r + 1) x (n + 1)` Vandermonde matrix of offsets `-r … r`, and `L` is the derivative functional at the centre (`L_m = m!/(m - d)! pos^(m - d)`). Rather than one solve per weight, it does **one** Householder QR of `V`, solves `R^T w = L`, and applies the stored reflectors in reverse to `[w; 0]`, which is `Q [w; 0]`. The centre kernel is then made exactly symmetric (even `d`) or antisymmetric (odd `d`), so a structurally zero weight is exactly `0.` rather than `1e-17` roundoff. The multidimensional result is the outer product of the per-level kernels. The 1-D kernel is in correlation order, scipy's `savgol_coeffs(..., use='dot')`.

**Data structures.** One `W x k` matrix holding the reflectors in place, the `R` diagonal kept aside, and per-level kernel arrays. The output is a fresh float64 tensor through `sig_emit(NULL, …)`: packed when large, otherwise a List of Reals.

**Complexity / limits.** `O(W k^2)` per level for the QR (`W = 2r + 1`, `k = n + 1`) plus `O(Π W_i)` for the outer product. There is no `Compile[]` lowering: the rank of the answer is fixed by a literal argument.

**Attributes:** `Protected`.

## References

- A. Savitzky and M. J. E. Golay, *Smoothing and differentiation of data by simplified least squares procedures*, Anal. Chem. **36** (1964) 1627-1639.
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed. (Johns Hopkins University Press, 2013), §5.2 (Householder QR).
- Source: [`src/signal/savgol.c`](https://github.com/stblake/mathilda/blob/main/src/signal/savgol.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral.c)

## Notes & additional examples

### Notes

- `SavitzkyGolayMatrix[{r}, n, d]` gives the `2r + 1` weights `c` such that `c . window` is the
  `d`-th derivative at the window centre of the least-squares polynomial of degree `n`. The
  weights are in **correlation order**, as scipy's `savgol_coeffs(2r+1, n, d, use='dot')`, so
  use them with `ListCorrelate`; `ListConvolve` needs `Reverse`.
- The derivative is per sample: divide by `h^d` for a sample spacing `h` (as
  `SavitzkyGolayFilter`'s `SamplingPeriod` does).
- `{r1, r2, …}` gives the outer product of the 1-D kernels, and `d` may be a list with one
  order per level. A bare integer radius means a matrix.
- Requirements: `n + 1 <= 2r + 1` and `d <= n` (`::deg`). The weights come from one
  Householder QR of the Vandermonde matrix and are made exactly symmetric (even `d`) or
  antisymmetric (odd `d`). Machine reals.
- Not compiled: the rank of the answer is fixed by a literal argument. Filtering a signal is
  `SavitzkyGolayFilter`, which also handles the ends.
