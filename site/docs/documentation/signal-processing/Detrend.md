# Detrend

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Detrend[x]`**

removes the least-squares straight line from x; Detrend\[x, n\] removes the least-squares polynomial of degree n (0: the mean); Detrend\[x, n, {b1, b2, ...}\] fits each segment between the 1-based breakpoints on its own (scipy.signal.detrend, MATLAB detrend). A matrix is time x channels. Machine precision.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

The least-squares straight line is removed

```mathematica
In[1]:= Detrend[{1., 3., 2., 4., 3., 5.}]
Out[1]= {-0.428571, 0.942857, -0.685714, 0.685714, -0.942857, 0.428571}
```

Degree 0 removes the mean

```mathematica
In[2]:= Detrend[{2., 4., 6., 4.}, 0]
Out[2]= {-2.0, 0.0, 2.0, 0.0}
```

A straight line leaves the curvature of a quadratic behind

```mathematica
In[3]:= Round[Detrend[N[Range[8]^2], 1], 0.0001]
Out[3]= {7.0, 1.0, -3.0, -5.0, -5.0, -3.0, 1.0, 7.0}
```

Degree 2 removes a quadratic trend completely

```mathematica
In[4]:= Chop[Detrend[N[Range[8]^2], 2]]
Out[4]= {0, 0, 0, 0, 0, 0, 0, 0}
```

A breakpoint at position 4 fits [1, 4) and [4, 6] separately

```mathematica
In[5]:= Chop[Detrend[{1., 2., 3., 10., 20., 30.}, 1, {4}]]
Out[5]= {0, 0, 0, 0, 0, 0}
```

A matrix is time x channels: each column is detrended

```mathematica
In[6]:= Round[Detrend[{{1., 10.}, {2., 30.}, {3., 20.}}], 0.0001]
Out[6]= {{0.0, -5.0}, {0.0, 10.0}, {0.0, -5.0}}
```

An NDArray in gives an NDArray out

```mathematica
In[7]:= Detrend[NDArray[{1., 3., 2., 4.}]]
Out[7]= NDArray[{-0.3, 0.9, -0.9, 0.3}]
```

The head lowers inside Compile

```mathematica
In[8]:= cdt = Compile[{{v, _Real, 1}}, Detrend[v, 0]]; cdt[{2., 4., 6., 4.}]
Out[8]= {-2.0, 0.0, 2.0, 0.0}
```

## Algorithm

detrend.c — polynomial trend removal and polynomial division.

```text
  Detrend[x]                  remove the least-squares straight line
  Detrend[x, n]               remove the least-squares polynomial of degree
                              n (0: the mean)   (MATLAB detrend(x, n))
  Detrend[x, n, {b1, b2, ...}] fit each segment [1, b1), [b1, b2), ... on
                              its own (scipy.signal.detrend's bp: the
                              breakpoints are 1-based positions)
  PolynomialDeconvolve[b, a]  {q, r} with b == ListConvolve-style
                              polynomial product a q + r (descending
                              coefficients; r has Length[b] entries),
                              scipy.signal.deconvolve / MATLAB deconv
```

A matrix x is time x channels. Machine precision.

## Implementation notes

**Algorithm.** `builtin_detrend` reads the degree (default 1, a nonnegative `Integer`) and ingests a real rank-1 or rank-2 signal (time x channels). Breakpoints are 1-based positions, strictly increasing and within `[1, n + 1]`. They are converted to 0-based segment starts; a leading 1 is accepted and ignored. Each segment of each channel goes to `detrend_seg`. It maps the segment's sample indices to `t = 2 i/(L - 1) - 1` on `[-1, 1]`, which keeps the Vandermonde matrix well conditioned. It builds the `L x k` matrix of powers (`k = deg + 1`, capped at `L`, so a short segment is interpolated) and solves the least-squares problem with `sig_lstsq`, a Householder QR with a rank test at `1e-14` of the largest pivot. It then subtracts the fitted polynomial, evaluated by Horner's rule, in place at stride `nch`. For degrees 0 and 1 this is `scipy.signal.detrend`'s `'constant'`/`'linear'` fit, segment by segment as with scipy's `bp`.

**Data structures.** A copy of the ingested buffer is detrended in place; each segment uses a temporary `L x k` matrix and right-hand side. The result is emitted by `sig_emit` in the input's presentation (`NDArray` in, `NDArray` out; large Lists packed). `Compile[]` rows `v`, `vi`, `vik`.

**Complexity / limits.** `O(L k^2)` per segment, so `O(n k^2)` per channel. Real data only: a complex sample makes the ingest fail and the call stays unevaluated. An invalid degree gives `::deg`, invalid breakpoints `::bp`. MATLAB's breakpoint option makes the fit continuous, which this head does not.

**Attributes:** `Protected`.

## References

- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed. (Johns Hopkins University Press, 2013), §5.2-5.3 (Householder QR and linear least squares).
- Source: [`src/signal/detrend.c`](https://github.com/stblake/mathilda/blob/main/src/signal/detrend.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spectral.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spectral.c)

## Notes & additional examples

### Notes

- This is `scipy.signal.detrend` (`type='linear'`, and `'constant'` for degree 0) and MATLAB's
  `detrend(x, n)` for higher degrees. The values agree with scipy's.
- `Detrend[x, n, {b1, b2, …}]` fits each segment `[1, b1)`, `[b1, b2)`, … on its own. The
  breakpoints are strictly increasing **1-based** positions (scipy's `bp`, which is 0-based).
  MATLAB instead makes the fit continuous across breakpoints, so its values differ.
- The fit is a Householder-QR least-squares solve on an abscissa scaled to `[-1, 1]`, so high
  degrees stay well conditioned. A segment with fewer points than coefficients is
  interpolated, so it detrends to zero.
- Real data only, machine precision; a matrix is time x channels.
- Surfaces: plain, packed and `NDArray` input; `Detrend[v]`, `[v, n]` and `[v, n, bp]` compile.
