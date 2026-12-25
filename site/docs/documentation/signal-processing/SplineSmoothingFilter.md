# SplineSmoothingFilter

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SplineSmoothingFilter[m, lambda]`**

applies the smoothing cubic-spline filter with regularisation lambda (default 5) to a matrix (spline\_filter).

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

A smooth surface plus a checkerboard of noise

```mathematica
In[1]:= m2 = Table[Sin[0.3 i] Cos[0.2 j] + 0.1 (-1)^(i + j), {i, 0, 39}, {j, 0, 39}];
```

Four raw values along a row

```mathematica
In[2]:= Round[m2[[20, 18 ;; 21]], 0.0001]
Out[2]= {0.6324, 0.3938, 0.5356, 0.26}
```

The default regularisation lambda = 5 removes the checkerboard

```mathematica
In[3]:= Round[SplineSmoothingFilter[m2][[20, 18 ;; 21]], 0.0001]
Out[3]= {0.5076, 0.4709, 0.4153, 0.3432}
```

A smaller lambda smooths less

```mathematica
In[4]:= Round[SplineSmoothingFilter[m2, 0.5][[20, 18 ;; 21]], 0.0001]
Out[4]= {0.53, 0.4913, 0.4336, 0.3581}
```

With lambda = 0 the interpolating spline sampled at its knots gives the data back, up to the 1e-6 boundary sums at the edges

```mathematica
In[5]:= Max[Abs[SplineSmoothingFilter[m2, 0] - m2]] < 10^-6
Out[5]= True
```

The result has the shape of the input

```mathematica
In[6]:= Dimensions[SplineSmoothingFilter[m2]]
Out[6]= {40, 40}
```

An NDArray is filtered on its buffer and stays an NDArray

```mathematica
In[7]:= Head[SplineSmoothingFilter[NDArray[m2]]]
Out[7]= NDArray
```

## Implementation notes

**Algorithm.** `builtin_spline_smoothing_filter` is scipy's `spline_filter`. With `lambda` from the second argument (default 5, `>= 0`), it evaluates `SplineFilterCoefficients[m, {"Cubic", lambda}]`, the `cspline2d` path of the coefficient head: separable mirror-symmetric second-order (smoothing) or first-order (`lambda <= 1/144`) recursions along rows and then columns. It then re-samples the spline at its knots by convolving the coefficients with the cubic B-spline's samples `{1, 4, 1}/6`, first along each row and then along each column, with the half-sample symmetric boundary of scipy's `sepfir2d` (`x[-1] = x[0]`, `x[n] = x[n-1]`, the `MI` macro). scipy rounds that kernel to single precision. Mathilda uses it exactly, so the two agree to about `1.4e-7`. With `lambda = 0` the composition is the identity up to the `1e-6` precision of the boundary sums.

**Data structures.** The matrix is ingested once (`SIG_RANK2`) to fix the presentation, and the coefficient matrix comes back from the evaluated inner call. One row-pass scratch matrix and one output matrix of `R x C` doubles. `sig_emit(xb.like, 2, ...)` returns a packed matrix, or an `NDArray` for an `NDArray` input. `AWARE`, and the `m`/`mr` rows of `signal_compile_rows.h` lower it in `Compile[]` over rank-2 real arrays.

**Complexity / limits.** `O(R C)`: the recursive passes plus two 3-tap convolutions. Rank-2 real machine-precision data only. If a level is too short for the boundary sums to converge, the inner call issues `SplineFilterCoefficients::conv` and the head stays unevaluated (scipy raises "did not converge"). At `lambda = 5` this needs a few dozen samples per level.

**Attributes:** `Protected`.

## References

- M. Unser, A. Aldroubi and M. Eden, *B-spline signal processing: Part II - Efficient design and applications*, IEEE Trans. Signal Process. **41** (1993) 834-848.
- M. Unser, *Splines: A perfect fit for signal and image processing*, IEEE Signal Process. Mag. **16**(6) (1999) 22-38.
- Source: [`src/signal/spline.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spline.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spline.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spline.c)

## Notes & additional examples

### Notes

- This is scipy's `spline_filter(m, lmbda)`: `SplineFilterCoefficients[m, {"Cubic", lambda}]` (scipy `cspline2d`), then the B-spline sampling kernel `{1, 4, 1}/6` along both levels with half-sample symmetric edges. scipy rounds that kernel to single precision, so results agree to about `1.4e-7`. Mathilda uses it exactly.
- `m` must be a real matrix. Its levels must be long enough for the mirror-boundary sums to converge at `1e-6` (a few dozen samples at `lambda = 5`). Otherwise `SplineFilterCoefficients::conv` is issued and the call stays unevaluated, where scipy raises "did not converge".
- Machine precision only. Packed and `NDArray` input run on the buffer, and the call compiles over a rank-2 real array, with or without `lambda`.
