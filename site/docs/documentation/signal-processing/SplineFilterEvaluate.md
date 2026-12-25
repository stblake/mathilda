# SplineFilterEvaluate

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SplineFilterEvaluate[c, xs, "Cubic" | "Quadratic"]`**

evaluates the spline with B-spline coefficients c at xs, mirrored outside the knots (cspline1d\_eval, qspline1d\_eval); {kind, dx, x0} places the knots at x0 + k dx.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The cubic spline through samples of t^2 at t = 0, ..., 7

```mathematica
In[1]:= c = SplineFilterCoefficients[{0., 1., 4., 9., 16., 25., 36., 49.}, "Cubic"];
```

Values between the knots, close to 6.25 and 12.25

```mathematica
In[2]:= SplineFilterEvaluate[c, {2.5, 3.5}, "Cubic"]
Out[2]= {6.25866, 12.2321}
```

The data back at the knots

```mathematica
In[3]:= Round[SplineFilterEvaluate[c, Range[1, 7], "Cubic"], 10.^-10]
Out[3]= {1.0, 4.0, 9.0, 16.0, 25.0, 36.0, 49.0}
```

Outside the knots the spline is mirrored: the value at -1 is the value at 1, at 8 the value at 6

```mathematica
In[4]:= SplineFilterEvaluate[c, {-1., 8.}, "Cubic"]
Out[4]= {1.0, 36.0}
```

{kind, dx, x0} puts knot k at x0 + k dx: here a spacing of 1/2

```mathematica
In[5]:= SplineFilterEvaluate[c, {0.25, 0.75}, {"Cubic", 0.5, 0.}]
Out[5]= {0.308546, 2.23321}
```

An offset origin x0 = 10

```mathematica
In[6]:= SplineFilterEvaluate[c, {10.5, 11.}, {"Cubic", 1., 10.}]
Out[6]= {0.308546, 1.0}
```

Quadratic coefficients of the same data

```mathematica
In[7]:= q = SplineFilterCoefficients[{0., 1., 4., 9., 16., 25., 36., 49.}, "Quadratic"];
```

The kind must match the one used for the coefficients

```mathematica
In[8]:= SplineFilterEvaluate[q, {2.5, 3.5}, "Quadratic"]
Out[8]= {6.25257, 12.2451}
```

Interpolating Sin sampled every 1/2: errors are below 0.003

```mathematica
In[9]:= Round[SplineFilterEvaluate[SplineFilterCoefficients[Sin[Range[0, 20]/2.], "Cubic"], {1.25, 5.25}, {"Cubic", 1/2, 0}] - Sin[{1.25, 5.25}], 0.0001]
Out[9]= {-0.0022, 0.0001}
```

## Implementation notes

**Algorithm.** `builtin_spline_filter_evaluate` parses the kind with `kind_of(..., eval = true)`: `"Cubic"`, `"Quadratic"`, or `{kind, dx, x0}` with `dx > 0`. It reads the coefficients and the points as rank-1 buffers. Each point is mapped to knot units, `(x - x0)/dx`, and evaluated by `spline_eval1`, the scheme of scipy's `cspline1d_eval`/`qspline1d_eval`. The argument is reflected about 0 and about `N - 1` (and folded periodically with period `2 (N - 1)` if it is still outside, for very short splines). The value is then the sum over the 4 (cubic) or 3 (quadratic) overlapping knots `j` of `c[j] beta(x - j)`, with indices clamped to `[0, N - 1]`. Here `beta` is the centred cubic B-spline `bspline3` (`2/3 - t^2 + |t|^3/2` on `|t| < 1`, `(2 - |t|)^3/6` on `|t| < 2`) or the quadratic `bspline2`.

**Data structures.** Borrowed or ingested coefficient and point buffers, and one output vector of the length of `xs`. `sig_emit_vec(xb.like, ...)` returns a packed list, or an `NDArray` when `xs` is one. `AWARE`, and the `aak` row in `signal_compile_rows.h` lowers it in `Compile[]` (rank-1 real result).

**Complexity / limits.** `O(m)` for `m` points: a constant 3 or 4 basis evaluations each, independent of `N`. No interpolation is done here. The coefficients must come from `SplineFilterCoefficients` of the same kind, otherwise the spline does not pass through the data. Real machine-precision vectors only, and an unknown kind gives `::kind`.

**Attributes:** `Protected`.

## References

- M. Unser, A. Aldroubi and M. Eden, *B-spline signal processing: Part I - Theory*, IEEE Trans. Signal Process. **41** (1993) 821-833.
- M. Unser, *Splines: A perfect fit for signal and image processing*, IEEE Signal Process. Mag. **16**(6) (1999) 22-38.
- Source: [`src/signal/spline.c`](https://github.com/stblake/mathilda/blob/main/src/signal/spline.c)
- Specification: [`docs/spec/builtins/signal-processing.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/signal-processing.md)
- Tests: [`tests/test_signal_spline.c`](https://github.com/stblake/mathilda/blob/main/tests/test_signal_spline.c)

## Notes & additional examples

### Notes

- This is scipy's `cspline1d_eval(c, xs, dx, x0)` and `qspline1d_eval`. Knot `k` (0-based) sits at `x0 + k dx` (defaults `dx = 1`, `x0 = 0`), and each value is the sum of the 4 (cubic) or 3 (quadratic) B-splines that overlap the point.
- Points outside `[x0, x0 + (n - 1) dx]` are reflected about the end knots, matching the mirror-symmetric boundaries that `SplineFilterCoefficients` assumes.
- `c` is a real vector of coefficients and `xs` a real vector of points. The result has the length of `xs`, and is an `NDArray` when `xs` is one. The call compiles over real vectors. Machine precision only. An unknown kind gives `::kind`.
