---
references:
  - "M. Unser, A. Aldroubi and M. Eden, *B-spline signal processing: Part I - Theory*, IEEE Trans. Signal Process. **41** (1993) 821-833."
  - "M. Unser, *Splines: A perfect fit for signal and image processing*, IEEE Signal Process. Mag. **16**(6) (1999) 22-38."
source: src/signal/spline.c
---
**Algorithm.** `builtin_spline_filter_evaluate` parses the kind with `kind_of(..., eval = true)`: `"Cubic"`, `"Quadratic"`, or `{kind, dx, x0}` with `dx > 0`. It reads the coefficients and the points as rank-1 buffers. Each point is mapped to knot units, `(x - x0)/dx`, and evaluated by `spline_eval1`, the scheme of scipy's `cspline1d_eval`/`qspline1d_eval`. The argument is reflected about 0 and about `N - 1` (and folded periodically with period `2 (N - 1)` if it is still outside, for very short splines). The value is then the sum over the 4 (cubic) or 3 (quadratic) overlapping knots `j` of `c[j] beta(x - j)`, with indices clamped to `[0, N - 1]`. Here `beta` is the centred cubic B-spline `bspline3` (`2/3 - t^2 + |t|^3/2` on `|t| < 1`, `(2 - |t|)^3/6` on `|t| < 2`) or the quadratic `bspline2`.

**Data structures.** Borrowed or ingested coefficient and point buffers, and one output vector of the length of `xs`. `sig_emit_vec(xb.like, ...)` returns a packed list, or an `NDArray` when `xs` is one. `AWARE`, and the `aak` row in `signal_compile_rows.h` lowers it in `Compile[]` (rank-1 real result).

**Complexity / limits.** `O(m)` for `m` points: a constant 3 or 4 basis evaluations each, independent of `N`. No interpolation is done here. The coefficients must come from `SplineFilterCoefficients` of the same kind, otherwise the spline does not pass through the data. Real machine-precision vectors only, and an unknown kind gives `::kind`.
