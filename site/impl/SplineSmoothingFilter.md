---
references:
  - "M. Unser, A. Aldroubi and M. Eden, *B-spline signal processing: Part II - Efficient design and applications*, IEEE Trans. Signal Process. **41** (1993) 834-848."
  - "M. Unser, *Splines: A perfect fit for signal and image processing*, IEEE Signal Process. Mag. **16**(6) (1999) 22-38."
source: src/signal/spline.c
---
**Algorithm.** `builtin_spline_smoothing_filter` is scipy's `spline_filter`. With `lambda` from the second argument (default 5, `>= 0`), it evaluates `SplineFilterCoefficients[m, {"Cubic", lambda}]`, the `cspline2d` path of the coefficient head: separable mirror-symmetric second-order (smoothing) or first-order (`lambda <= 1/144`) recursions along rows and then columns. It then re-samples the spline at its knots by convolving the coefficients with the cubic B-spline's samples `{1, 4, 1}/6`, first along each row and then along each column, with the half-sample symmetric boundary of scipy's `sepfir2d` (`x[-1] = x[0]`, `x[n] = x[n-1]`, the `MI` macro). scipy rounds that kernel to single precision. Mathilda uses it exactly, so the two agree to about `1.4e-7`. With `lambda = 0` the composition is the identity up to the `1e-6` precision of the boundary sums.

**Data structures.** The matrix is ingested once (`SIG_RANK2`) to fix the presentation, and the coefficient matrix comes back from the evaluated inner call. One row-pass scratch matrix and one output matrix of `R x C` doubles. `sig_emit(xb.like, 2, ...)` returns a packed matrix, or an `NDArray` for an `NDArray` input. `AWARE`, and the `m`/`mr` rows of `signal_compile_rows.h` lower it in `Compile[]` over rank-2 real arrays.

**Complexity / limits.** `O(R C)`: the recursive passes plus two 3-tap convolutions. Rank-2 real machine-precision data only. If a level is too short for the boundary sums to converge, the inner call issues `SplineFilterCoefficients::conv` and the head stays unevaluated (scipy raises "did not converge"). At `lambda = 5` this needs a few dozen samples per level.
