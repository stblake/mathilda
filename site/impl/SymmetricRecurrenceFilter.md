---
references:
  - "M. Unser, A. Aldroubi and M. Eden, *B-spline signal processing: Part II - Efficient design and applications*, IEEE Trans. Signal Processing **41** (1993) 834-848."
  - "M. Unser, *Splines: a perfect fit for signal and image processing*, IEEE Signal Processing Magazine **16**(6) (1999) 22-38."
source:
  - src/signal/spline.c
  - src/signal/sig_iirdesign.c
---
**Algorithm.** `builtin_symmetric_recurrence_filter` reads `Tolerance` (default `1e-11`, scipy's C default for doubles, which must lie in `(0, 1)`) and the section spec, then checks stability (`::stab`). It filters a vector, or each **row** of a matrix (scipy filters the last axis), in place. Both kinds port scipy's `symiirorder1`/`symiirorder2` together with the initial conditions of its C layer.

- **First order** (`symiir1_line`) — `sym1_ic` forms the mirror-symmetric causal start `y0 = x0 + Σ z1^(k+1) x[k]`, adding terms until `(z1^k)^2 <= tol^2`. The causal pass `y1[n] = x[n] + z1 y1[n-1]` follows. The anticausal start is `-c0/(z1 - 1) y1[N-1]`, and the anticausal pass is `y[n] = c0 y1[n] + z1 y[n+1]`.
- **Second order** (`symiir2_line`, `N >= 3`) — `c_hc` and `c_hs` are scipy's closed forms for the causal impulse response and the symmetric two-sided response of the pole pair `r Exp[±I w]`, with the cases `w = 0` and `w = π` handled separately. They give two forward starting values (summed while the term squared exceeds `tol^2`) and two backward ones (summed while it exceeds `tol`). That asymmetry is reproduced deliberately, so the sums stop where scipy's do. The two passes run as one biquad `{cs, 0, 0, 1, -2 r cos w, r^2}` through `sig_sosfilt`, from those states, with `cs = 1 - 2 r cos w + r^2`.

A sum that has not converged within the data gives `::conv` (scipy raises an error). `SplineFilterCoefficients` uses the same line routines with `tol = 1e-6` for its 2-D forms.

**Data structures.** A copy of the ingested real buffer is filtered row by row in place. One temporary line holds the causal pass, plus a reversed copy for the second-order backward pass. The result is emitted by `sig_emit` in the input's presentation (`NDArray` in, `NDArray` out). `Compile[]` rows `vk` and `vkk` (with the `Tolerance` rule), real or integer data.

**Complexity / limits.** `O(N)` per row for the passes, plus about `log(tol)/log|z1|` (or `/log r`) terms for each starting sum. The data must be longer than that number of terms: about 37 samples for `z1 = 0.5` at the default tolerance. Real data only, machine precision. A matrix is filtered along rows only, not separably in both directions.
