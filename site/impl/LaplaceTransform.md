---
source: src/calculus/laplace.c
---
**Algorithm.** `builtin_laplace_transform` calls `lt_transform`, which applies these steps in order:

1. Lists and sums are transformed term by term, and factors without `t` are taken out. `Cosh` and `Sinh` are written as exponentials.
2. A factor `E^(a t)` is removed and `s` replaced by `s - a`.
3. Derivatives of an undefined function use `s^n F(s) - s^(n-1) f(0) - ...` (`lt_derivative`). Further rules cover `t^n g(t)`, `f(a t)`, delayed steps, convolution integrals and `DiracDelta`.
4. Periodic and step functions (`Floor`, `Mod`, `SquareWave`, `Abs[Sin[t]]`, ...) go to `LTPeriodic` in `src/internal/Transforms.m`. It integrates over one period and sums a geometric series.
5. Everything else is the defining integral, given to `Integrate` with `s > 0` and the user's assumptions. A condition in the answer is used for simplification and then dropped.

For a numeric `s` the transform is found with a symbol first. The point is then compared with the region of convergence recorded on the way (`lt_roc_add`).

**Data structures.** Plain expressions. A transform that is not known is kept as an unevaluated `LaplaceTransform`.

**Complexity / limits.** The cost is mostly that of `Integrate` in step 5. All steps are exact; there is no numerical method. `Protected`.
