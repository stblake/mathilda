---
source:
  - src/hyperbolic.c
  - src/ndkernels.c
references:
  - "W. Kahan, \"Branch cuts for complex elementary functions, or much ado about nothing's sign bit\", in *The State of the Art in Numerical Analysis* (Oxford, 1987)."
---
**Algorithm.** `builtin_arccosh` (`src/hyperbolic.c`): `ArcCosh[1] = 0`; then, for an exact real `x` with `-1 <= x < 1` (its machine value found by `numeric_machine_value` or `numericalize_machine_unplanned`), it evaluates `ArcCos[x]` and, when that has a closed form, returns `I ArcCos[x]`. This gives `ArcCosh[0] = I Pi/2`, `ArcCosh[1/2] = I Pi/3` and `ArcCosh[-1] = I Pi`. `Infinity` maps to `Infinity` and `ComplexInfinity` to `ComplexInfinity`. An arbitrary-precision real in `[-1, 1)` is computed as `Complex[0, mpfr_acos(x)]`, so the real part is an exact `0`. Other MPFR arguments use `mpfr_acosh` or `mpfr_complex_acosh`, which takes the cancellation-free form built from `Sqrt[z - 1]` and `Sqrt[z + 1]`. A machine argument calls C99 `cacosh` directly, and the result is real only for a real argument `>= 1`.

**Data structures.** `Expr` trees. The buffer kernel is `NDKU_ArcCosh = UK_ESC(ArcCosh, cacosh(z))` in `src/ndkernels.c`. It is an *escaping* kernel: it has only a complex arm, and the engine promotes the output dtype to complex as soon as one element leaves the real axis. `Compile[]` lowers through the same descriptor, so its result type is `Complex` even for a real argument.

**Complexity / limits.** One `cacosh` per element, or one MPFR call. The branch cut is the real axis `x < 1`, approached from above, so `ArcCosh[-2.]` is `1.31696 + 3.14159 I`. No exact value is produced for `x > 1` (`ArcCosh[2]` stays symbolic) or for a non-real exact argument.
