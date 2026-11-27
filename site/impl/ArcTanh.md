---
source:
  - src/hyperbolic.c
  - src/ndkernels.c
references:
  - "W. Kahan, \"Branch cuts for complex elementary functions, or much ado about nothing's sign bit\", in *The State of the Art in Numerical Analysis* (Oxford, 1987)."
---
**Algorithm.** `builtin_arctanh` (`src/hyperbolic.c`): `Interval` arguments go through `interval_apply_function`. Then `odd_fold`, and `hyp_i_fold(arg, "ArcTan", +1)` for `ArcTanh[I y] = I ArcTan[y]`, which gives `ArcTanh[I] = I Pi/4` through the exact `ArcTan` table. The special values are `ArcTanh[0] = 0`, `ArcTanh[1] = Infinity` (a pole; `-1` reaches `-Infinity` through the odd fold) and `ArcTanh[Infinity] = -I Pi/2` (`half_i_pi(-1)`). `ComplexInfinity` is left alone because the limit depends on the direction. MPFR arguments use `mpfr_atanh`, or `mpfr_complex_atanh` off `(-1, 1)`. The complex form avoids cancellation by computing `Log[((1+a)^2 + b^2)/((1-a)^2 + b^2)]/4`. A machine argument calls C99 `catanh`. On the cut `x > 1` the imaginary sign is flipped so the value is the lower side, `-I Pi/2`, matching the MPFR path.

**Data structures.** `Expr` trees. The buffer kernel is `NDKU_ArcTanh = UK_ESC_FLIP(ArcTanh, catanh(z))` in `src/ndkernels.c`, an escaping complex-only kernel that applies the same `x > 1` flip. `Compile[]` lowers through that descriptor.

**Complexity / limits.** One `catanh` or one MPFR call per value. At `+-1.` the kernel produces an infinity, which the pole rule in `src/infinity_rules.c` turns into the exact call's answer, `Infinity` or `-Infinity`. A list containing `+-1.` therefore ends up unpacked.
