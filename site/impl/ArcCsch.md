---
source:
  - src/hyperbolic.c
  - src/mth_machine_elem.h
  - src/ndkernels.c
---
**Algorithm.** `builtin_arccsch` (`src/hyperbolic.c`) treats `ArcCsch[z]` as `ArcSinh[1/z]`. It applies `odd_fold`, then `hyp_i_fold(arg, "ArcCsc", -1)` (`ArcCsch[I y] = -I ArcCsc[y]`, which gives `ArcCsch[I] = -I Pi/2` and `ArcCsch[2 I] = -I Pi/6` from the exact `ArcCsc` table). Every infinity gives `0`, and `ArcCsch[0]` is `ComplexInfinity`. An MPFR real uses `mpfr_asinh_recip_op` (`asinh(1/x)` at the input's precision), and an MPFR complex uses `mpfr_complex_acsch`. A machine argument calls `mth_acsch_machine_z` (`src/mth_machine_elem.h`): `asinh(1/x)` for real `x`, and otherwise `mth_asinh_machine_z(1/z)` with its imaginary-cut side rule.

**Data structures.** `Expr` trees. The buffer kernel is `UK_CLOSED(ArcCsch, asinh(1.0 / x), mth_acsch_machine_z(z))` in `src/ndkernels.c`. It is real-closed, so a real packed buffer stays real and packed. `Compile[]` lowers through it.

**Complexity / limits.** One reciprocal and one `asinh` per element. The value is real on the whole real line except `0`. It decays like `1/x`, so the kernel is not on the no-check lane list: a huge argument can underflow, and that lane is checked.
