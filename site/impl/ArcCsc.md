---
source:
  - src/trig.c
  - src/ndkernels.c
---
**Algorithm.** `builtin_arccsc` (`src/trig.c`) treats `ArcCsc[z]` as `ArcSin[1/z]`. It applies `odd_fold`, then `trig_i_fold(arg, "ArcCsch", -1)` (`ArcCsc[I y] = -I ArcCsch[y]`). Every infinity gives `0`, and `ArcCsc[0]` is `ComplexInfinity`. `exact_arccsc` inverts the forward `exact_csc` table over the same denominators as `ArcSec`, giving `ArcCsc[2] = Pi/6` and `ArcCsc[Sqrt[2]] = Pi/4`. For an MPFR real with `|x| >= 1`, `mpfr_asin_recip_op` computes `atan2(sign x, sqrt((x - 1)(x + 1)))` without a rounded `1/x`. Otherwise it uses `mpfr_complex_acsc`. A machine value calls `casin(1/c)`, with the imaginary sign flipped for a real `0 < |x| < 1`, so that the value matches the MPFR path and `ArcSin[1/x]`.

**Data structures.** `Expr` trees. The buffer kernel is `UK_ESC_RECIP_FLIP(ArcCsc, casin(1.0 / z))` in `src/ndkernels.c`. It is escaping: a buffer becomes complex once one element is. `Compile[]` lowers through the descriptor.

**Complexity / limits.** One reciprocal and one `casin` per element. The value is real only for real `|x| >= 1`. The exact table covers only the arguments `Csc` itself produces at rational multiples of `Pi` with those denominators.
