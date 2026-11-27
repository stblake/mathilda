---
source:
  - src/trig.c
  - src/ndkernels.c
---
**Algorithm.** `builtin_arcsec` (`src/trig.c`) treats `ArcSec[z]` as `ArcCos[1/z]`. A superficially negative argument is rewritten by `arc_pi_minus_fold` to `Pi - ArcSec[x]`. Every infinity gives `Pi/2`, and `ArcSec[0]` is `ComplexInfinity`. `exact_arcsec` scans `exact_sec(n, d)` for `d` in `{1, 2, 3, 4, 5, 6, 10, 12}` and `0 <= n <= d` and returns `n/d Pi` on an exact match, giving `ArcSec[2] = Pi/3` and `ArcSec[2/Sqrt[3]] = Pi/6`. For an MPFR real with `|x| >= 1`, `mpfr_acos_recip_op` computes `atan2(sqrt((x - 1)(x + 1)), sign x)`. That never forms `1/x`, so full precision is kept next to `x = +-1`. Otherwise it uses `mpfr_complex_asec`. A machine value calls `cacos(1/c)`. For a real `0 < |x| < 1` the imaginary sign is flipped, because there `1/x` lies on `ArcCos`'s cut and C99 picks the opposite side.

**Data structures.** `Expr` trees. The buffer kernel is `UK_ESC_RECIP_FLIP(ArcSec, cacos(1.0 / z))` (`src/ndkernels.c`), an escaping complex-only kernel with the same flip. `Compile[]` lowers through it.

**Complexity / limits.** One reciprocal and one `cacos` per element. The value is real only for real `|x| >= 1`. Inside `(-1, 1)` the value is complex: `0 + i acosh(1/x)` for `0 < x < 1`, and `Pi - i acosh(-1/x)` for `-1 < x < 0`.
