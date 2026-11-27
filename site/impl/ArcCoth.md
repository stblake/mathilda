---
source:
  - src/hyperbolic.c
  - src/ndkernels.c
---
**Algorithm.** `builtin_arccoth` (`src/hyperbolic.c`) treats `ArcCoth[z]` as `ArcTanh[1/z]`. It starts with `odd_fold`, then `hyp_i_fold(arg, "ArcCot", -1)` (`ArcCoth[I y] = -I ArcCot[y]`, so `ArcCoth[I] = -I Pi/4`). Every infinity gives `0` (`is_any_infinity`). `ArcCoth[1]` is `Infinity`, and `ArcCoth[0]` is the principal value `I Pi/2`. For an arbitrary-precision real the result is `mpfr_atanh_recip_op`, which computes `sign(x) log1p(2/(|x| - 1))/2` without ever forming `1/x`, so precision is kept next to `x = +-1`. Off the real domain it is `mpfr_complex_acoth`. A machine argument calls `catanh(1/c)`, and for a real `0 < |x| < 1` (where `1/x` lies on `ArcTanh`'s cut) the imaginary sign is flipped to the lower side.

**Data structures.** `Expr` trees. The buffer kernel is `NDKU_ArcCoth = UK_ESC_RECIP_FLIP(ArcCoth, catanh(1.0 / z))` (`src/ndkernels.c`). It is escaping (complex dtype as soon as one element is complex) and applies the same flip. `Compile[]` lowers through it.

**Complexity / limits.** One reciprocal and one `catanh` per element. The value is real only for real `|x| > 1`. A real `x` inside `(-1, 1)` gives `ArcTanh[x]`'s real part plus `-+ I Pi/2`. Exact closed forms come only from the special points and the `ArcCot` bridge; `ArcCoth[2]` stays symbolic.
