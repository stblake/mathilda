---
source:
  - src/trig.c
  - src/mth_machine_elem.h
  - src/ndkernels.c
---
**Algorithm.** `builtin_arccot` (`src/trig.c`) treats `ArcCot[z]` as `ArcTan[1/z]`. It tries `Interval` arguments (`interval_apply_function`), then `odd_fold` (`ArcCot[-x] = -ArcCot[x]`) and `trig_i_fold(arg, "ArcCoth", -1)` (`ArcCot[I y] = -I ArcCoth[y]`). Every infinity gives `0` (`is_any_infinity_arg`). Next `exact_arccot` inverts the forward table: for each denominator `d` in `{1, 2, 3, 4, 5, 6, 8, 10, 12}` and each `n < d` it evaluates `exact_cot(n, d)`, and it returns `n/d Pi` when the result is `expr_eq` to the argument. That gives `ArcCot[Sqrt[3]] = Pi/6` and `ArcCot[-1 + Sqrt[2]] = 3 Pi/8`. MPFR reals use `mpfr_atan_recip_op` (`atan(1/x)`) and MPFR complexes use `mpfr_complex_acot`. Machine values use `mth_acot_machine_z` (`src/mth_machine_elem.h`): `atan(1/x)` for real `x`, and otherwise `mth_atan_machine_z(1/z)`.

**Data structures.** `Expr` trees. The buffer kernel is `UK_CLOSED(ArcCot, atan(1.0 / x), mth_acot_machine_z(z))` in `src/ndkernels.c`. It is real-closed, so a real packed buffer stays real and packed. `Compile[]` lowers through the same descriptor.

**Complexity / limits.** The exact inversion does at most a few dozen table evaluations, and `exact_inverse_table_cannot_match` rejects most arguments before any of them run. The numeric path costs one `atan`. `ArcCot` is odd and discontinuous at `0`: `ArcCot[0] = Pi/2`, and the machine value follows the IEEE sign of zero, so `ArcCot[-0.] = -Pi/2`.
