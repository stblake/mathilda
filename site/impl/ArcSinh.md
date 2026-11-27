---
source:
  - src/hyperbolic.c
  - src/mth_machine_elem.h
  - src/ndkernels.c
references:
  - "W. Kahan, \"Branch cuts for complex elementary functions, or much ado about nothing's sign bit\", in *The State of the Art in Numerical Analysis* (Oxford, 1987)."
---
**Algorithm.** `builtin_arcsinh` (`src/hyperbolic.c`) tries, in order: an `Interval` argument through `interval_apply_function`; `odd_fold` (`ArcSinh[-x] = -ArcSinh[x]` for a superficially negative argument); `hyp_i_fold(arg, "ArcSin", +1)`, the principal-branch bridge `ArcSinh[I y] = I ArcSin[y]`, which is how `ArcSinh[I/2]` reaches `I Pi/6` through the exact `ArcSin` table; and the special points `0`, `Infinity` and `ComplexInfinity`. An arbitrary-precision real goes to `mpfr_asinh` through `numeric_mpfr_apply_unary`, an arbitrary-precision complex to `mpfr_complex_asinh` (`src/numeric_complex.c`). A machine argument calls `mth_asinh_machine_z` (`src/mth_machine_elem.h`): libm `asinh` for a real argument, C99 `casinh` otherwise, with `mth_imag_cut_side` choosing the side of the imaginary-axis cut `|Im z| > 1` so the function stays odd there.

**Data structures.** Plain `Expr` trees. The packed and `NDArray` kernel is `NDKU_ArcSinh`, declared by `UK_CLOSED(ArcSinh, asinh(x), mth_asinh_machine_z(z))` in `src/ndkernels.c` and registered with `REG_U`. A real buffer stays real and packed. `Compile[]` reaches the same descriptor through `try_kernel` (`src/compile/compile_emit_mathfn.c`), so the scalar, packed, `NDArray` and compiled answers come from one helper.

**Complexity / limits.** Each element costs one libm or C99 complex call; arbitrary precision costs one MPFR evaluation at the argument's precision. Exact closed forms exist only where the `ArcSin` bridge finds one (an imaginary argument with an exact `ArcSin` value) or at the special points. `ArcSinh[Sinh[x]]` is not folded, because it equals `x` only on the strip `|Im x| < Pi/2`.
