---
source:
  - src/hyperbolic.c
  - src/mth_machine_elem.h
  - src/ndkernels.c
---
**Algorithm.** `builtin_sech` (`src/hyperbolic.c`) runs the same cascade as `Coth`:

1. `interval_apply_function`.
2. `strip_inverse_call` (`Sech[ArcSech[x]] = x`).
3. `hyp_of_log` (`Sech[Log[a]] = 2 a/(a^2 + 1)`, so `Sech[Log[2]] = 4/5`).
4. `try_simp_forward_of_inverse_hyp` (`Sech[ArcSinh[x]] = 1/Sqrt[1 + x^2]`).
5. `even_fold` (`Sech[-x] = Sech[x]`).
6. `hyp_ipi_shift` (`Sech[2 + I Pi] = -Sech[2]`).
7. `hyp_i_fold(arg, "Sec", 0)` (`Sech[I y] = Sec[y]`).
8. The special values `Sech[0] = 1` and `Sech[+-Infinity] = 0`.

MPFR arguments use `mpfr_sech` or `mpfr_complex_sech`. A machine real goes through `mth_sech_machine_z` (`1/cosh(x)`) and then `numeric_machine_real_or_promote`, so a result that underflows a double, such as `Sech[800.]`, is promoted to an extended-exponent number instead of returning `0.`.

**Data structures.** `Expr` trees. The buffer kernel is `UK_CLOSED(Sech, 1.0 / cosh(x), mth_sech_machine_z(z))` in `src/ndkernels.c`, registered with `REG_U`. It is not on the no-check lane list, because `Sech` underflows. `Compile[]` lowers through the descriptor.

**Complexity / limits.** One `cosh` and one division per element. For `|x|` above about 710 the double result is subnormal or zero, so the scalar promotes and a buffer lane is checked. A magnitude past MPFR's exponent range gives `Underflow[]`.
