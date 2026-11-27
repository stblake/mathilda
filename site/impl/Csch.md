---
source:
  - src/hyperbolic.c
  - src/mth_machine_elem.h
  - src/ndkernels.c
---
**Algorithm.** `builtin_csch` (`src/hyperbolic.c`) tries, in order:

1. `interval_apply_function`.
2. `strip_inverse_call` (`Csch[ArcCsch[x]] = x`).
3. `hyp_of_log` (`Csch[Log[a]] = 2 a/(a^2 - 1)`, so `Csch[Log[2]] = 4/3`).
4. `try_simp_forward_of_inverse_hyp` (`Csch[ArcSinh[x]] = 1/x`).
5. `odd_fold`.
6. `hyp_ipi_shift`.
7. `hyp_i_fold(arg, "Csc", -1)` (`Csch[I y] = -I Csc[y]`).
8. The special values `Csch[0] = ComplexInfinity` and `Csch[+-Infinity] = 0`.

MPFR arguments use `mpfr_csch` or `mpfr_complex_csch`. A machine real goes through `mth_csch_machine_z` (`1/sinh(x)`) and `numeric_machine_real_or_promote`, so `Csch[-800.]` promotes to `-7.34*10^-348` rather than underflowing to zero.

**Data structures.** `Expr` trees. The buffer kernel is `UK_CLOSED(Csch, 1.0 / sinh(x), mth_csch_machine_z(z))` in `src/ndkernels.c`, which `Compile[]` also lowers through.

**Complexity / limits.** One `sinh` and one division per element. `Csch[0.]` is a pole, answered `ComplexInfinity` by the pole rule in `src/infinity_rules.c`. Large arguments underflow exactly as `Sech` does.
