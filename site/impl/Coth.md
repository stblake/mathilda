---
source:
  - src/hyperbolic.c
  - src/mth_machine_elem.h
  - src/ndkernels.c
---
**Algorithm.** `builtin_coth` (`src/hyperbolic.c`) tries, in order:

1. An `Interval` argument, through `interval_apply_function`.
2. `strip_inverse_call` (`Coth[ArcCoth[x]] = x`).
3. `hyp_of_log`, which makes `Coth[Log[a]]` the rational function `(a^2 + 1)/(a^2 - 1)`.
4. `try_simp_forward_of_inverse_hyp` (`Coth[ArcTanh[x]] = 1/x`, `Coth[ArcSinh[x]] = Sqrt[1 + x^2]/x`, taken as reciprocals of the `Tanh` rules so both families agree on every branch).
5. `odd_fold`.
6. `hyp_ipi_shift`, the quarter-period table (`Coth[x + I Pi/2] = Tanh[x]`; a multiple of `I Pi` drops out).
7. `hyp_i_fold(arg, "Cot", -1)` (`Coth[I y] = -I Cot[y]`).
8. The special values `Coth[0] = ComplexInfinity` and `Coth[+-Infinity] = +-1`.

MPFR arguments use `mpfr_coth` or `mpfr_complex_coth`. A machine argument calls `mth_coth_machine_z`, which is `1/tanh(x)` for a real argument and `1/ctanh(z)` otherwise.

**Data structures.** `Expr` trees. The buffer kernel is `UK_CLOSED(Coth, 1.0 / tanh(x), mth_coth_machine_z(z))` in `src/ndkernels.c`, the same expression as the scalar helper (the `MTH_ELEM_FWD` table in `src/mth_machine_elem.h`). `Compile[]` lowers through that descriptor, so every surface returns the same value.

**Complexity / limits.** One `tanh` and one division per element. `Coth[0.]` hits the pole, and the pole rule in `src/infinity_rules.c` answers `ComplexInfinity` as the exact call does. Exact values appear only through the folds above. `Coth[1]` stays symbolic.
