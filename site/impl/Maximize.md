---
source: src/calculus/minimize.c
references:
  - "H. W. Kuhn, A. W. Tucker, Nonlinear programming, Proc. Second Berkeley Symp. on Mathematical Statistics and Probability (1951) 481-492."
  - "G. E. Collins, Quantifier elimination for real closed fields by cylindrical algebraic decomposition, LNCS 33 (1975) 134-183."
---
**Algorithm.** `builtin_maximize` calls `mz_run` with its maximum flag set. The driver minimizes `-f` exactly as `Minimize` does and changes the sign of the value at the end with `mz_negate_value`. The stages are the same: radicals and quotients are made polynomial (`mz_rad_walk`, `mz_rational_solve`), then one-variable, separable, critical-point, Karush-Kuhn-Tucker and quantifier-elimination solvers run, or the integer engine `mz_integer_opt`. Inexact input goes to `NMaximize`. Messages carry the name `Maximize`.

**Data structures.** As for `Minimize`: exact candidate points from `Solve`, ordered by the exact sign test `rru_sign_compare`. Extra variables made for radicals and multipliers are removed from the result.

**Complexity / limits.** As for `Minimize`. Proofs by cylindrical decomposition limit the practical size to two or three variables of moderate degree, and there can be at most 6 inequalities. The attribute is `Protected`.
