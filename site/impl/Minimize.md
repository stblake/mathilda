---
source: src/calculus/minimize.c
references:
  - "H. W. Kuhn, A. W. Tucker, Nonlinear programming, Proc. Second Berkeley Symp. on Mathematical Statistics and Probability (1951) 481-492."
  - "F. John, Extremum problems with inequalities as subsidiary conditions, in Studies and Essays Presented to R. Courant (Interscience, 1948) 187-204."
  - "G. E. Collins, Quantifier elimination for real closed fields by cylindrical algebraic decomposition, LNCS 33 (1975) 134-183."
---
**Algorithm.** `mz_run` splits the function from the constraints and reads variables, domain and time limit. Inexact input goes to `NMinimize` (`mz_numeric_fallback`). Over the reals, `mz_rad_walk` replaces radicals by new variables and `mz_rational_solve` turns a quotient into a polynomial problem. Without constraints `mz_unconstrained_min` tries one-variable pieces (`mz_univar_piecewise`), one-variable polynomials (`mz_univar_poly`), separable sums (`mz_separable_min`), isolated critical points (`mz_exact_poly`) and quantifier elimination (`mz_qe_infimum`). With constraints it eliminates variables fixed by equations, then solves the Karush-Kuhn-Tucker system for each set of active inequalities. The best candidate must be a proved lower bound, by `Reduce` or because the region is compact. `mz_integer_opt` handles the integers.

**Data structures.** Candidate points are rows of exact numbers from `Solve`. They are ordered by an exact sign test for algebraic numbers, `rru_sign_compare`. If it cannot decide, the call returns unevaluated.

**Complexity / limits.** Cylindrical decomposition is doubly exponential in the number of variables, so two or three variables of moderate degree are practical. At most 6 inequalities and 2 million integer points are examined. The attribute is `Protected`.
