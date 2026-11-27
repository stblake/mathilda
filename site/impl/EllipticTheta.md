---
references:
  - "NIST Digital Library of Mathematical Functions, §20.2 (Jacobi theta functions)."
source: src/special_functions/elliptic_theta.c
---
**Algorithm.** `builtin_elliptic_theta` calls `th_builtin(res, 0)`. The two-argument form re-evaluates as `EllipticTheta[a, 0, q]` and stays in its own form if that result is unevaluated. A first argument outside 1..4 emits `EllipticTheta::etype`. Machine scalars go to `sf_machine_theta`, where `theta_series` sums the q-series in double-complex arithmetic for `|q| <= 0.98`. It builds `q^(n^2)` and `q^(n(n+1))` by recurrence and takes `q^(1/4)` on the principal branch (`tqrt4`). The kernel declines when the series cancels by more than `2^8`, or when the terms grow (large `|Im u|`). arb then answers through `acb_modular_theta` at `tau = log(q)/(i pi)`, `z = u/pi`, which reduces `tau` to the fundamental domain. Exact rules: `q = 0` gives 0, 0, 1, 1. The values `theta_1(0, q)` and the derivative zeros are `ConditionalExpression[0, Abs[q] < 1]` (`th_cond_zero`). Any other exact call stays unevaluated.

**Data structures.** A small `tcx` struct of `double` re/im with hand-written `sin`/`cos`/`mul`, without `<complex.h>`. `acb_t` on the arb path (`flint_num_theta`).

**Complexity / limits.** The series needs `O(sqrt(p / -log|q|))` terms. Near `|q| = 1` the modular transformation keeps the arb route uniform. The head is `NHoldFirst`, so `N` never turns the integer index into a real.
