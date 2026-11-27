---
references:
  - "NIST Digital Library of Mathematical Functions, §20.2 (Jacobi theta functions)."
source: src/special_functions/elliptic_theta.c
---
**Algorithm.** `builtin_elliptic_theta_prime` calls `th_builtin(res, 1)`, the routine `EllipticTheta` uses, with the derivative flag set. `theta_series` differentiates the same q-series term by term in `u` (`sin` and `cos` swap and each term picks up its frequency factor). Declines go to arb's `acb_modular_theta_jet`, which takes the first-order jet. The two-argument form is the derivative at `u = 0`. Exact rules: at `q = 0` every derivative is 0. `theta'_2`, `theta'_3` and `theta'_4` at `u = 0` are `ConditionalExpression[0, Abs[q] < 1]`. `D[EllipticTheta[a, u, q], u]` rewrites to this head, and its own higher derivatives stay inert.

**Data structures.** As for `EllipticTheta`: `tcx` double re/im pairs, and `acb_t` balls on the arb path. `sf_machine_theta` with `prime = 1` is the kernel shared with the packed map and `Compile[]`.

**Complexity / limits.** Same convergence and fallback thresholds as `EllipticTheta`. Attributes are `Listable`, `NHoldFirst`, `NumericFunction` and `Protected`.
