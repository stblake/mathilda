---
references:
  - "NIST Digital Library of Mathematical Functions, §25.10 (Riemann–Siegel theta function)."
source: src/special_functions/riemann_siegel.c
---
**Algorithm.** `builtin_riemann_siegel_theta` calls `rs_eval(res, 1)`. An exact `0` gives `0`, and any other exact argument stays symbolic. A machine real or complex `t` goes to `sf_machine_riemann_siegel_theta` (or its `_c` variant). These call `flint_hardy_d(1, ...)`, which runs arb's `acb_dirichlet_hardy_theta` at a 53-bit target behind the precision ladder of `flint_num_bridge.c` and rounds the result to doubles. This helper is the one the NDArray kernels and `Compile[]` call. Arbitrary precision uses the same arb function at the argument's precision (`flint_num_hardy`). For a real `t`, only the real part of the ball is kept (`rs_real_part`). A build without FLINT evaluates the defining expression `(LogGamma[1/4 + I t/2] - LogGamma[1/4 - I t/2])/(2 I) - t Log[Pi]/2` (`rs_theta_expr`) numerically.

**Data structures.** `acb_t` balls inside arb, and raw `double` re/im at the machine boundary.

**Complexity / limits.** The cost is that of a log-gamma evaluation, so it is cheap at any height. The function is odd. For complex `t` it is the analytic continuation of the defining expression.
