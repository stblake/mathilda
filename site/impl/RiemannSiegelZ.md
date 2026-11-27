---
references:
  - "NIST Digital Library of Mathematical Functions, §25.10 (Riemann–Siegel formula, Hardy's Z function)."
source: src/special_functions/riemann_siegel.c
---
**Algorithm.** `builtin_riemann_siegel_z` calls `rs_eval(res, 0)`. An exact `0` gives `Zeta[1/2]`, and any other exact argument stays symbolic. A machine `t` goes to `sf_machine_riemann_siegel_z` (or `_z_c`), which calls `flint_hardy_d(0, ...)`, that is, arb's `acb_dirichlet_hardy_z` at a 53-bit target, rounded to doubles. This helper is the one the NDArray kernels and `Compile[]` share. Arbitrary precision uses `flint_num_hardy` at the argument's precision. A real `t` keeps only the real part, since `Im Z` is zero by construction. If arb cannot certify the value, the call stays unevaluated, and so does a machine call whose ball has fewer than 50 correct bits. The defining expression would only repeat the computation without an error bound. A build without FLINT uses `Exp[I theta] Zeta[1/2 + I t]` (`rs_z_expr`).

**Data structures.** `acb_t` balls inside arb, and `double` re/im at the boundary.

**Complexity / limits.** The Riemann–Siegel sum needs about `Sqrt[t/(2 Pi)]` terms. Past `|t| = 10^18` (`RS_Z_MAX_T`), the call stays unevaluated rather than returning an uncertified number.
