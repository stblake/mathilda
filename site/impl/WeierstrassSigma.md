---
references:
  - "NIST Digital Library of Mathematical Functions, ch. 23 (Weierstrass elliptic and modular functions)."
source:
  - src/special_functions/weierstrass.c
  - src/flint_num_bridge.c
  - src/ndkernels.c
  - src/compile/compile_emit_mathfn.c
---
**Algorithm.** `builtin_weierstrass_sigma` is `wp_builtin(res, WP_SIGMA)`, shared by the four Weierstrass functions. It applies the exact rules first: `{0, 0}`, the double-root closed forms through `wp_double_root`, the pole at `u = 0`, and parity. A packed or `NDArray` `u` goes to `wp_ndarray`. Inexact numeric input at up to 53 bits goes to `sf_machine_weierstrass`; higher precision goes to `flint_num_weierstrass`. The machine plan (`sf_wp_plan`) takes the roots of `4t^3 - g2 t - g3` (`wp_roots`: Cardano plus Newton) and builds a period basis from the complete elliptic integral by complex AGM (`wp_K`, `wp_agm`). `sf_wp_normalize` reduces `tau = w3/w1` to the fundamental domain. The basis is certified by recomputing the invariants from the theta constants (`wp_theta0`); if it fails, the next root ordering is tried. `wp_refine` / `wp_constants` then carry `tau`, `1/(2 w1)`, the nome and `eta` in double-double. `sf_wp_eval_plan` reduces `z = u/(2 w1)` modulo the lattice and evaluates the theta series (`wp_thetas`, at most 6 terms since `|q| <= 0.066`). `sigma` is `theta1` times an exponential whose exponent is formed in double-double. A value that cancels near a zero of the function is recomputed in arb from the plan (`wp_eval_plan_arb` -> `flint_wp_unit_d`).

**Data structures.** `WpPlan` (`weierstrass.h`) stores the invariants, the reduced half-periods, `tau` and `1/(2 w1)` as double-double pairs, the nome and its fourth root, the theta-constant products and `eta`. An 8-slot round-robin memo `g_wp_memo` (`wp_plan_get`, mutex-guarded when threads are enabled) keeps plans for recently used invariants.

**Complexity / limits.** With a memoised plan, a machine value costs about 1 microsecond; a new pair of invariants about 20 microseconds. Packed `u` runs in parallel chunks (`wp_nd_chunk`) and `Compile[]` lowers the head at scalar and rank-1 shapes through the same `sf_machine_weierstrass`, so all surfaces agree. Arbitrary precision builds the lattice in ball arithmetic and calls arb's `acb_elliptic_*` routines. Exact non-degenerate arguments stay unevaluated.
