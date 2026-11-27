---
references:
  - "NIST Digital Library of Mathematical Functions, ch. 23 (Weierstrass elliptic and modular functions)."
source:
  - src/special_functions/weierstrass.c
  - src/flint_num_bridge.c
---
**Algorithm.** `builtin_weierstrass_invariants` takes `{w1, w3}`. For inexact machine half-periods, `sf_wp_normalize` reduces the basis to the fundamental domain; if the half-periods are dependent it emits `EllipticReducedHalfPeriods::nind` and stays unevaluated. `wp_invariants_machine` then computes `g2 = (2/3) c^2 (theta2^8 + theta3^8 + theta4^8)` and `g3 = -(4/27) c^3 (theta3^4 + theta4^4)(theta2^4 - theta4^4)(theta2^4 + theta3^4)` with `c = (Pi/(2 w1))^2`, from the theta constants of `tau`, and clears an imaginary part below the rounding level. Higher precision, or a `tau` too close to the real axis, goes to `flint_num_wp_invariants`. For exact input it reports a zero half-period or a real ratio `w3/w1` as dependent; otherwise it recognises the square lattice (`w3/w1 = +-I`, giving `{Gamma[1/4]^8/(256 Pi^2 w1^4), 0}`) and the hexagonal lattice (`w3/w1` one of `+-(-1)^(1/3)`, `+-(-1)^(2/3)`, giving `{0, Gamma[1/3]^18/(4096 Pi^6 w1^6)}`) after `Together`.

**Data structures.** No state beyond a few complex doubles; the exact branch builds its tests as small pure functions (`wp_apply`).

**Complexity / limits.** Constant cost. The exact square and hexagonal rules match the ratio `w3/w1` only syntactically after `Together`: a ratio written as `E^(I Pi/3)` is not recognised (it stays unevaluated), while `(-1)^(1/3)` is. Other exact half-periods stay unevaluated.
