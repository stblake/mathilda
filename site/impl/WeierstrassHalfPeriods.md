---
references:
  - "NIST Digital Library of Mathematical Functions, ch. 23 (Weierstrass elliptic and modular functions)."
source:
  - src/special_functions/weierstrass.c
  - src/flint_num_bridge.c
---
**Algorithm.** `builtin_weierstrass_halfperiods` takes a two-element list. `{0, 0}` gives `{Infinity, DirectedInfinity[I]}`. For inexact machine invariants it builds the same certified plan as the function values (`sf_wp_plan`). The plan takes the roots of `4t^3 - g2 t - g3` (`wp_roots`: Cardano plus Newton) and builds a period basis from the complete elliptic integral by complex AGM (`wp_K`, `wp_agm`). `sf_wp_normalize` reduces `tau = w3/w1` to the fundamental domain. The basis is certified by recomputing the invariants from the theta constants (`wp_theta0`); if it fails, the next root ordering is tried. It returns the reduced pair `{w1, w3}`; a double root (`P.kind == 2`) returns `{-I Pi/(2 c), Infinity}` or `{Pi/(2 c), I Infinity}` with `c = Sqrt[3 |e|]`. Exact invariants with a double root (`wp_double_root`) get the symbolic form of the same rule, through `e = -3 g3/(2 g2)`. Higher precision goes to `flint_num_wp_halfperiods`, which finds the roots with `acb_poly_find_roots`, uses `acb_elliptic_k` and certifies with `acb_elliptic_invariants`.

**Data structures.** Uses the `WpPlan` record of the Weierstrass functions. The answer is a `List` of two reals or complexes; a real or purely imaginary half-period is returned as a `Real` or as a complex with zero real part.

**Complexity / limits.** Constant cost: a cubic, two AGMs and a few theta series, about 20 microseconds at machine precision. The normalisation is `tau = w3/w1` in the closed fundamental domain (`Re tau = +1/2` on that boundary, `Re tau >= 0` on `|tau| = 1`), then `Re w1 > 0`. Exact non-degenerate invariants stay unevaluated.
