---
references:
  - "NIST Digital Library of Mathematical Functions, §16.13–16.16 (Appell functions)."
source:
  - src/special_functions/appell.c
  - src/special_functions/appell_arb.c
---
**Algorithm.** `builtin_appellf3` calls `ap_builtin(3, res)`. The engine sums `Sum_m (a1)_m (b1)_m/((c)_m m!) x^m 2F1(a2, b2; c+m; y)`, which converges for `|x| < 1` and any `y` off its cut. The inner functions follow DLMF 15.5.16 (`ap_rec`). The recurrence runs backward when `G_m` is the minimal solution, which happens when `|1 - 1/y| > 1`. The machine kernel `sf_machine_appell` sends any F3 call whose inner variable lies beyond 0.6, and any cancelling sum, to arb at 53 bits, so the scalar, packed and compiled answers stay identical. Arbitrary precision uses `appell_acb`. Exact rules reduce `x = 0` or `y = 0` to `Hypergeometric2F1`.

**Data structures.** Seven parameters as `double` re/im pairs, an `AppellPlan`, and `acb_t` arrays on the arb path.

**Complexity / limits.** Two directly summed Gauss values and a linear recurrence per machine call. Because of the conservative 0.6 inner-variable threshold, more F3 calls reach arb than calls to the other Appell functions do.
