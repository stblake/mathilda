---
references:
  - "NIST Digital Library of Mathematical Functions, §16.13–16.16 (Appell functions)."
source:
  - src/special_functions/appell.c
  - src/special_functions/appell_arb.c
---
**Algorithm.** `builtin_appellf1` calls `ap_builtin(1, res)`. If every argument is a number and at least one is inexact, `sf_machine_appell` runs the machine plan. `appell_plan` picks one of the five Euler-integral substitutions (DLMF 16.16.1–5) and an orientation, choosing the combination with the smallest outer ratio. The result is then summed as a single outer series, `Sum_m (a)_m (b1)_m/((c)_m m!) x^m 2F1(a+m, b2; c+m; y)`. The inner Gauss functions are not evaluated one by one. They satisfy a three-term recurrence in `m` (`ap_rec`), which is run in its stable direction: backward, starting from two directly summed values, when `|y| < 1` (`ap_backward`). The double-complex kernel hands the work to arb at 53 bits whenever the sum cancels (the sum of `|terms|` exceeds 4 times `|sum|`), the ratio is above 0.97, or no expansion converges. Arbitrary precision runs the same plan in ball arithmetic (`appell_acb` in `appell_arb.c`), with a tail bound. Where no series converges, it integrates the Euler integral with `acb_calc_integrate` instead. Exact rules are in `ap_exact`: `x = 0` or `y = 0`, `x = y`, `a = c`, and `c = b1 + b2` reduce to `Hypergeometric2F1`, and a negative-integer `a` gives the terminating polynomial `ap_f1_poly`.

**Data structures.** Six parameters as `double re[]/im[]` pairs, an `AppellPlan` (transformation, orientation, ratio) and `cd` double-complex values. The arb path uses `acb_t` arrays. The kernel is the helper the NDArray map and the `Compile[]` lowering share.

**Complexity / limits.** About three 2F1 evaluations plus a linear recurrence per machine call. The outer series converges for `|x| < 1`. The cut `x, y ∈ [1, ∞)` is taken from below. Near the region boundaries, or when cancellation occurs, the cost of the arb fallback grows with precision.
