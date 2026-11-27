---
references:
  - "NIST Digital Library of Mathematical Functions, §16.13–16.16 (Appell functions)."
source:
  - src/special_functions/appell.c
  - src/special_functions/appell_arb.c
---
**Algorithm.** `builtin_appellf2` calls `ap_builtin(2, res)`. Numeric calls use the shared Appell engine with the outer series `Sum_m (a)_m (b1)_m/((c1)_m m!) x^m 2F1(a+m, b2; c2; y)`. That series converges for `|x| < min(1, |1 - y|)`, and either variable may be the outer one. `appell_plan` also considers the three Pfaff-type transformations (DLMF 16.16.6–8) and keeps the one with the smallest outer ratio. The inner `G_m` follow Gauss's contiguous relation DLMF 15.5.11 (`ap_rec`). When the recurrence's two roots lie within a factor 1.5 of each other in modulus (`ap_separation`), each `G_m` is evaluated directly instead. The machine kernel is `sf_machine_appell`. It falls back to arb in-kernel on cancellation, slow convergence, or a denominator parameter left of 1/2. Arbitrary precision uses `appell_acb`. Exact rules (`ap_exact`) reduce `x = 0` or `y = 0` to `Hypergeometric2F1`.

**Data structures.** As for `AppellF1`: `double` re/im parameter arrays, an `AppellPlan`, double-complex arithmetic, and `acb_t` balls on the arb path.

**Complexity / limits.** A fixed handful of Gauss evaluations plus an `O(M)` recurrence, where `M` is the number of outer terms. The cost rises sharply near `|x| + |y| = 1`, where the plan's ratio approaches 1 and arb takes over.
