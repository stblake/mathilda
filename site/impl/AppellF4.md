---
references:
  - "NIST Digital Library of Mathematical Functions, §16.13–16.16 (Appell functions)."
source:
  - src/special_functions/appell.c
  - src/special_functions/appell_arb.c
---
**Algorithm.** `builtin_appellf4` calls `ap_builtin(4, res)`. The engine sums `Sum_m (a)_m (b)_m/((c1)_m m!) x^m 2F1(a+m, b+m; c2; y)`, which converges for `|x| < min |1 ∓ sqrt y|^2`. The inner functions follow the `(a, b) → (a+1, b+1)` relation derived from the hypergeometric equation in theta form (`ap_rec`). A degenerate step at `a + b - c2 + 1 + 2m = 0` is handled by evaluating each `G_m` directly. The machine kernel `sf_machine_appell` falls back to arb in-kernel on cancellation or slow convergence. Arbitrary precision uses `appell_acb`. Exact rules (`ap_exact`) reduce `x = 0` or `y = 0` to `Hypergeometric2F1`. The derivative rule `D[AppellF4, x] = a b/c1 AppellF4[a+1, b+1, c1+1, c2, x, y]` lives in `calculus/deriv.c`, together with the y-derivative.

**Data structures.** As for the other Appell heads: `double` re/im parameter arrays, an `AppellPlan`, double-complex values, and `acb_t` balls.

**Complexity / limits.** The defining double series converges only for `Sqrt[|x|] + Sqrt[|y|] < 1`. Outside that region the result comes from the analytic continuation of the inner function, and the cost rises as the outer ratio approaches 1.
