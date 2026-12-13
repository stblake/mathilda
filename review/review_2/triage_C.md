# review_2 triage: agent C (calculus)

This covers the calculus items of `review/review_2/Mathilda_Bug_Report.md`: wrong answers,
hangs and code-review findings. The report was written against v0.7081; this triage was
re-run on main v0.7138. Expected values were derived from first principles and checked
numerically with `NIntegrate` and finite differences.

| id | status | evidence / reason | commit |
|---|---|---|---|
| W1 `Integrate[Abs[Exp[x]-3],{x,0,2}]` | FIXED | Was -0.389. Solve returns the family `Log[3] + 2 I Pi C[1]`, and the breakpoint finder dropped every root containing `Complex`, so the interval was integrated on one branch. It now finds the real members of such a family. Result `-11 + E^2 + 6 Log[3]` = 2.98073. | f8c96ac4c |
| W1b Abs/Sign/Max/Min/Boole/Piecewise/HeavisideTheta/Sqrt[(..)^2] | FIXED | Same cause. `Sign`: `2 - 2 Log[2]`. `Boole`/`Piecewise`/`HeavisideTheta`: `2 - Log[2]`. `Max`, `Min` and `Sqrt[(..)^2]` match `NIntegrate`. | f8c96ac4c |
| W2 `D[ArcCosh[x],x]` at -2.3; `Series[ArcCosh[x],{x,-3,1}]` | FIXED | The rule was `1/Sqrt[x^2-1]`. It is now `1/(Sqrt[x-1] Sqrt[x+1])`, which gives -0.482805, and the series coefficient is `-1/(2 Sqrt[2])`. All 12 inverse trig/hyperbolic derivatives were checked against finite differences at real points on both sides of every cut and at complex points. | 6c7cb07f4 |
| W3 `D[ArcSech[x],x]` at -0.7 | FIXED | Now uses the chain rule through `ArcCosh[1/x]`, giving +2.0004. | 6c7cb07f4 |
| W4 `Limit[ArcCot[x],x->0,Direction->1]` | FIXED | Now `-Pi/2` (from above `Pi/2`, two-sided `Indeterminate`). Substitution is refused at a real jump of `ArcCot`, `ArcCoth`, two-argument `ArcTan` or `Arg`. The same audit found two more wrong one-sided limits: `Arg[x]` from below was 0 (now `Pi`), and `ArcCsch[x]` from below was `Infinity` (now `-Infinity`). The second came from a Series `ArcSinh`-at-infinity branch that was wrong under `x<0`; both are fixed. | 76e2c2d11 |
| W5 `Integrate[Cos[a x]/(1+x^2),{x,-Inf,Inf}]` | FIXED | The condition is now `Im[a] == 0` instead of the unsatisfiable `Im[a]<0 && Im[a]>0`. Cause: an undecided phase class was given only the decay condition, which drops pure oscillation. The value prints as `Pi/E^Sqrt[a^2]` (equal to `Pi E^-Abs[a]` for real a); that form comes from a stage outside the converge helpers and was not changed. | b1f4ae77a |
| W6 `Integrate[ArcSin[Sin[x]],x]` | FIXED | The old answer jumped by `Pi^2/4` at `Pi/2 + k Pi`. It is now the continuous `Sign[Cos[x]] ArcSin[Sin[x]]^2/2 + Pi^2 (1 - Sign[Cos[x]])/8`, and the same is done for ArcCos/ArcTan/ArcCot/ArcSec/ArcCsc compositions. Checked against `NIntegrate` over several periods. The leaked `CoefficientList::poly` is gone. | 6bd3a0ac3 |
| W7 `Series[Piecewise[{{x,x>0}},0],{x,0,3}]` | FIXED | Was `O[x]^4`. Now returned unevaluated: Taylor-via-D declines at a branch switch. The stray `Piecewise::pairs` from the outer-Taylor composition is gone. | 76e2c2d11 |
| W8 `D[If[x>0,x^2,x^3],x]` | FIXED | Now `If[x > 0, 2 x, 3 x^2]`; `Which` is handled the same way. | 6c7cb07f4 |
| H7 `Limit[Nest[Sin,x,50],x->0]` | FIXED | `rewrite_reciprocal_trig` and `rewrite_hyperbolic_to_exp` did 2^depth work. Now returns 0 in 2 ms. | 76e2c2d11 |
| H7 `Integrate[Nest[Sin,x,30],x]` | FIXED (terminates) | The Risch stage built a ~10^9-leaf `TrigToExp` tree; it now declines when the estimated exp form exceeds 200000 leaves. The call now returns unevaluated, after about 90 s spent in the budgeted ParallelMixed stages (at load average near 300). | 6bd3a0ac3 |
| H7 `Apart[1/(x^100000-1),x]` | NOT FIXED | This is not a hang but cost roughly quadratic in degree (n=1000: 0.36 s; n=2000: 1.3 s), which extrapolates to about an hour at 10^5. The partial-fraction engine was not changed. | - |
| S1 `Integrate[Cos[x]/(1+Sin[x]^2),{x,0,1}]` 58 s | FIXED | All the time was in King's averaging `Simplify` of `f(x)+f(1-x)`, which `CPUTimeConstrained` does not stop. King now uses the exponential normal form and calls Simplify only when there are opaque kernels. Now 0.1 s. | 6514089ab |
| §5.5 deriv.c closed-form memo poisoned by a timeout | FIXED | The reservation is now pending and committed only when `D` finishes normally; a stale pending entry is recomputed (unwind counter). | 6c7cb07f4 |
| §5.6 gruntz_limit resets global state on entry | FIXED | Re-entrant: a nested call runs on a fresh state and the outer state is restored. No user-level reproducer was constructed; this was fixed from the code. | 57889c4bf |
| §5.17 `LaplaceTransform[1,t,-1]` = -1 | FIXED | The region of convergence is tracked. Outside an exact bound the transform stays unevaluated; where the bound is only sufficient, the defining integral decides (`LaplaceTransform[1/(1+t^2),t,0] = Pi/2`). | b048d4380 |
| §8 `DeleteDuplicates::normal` in `Integrate[x/(1+x^2),{x,0,Infinity}]` | FIXED | Came from `x /. {}` when the denominator has no real root. The integral is divergent and stays unevaluated with `Integrate::idiv`, which is correct. | 6bd3a0ac3 |
| §8 `CoefficientList::poly` in `Integrate[ArcSin[Sin[x]],x]` | FIXED | The Risch field degree probe now uses the quiet probe. | 6bd3a0ac3 |
| §7 `Limit[..., Direction->Automatic]` | FIXED | Accepted as the default (two-sided). | 76e2c2d11 |
| §7 indefinite Integrate of Abs/Sign/Floor/Max | FIXED (real variable); Floor NOT FIXED | Over a complex variable (the default) these heads are not holomorphic, so they correctly stay unevaluated. When x is provably real (Assumptions / `$Assumptions`), Abs/Sign/Max/Min of linear arguments now integrate through `UnitStep` to the continuous real antiderivative: `Integrate[Abs[x], x, Assumptions -> Element[x, Reals]] = -x^2/2 + x^2 UnitStep[x]`, checked against `NIntegrate`. Floor is not covered. | 3a9ed1927 |
| (agent H) `Limit[x Exp[-x], x -> -Infinity]` = Infinity | FIXED | Now `-Infinity`. Cause: the log reduction took `Log[x]` at negative x and dropped the `I Pi` that carries the sign. The sign of a factor with an x-free exponent is now read off its own limit and moved into the constant. | c576a5112 |
| (agent H) `Solve[Sinh[x - 1] == 0, x, Reals]` gives complex families | NOT FIXED | The root cause is in the Reals solver (src/solve), which is outside my calculus scope. | - |
| follow-up: Series[Abs[x]] formal row; FD test points | FIXED | `series_tests` pins the formal `Derivative[k][Abs][0]` Taylor row of `Abs`, so `Abs` is exempt from the branch-switch decline. The finite-difference test point `0.3 I` lay on the ArcCot/ArcCsch cuts and was moved off them. | cd2dae348 |

Tests:
- `tests/test_deriv.c`: `test_inverse_derivative_branches`, `test_if_which_deriv`,
  `test_closed_form_memo_after_abort`.
- `tests/test_audit_calculus.c`: `test_review2_calculus`, with 36 checks covering W1, W1b,
  W4, W5, W6, W7, H7, S1, §8, Laplace and `Direction -> Automatic`.

Verification:
- `make check-c99 check-messages check-tc-unwind`: all OK (115 registered counters).
- Unit tier `ctest -LE nightly -j2` (878 tests): run in two parts, because the first run was
  killed externally partway through. Everything passed except two tests, and both passed
  when rerun alone, so they are load flakes:
  - `trager_high_genus_tests` hit SIGALRM at 122 s under a load average above 200; alone it
    passes in 53 s.
  - `term_editor_latency_tests` is a latency gate.
  - The Lean suites are skipped (Lean is not installed).
- The calculus suites (limit, gruntz, series, deriv, audit_calculus, integrate_*) were rerun
  after the last commit, and all pass.
