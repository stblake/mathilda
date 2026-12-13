# Triage F: special-function numerics and exact values (report section 3.5)

Report: `review/review_2/Mathilda_Bug_Report.md` (2026-12-11, v0.7081). Items were re-run on
v0.7138 (`672db8ccf`) with `./Mathilda -file`. The independent numeric oracle is mpmath 1.3.0
under `python3.11`, evaluated at the same double. Where the report's expected value came from
memory, the convention was derived from the definition and checked against the mpmath value.
No wolframscript was used.

| id | status | evidence / reason | commit |
|---|---|---|---|
| F1 `LegendreQ[1,2.]` complex | INVALID | The default `LegendreQ[n, z]` is the type 2 function (`P_n/2 (Log[1+z] - Log[1-z]) - W`). Off `(-1, 1)` it is complex: at `x = 2`, `-Log[1-x] = -Log[-1] = -I Pi`, so `LegendreQ[1,2] = -1 + Log[3] - I Pi`. mpmath `legenq(1,0,2,type=2)` gives `0.0986123 - 3.14159j`, the same value. The real `-1 + Log[3]` the report expects is the type 3 function, and `LegendreQ[1,0,3,2]` already returns it. The imaginary part is `-(Pi/2) P_n(x)`, not `-Pi P_n`. Exact, `N`, packed (`LegendreQ[1,{2.,3.}]`) and `Compile[]` agree. | - |
| F2 `Zeta[3,-1/2]` etc. | INVALID | `Zeta[s, a]` is the generalized zeta `Sum ((k+a)^2)^(-s/2)`, skipping `k + a = 0`. It sums `|k+a|^-s`; the pure `(k+a)^-s` sum is `HurwitzZeta`. Summing directly in that convention gives `8 + 8 + zeta(3,3/2) = 16.4144`, `1 + zeta(3) = 2.2021`, `1/27+1/8+1+zeta(3) = 2.3641` and `0.8165+1.4142-0.6049 = 1.6258`. These match all four observed values. The report's numbers are `HurwitzZeta`'s, and `N[HurwitzZeta[3,-1/2]] = 0.414398` and `N[HurwitzZeta[1/2,-3/2]] = -0.604899 - 2.23071 I` already match mpmath `zeta(s, a)`. | - |
| F3 `MathieuC[0,0,0.5] = 0.7071` | INVALID (by design) | The normalization was fitted to the reference in v0.6165 (`sf_machine_mathieu.h`). An integer exponent uses the DLMF normalization, so `ce_0 = 1/Sqrt[2]` at `q = 0`; `MathieuC[1,0,x] = Cos[x]`. The report itself says `C(0) = 1` was unconfirmed. | - |
| F3b `MathieuS[1,0.3,0.5]` imaginary, `MathieuC[-1.,2.,3.]` | NOT FIXED (by design) | Both are in an instability band, where the exponent `nu` is complex. There the user chose the analytic normalization `Sum c_k^2 = 1`, because the reference's phase could not be fitted from 12+ probes. The value is an ODE solution scaled by a `z`-independent constant, here `+-I`. The report's "real" values come from its own ODE integration with its own normalization. Changing this needs a user decision. | - |
| `MathieuCharacteristicExponent` | NOT FIXED | It is a new numeric head, so it needs the packed/NDArray, `Compile[]` and `WorkingPrecision -> 30` lowering surfaces. The reference's representative and the sign of `Im nu` in instability bands could not be verified. A plain `nu` taken from the plan (`sf_machine_mathieu_plan_info`, arb `refine_nu`) would fix a convention without ground truth. This overlaps agent H (missing functions). | - |
| F4 `BesselY[-0.5,1.*^-200]` etc. | FIXED | The connection formula multiplied the large `J_nu ~ z^nu` by a rounded `cos(nu pi)`, which must be exactly 0 at a half-integer. Now `nu` is reduced exactly. `BesselY[-0.5,1.*^-200] = 7.97885*^-101`, `BesselY[-1.5,1.*^-300] = -2.65962*^-451` and `N[BesselY[-1/2,10^-100],20] = 7.9788456...*^-51`, all matching mpmath. | 967a20034 |
| F5 `HarmonicNumber[1.*^-15]` | FIXED | For `|x| < 1/2` the non-cancelling Euler-Maclaurin sum replaces `psi(1+x) + EulerGamma`, in the shared machine helper. An MPFR small `x` gets guard digits. `HarmonicNumber[1.*^-15] = 1.6449340668482251*^-15` (mpmath ...253) and `HarmonicNumber[1.*^-100] = 1.64493*^-100`. | 1412a0107 |
| F5 `PolyGamma[0,-1.*^-9]` | FIXED | The reflection reduced `x - floor(x)`, which is inexact here; it now uses `x - round(x)`. The result is `999999999.4227843`, exactly mpmath's. | 1412a0107 |
| F6 `LogGamma[-0.999999999]` | FIXED | The reflection now uses the exact distance `|x - round(x)|` instead of libm `lgamma`, and the packed and `Compile[]` surfaces share it. The result is `20.723265865651125` (mpmath ...127); it was `...576333472`. | 1412a0107 |
| F7 / C10b `BarnesG[-1.*^15..-1.*^308]` segfault | FIXED | These doubles are integers, so the answer is the zero `0.`. The arb route has no cap. The shifted series is limited to 2000 shifts, and past that the result is `Overflow[]`. `BarnesG[-1.*^12] = 0.` was already correct, since `-1e12` is an integer and a zero of `G`. | c56ed737c |
| F12 `Pochhammer[1.*^15,2.5]`, `Beta[1.*^15,2.5]` | FIXED | Large-argument Stirling ratio in the shared helpers: `3.16228*^37` and `4.20374*^-38`, matching mpmath. | 2bffed845 |
| F12 `BesselI[0,1.*^10]` unevaluated | FIXED | Past the MPFR range the result is now `Overflow[]`, as it is for `Exp`. It used to stay unevaluated. | 2bffed845 |
| F12 `Exp[1.*^9]`, `N[Exp[10^10],20]`, `Gamma[1.*^10]`, `Factorial[1.*^8]` | NOT FIXED | Each `Overflow[]` is correct under the current numeric tower. The magnitudes (`10^(4.3e8)` and up) are past MPFR's default exponent range `2^(2^30)`, which is the tower's ceiling. Raising it toward the reference's `2^(2^52)` is a global change. MPFR's exponent range is per thread, so the worker threads need it too. It also needs size guards on every MPFR-to-integer conversion (`Floor`, `Round`, `Rationalize`, `ContinuedFraction`), or `Floor[Exp[1.*^12]]` would abort in GMP. This needs a decision of its own, together with agent B's size guards. | - |
| `Sin[Pi/8]`, `Cos[3Pi/8]` | INVALID | The reference leaves `Sin`/`Cos` at odd multiples of `Pi/8` unevaluated and evaluates `Tan[Pi/8] = -1 + Sqrt[2]`. That was established earlier and is recorded in `src/trig.c` (ArcCos#4 note) and `tests/test_audit_calculus.c`. The automatic set is denominators 1, 2, 3, 4, 5, 6, 10 and 12 for `Sin`/`Cos`, plus 8 for `Tan`/`Cot`, and the current code implements exactly that. | - |
| `Cos[Pi/15]`, `Sin[Pi/60]` | INVALID | Not in the automatic set. These are `FunctionExpand` territory. | - |
| `PolyGamma[0,1/2]` | INVALID | The reference leaves digamma at every non-integer rational unevaluated (`polygamma.c`, v0.6130, which keeps it symbolic for the correctly rounded `N`). `FunctionExpand[PolyGamma[0,1/2]] = -EulerGamma - Log[4]`. | - |
| `Gamma[1/2,x]` | FIXED | A positive half-integer order expands like an integer one: `Sqrt[Pi] Erfc[Sqrt[x]]`, and `Gamma[3/2,x] = Sqrt[x]/E^x + 1/2 Sqrt[Pi] Erfc[Sqrt[x]]`. Negative half-integers stay symbolic, because their form cancels under `N`. | 43b7323bd |
| `EllipticF[Pi,1/2]` | FIXED | Quasi-periodicity gives `F[k Pi/2, m] = k K[m]` and `E[k Pi/2, m] = k E[m]`. | 556a60eaf |
| `ArcCosh[I]` | NOT FIXED | The value is `Log[1+Sqrt[2]] + I Pi/2`, and `N[ArcCosh[I]]` already gives it. Whether the reference evaluates it automatically, and in which form (`ArcSinh[1] + I Pi/2`?), could not be verified, so no rule was added. | - |
| `HarmonicNumber[-1]` | FIXED | `ComplexInfinity`, for any order with `Re r > 0`. | b664d2637 |
| `HarmonicNumber[2,Infinity]` | FIXED | Gives `1`, the term-by-term limit (the report's expectation). `HarmonicNumber[n,-Infinity]` gives `Infinity` for `n >= 2`. | b664d2637 |
| `Log[E^E]`, `Log[-E]` | FIXED | `E` and `1 + I Pi`. Also `Log[E^Pi] = Pi` and `Log[-2/3] = I Pi + Log[2/3]`. | 57002fc60 |
| `Exp[1+I Pi]`, `Exp[x+I Pi]` | FIXED | `-E` and `-E^x`. Also `Exp[x + I Pi/2] = I E^x`. | 57002fc60 |
| `Exp[I Pi 10^20]` | FIXED | `1`. Big-integer multiples and big half-integers work, and `(-1)^(p/q)` reduces a big `p` mod `2q`. | 57002fc60 |
| `HypergeometricU[1,1,0.]` gives `ComplexInfinity` | INVALID | `U(1,1,z) = e^z Gamma(0,z)`, a logarithmic singularity. This matches the project's convention for the same singularity: `Gamma[0,0]`, `ExpIntegralE[1,0]` and `ExpIntegralE[1,0.]` are all `ComplexInfinity`. The report marked its `Infinity` as unverified. | - |
| `N[ExpIntegralE[1,2+3I],30]`, `N[ExpIntegralEi[1+I],30]` | FIXED-ALREADY | Both evaluate on v0.7138 and match mpmath to 30 digits (`-0.0248262079441993629248773807229 + 0.0203166749110446226668366963030 I`, `1.76462598556385406842673816135 + 2.38776985151052241926279208910 I`). | - |

## Notes

- Shared files touched: `src/power.c` and `src/logexp.c` (the `E^(... I q Pi)` and `Log`
  rules, commit 57002fc60). Both are arithmetic-adjacent and may overlap agent E.
- Seen in passing, not fixed (agent E's area): `Gamma[5/2, 2]` prints
  `(3/Sqrt[2] + 2 Sqrt[2])/E^2`, because `Plus` does not combine `3/Sqrt[2]` with
  `2 Sqrt[2]`. `FunctionExpand[Sin[Pi/8]]` stays unevaluated.

## Verification

- `make check-c99`, `make check-messages` and `make check-tc-unwind` all pass.
- Full unit tier (`ctest -LE nightly`, 878 suites, `-j2` at a load average of 100 to 300)
  passed except ten suites, and all ten pass when rerun alone (`ctest -j1`).
  - Nine were SIGALRM load timeouts of the 120 s per-suite alarm: `intrat`, `elliptic`, three
    `trager_*`, two `integrate_gr132_*`, `integrate_generalised_goursat_fields` and
    `bronstein_nf`.
  - `integrate_symmetry` failed twice in five runs with a one-time 56-byte change on
    `Integrate[UnitTriangle[x] Cos[x], {x, -2, 2}]`. That is the FLINT pooled-integer
    expression `test_utils.h` documents. Instrumenting the new `src/power.c` rules showed
    that neither fires during that integral, so this is a load-dependent flake, not a
    regression.
