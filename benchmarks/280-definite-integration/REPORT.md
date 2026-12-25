# 280: a review of exact definite integration

This review runs a new corpus of **1213 definite integrals** through `Integrate[f, {x, a, b}, ...]`. Every reference value was checked numerically. The kernel was the v0.7427 binary (`2871be61f`) built in this worktree. Each case ran in its own process, with a 60 s TimeConstrained limit, a 105 s wall limit and a 4 GB RSS watchdog, at most 6 at a time on a shared, loaded machine.

## Summary

- **Correct: 1108 of 1213 (91%).** That is 1089 CORRECT plus 19 CORRECT-COND. By difficulty: easy 99%, medium 95%, hard 83%.
- **WRONG: 1 genuine wrong value.** An iterated integral over a disk returns an answer that still contains the inner integration variable (mul-020, below).
- **WRONG-DIVERGENCE: 10 cases.**
  - Eight are principal values over (−∞, ∞) with a pole on the real line. Every one is rejected with `Integrate::idiv`, although the same integrals over finite ranges are right.
  - One is a convergent 2-D integral reported divergent.
  - One is a divergent integral returned as the finite-looking `Gamma[s, 0]`.
- **Not evaluated: 75 UNEVAL and 11 PARTIAL.**
  - All 11 PARTIAL cases are ConditionalExpressions whose condition is narrower than the true region.
  - **No answer is NUMERIC.**
- **No CRASH and no MEMORY kill.** The 8 TIMEOUTs repeat on a re-run. One of them (trk-016) peaked at 2.7 GB before its limit.
- **Divergent records: 112 of 114 handled correctly.** 101 gave `Integrate::idiv` and 11 stayed silently unevaluated.
- **Every antiderivative-discontinuity trap in the adversarial family was right** or declined. That covers Weierstrass forms over ranges that cross π, the real ArcTan form of (1 + x²)/(1 + x⁴) across 0, `Tan[x]^2` over [0, π], and others. So did every branch trap (`Log[Sin[x]]` over [0, 2π] declines instead of dropping I π²).
- **Speed:** median 0.03 s per case, 90th percentile 0.7 s. 4 correct answers took more than 10 s.

The results are strong. The gaps are concentrated in a few techniques; they are listed at the end.

## How to reproduce

```bash
PY=/usr/local/bin/python3.11; B=benchmarks/280-definite-integration
make -j8                                   # ./Mathilda
$PY $B/build_corpus.py                     # families/*.py -> corpus/*.m + corpus.jsonl
$PY $B/verify.py --jobs 6 --out /tmp/v.jsonl      # re-check every reference value (~2 h)
$PY $B/run.py --jobs 6 --out results/run.jsonl    # the review run (~25 min)
$PY $B/report.py results/run.jsonl                # the tables below
$PY $B/attribute.py results/run.jsonl --out results/attribution.jsonl   # Method pins on WRONG*
```

| file | role |
|---|---|
| `families/*.py` | The corpus source, one file per family, built with `spec.rec()`. Derivations are in each record's `src`. `_exact.py` does exact Gaussian-rational residue arithmetic for the generated rational and trigonometric cases. |
| `corpus/*.m` | The checked-in corpus. Each record is `{id, Hold[Integrate[...]], expected, assumptions, source, difficulty, samples}`; `expected` is `"DIVERGENT"` for a divergent integral. |
| `corpus.jsonl` | The same records with harness metadata: breakpoints, oscillation frequency, principal-value poles, outside samples. |
| `fullform.py` | Reads FullForm into mpmath, so integrands, reference values and Mathilda's answers can be evaluated without Mathilda. |
| `verify.py` | The two numeric oracles for the reference values. |
| `run.py` | The review harness: one process per case, scoring and verdicts. |
| `report.py` | Builds the tables. |
| `attribute.py` | Re-runs a case with each definite `Method` pinned. |
| `results/run.jsonl` | One row per case: raw InputForm, time, messages, per-sample relative errors, verdict. |
| `results/verify.jsonl` | The oracle evidence for every reference value. |
| `results/attribution.jsonl` | The Method-pin runs. |
| `results/rerun*.jsonl` | Re-runs of the TIMEOUT and WRONG cases and of every ConditionalExpression answer. |

## The corpus

There are 16 families. The difficulty labels are 251 easy, 508 medium and 454 hard.

| family | n | what |
|---|---|---|
| rational | 108 | (−∞, ∞) and [0, ∞). Classical closed forms, x^m/(1+x^n), 1/∏(x+a_k), and 15 generated denominators of degree up to 12, factored or expanded, with poles of multiplicity up to 5 (exact residues). Symbolic parameters. Principal values with real poles, and the same integrals without PV (divergent). |
| trig | 90 | Rational functions of Cos and Sin over [0, 2π] and [0, π]. 22 generated cases with Gaussian-rational poles in z = e^{ix}, multiple factors and multiplicity up to 4. Poisson kernel, Bessel integrals, log-trig, Sin^p Cos^q Beta types, Dirichlet and Fejér kernels. |
| fourier | 83 | sin(ax)/x and Dirichlet types, sin^n x/x^n, Fresnel, oscillatory × rational, (cos ax − cos bx)/x, Borwein products up to the first that falls below π/2, principal values. |
| expo | 125 | x^n e^{−ax}, Gamma integrals, Gaussian moments, e^{−ax²−b/x²}, Bose and Fermi integrals (ζ, η), Laplace transforms at numeric and symbolic s, erf/erfc, Frullani, Gumbel. |
| log | 117 | log x/(1+x²), log^n x/(1∓x) (ζ, η), log·log, log(1±x)/x, log-trig over [0, π/2], polylog-valued results, Catalan. |
| invtrig | 79 | Inverse trig and hyperbolic integrands, Frullani with ArcTan and Tanh, hyperbolic kernels (x/sinh, e^{ax}/cosh, Mellin), dilogarithm values. |
| algebraic | 88 | Beta types, x^p/√(1−x^q), complete elliptic K and E in the parameter m, Γ(1/4) constants, Ramanujan/Mellin types, nested radicals. |
| special | 108 | Bessel integrands (Weber–Schafheitlin on both sides of the jump, Lipschitz–Hankel, Mellin), LogGamma (Raabe, Kummer), erf, Ei/E1, Si/Ci, elliptic, Airy, PolyLog and Zeta integrands, Legendre/Chebyshev orthogonality. |
| parametric | 56 | 20 `GenerateConditions -> True` records with samples inside and outside the convergence region, and 36 Assumptions-dependent values: signs, integer n, orderings. |
| piecewise | 68 | Abs, Floor/Ceiling/Round/FractionalPart, Max/Min, Sign, UnitStep, HeavisideTheta, Boole, Clip, Ramp and Piecewise, on finite and infinite ranges. |
| divergent | 55 | Endpoint and interior non-integrable singularities, slow decay, oscillation without decay, parametric divergence. |
| singular | 47 | Integrable endpoint and interior singularities, oscillation at 0, and differences of divergent terms (1/x − cot x, 1/log x + 1/(1 − x), ...). |
| trick | 51 | King, Glasser, Feynman/Frullani, the Ahmed, Serret and Coxeter integrals, x → 1/x symmetry, 22/7 − π and 355/113 − π. |
| multiple | 34 | 2-D and 3-D iterated integrals with constant and variable limits (Beukers ζ(2) and ζ(3), the disk, the simplex). |
| complex | 48 | Complex integrands and parameters. Principal branches of Log and Power on the negative axis, and complex limits on straight segments. |
| adversarial | 56 | Antiderivatives that jump inside the range, absolute values hidden in radicals, integrands complex on part of the range, and parameters with **no** Assumptions sampled at both signs. |

### How the reference values were checked

Every expected value comes from a table entry or from a derivation written in `src`. Each one was then checked against **two numeric oracles that are independent of Integrate**, at every parameter sample:

1. **mpmath** at 50 digits, evaluating both the integrand and the closed form from Mathilda's FullForm through `fullform.py`. It uses `quad` with the record's breakpoints. Oscillatory infinite ranges use `quadosc` beyond a finite tanh-sinh stretch. Principal values use a symmetrised Gauss–Legendre window around each pole. For an integrand with infinitely many jumps, `nsum` adds up one period at a time.
2. **Mathilda's own `NIntegrate`** at `WorkingPrecision -> 40`, with `Method -> "DoubleExponential"` as a second try and `"PrincipalValue"` for PV records.

A record passes when the closed form agrees with at least one oracle to within 1e-20 relative. In addition, `N[expected, 50]` in Mathilda must match mpmath's evaluation of the same closed form to 1e-30. **All 1213 records pass** (`results/verify.jsonl`).
- **Of the 1099 convergent records:** 936 are confirmed by both oracles at 1e-20 at every sample, 94 by NIntegrate only, 68 by mpmath only, and 1 by different oracles at different samples. When only one oracle confirms, the other declined or lost digits. Typical cases are mpmath on an endpoint singularity whose nodes round onto the endpoint (28 algebraic records), and NIntegrate on an infinite oscillatory range.
- **The 114 divergent records** are not integrated numerically. The reason each one diverges is stated in its `src`.
- **Eight records** carry a documented looser tolerance, from 1e-15 to 1e-17. Their integrands oscillate infinitely at 0 (`Sin[1/x]`, `Sin[Tan[x]]/Tan[x]`) or decay slowly (Bessel products, the Borwein n = 4 product, `Sin[a x] Sin[b x]/x^2`).

**Roughly 30 reference values were wrong when first written,** and the oracles caught every one of them. They were re-derived before the run. Examples:
- ∫₀^{2π} sin⁶ is 5π/8, not 5π/4.
- ∫₀^{π/2} dx/(2 − cos x) is 2π/(3√3).
- The PV of 1/(cos x − 1/2) over [0, π] is 0.
- ∫₀^{π/2} x/√(tan x) is π(π − 2 log 2)/(4√2).

**About ten records were dropped** because neither oracle could evaluate them: Fresnel-type chirps over the whole line, ∫ Ai over ℝ, 1/(x log² x) near 0, the oscillatory 2-D integral e^{−xy} sin x, FractionalPart[1/x], and an oscillatory principal value at infinity.

### How each answer was scored (`run.py`)

- **The raw result is printed before any scoring.** It is first made inert (`Integrate -> sInt`): an unevaluated `Integrate[...]` held in a variable is re-run every time it is referenced, which turned a 39 s decline into a wall kill.
- **CORRECT** means the difference is below 1e-25 relative at every sample, by two evaluators:
  - Mathilda's `N[result − expected, 80]`, or its 50-digit values when N of the difference fails (`N::meprec` on a `Root`);
  - mpmath's evaluation of the result's FullForm.

  `PossibleZeroQ[result − expected]` and the LeafCounts are recorded beside it.
- **WRONG** means both evaluators disagree beyond 1e-20, or an integration variable survives in the result. Each WRONG case was re-run in a fresh process.
- **ConditionalExpression answers** are scored in two parts.
  - The condition is split off *before* the sample values are substituted, because `ConditionalExpression[v, False]` evaluates to `Undefined`.
  - **CORRECT-COND:** the value is right and the condition is True at every sample inside the assumptions, and False at every sample where the integral diverges.
  - **PARTIAL:** the value is right where the condition holds, but the condition excludes a sample where the integral converges.
  - **WRONG:** the condition is True at a point where the integral diverges.
- **Divergent records.** `Integrate::idiv`, an infinite result, or a silent unevaluated return is CORRECT. A finite value is WRONG-DIVERGENCE. So is an idiv message on a convergent record.
- **UNEVAL** means the head is `Integrate`. **PARTIAL** (when no ConditionalExpression is involved) means `Integrate` survives inside the answer. **NUMERIC** means the answer contains inexact numbers. **UNCHECKED** means neither evaluator could reduce the answer to a number; none remained after rescoring.
- **TIMEOUT** comes either from TimeConstrained or from the wall kill. **MEMORY** means RSS rose above 4 GB. **CRASH** means the process exited on a signal.

## Results

### By verdict

| verdict | count |
|---|---|
| CORRECT | 1089 |
| CORRECT-COND | 19 |
| WRONG | 1 |
| WRONG-DIVERGENCE | 10 |
| UNEVAL | 75 |
| PARTIAL | 11 |
| TIMEOUT | 8 |
| MEMORY, CRASH, NUMERIC, UNCHECKED | 0 |

### By family

| family | n | OK | OK-C | WRONG | W-DIV | UNEV | PART | T/O | correct % |
|---|---|---|---|---|---|---|---|---|---|
| rational | 108 | 100 | 0 | 0 | 8 | 0 | 0 | 0 | 93 |
| trig | 90 | 83 | 0 | 0 | 0 | 6 | 0 | 1 | 92 |
| log | 117 | 112 | 0 | 0 | 0 | 5 | 0 | 0 | 96 |
| invtrig | 79 | 73 | 0 | 0 | 0 | 5 | 0 | 1 | 92 |
| parametric | 56 | 30 | 13 | 0 | 0 | 4 | 9 | 0 | 77 |
| piecewise | 68 | 62 | 0 | 0 | 0 | 6 | 0 | 0 | 91 |
| divergent | 55 | 53 | 0 | 0 | 1 | 0 | 0 | 1 | 96 |
| singular | 47 | 45 | 0 | 0 | 0 | 2 | 0 | 0 | 96 |
| trick | 51 | 45 | 0 | 0 | 0 | 5 | 0 | 1 | 88 |
| multiple | 34 | 31 | 0 | 1 | 1 | 1 | 0 | 0 | 91 |
| complex | 48 | 46 | 0 | 0 | 0 | 1 | 1 | 0 | 96 |
| algebraic | 88 | 77 | 0 | 0 | 0 | 10 | 0 | 1 | 88 |
| special | 108 | 94 | 0 | 0 | 0 | 14 | 0 | 0 | 87 |
| fourier | 83 | 78 | 0 | 0 | 0 | 2 | 0 | 3 | 94 |
| expo | 125 | 120 | 0 | 0 | 0 | 5 | 0 | 0 | 96 |
| adversarial | 56 | 40 | 6 | 0 | 0 | 9 | 1 | 0 | 82 |
| **all** | **1213** | **1089** | **19** | **1** | **10** | **75** | **11** | **8** | **91** |

### By difficulty

| difficulty | n | OK | OK-C | WRONG | W-DIV | UNEV | PART | T/O | correct % |
|---|---|---|---|---|---|---|---|---|---|
| easy | 251 | 247 | 2 | 0 | 0 | 1 | 1 | 0 | 99 |
| medium | 508 | 479 | 5 | 0 | 1 | 17 | 5 | 1 | 95 |
| hard | 454 | 363 | 12 | 1 | 9 | 57 | 5 | 7 | 83 |
| **all** | **1213** | **1089** | **19** | **1** | **10** | **75** | **11** | **8** | **91** |


## WRONG answers (1)

There is one, and it was re-verified: three runs in fresh processes gave the same answer, and both evaluators flag it. It is ranked by severity because it is a silent, plausible-looking wrong value.

**mul-020 (severity: high, a silent wrong value).**

- **Input:** `Integrate[Exp[-(x^2 + y^2)], {x, -1, 1}, {y, -Sqrt[1 - x^2], Sqrt[1 - x^2]}]`
- **Got:** `E^(-1/2 - y^2)*Pi*(BesselI[0, 1/2] + BesselI[1, 1/2])`. The bound variable `y` is still in the answer.
- **Correct:** `Pi (1 - 1/E)` = 1.98587 (the Gaussian over the unit disk). Both oracles agree with this value to 1e-29.
- **Minimal repro:** `Integrate[Exp[-x^2 - y^2], {x, 0, 1}, {y, 0, Sqrt[1 - x^2]}]` returns `1/4 E^(-1/2 - y^2) Pi (BesselI[0, 1/2] + BesselI[1, 1/2])`; the correct value is `Pi (1 - 1/E)/4`.
- **What the answer is:** it equals `E^(-y^2) * Integrate[2 Sqrt[1 - x^2] E^(-x^2), {x, -1, 1}]`. The `y` integral was replaced by "integrand × length of the y-range", as if the integrand were constant in `y`.
- **The individual steps are correct.** The inner step, with the outer-range assumptions that the driver adds (issue #231), is right: `Integrate[Exp[-x^2 - y^2], {y, 0, Sqrt[1 - x^2]}, Assumptions -> 0 < x < 1]` = `Sqrt[Pi] Erf[Sqrt[1 - x^2]]/(2 E^x^2)`. The outer integral of that result does not close, and it stays unevaluated when called on its own.
- **Suspected stage:** a fallback in the iterated-integral driver (`src/calculus/integrate.c`, "Definite / iterated integration", near line 4712). It runs when the outer step of the iterated fold declines. Every definite `Method` pin declines on this input, so the wrong value is produced outside the method cascade.
- **Scope:** with polynomial integrands over the same region (`x^2 + y^2`, `1`), and with a Gaussian over a square or a triangle, the answer is right. The trigger is an inner result that the outer step cannot integrate.

## Divergence-handling failures (10 WRONG-DIVERGENCE)

### Principal values over (−∞, ∞) with a real pole (8 cases)

Each of these returns unevaluated with `Integrate::idiv`, although the principal value exists.

| id | input (all with `PrincipalValue -> True`) | correct PV |
|---|---|---|
| rat-083 | `1/((x^2 + 1) (x - 1))` on (−∞, ∞) | `-Pi/2` |
| rat-085 | `1/((x^2 + 1) x (x - 2))` | `-Pi/5` |
| rat-087 | `x/(((x - 1)^2 + 1) (x + 1))` | `3 Pi/5` |
| rat-089 | `(x^2 + 1)/((x^2 + 4) (x - 1) (x + 1))` | `3 Pi/10` |
| rat-091 | `1/((x^2 + 1)^2 (x - 3))` | `-9 Pi/50` |
| rat-093 | `(x + 2)/(((x - 1)^2 + 4) (x^2 + 1) x)` | `Pi/4` |
| rat-099 | `1/(x^3 - 1)` | `-Pi/Sqrt[3]` |
| rat-105 | `x/(1 + x^2)` (a PV at infinity, by the symmetric-limit convention) | `0` |

Each correct value is 2πi Σ Res_{UHP} + πi Σ Res_{real}, computed in exact arithmetic and confirmed numerically to 1e-50.

- **What works.** The same mechanism succeeds on every finite range and on [0, ∞): `1/x` on [−1, 2], `1/(x^2 - 1)` on [0, ∞) and on [0, 3], `x/(x^4 - 1)` on [0, ∞), `1/(x (x - 1) (x - 2))` on [−1, 3], `Tan[x]` on [0, π], `1/(Cos[x] - 1/2)` on [0, π], and `Sin[x]/(x - 1)` and `Cos[x]/(x - 1)` on [0, 2].
- **Attribution.** With NewtonLeibniz, Residue or LineIntegral pinned, the case still fails with idiv. With Symmetry pinned, the even case rat-089 is **correct** (3π/10), because it folds onto [0, ∞) first.
- **What would close the group.** In the Residue stage, add the half-residue rule (πi × the residue at each simple real pole) when `PrincipalValue -> True` and the range is the whole line. Alternatively, split the range at 0 and reuse the half-line PV path, which already works.
- **Repro:** `Integrate[1/((x^2 + 1) (x - 1)), {x, -Infinity, Infinity}, PrincipalValue -> True]` should be `-Pi/2`.

### Other divergence errors (2 cases)

| id | input | got | correct |
|---|---|---|---|
| mul-023 | `Integrate[Exp[-x - y]/(x + y), {x, 0, Infinity}, {y, 0, Infinity}]` | unevaluated, `Integrate::idiv` | `1` |
| div-043 | `Integrate[x^(s - 1) Exp[-x], {x, 0, Infinity}, Assumptions -> s < 0]` | `Gamma[s, 0]` | divergent |

- **mul-023:** the integral converges: put u = x + y; equivalently, the inner y integral is E₁(x), whose integral over (0, ∞) is 1. The inner integral diverges only at the single endpoint x = 0, which is a null set of the outer integral. The driver seems to require the inner integral to converge on the closed range. Every pin also gives idiv.
- **div-043:** `Gamma[s, 0]` is infinite for s < 0, so the answer is a finite-looking symbol for a divergent integral. Severity: medium. When `Method -> "GRTable"` is pinned it reproduces `Gamma[s, 0]`; every other method pin declines or gives idiv. So the table entry is applied outside its validity condition (Re s > 0).

### Divergent records handled correctly

Of the 114 divergent records, 112 are correct:
- 101 with `Integrate::idiv`;
- 11 silently unevaluated, which the brief accepts. They are `Log[1 + x]/x` and `ArcTan[x]/x` on [0, ∞), `ArcTanh[x]/(1 - x)` on [0, 1], `Floor[1/x]` on [0, 1], `Abs[Sin[x]]/x` on [1, ∞), `BesselY[0, x]/x` and `Gamma[x]` on [0, 1], `BesselJ[0, x]^2` and `BesselJ[0, x] Sin[x]` on [0, ∞), `Erf[x]/x` on [0, ∞), and `Exp[-Exp[x]]` on (−∞, ∞).

The other two are div-043 (above) and the TIMEOUT `Zeta[x]` on [0, 2].

None of the classic traps produced a finite value: `Tan[x]^2` on [0, π], `1/(1 + Tan[x])` on [0, π] (where King's reflection would give π/2), `1/x^3` on [−1, 1], `Exp[1/x]/x^2` on [−1, 1], `Sec[x]^2` on [0, π], `1/(1 + x^2)` on the segment [0, 2I] (which passes through the pole at I), and the parametric `x^a` on [0, 1] with a < −1.

## Crashes, timeouts and memory

There were **no crashes and no MEMORY kills.** All 8 TIMEOUTs repeated in a re-run at lower load (`results/rerun.jsonl`), and every one was stopped by TimeConstrained at 60 s, not by the wall kill.

| id | input | correct value | note |
|---|---|---|---|
| trk-016 | `Integrate[1/((1 + x^2) (1 + x^2017)), {x, 0, Infinity}]` | `Pi/4` | **2.7 GB peak RSS** before the limit, close to the 4 GB watchdog. It appears to expand x^2017 (partial fractions). The x → 1/x symmetry gives π/4 directly. |
| fou-034, fou-035, fou-036 | Borwein products `Sin[x]/x Sin[x/3]/(x/3) ...` with 5, 7 and 8 factors | `Pi/2`, `Pi/2`, and `467807924713440738696537864469 Pi/935615849440640907310521750000` | The 3-factor product is correct, in 1 s. |
| trg-048 | `Integrate[1/(1 + Sin[x]^4), {x, 0, 2 Pi}]` | `Pi Sqrt[2 + Sqrt[2]]/2^(1/4)` | Rational in Sin² with an irreducible quartic. A wall kill under heavy load in the first test run. |
| inv-035 | `Integrate[ArcTanh[x]^2, {x, 0, 1}]` | `Pi^2/12` | |
| alg-019 | `Integrate[1/(1 - x^3)^(1/3), {x, 0, 1}]` | `2 Pi/(3 Sqrt[3])` | Beta after u = x³. |
| div-037 | `Integrate[Zeta[x], {x, 0, 2}]` | divergent (pole at 1) | |

Repro for any of them: `./Mathilda -file` on a file containing `Print[TimeConstrained[<input>, 60]]`.

## UNEVAL and PARTIAL gaps, grouped by missing technique

There are 75 UNEVAL and 11 PARTIAL cases. The groups below are ranked by size and by how cheaply they could close.

1. **Parametric answers that need Abs, Sign or Piecewise (no Assumptions).** 7 UNEVAL, all in the adversarial family. Examples: `Abs[x - a]` on [0, 1], `1/(x - a)` on [0, 1], `1/Sqrt[x^2 + a^2]` on [0, 1], `x/(x^2 + a)^2` on [0, 1], `1/(1 + a Cos[x])` and `1/(a + Cos[x])` on [0, 2π], `1/(x^2 + 2 x Cos[t] + 1)` on [0, ∞). With a sign assumption most of them close. Mathilda also gets the related `1/(x^2 + a^2)`, `Exp[-a^2 x^2]` and `Cos[a x]/(1 + x^2)` right with a condition such as `a^2 > 0`. To close the group: return a conditional or Piecewise answer when the antiderivative is fine but the sign of a parameter decides the branch, as the `1/x` on {x, a, b} case already does (`Log[b] - Log[a]` with `a < 0 && b < 0 || a > 0 && b > 0`).
2. **Conditions narrower than the convergence region.** All 11 PARTIAL cases.
   - The condition is real-only: `ConditionalExpression[1/a, a > 0]` for `Exp[-a x]`, and likewise for `Gamma[s]` (`s > 0`), `Sqrt[Pi]/Sqrt[a]`, `Pi Csc[Pi a]` (`0 < a < 1`) and `6/a^4`. The true region is `Re[a] > 0` (respectively `0 < Re[a] < 1`).
   - Or the condition adds a spurious `b > 0` for an integrand even or odd in b: `Exp[-a x] Cos[b x]`, `Exp[-a x] Sin[b x]` and `x Exp[-a x] Sin[b x]`, under `Assumptions -> a > 0 && Element[b, Reals]`. `Sin[a x]/x` with `Element[a, Reals]` (and with no assumption) gives `ConditionalExpression[Pi/2, a > 0]` where `Pi Sign[a]/2` is right.
   - `1/(x^2 + 2 I)` gives `ConditionalExpression[(1/2 - I/2) Pi, 2 I > 0]`: a condition on a constant that should simply evaluate away.

   par-007 and par-012 (the Bessel/Laplace cases) are scored CORRECT-COND only because no sample had b < 0. They carry the same spurious `b > 0`.
3. **Elliptic integrals.** 5 UNEVAL, plus 3 correct but unreduced. Examples: `1/Sqrt[(1 - x^2)(1 - m x^2)]` on [0, 1] → `EllipticK[m]`, `Sqrt[(1 - m x^2)/(1 - x^2)]` → `EllipticE[m]`, `x^2/Sqrt[...]`, `1/(Sqrt[1 - x^2] Sqrt[2 - x^2])` on [−1, 1]. Integrands of K and E, such as ∫₀¹ K(m) dm = 2, ∫ E(m) = 4/3, `x EllipticK[x^2]` and `x EllipticE[x^2]`, are UNEVAL. ∫ `EllipticK[x^2]` dx = 2 Catalan comes back as `(Pi/2) HypergeometricPFQ[{1/2, 1/2, 1/2}, {3/2, 1}, 1]`, which is correct but not reduced to Catalan. To close: a definite-stage recogniser for the Legendre normal forms on [0, 1], and a 3F2(1) → Catalan reduction in FunctionExpand/Simplify.
4. **x → 1/x symmetry with a non-integer or symbolic exponent.** 5 UNEVAL and 1 TIMEOUT: `1/((1 + x^2)(1 + x^a))` with a = √2, π, a symbolic real a (in two families), and x^2017 (TIMEOUT, 2.7 GB). The x → 1/x antisymmetry for `Log[x] Exp[-x - 1/x]/x` is also missing. By contrast, `Log[x]/(1 + x^2)` and `Log[x]/(x^2 + 2 x Cos[1] + 1)` (= 0) are right. To close: a definite stage on [0, ∞) that tests f(x) + f(1/x)/x² for a simpler form, as the King stage does for x → a + b − x, and run it before partial fractions.
5. **Special-function integrands whose value comes from a Mellin–Barnes or table entry.** 9 UNEVAL: `x LogGamma[x]` on [0, 1] (Glaisher), `Erf[x] Exp[-(x - 1)^2]` over ℝ, `1 - Erf[x]^2` on [0, ∞), `Exp[-p x] ExpIntegralE[1, x]` with symbolic p, `CosIntegral[x]^2` and `(SinIntegral[x] - Pi/2)^2` on [0, ∞) (both π/2), `AiryAi` on (−∞, 0], `AiryAi^2` and `AiryAi AiryAiPrime` on [0, ∞). Note that Ai on [0, ∞) = 1/3 *is* correct. To close: extend MeijerConvolution to products of two G-functions with these kernels (Ai, Ci, Si, E₁, erfc are all Meijer G), and add the Kummer-style moments of LogGamma against x.
6. **Products of logarithms and log-trig products.** 7 UNEVAL and 1 TIMEOUT: `Log[Sin[x]] Log[Cos[x]]` on [0, π/2] (in two families), `Log[x] Log[Log[1/x]]` on [0, 1], `Log[x]/Sqrt[x (1 - x)]` on [0, 1] (a derivative of Beta), `Log[x] PolyLog[2, x]` on [0, 1] (in two families), `ArcTanh[x]/x` on [0, 1] (= π²/8, UNEVAL), and `ArcTanh[x]^2` (TIMEOUT). To close: differentiate the Beta and Gamma forms with respect to the exponent, as is done for `x^a Log[x]` (whose GenerateConditions form is correct). Take `Log[x]/Sqrt[x(1 - x)]` = ∂_a B(a, 1/2) at a = 1/2, and log-sin products from ∂²B. For `Li2` × `Log`, integrate the series term by term.
7. **Hyperbolic tails whose antiderivative needs a limit of a difference.** 5 UNEVAL: `1 - Tanh[x]`, `Log[Tanh[x]]` and `Log[Cosh[x]] - x + Log[2]` on [0, ∞), and the Frullani pair `(Tanh[a x] - Tanh[b x])/x` with a symbolic ratio. The antiderivatives (for example x − Log[Cosh[x]] → Log 2) are elementary, so the decline is in the limit at ∞ of a difference of growing terms. The numeric `(Tanh[2 x] - Tanh[x])/x` is correct.
8. **Frullani and Laplace forms with mixed kernels (γ-valued).** 7 UNEVAL: `(1/(1 + x^2) - Exp[-x])/x` (= γ), `(Exp[-x] - 1)/x + 1/(1 + x)` (= −γ), `Exp[-2 x] (1 - Cos[x])/x` (= Log[5/4]/2), `Exp[-x] (Sin[x]/x)^2`, `Exp[-4 x - 1/(4 x)]/Sqrt[Pi x]`, the Gumbel moment `x Exp[x - Exp[x]]` on (−∞, 0], and the GenerateConditions form of `Exp[-a x - b/x]/Sqrt[x]`. The plain `Exp[-a x - b/x]` with a, b > 0 is correct (the K₁ form). To close: split the integrand into terms that diverge separately and join them through a regularised Frullani or Laplace parameter (DiffUnderInt with a parameter introduced on purpose).
9. **Trigonometric generating functions and symbolic-integer kernels.** 6 UNEVAL: `Cos[Sin[x]]` on [0, π] (π J₀(1)), `Exp[Cos[x]] Cos[Sin[x]]` on [0, 2π] (2π), `Cos[n x]/(1 - 2 r Cos[x] + r^2)` with symbolic integer n (the numeric-n case is correct), `Sin[(2 n + 1) x]/Sin[x]` with symbolic n (the n = 3 case is correct), and `1/(a^2 Cos^2 + b^2 Sin^2)` with its square, for symbolic a, b > 0. To close: a Jacobi–Anger / Bessel-integral recogniser on periods, and Poisson or Dirichlet kernel rules for a symbolic integer n.
10. **Piecewise integrands with nonlinear or infinitely many breakpoints.** 6 UNEVAL: `Floor[x^2]` on [0, 2] and `Floor[Exp[x]]` on [0, Log 5], which have finitely many breakpoints but need roots of x² = k and e^x = k; `Floor[x] Exp[-x]`, `Floor[x]/x^3` and `FractionalPart[x]/x^2` on infinite ranges, which need a sum over unit intervals; and `Piecewise[{{Cos[x], Abs[x] < Pi/2}}, 0] Exp[-x^2]`. Every other piecewise record, including Floor of a linear argument, Max/Min, Abs, Sign, Clip and Boole of a cubic, is correct. To close: solve for the breakpoints of `Floor[g(x)]` with a monotone g, and on infinite ranges hand Σ_k ∫_k^{k+1} to Sum.

Other, smaller gaps:
- **Algebraic integrands with symbolic endpoints.** `1/Sqrt[(x - a)(b - x)]` on [a, b] with a < b is UNEVAL. Its numeric version is correct, as is `Sqrt[a^2 - x^2]` on [−a, a].
- **Other algebraic cases.** `1/((x + a) Sqrt[x(1 - x)])` with a > 0, and the Mellin transform of `(Sqrt[x^2 + 1] - x)^a` (UNEVAL after 57 s).
- **Classic constants.** The Ahmed and Coxeter integrals, `x/Sqrt[Tan[x]]` on [0, π/2], and the 2-D Beukers ζ(3) integral `-Log[x y]/(1 - x y)` (UNEVAL after 15.6 s; the ζ(2) and ζ(3)-cube Beukers integrals are correct).
- **The `Sinc` head is not recognised.** `Sinc[x]` on [0, ∞) and `Sinc[x]^2` over ℝ are UNEVAL, while the same integrals written as `Sin[x]/x` are correct. An integrand rewrite `Sinc[u] -> Sin[u]/u` would close both.
- **Integrands complex on part of the range.** `Log[Sin[x]]` and `Sqrt[Sin[x]]` on [0, 2π], and `Log[x]/(1 + x^2)` over ℝ, decline. This is safe; the simpler complex cases (`Log[x]` on [−1, 1], `Sqrt[x]`, `(x - 1)^(1/3)`, `x^(1/3)` on [−1, 1], `Log[x - 2]` on [0, 1]) are all correct.
- **Integer-parameter Gamma forms.** `Log[x]^n` and `x^a Log[x]^n` with symbolic integer n are UNEVAL. They need Γ^{(n)} or n!-type answers.
- `Integrate[(1 - Cos[a x])/x^2, {x, 0, Infinity}, Assumptions -> Element[a, Reals]]` is UNEVAL, while the version with `a > 0` is correct.

## Correct but slow (more than 10 s)

| id | time | input |
|---|---|---|
| alg-010 | 19.9 s | `Integrate[(1/x - 1)^(1/3), {x, 0, 1}]` → `2 Pi/(3 Sqrt[3])`. This is B(4/3, 2/3); a Beta substitution gives it at once. |
| rat-045 | 16.6 s | `Integrate[1/((x + a) (x + b)), {x, 0, Infinity}, Assumptions -> a > 0 && b > 0 && a != b]`. The answer is also badly formed; see below. |
| trk-048 | 10.6 s | `Integrate[Exp[Cos[x]] Cos[Sin[x]] Cos[x], {x, 0, 2 Pi}]` → `Pi` |
| trk-047 | 10.5 s | `Integrate[Sin[Tan[x]]/Tan[x], {x, 0, Pi/2}]` → `Pi (1 - 1/E)/2` |

Among the declines, mul-007 (15.6 s) and alg-061 (57 s) are also slow.

## Form quality of correct answers (lower priority)

22 correct answers have LeafCount > 2 × expected + 10. The worst are below. Each is numerically equal to the reference value to at least 25 digits.

- `Integrate[1/((x + a) (x + b)), {x, 0, Infinity}, Assumptions -> a > 0 && b > 0 && a != b]` returns `(Sqrt[-(-a + b)^(-2)]*Pi)/2 - (Sqrt[-(-a + b)^(-2)]*(-a + b)*Pi)/(2*(a - b)) - ArcTanh[(-a - b)/(a - b)]/(a - b) + ArcTanh[(-a - b)/(a - b)]/(-a + b)`. That is `Log[a/b]/(a - b)` in disguise: the Sqrt terms cancel, and they carry imaginary intermediates.
- `Integrate[ArcTan[x]/(1 + x), {x, 0, 1}]` returns a 185-leaf expression with complex exponentials, `Log[2 Cos[Pi/8]]` and `PolyLog[2, ...]` of complex arguments. The answer is `Pi Log[2]/8`.
- `ArcTan[x]^2` on [0, 1] returns 107 leaves with `E^(-I Pi/4)`. The answer is `Pi^2/16 - Catalan + Pi Log[2]/4`.
- **Unreduced Weierstrass answers.** The adversarial jump cases come back in that form, for example `Sqrt[2] Pi + ArcTan[Tan[5/2]/Sqrt[2]]/Sqrt[2] + ArcTan[(Tan[5/2] + Tan[5/2]^3)/Sqrt[2]]/Sqrt[2]` for `1/(1 + Cos[x]^2)` on [0, 5]. They are correct, which is the important part. Also `ArcTan[1/(2 Sqrt[2])]/Sqrt[2] + ArcTan[2 Sqrt[2]]/Sqrt[2]` for π/(2√2).
- **Ei and Ci left in complex-exponential form.** `Sin[x]/(x + 1)` on [0, ∞) returns `E^(±I)`, `ExpIntegralEi[-I]` and so on instead of `Cos[1] (Pi/2 - SinIntegral[1]) + Sin[1] CosIntegral[1]`. The PV cases `Sin[x]/(x - 1)` and `Cos[x]/(x - 1)` on [0, 2] come back wrapped in `Re[...]`.
- **Hypergeometric values not reduced.** `3F2(1/2, 1/2, 1/2; 3/2, 1; 1)` is `4 Catalan/π`.
- **Radicals and conditions not simplified.** Conditions on constants (`2 I > 0`) are not simplified, and nested radicals survive inside ConditionalExpressions: `1/(Sqrt[a^2 + b^2] Sqrt[1 + b^2/a^2])` is `a/(a^2 + b^2)` for a > 0.
- **Piecewise instead of Min, Abs or Sign.** For example, `Sin[a x] Sin[b x]/x^2` gives `Piecewise[{{b Pi/2, b^2/a^2 < 1}, ...}]` where `Pi Min[a, b]/2` would do.

The full table is `report.py results/run.jsonl --section form`.

## Side findings (outside Integrate)

These were found while verifying the corpus.
- **A PossibleZeroQ false negative.** It answers `False` (not merely "unknown") for an exact identity: `PossibleZeroQ[-3 (Zeta[4, 1/4] - Zeta[4, 3/4])/128 + 6 DirichletBeta[4]]` is False. The difference is 0, because β(4) = (ζ(4, 1/4) − ζ(4, 3/4))/256. This came from log-023 (`Log[x]^3/(1 + x^2)` on [0, 1]), whose answer is correct. Severity: medium. PossibleZeroQ is the project's verifier.
- **NIntegrate at `WorkingPrecision -> 40` returned silently inaccurate values:**
  - `(x - 1)/(x^3 - 1)` on [0, ∞), which has a removable singularity at 1: relative error 6.6e-6.
  - `FractionalPart[1/x]` on [0, 1]: 0.42278825 against 1 − γ = 0.42278434.
  - `AiryAi[x]` over (−∞, ∞): 3.2e84. With `Method -> "DoubleExponential"`, Ai on (−∞, 0] gave 3.6e190.
  - `Cos[x]/Sqrt[Abs[x]]` over ℝ: returned unevaluated.
  - `Method -> "PrincipalValue"` fails on infinite ranges. That is why the fourier PV records use [0, 2].
- **`$Assumptions`-free defaults are fine.** Every `Assumptions` record whose answer was CORRECT also passed the Assumptions-region samples, and no answer carried a condition that contradicted its assumptions.

## For the lead: what to double-check in the corpus

- **Reference values that only one oracle confirms.** 94 records are confirmed by NIntegrate alone (`WorkingPrecision -> 40`, at 1e-20) and 68 by mpmath alone. By family, the NIntegrate-only records are: algebraic 28, fourier 11, multiple 11, special 9, singular 9, parametric 7, piecewise 6, others 1 to 4. During authoring, an independent mpmath re-check (endpoint values set to 0) confirmed most algebraic ones to about 1e-28. Spot-check alg-011, alg-028 and alg-029 (that re-check reached only 1e-11 to 1e-19) and spf-090 (Ai on (−∞, 0], NIntegrate only).
- **The eight looser tolerances** (listed under "How the reference values were checked").
- **rat-105**, the PV of `x/(1 + x^2)` over ℝ (= 0), tests the symmetric-limit convention at infinity, not an interior pole. It is arguable whether `PrincipalValue -> True` should cover it.
- **div-043** (`Gamma[s, 0]`) is scored WRONG-DIVERGENCE. One could argue for UNEVAL-like leniency, because `Gamma[s, 0]` is infinite for s < 0 rather than a finite number. In the harness it is still a finite-looking closed form.
- **The adversarial and parametric families sample parameters at both signs without Assumptions.** A conditional answer whose condition excludes a sample is scored PARTIAL, not WRONG. This is deliberate: the value is right wherever it is claimed.
- **Duplicates across families** were removed with `spec.without()`. Each family file ends with a short list of what it defers to another family.
- **Source strings.** These are table entries (GR, DLMF), "derived" (the derivation is in the string) or "classical". A few GR numbers were cited from memory and are approximate. The values themselves were all checked numerically, but the GR numbers are not authoritative.
