# Trager over Q(params): audit and fixes

**Question.** Does `Integrate[f, x, Method -> "Trager"]` work as well on integrands with
symbolic parameters as on the same integrands with rational constants?

**After round 2 (sections 9 to 15).** Every parametric variant gets a verdict: 265 of 265. Every answer is verified, and no verdict that was decided before has changed. Two changes closed the last eight variants. Residue fields with parameters in their minimal polynomial now run in the native field kernels (section 10), and composita are reduced through the Kummer ring (section 11). `GenerateConditions -> True` now attaches a proven exceptional locus to an indefinite answer (section 13).

**After the fixes (sections 7 and 8).** 97% of the parametric variants get a verdict
(257 of 265, against 85% before), and every answer is verified by PossibleZeroQ. The 8
left undecided are composita, which need the general engine over Q(params), and three
timeouts.

**Short answer (v0.7066).** Mostly, but not seamlessly. 85% of the parametric variants
get a verdict (answer or certificate), against 100% of their rational baselines. No
parametric verdict was wrong at a random specialisation. The gaps are concentrated:
nested radicals with a parameter in a conic's leading coefficient, a too-strict
specialisation test, a PossibleZeroQ false negative on RootSums with complex sampled
coefficients, radicals of parameters, composita, and a slow tail.

- Harness: `tools/trager_param_audit.py`. One fresh process per variant, 60 s
  `TimeConstrained`, a process timeout and a 4 GB RSS watchdog.
- Corpus: `tests/data/trager_param_corpus.tsv`, 126 integrands.
- Raw records at v0.7066: `tests/data/trager_param_audit_v7066.json`.
- Re-run: `python3 tools/trager_param_audit.py [--filter RE] [--jobs 3]`. Use
  `--report-only` to regenerate the tables, and `--home DIR` to run against a frozen
  `src/internal` for before/after comparisons.

## 1. The corpus

The 126 integrands are taken from:
- the FriCAS Trager stress corpus (`tests/data/trager_stress_corpus.m`: binomial,
  third-kind, goursat, recip, even-substitution, chebyshev, torsion-heavy and
  rational-radicand families);
- the general-curve corpus (`tests/data/trager_general_corpus.m`: nested radicals and
  composita);
- the Trager documentation examples (the minimal-field, fast-ideal and v0.7065
  parameter witnesses);
- new derivative cases, `D[G, x]` for elementary `G` with parameters, which are
  elementary by construction;
- the coordinator's family (section 6).

In each integrand one or two numeric constants are replaced by `a` and `b` (in the
`s(c x - s)` family also `c`). The parameters sit in the radicand (R), in the
denominator outside the radical (D), in the numerator (N), or in several of these places.

Every integrand runs as:
- the all-symbolic variant;
- each parameter alone, with the others at their base values;
- the **baseline**, with every parameter at its rational base value. This is the
  source integrand.

That makes 265 parametric variants and 126 baselines.

Curve classes:

| class | meaning |
|---|---|
| sqrt-g0 | a square root of a quadratic, genus 0 |
| ratradicand | a radical of a rational function |
| sqrt-g1 | a square root of a cubic or quartic, genus 1 |
| sqrt-g2 | a square root of degree 5 or 6 |
| cbrt | cube roots |
| qrt | fourth roots |
| n5plus | degree 5 and 6 radicals and linear radicands |
| deriv | derivatives of elementary functions |
| sqrtparam | a radical of a parameter: `Sqrt[a]` as a constant |
| general | nested radicals and composita (two radicands) |

## 2. Outcomes at v0.7066

**Parametric variants by curve class**

| class | n | ELEM | NONELEM | DECLINE | TIMEOUT | CHECKFAIL | INTERNAL | median s |
|---|---|---|---|---|---|---|---|---|
| cbrt | 40 | 9 | 29 | 0 | 0 | 0 | 2 | 0.07 |
| deriv | 24 | 24 | 0 | 0 | 0 | 0 | 0 | 0.24 |
| general | 41 | 13 | 5 | 17 | 1 | 0 | 5 | 0.03 |
| n5plus | 13 | 5 | 6 | 0 | 2 | 0 | 0 | 0.32 |
| qrt | 38 | 8 | 25 | 0 | 0 | 5 | 0 | 0.60 |
| ratradicand | 18 | 17 | 0 | 0 | 1 | 0 | 0 | 0.83 |
| sqrt-g0 | 28 | 28 | 0 | 0 | 0 | 0 | 0 | 0.42 |
| sqrt-g1 | 40 | 18 | 22 | 0 | 0 | 0 | 0 | 0.39 |
| sqrt-g2 | 15 | 8 | 7 | 0 | 0 | 0 | 0 | 0.27 |
| sqrtparam | 8 | 0 | 2 | 6 | 0 | 0 | 0 | 0.00 |
| **total** | **265** | **130** | **96** | **23** | **4** | **5** | **7** | |

**The baselines** all get a verdict: 81 ELEM and 45 NONELEM, with no declines,
timeouts or errors.

**Parametric variants by parameter position**

| position | n | ELEM | NONELEM | DECLINE | TIMEOUT | CHECKFAIL | INTERNAL |
|---|---|---|---|---|---|---|---|
| R | 127 | 71 | 40 | 9 | 2 | 1 | 4 |
| D | 51 | 19 | 25 | 4 | 1 | 2 | 0 |
| N | 11 | 7 | 4 | 0 | 0 | 0 | 0 |
| R and D (2 params) | 40 | 17 | 21 | 0 | 0 | 2 | 0 |
| R only (2 params) | 12 | 6 | 1 | 4 | 0 | 0 | 1 |
| other combinations | 24 | 10 | 5 | 6 | 1 | 0 | 2 |

The numerator position is safe: it is linear in the parameters, so `paramLinearSplit`
applies (v0.7065). Failures concentrate where a parameter enters the radicand, and
especially a nested radicand.

**Parametric outcome against the baseline outcome**

| baseline \ parametric | ELEM | NONELEM | DECLINE | TIMEOUT | CHECKFAIL | INTERNAL |
|---|---|---|---|---|---|---|
| ELEM (81 integrands) | 130 | 7 | 16 | 1 | 5 | 7 |
| NONELEM (45) | 0 | 89 | 7 | 3 | 0 | 0 |

All 7 cases of "baseline ELEM, parametric NONELEM" are legitimate: the base value is a
special value. See section 4.

## 3. Failure modes, ranked by count

| # | mode | n | cases | cause |
|---|---|---|---|---|
| 1 | DECLINE "nested radicals" | 11 | nr-01..08 with `a` symbolic | Unnest's Euler step needs `Sqrt[lc]` of the inner conic; with `lc = a` there is none over Q(params) and no rational point |
| 2 | INTERNAL NoGoodParameterSpecialization | 7 | c3-09, nr-01/c, nr-03, nr-07/c, nr-08/c | `paramGoodSpecialization` compared factorisations (two quadratics over Q(params)) where the specialisation returns the squarefree part (one quartic), so no point was ever good |
| 3 | DECLINE "algebraic constant" | 6 | sp-01..04 | a radical of a parameter (`x - Sqrt[a]`), Trager:algebraic-constant |
| 4 | DECLINE "radical compositum" | 5 | gc-03..05 | two radicands with a parameter: the general engine does not take parameters |
| 5 | CHECKFAIL AntiderivativeCheckFailed | 5 | q4-01 (all 3), q4-11/ab, q4-11/b | a PossibleZeroQ false negative on a correct RootSum answer (section 5.1) |
| 6 | TIMEOUT (60 s) | 4 | n5-03/a, n5-03/ab, n5-11/a, gc-10/a | the log part over Q(a) for degree-6 radicals; a compositum |
| 7 | DECLINE "unnested answer not verified" | 1 | nr-07/b | the same false negative through Unnest |

## 4. Specialisation

For each answered or certified parametric variant (226), the audit runs two kinds of
points:
- 3 random rational parameter points with distinct values (678 points in all);
- up to 4 special points (360 in all). These are the rational roots of: the
  discriminants of the radicands, the resultant of the denominator with the
  radicand, the discriminant of the denominator, the radicand's extreme
  coefficients, the discriminants of the answer's RootSum polynomials, and the
  denominators of its coefficients.

At each point the generic result is checked against the specialised integrand: the
answer numerically (a diagnostic), and the verdict by Trager on `f(s)`.

- **Random points: 0 inconsistencies.** No generic answer was wrong or singular, and no
  generic certificate was contradicted by an elementary specialisation.
- **Special points: 148 failures of a generic result, all at legitimate degenerations.**
  - 67: the generic answer is singular. The coefficients have a pole, for example
    `ArcTanh[...]/Sqrt[4 + a]` at `a = -4`, or `Sqrt[a]` at `a = 0`.
  - 12: the generic answer is wrong. The radicand stops being squarefree, so
    `Sqrt[(x^2 - 1)^2] != x^2 - 1`, as in g1-09 at `a = -2` and n5-07 at `a = -2`. Or
    the radical becomes rational: `(x^3 + 0)^(1/3)`.
  - 64: a generic certificate where the specialised integrand is elementary. Almost all
    are at `a = 0`, where the radical degenerates and the genus drops.
  - 5: unclear. Overflow or no evaluable point.
- **Torsion specialisations.** The base value itself is special in 7 cases. The generic
  integrand is not elementary, but the rational one is, because a divisor becomes
  torsion at that value:
  - g1-04, `(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + a])` at `a = 1`;
  - g1-11, the Goursat example at `a = 71`;
  - g1-20 at `a = 4`;
  - q4-13 (all three variants) at `b = 4`, `a = 1`;
  - nr-04/c at `c^2 = a`.

  These are not discriminant values. They cannot be found from the integrand's data
  alone. A conditional answer would need the torsion locus: the parameter values where
  the residue divisor's order is finite. That is an algebraic subset, but computing it
  means the Jacobian's torsion over Q(params).

**Convention.** The generic answer and the generic certificate hold on a Zariski-dense
open set of parameter values. That is the convention of Integrate on parameters
everywhere else in Mathilda, and of the residue stage's Piecewise for one parameter. The
two kinds of failure differ:
- The first two kinds (singular or wrong answers) occur where the integrand itself
  degenerates (a radicand with a repeated or vanishing factor). A conditional answer
  `ConditionalExpression[F, disc != 0]` would make them explicit. All of them sit on
  the discriminant locus of the radicand, the denominator and the RootSum polynomials,
  which the audit computes in about 0.1 s.
- The certificate kind is more serious, but it is no different from a certificate
  over Q(x) read at a special point. "Not elementary over Q(a)-bar(x)" is a statement
  about the generic member of the family.

## 5. Timing against the rational baseline

219 pairs got the same verdict at both. The parametric run takes a median 1.9x the
baseline, with a long tail:

| case | baseline s | param s | ratio |
|---|---|---|---|
| n5-10/a `1/(x^2 ((x + 1)/(x - a))^(1/5))` | 0.16 | 27.3 | 168x |
| d-10/ab `D[Log[(x^2 + b) Sqrt[x^3 + a] + x^3 + 1], x]` | 0.14 | 7.0 | 49x |
| n5-09/a `((1 - x)/(a + x))^(1/4)` | 0.09 | 4.3 | 46x |
| n5-07 `x/(x - b) (x + a)^(-1/3)` | 0.04 | 0.6 | 14x |

The task's witness, `1/((x^4 + b)^2 (x^4 + a)^(1/4))` (q4-01/ab), took 30 s and ended
in CHECKFAIL. Within those 30 s, the final check took 1.9 s.

### 5.1 The PossibleZeroQ false negative (CHECKFAIL)

On the q4-01 answer, `D[F, x] - f` is 0 to 60 digits at real and complex points.
PossibleZeroQ answered False after 1.3 s.

The sampler draws complex parameter values, and the falsifying draw was
`b = 0.2806 - 7.7525 I`. At such a point the RootSum is expanded over `Root[p, k]` with
complex machine-real coefficients. The complex root path of `Root` numericalisation
(`nroots_root_complex`) expanded the polynomial body with Expand. Expand did the
coefficient arithmetic in doubles, so every root came out at 53 bits, however high the
rung.

The residual then sat at 2^-60 at 200 and at 500 bits. It is marked MPFR at full
precision, so it is not "pinned", and the plateau read as a non-zero value. The real
coefficient path had been fixed for exactly this (v0.6091: the exact dyadic value of a
machine real is taken before expanding). The complex path had not.

## 6. The `s (c x - s)` family

These cases came from the coordinator, with `s = Sqrt[a x^2 - b]`:

| id | integrand | baseline (a = b = c = 1) | v0.7066 |
|---|---|---|---|
| nr-01 | `Sqrt[b - a x^2 + c x s]` | ELEM, 0.4 s | DECLINE "nested radicals" |
| nr-04 | `s/(b - a x^2 + c x s)^(3/2)` | ELEM (c^2 = a is special) | DECLINE |
| nr-06 | `1/(b - a x^2 + c x s)^(3/2)` | ELEM, algebraic | DECLINE |
| nr-07 | `Sqrt[b - a x^2 + c x s]/(b + a x^2)^2` | ELEM, RootSum of degree 4 | DECLINE |
| nr-08 | `Sqrt[b - a x^2 + c x s]/(b - a x^2 - c x s)` | ELEM | DECLINE |

The route that declines is **Unnest's Euler step**, not the general curve or the
surface construction. The Euler parameter `w = s + alpha x` needs `alpha^2 = a`. With
`a` symbolic there is no root in Q(params), and the conic `s^2 = a x^2 - b` has no
rational point over Q(a, b). So `UnnestRadicals` fails, and Trager falls through to
canonicalForm's diagnosis, "nested radicals". With `a` numeric and `b`, `c` symbolic,
Unnest succeeds (nr-03). The image then hit failure mode 2.

## 7. Fixes (Phase 2), in order of impact

Each fix keeps the former route behind a switch, and a differential test compares the
two. The after-run is `tests/data/trager_param_audit.json`. It used a frozen
`src/internal` at the commit of fix 5, merged with main v0.7067.

| # | fix | switch | audit variants closed |
|---|---|---|---|
| 1 | **Root numericalisation, complex machine coefficients**: the exact dyadic body at MPFR precision (`src/root_numeric.c`), which removes the PossibleZeroQ false negative of section 5.1 | none (a numerics bug) | 5 CHECKFAIL becomes ELEM (q4-01 ×3, q4-11 ×2) |
| 2 | **Good specialisations compare the squarefree decomposition** (`paramSquarefreeProfile`, TorsionModP.m) | `tragerOption["SpecializationProfile"]` | 7 INTERNAL becomes ELEM (c3-09 ×2, nr-01/c, nr-03 ×2, nr-07/c, nr-08/c) |
| 3 | **The orbit log part's zero residual read at two specialisations** (`paramResidualZeroQ`, Pipeline.m). The answer is proved by the final exact check, with a rerun on the exact residual if that check fails. Certificates still come from the exact residual | `tragerOption["SpecializedResidual"]` | speed: q4-01 34 s to 6 s, n5-10 27 s to 7 s, c3-09/ab 14 s to 5 s; n5-11/a TIMEOUT becomes ELEM in 12 s |
| 4 | **Nested radicals: a parameter as kappa^2** when the Euler step needs its square root (`Unnest\`paramSquareUnnest`; Trager integrates the image over its own parameters) | `Unnest\`$ParameterSquares` | 11 DECLINE becomes ELEM/NONELEM (nr-01, 02, 04, 06, 07, 08) |
| 5 | **Radicals of parameters as new parameters**, `p = kappa^n` (`tragerParamRadicals`) | `tragerOption["ParamRadicals"]` | 6 DECLINE becomes NONELEM (sp-01..04), each under 0.3 s |

Fix 3 made the Trager stage of the Automatic cascade answer
`1/((x^4 + b)^2 (x^4 + a)^(1/4))` within its 10 s budget, where it used to run out. The
cascade then returned Trager's degree-4 RootSum (leaf 290) instead of GeneralisedGoursat's
ArcTan + ArcTanh (leaf 116, stage 17). So a sixth change landed: a Trager answer that keeps
a RootSum on a pseudo-elliptic integrand is offered to GeneralisedGoursat, and the answer
with fewer RootSums, then fewer leaves, is kept (`src/calculus/integrate.c`, as the nested
stage does with ParallelMixedTower's offer). Trager's own RootSum over Q(a, b) is written
out by the shared `RootSumPresent` pass only when its binomial's radical content is taken
out first. That is presentation work, left to its owner.

The remaining declines now name their limitation: "nested radicals over Q(parameters)" and
"radical compositum over Q(parameters)". Both say that the general-curve engine does not
take symbolic parameters.

### Before and after

| | v0.7066 | after |
|---|---|---|
| parametric variants decided (ELEM + NONELEM) | 226 / 265 (85%) | **257 / 265 (97%)** |
| ELEM / NONELEM | 130 / 96 | 153 / 104 |
| DECLINE / TIMEOUT / CHECKFAIL / INTERNAL | 23 / 4 / 5 / 7 | 5 / 3 / 0 / 0 |
| answers verified by PossibleZeroQ | 130 / 130 | 153 / 153 |
| random-point inconsistencies | 0 | 0 |
| total parametric time (s) | 517 | 437 |
| baselines decided | 126 / 126 | 126 / 126 |

**By class, after:**

| class | n | ELEM | NONELEM | DECLINE | TIMEOUT |
|---|---|---|---|---|---|
| cbrt | 40 | 11 | 29 | 0 | 0 |
| deriv | 24 | 24 | 0 | 0 | 0 |
| general | 41 | 28 | 7 | 5 | 1 |
| n5plus | 13 | 5 | 6 | 0 | 2 |
| qrt | 38 | 13 | 25 | 0 | 0 |
| ratradicand | 18 | 18 | 0 | 0 | 0 |
| sqrt-g0 | 28 | 28 | 0 | 0 | 0 |
| sqrt-g1 | 40 | 18 | 22 | 0 | 0 |
| sqrt-g2 | 15 | 8 | 7 | 0 | 0 |
| sqrtparam | 8 | 0 | 8 | 0 | 0 |

No variant that was decided before changed its verdict. 31 variants went from undecided
to decided. The median parametric/baseline time ratio is 2.1x, with a maximum of 55x. The
tail is now the nested family: nr-08/abc takes 9.9 s against 0.18 s at the baseline, and
nr-07/abc takes 17 s.

**Note on form.** Several rational baselines grew in LeafCount between the two runs:
- c3-13: 63 to 133;
- q4-01: 99 to 168;
- n5-11: 79 to 216, and 0.16 s to 1.4 s.

The cause is the v0.7067 presentation merge, not these fixes. A main-only snapshot
reproduces the same leaf counts.

### The `s (c x - s)` family, after

The fixture suite is `tests/test_trager_param_nested.c`.

| id | integrand | answer |
|---|---|---|
| nr-01 | `Sqrt[b - a x^2 + c x s]` | elementary, 4.3 s, leaf 1336; one parameter 1.8 to 2.7 s |
| nr-04 | `s/(...)^(3/2)` | not elementary (0.04 s); elementary exactly at `c^2 = a`, where the specialised integrand answers |
| nr-06 | `1/(...)^(3/2)` | algebraic (Hermite only, no Log, ArcTan or RootSum), 0.4 s, leaf 238 |
| nr-07 | `Sqrt[...]/(b + a x^2)^2` | elementary, 17 s, leaf 5181; with `a` alone 7.8 s |
| nr-08 | `Sqrt[...]/(b - a x^2 - c x s)` | elementary, 9.9 s, leaf 1672 |

The answers carry `Sqrt[a]`, the kappa of the Euler step. They are verified, but they are
large. The nested answers are presented only by the existing pass, so the RootSums of
nr-07 remain. Making them smaller is presentation work in the files owned by the other
agent.

## 8. What was still open after round 1

1. **General curves with parameters.** The five composita (gc-03..05) and nested radicals
   that Unnest cannot flatten need the general engine over Q(params): an integral basis over
   Q(params), or one that stays integral generically and is checked at the end.
2. **Degree-6 radicals over Q(a)** (n5-03 `(x^2 + b)/x (x^4 + a)^(1/6)`) still pass 60 s.
   The next profile target is the torsion over Q(a) of a curve of genus 3 or more.
3. **The minimal-field log part over Q(params)** is still skipped (`tragerParams === {}` in
   `tragerLogPart`). The orbit route over Q(params) already builds one Galois orbit at a
   time, and fix 3 makes its residual cheap. Factoring R(Z) over Q(params) and presenting
   quadratic and binomial factors with formal radicals of the parameters is the
   remaining step.
4. **Special parameter values.** The generic answers fail only on the discriminant locus
   (section 4). A `ConditionalExpression[F, disc != 0]` wrapper is the natural next step;
   the audit computes the locus cheaply. The torsion locus (g1-04 at `a = 1`) is a
   separate, harder question.

Round 2 (sections 9 to 15) takes these up in order.

## 9. Round 2: outcome

Both runs used the same harness and corpus (`--jobs 2` before, `--jobs 3` after, 60 s per
variant). The before run is v0.7070: the main binary with a frozen `src/internal` at
937106542. The after run is this branch. Raw records are in
`tests/data/trager_param_audit.json` (after) and `tests/data/trager_param_audit_v7070.json`
(before).

| | v0.7070 | round 2 |
|---|---|---|
| parametric variants decided (ELEM + NONELEM) | 257 / 265 (97%) | **265 / 265 (100%)** |
| ELEM / NONELEM | 153 / 104 | 156 / 109 |
| DECLINE / TIMEOUT / CHECKFAIL / INTERNAL | 5 / 3 / 0 / 0 | 0 / 0 / 0 / 0 |
| answers verified by PossibleZeroQ | 153 / 153 | 156 / 156 |
| random-point inconsistencies | 0 | 0 |
| total parametric time (s) | 399 (219 without the 3 timeouts) | 194 |
| median parametric / baseline time ratio | 1.9x (max 55x) | 1.6x (max 50x) |
| baselines decided | 126 / 126 | 126 / 126 |

**By class, after:**

| class | n | ELEM | NONELEM | DECLINE | TIMEOUT | median s |
|---|---|---|---|---|---|---|
| cbrt | 40 | 11 | 29 | 0 | 0 | 0.07 |
| deriv | 24 | 24 | 0 | 0 | 0 | 0.30 |
| general | 41 | 31 | 10 | 0 | 0 | 0.38 |
| n5plus | 13 | 5 | 8 | 0 | 0 | 0.19 |
| qrt | 38 | 13 | 25 | 0 | 0 | 0.36 |
| ratradicand | 18 | 18 | 0 | 0 | 0 | 0.34 |
| sqrt-g0 | 28 | 28 | 0 | 0 | 0 | 0.12 |
| sqrt-g1 | 40 | 18 | 22 | 0 | 0 | 0.15 |
| sqrt-g2 | 15 | 8 | 7 | 0 | 0 | 0.13 |
| sqrtparam | 8 | 0 | 8 | 0 | 0 | 0.08 |

**The eight variants that changed verdict.** None of them was decided before.

| variant | v0.7070 | round 2 | fix |
|---|---|---|---|
| gc-03/a `1/(Sqrt[x] + (x + a)^(1/3))` | DECLINE | NONELEM, 3.7 s | section 11 |
| gc-04/a, /b, /ab `1/(Sqrt[x + a] + Sqrt[x - b])` | DECLINE | ELEM, 0.11 to 0.16 s, leaf 37 to 44 | section 11 |
| gc-05/a `Sqrt[x]/(1 + (x + a)^(1/3))` | DECLINE | NONELEM, 0.18 s | section 11 |
| gc-10/a `(1 + x)^(1/3)/(Sqrt[x] + a)` | TIMEOUT | NONELEM, 0.76 s | section 11 |
| n5-03/a, /ab `(x^2 + b)/x (x^4 + a)^(1/6)` | TIMEOUT | NONELEM, 3.9 and 4.2 s | section 10 |

**No variant decided before changed its verdict.** All 257 keep their outcome, and all 126
baselines keep theirs.

**Time and form on the variants decided both times** (time > 0.5 s at v0.7070):
- Faster: c3-14/a 0.63 to 0.13 s; n5-03/b 7.8 to 2.9 s; nr-08/abc 8.9 to 4.6 s; the
  n5-07 family 0.58 to 0.18 s; and most of the qrt, cbrt and nested cases by 10% to 50%.
- The nested `s (c x - s)` answers, leaf count before and after:

  | variant | v0.7070 | round 2 |
  |---|---|---|
  | nr-07/abc | 5181 (16.0 s) | 1027 (10.7 s) |
  | nr-07/a | 1544 | 815 |
  | nr-07/c | 695 | 370 |
  | nr-08/abc | 1672 (8.9 s) | 744 (4.6 s) |
  | nr-01/abc | 1336 (5.1 s) | 749 (3.5 s) |
  | nr-03/bc | 531 | 228 |

  Two things shrank them: the native field arithmetic, which builds smaller generators, and
  the kappa back map (section 12).
- Slower: gc-06 `(Sqrt[x] + (x + a)^(1/3))/(x + b)`, 0.7 to 1.6 s, leaf 144 to 162. Its
  cube-root piece now writes the logand `(a + x)^(1/3) - (a - 2)/#^2` where the package
  route wrote `(a + x)^(1/3) - #`. The two are the same element of Q(a)[#]/(#^3 - a + 2):
  the generator the native gcd returns is a different associate, and the presentation does
  not reduce its content modulo the RootSum polynomial. q4-01/a 5.8 to 8.1 s, inside the
  noise of the other q4-01 variants (q4-01/ab 5.8 to 4.9 s, q4-01/b 4.4 to 3.4 s).

## 10. Residue fields whose minimal polynomial has parameters

### 10.1 Where the time went

The degree-6 radical `(x^2 + b)/x (x^4 + a)^(1/6)` (n5-03) timed out at 60 s with either
parameter symbolic. Its profile at 90 s:

| function | seconds | calls |
|---|---|---|
| `kc` (canonical form over the field) | 68.9 | 48 636 |
| `tragerOrbitLogTerms` | 44.2 | 2 |
| `kDivRem` | 28.0 | 755 |
| `fnInvertT` | 4.6 | 33 638 |

A single `kDivRem` took 11.6 s: a polynomial of degree 108 in the curve variable divided
by one of degree 18. Its field is the residue field of the orbit route,

  K = Q(a)[t]/(t^6 - a),

the field of the residue `a^(1/6)`. Over Q the same division goes to FLINT's polynomial
kernels (`FLINT`PolynomialQuotientRemainder` and the rest, `src/poly/flint_polymat.c`).
Over Q(params) they run on the `ffield` ring `Q(v_1, ..., v_r)[t]/(mu)` of
`src/poly/ffield/ff_fnx.c`.

That ring required `mu` to have rational coefficients, so it was `Q(theta)(v)`, an
extension of the constants. Most residue fields over Q(params) have a generator that
depends on the parameters, for example `t^6 - a`, or the cubic
`t^3 - t^2 + 4a t/(4 + 27a) - a^2/(4 + 27a)` of section 10.3. Every such field was
refused. The package then ran schoolbook division in its own arithmetic, one `Together`
per coefficient per step.

The second cost was the inverse modulo `mu`. `fnInvertT` inverted a denominator by
`PolynomialExtendedGCD` over Q(a), whose remainders are large rational functions. On
`x^(5/2)/(a^2 + 2a x + x^2 - x^3)` one inverse modulo the cubic took 10 s.

### 10.2 The ring k[t]/(mu) with mu over k = Q(p)

Let k = Q(p_1, ..., p_r) and let mu in k[t] be monic and irreducible of degree n >= 2.
Then K = k[t]/(mu) is a field of degree n over k. An element is the vector
(c_0, ..., c_(n-1)) of its coordinates in the basis 1, t, ..., t^(n-1). Each c_j is a
reduced fraction of polynomials in Z[p] (FLINT's `fmpz_mpoly_q`). Equality is
coordinatewise, so the representation is canonical. The operations:

- Addition and subtraction are coordinatewise.
- Multiplication forms the product of the two polynomials in t, of degree at most
  2n - 2, and reduces it from the top by t^k = -Sum_(j<n) mu_j t^(k - n + j). Every
  product mu_j c is taken in k.
- Inversion is Gaussian elimination over k on the n x n matrix of multiplication by the
  element.

This is the existing ring with the constants mu_j in k instead of Q. Only the reduction
step changes: it uses `fmpz_mpoly_q_mul` by mu_j instead of `fmpz_mpoly_q_mul_fmpq`.
Every FLINT `gr_poly` and `gr_mat` algorithm then runs over K unchanged: division with
remainder, gcd, extended gcd and Hermite forms. `ff_fnx_ctx_init_param` builds the
context, and `pm_field_init` uses it when `mu` cannot be read over Q.

**Soundness.** The kernel never returns a wrong value on a reducible mu. If mu is
reducible, K is not a field. Every FLINT algorithm divides only through the ring's
inversion, which runs Gaussian elimination on the multiplication matrix and reports
`GR_DOMAIN` on a singular matrix. A singular matrix means a zero divisor. The kernel call
then returns unevaluated, and the package's route runs. The caller guarantees that mu is
irreducible over k: the residue fields of the orbit route come from the irreducible
factors of R(Z) over k (`tragerFactorList`).

The modular algorithms need mu over Q: the certified multi-modular Hermite form, gcd and
extended gcd. They are reached only through `pm_elem_to_qt`, which now declines on a
parametric mu. So they are never entered over K, and the generic algorithms run instead.

A degree-1 mu (a rational root) gives the base field itself. The element reader treats a
one-dimensional ring as mu = t, so such a mu is declined and the package handles it.

Option: `tragerOption["NativeParamExtension"]`. False selects the package route, which is
the reference.

### 10.3 Inverses by the adjugate

**Lemma A.** Let mu in k[t] have degree n, and let d be in k[t]. Let M be the matrix of
multiplication by d on 1, t, ..., t^(n-1) modulo mu: column j is the coordinate vector of
d t^j mod mu. Let c = (C_11, C_12, ..., C_1n) be the first row of cofactors of M, which is
the first column of adj(M), and let c(t) = Sum_i c_i t^(i-1). Then

  d c(t) = det(M)  (mod mu).

*Proof.* M adj(M) = det(M) I, so M c = det(M) e_1. The left side is the coordinate vector
of d c(t) mod mu, and the right side is the coordinate vector of the constant det(M).
QED.

So 1/d = c(t)/det(M) whenever det(M) != 0. det(M) = 0 holds exactly when d is a zero
divisor modulo mu. The entries of c and det(M) are polynomials in the coordinates of d
and the coefficients of mu. The only division comes at the end, so the intermediate
fractions of the Euclidean algorithm over k never arise. `fnAdjugateInverse` uses this
for n <= 8 (`tragerOption["AdjugateInverseMaxDegree"]`). On the cubic of
`x^(5/2)/(a^2 + 2a x + x^2 - x^3)`, one inverse fell from 10 s to 0.01 s. Option:
`tragerOption["AdjugateInverse"]`.

### 10.4 A cost moved: the check after kappa -> p^(1/n)

The native kernels build different generators, and one answer form cost more to verify.
On `(x + a^(1/3))/((x^3 + a) Sqrt[x^2 + 1])` the integration over Q(kappa), a = kappa^3,
took 0.4 s. The PossibleZeroQ check after the back map then took 35 s, against 0.6 s on
the package route's form. That check is redundant, by this lemma.

**Lemma P.** Suppose D_x G(x, kappa) = f(x, kappa^n) holds identically in (x, kappa). Then
F(x, p) = G(x, p^(1/n)) satisfies D_x F = f(x, p) at the generic p.

*Proof.* The principal root maps a dense open set of p onto an open sector of kappa. The
identity holds on a dense subset of that sector, and so on all of it by continuity. Also
f(x, (p^(1/n))^n) = f(x, p). QED.

So the check runs under a CPU budget (`tragerOption["ParamRadicalsCheckBudget"]`, 5 s).
If the budget expires, the answer rests on the exact check over Q(kappa) and Lemma P. A
check that returns False is still a failure. The case now takes 6.5 s.

## 11. Composita over Q(params)

### 11.1 Why they declined

An integrand rational in x and several flat radicals is split by Kummer class
(`KummerSplit`, `src/internal/mixed/KummerRadicals.m`). The pieces are g M, with g
rational and M a monomial in the radicals, and each piece is integrated through one
radical. The split needs a denominator free of radicals. With a radical sum in the
denominator, as in `1/(Sqrt[x] + (x + a)^(1/3))`, it returned None.

Over Q the general-curve engine then takes the integrand as a function on one plane
curve. Its integral basis comes from the van Hoeij kernel, which works over Q or a
number field and takes no parameters. So over Q(params) the integrand declined.

### 11.2 Clearing the denominator in the Kummer ring

Let s_i = b_i^(1/q_i) for i = 1..m be the radicals, with b_i in k(x). Let

  A = k(x)[S_1, ..., S_m]/(S_i^(q_i) - b_i).

Write f = N(S)/D(S) with N, D in A. Take the last radical first. D is a polynomial of
degree < q_m in S_m over the ring A' of the other radicals. Apply Lemma A over A', with
mu = S_m^(q_m) - b_m. The first cofactor column c of the multiplication matrix of D gives
D c(S_m) = det, and det lies in A'. Repeat for S_(m-1), ..., S_1. This gives E in A with
D E in k(x). Then

  f = (N E)/(D E),

an identity of functions wherever both sides are defined. The principal values satisfy
the relations: (b^(1/q))^q = b, and (b^(1/q))^k = b^(k/q) for integer k. So the rewritten
integrand is the integrand itself. If a determinant is 0, D is a zero divisor of A (the
radicals are dependent there) and the step returns None. The function is
`KummerRationalize`.

### 11.3 Soundness of the piecewise verdicts

**Theorem K.** Let K = C(x)(s_1, ..., s_m) be a Kummer extension, with Galois group G
over C(x). Let f = Sum_M g_M M be the Kummer decomposition of f in K. Suppose M is alone
in its class: no other monomial of the decomposition has a quotient with M that lies in
C(x). If g_M M has no elementary integral over C(x)(M), then f has none.

*Proof.* G acts by s_i -> zeta_i s_i and commutes with d/dx. The monomials alone in their
class are eigenvectors for distinct characters chi of G. Let

  pi_chi = |G|^(-1) Sum_(sigma in G) chi(sigma)^(-1) sigma.

Then pi_chi(f) = g_M M. Suppose f has an elementary integral. By Liouville's theorem it
has the form f = v' + Sum_j c_j u_j'/u_j, with v and the u_j in K (constants adjoined) and
constants c_j. Apply pi_chi:

  g_M M = (pi_chi v)' + |G|^(-1) Sum_sigma Sum_j chi(sigma)^(-1) c_j sigma(u_j)'/sigma(u_j).

This is an elementary integral of g_M M over K. K is an algebraic extension of
C(x)(M). Apply Liouville's theorem again, to g_M M in C(x)(M): it has an elementary
integral over C(x)(M). That contradicts the hypothesis. QED.

The same argument holds with C replaced by the algebraic closure of Q(params). So a
certificate for one such piece, obtained over Q(params), is a certificate for f. An answer
is the sum of the piece answers, and each of them is verified (`KummerIntegrate`).

### 11.4 Order: the screen

A certificate needs only one piece, and that piece is often the cheapest. On
`1/(Sqrt[x] + (x + a)^(1/3))` the piece `x^(3/2) (x + a)^(2/3)/(a^2 + 2a x + x^2 - x^3)` is
certified in 0.03 s. Two pieces before it take seconds each, because their residues are
the roots of an irreducible cubic over Q(a).

So `tragerKummerRationalized` first runs every piece that is alone in its class, smallest
first, under a CPU budget (`tragerOption["KummerScreenBudget"]`, 3 s). By Theorem K, a
certificate there ends the integral. The screen never answers. If the budget expires, or
the piece is elementary, the decision passes to `KummerIntegrate`, which runs every piece
without a budget. So the screen changes the time but never the verdict.

The route runs over Q(params) only (`tragerOption["KummerRationalize"]`). Over Q the
general engine keeps the compositum.

| case | v0.7070 | now |
|---|---|---|
| gc-04 `1/(Sqrt[x + a] + Sqrt[x - b])` (a, b, ab) | DECLINE | ELEM, 0.11 to 0.16 s, leaf 37 to 44 |
| gc-03 `1/(Sqrt[x] + (x + a)^(1/3))` | DECLINE | NONELEM, 3.7 s (the base a = 0 is the special x^(1/6)) |
| gc-05 `Sqrt[x]/(1 + (x + a)^(1/3))` | DECLINE | NONELEM, 0.18 s |
| gc-10 `(1 + x)^(1/3)/(Sqrt[x] + a)` | TIMEOUT | NONELEM, 0.76 s |

## 12. The kappa back map

Two routes introduce kappa:
- Unnest's Euler step writes a parameter as a = kappa^2 (round 1, fix 4).
- Radicals of parameters become new parameters, p = kappa^n (fix 5).

Both map the answer back by kappa -> Sqrt[a] (or p^(1/n)). RootSum holds its arguments,
so a plain replacement left `(Sqrt[a])^2` and `(Sqrt[a])^4` unevaluated inside the
RootSum polynomial and its summand. nr-07 printed
`-c^4 + 16 c^2 (Sqrt[a])^2 - 64 (Sqrt[a])^4 + ...`. `Unnest`ReplaceThroughRootSums` now
rebuilds every RootSum from its replaced, evaluated parts. No kappa and no `(Sqrt[a])^k`
is left in an answer.

On nr-07/abc the leaf count falls from 1211 to 1027. At v0.7070 it was 5181, because the
answer also came through the slower package arithmetic of section 10.

## 13. Special parameter values: the convention

### 13.1 The convention

1. **Generic answers by default.** An antiderivative over Q(params) is returned as it is,
   with no condition. It holds at every parameter value off a proper Zariski-closed set,
   so in particular at every generic value. Indefinite integration follows this
   convention everywhere: an indefinite integral is never conditioned by default.
2. **`GenerateConditions -> True` gives the exceptional locus.** On an indefinite integral
   with symbolic parameters, `Integrate[f, x, GenerateConditions -> True]` returns
   `ConditionalExpression[F, c_1 != 0 && ... && c_m != 0]`. The c_i are the polynomials
   of `Trager`GenericConditions[f, F, x]`. Theorem C below proves that F is an
   antiderivative of f at every parameter value where none of them vanishes.
   - Outside the theorem's scope (nested radicals, or more than one radical of the
     parameters) the answer is returned unconditioned, as in item 1.
   - With no parameters the answer is returned as it is.
3. **Certificates are generic.** "Not elementary" over Q(params) is a statement about the
   generic member of the family. It can fail at special values where a divisor becomes
   torsion (section 13.4). These values are not computed.

### 13.2 The exceptional locus

The *atoms* of an expression are the subexpressions at which its value can be singular or
branched: the base of a negative or fractional power, and the argument of Log, ArcTan or
ArcTanh. Every flat radical b^(k/q) is named S_b^k with S_b^q = b. An atom h is then a
quotient N/D of polynomials in x, the parameters p and the names, reduced modulo the
relations. `GenericConditions` collects the following polynomials:

- (E1) For an atom free of x (`Sqrt[a]`, `1/(4 + a)`): N and D.
- (E2) For an atom depending on x: the content of N and of D, that is the gcd of their
  coefficients in x and the names.
- (E3) For a flat radicand b(x, p): the leading and trailing coefficients and the
  discriminant in x of its numerator and denominator. Also the resultants of distinct
  radicands, the resultant of the radical-free denominator of f with each radicand, and
  that denominator's discriminant and leading coefficient.
- (E4) For a RootSum[q, g] of F: the leading coefficient and the discriminant in Z of q.
  Also, for each atom h(Z, x) of the summand g, the resultant in Z of q with the leading
  coefficient in x of N and of D.

The locus E is the union of the zero sets of the irreducible factors that involve p. Each
factor is made primitive with a positive leading coefficient.

### 13.3 Theorem C

**Theorem C.** Let f(x, p) be an algebraic function with flat radicals. Let F(x, p) be an
expression built from x, p, flat radicals, Log, ArcTan, ArcTanh and RootSum, with at most
one radical c(p)^(1/n) of the parameters. Suppose D_x F = f holds at the generic point, for
every x where both sides are defined. Then for every s in C^r off E, D_x F(x, s) = f(x, s)
holds for every x off a nowhere dense set.

*Proof.* Fix s off E. We show that every atom of F and f, specialised at s, is a function
of x that is neither identically zero nor identically infinite, and that it is analytic in
(x, p) near (x0, s) for x0 off a nowhere dense set.

1. *The curves.* By (E3), each flat radicand b(x, s) has the same degree and distinct
   roots as b(x, p) at generic p. So b(x, s) is squarefree and non-constant, and
   y^q - b(x, s) is irreducible over C(x). Distinct radicands keep distinct roots and stay
   apart from the poles of f, so the radicals stay multiplicatively independent modulo
   powers.
2. *The atoms.* An atom depending on x is h = N/D in the named radicals, reduced modulo
   y^q = b. By step 1, a reduced polynomial is zero as a function on the curve only if all
   its coefficients vanish. By (E2) the content of N and of D is nonzero at s, so some
   coefficient survives. Hence N(x, s) and D(x, s) are nonzero functions with isolated
   zeros. An atom free of x is nonzero and finite at s by (E1).
3. *The RootSums.* By (E4), the roots Z_j(p) of q stay simple and finite near s, so they
   are analytic functions of p there. For every root, the leading coefficient in x of each
   atom of the summand is nonzero at s. So, as in step 2, the summand's atoms are nonzero
   functions of x at s.
4. *Continuity.* Let A be the set of points (x, p) at which every atom is analytic and
   nonzero, off the branch cuts of its radicals and logarithms. By steps 1 to 3, the slice
   A_s = {x : (x, s) in A} is the complement of a nowhere dense set. The function
   D_x F - f is analytic on A and vanishes at the generic points of A, which are dense in
   A. So it vanishes on all of A, and in particular on A_s.

   It remains to treat the one radical of the parameters, c(p)^(1/n). It is analytic at s
   when c(s) is nonzero (E1) and off its cut. On its cut, its principal value is the limit
   from Im c > 0. Since c is a non-constant polynomial, there is a path p(t) -> s with
   Im c(p(t)) > 0. Along that path every atom converges locally uniformly in x, so
   D_x F - f = 0 passes to the limit. QED.

The proof needs the hypothesis of a single radical of the parameters in the last step.
Take two radicals c_1(p)^(1/n_1) and c_2(p)^(1/n_2), both on their cuts at s. A path along
which both approach from above need not exist (for example c_2 = -c_1). So such answers
are left unconditioned.

Nested radicals are also left unconditioned. Their reduction is a tower, and the content
test of (E2) would need the tower's normal form.

### 13.4 Validation against the round-1 audit

The round-1 records hold every specialisation the audit made: 3 random and up to 4
special points per answer. For the 153 answers, `GenericConditions` was evaluated at each
of these points.

| | points |
|---|---|
| generic answer singular or wrong, point excluded by E | **80 of 80** |
| generic answer singular or wrong, point not excluded | **0** |
| generic answer held, point kept | 351 |
| generic answer held, point excluded (E is a superset) | 106 |
| answers outside the scope (nested radicals, several radicals of parameters) | 36 |

E is conservative. For `Log[x - Sqrt[a]]` the factor a comes from the radical of the
parameter, yet the answer still holds at a = 0. But E never misses a failure.

`GenerateConditions` conditions answers only. It does not cover round 1's certificate
kind: 64 points where a generic certificate meets an elementary specialisation, nearly
all at a = 0.

Nine integrands are elementary only at special values where the torsion order changes:
g1-04 at a = 1, the Goursat example at a = 71, q4-13 at b = 4 and a = 1, and others. The
locus there is the set of p at which a divisor of infinite order over Q(p)-bar becomes
torsion. For each N, torsion of order N is a closed condition, so the locus is a countable
union of proper subvarieties. In general it is not a finite union, and no finite list of
polynomials describes it. That is why certificates are stated generically.

## 14. The minimal-field log part over Q(params)

Over Q(params) the log part is already built one Galois orbit at a time:
- The residue polynomial R(Z) is factored over Q(params) (`tragerFactorList`).
- Each irreducible factor q gets its own field Q(params)[Z]/(q), and its orbit divisor is
  taken over that field.

Round 1's section 8.3 read the guard `tragerParams === {}` on the minimal-field block as a
skip. But over Q(params), when some factor has degree > 1, the Q-basis construction is not
taken first (`basisFirst = False`). The order is then the trace certificate followed by
the orbits, which is the order the minimal-field block sets over Q. So the two routes
coincide. The orbit route was unusable on degree-6 radicals because of its arithmetic
(section 10), and that arithmetic is now native.

Presentation: no quadratic RootSum survives in a parametric answer of the corpus. The
shared pass expands quadratic factors with one radical of their discriminant. Two kinds
remain:
- biquadratic (even quartic) RootSums over Q(params), such as
  `RootSum[1 + (1 - 4a) #^2 + a (1 - 4a)^2 #^4 &, ...]` for `1/((x^2 + x + a) Sqrt[x])`;
- binomial ones, as in q4-01.

Both belong to the shared RootSum presentation (`src/internal/algebraic/RootSumPresent.m`),
which is outside this work.

## 15. What is still open

1. **The general-curve engine over Q(params).** Every compositum and nested radical of the
   corpus is now decided, but two classes are reached only through other routes. Composita
   go through the Kummer ring (section 11), and nested radicals through Unnest (round 1). A
   compositum whose Kummer split has two monomials in one class, or a nested radical that
   Unnest cannot flatten, still declines with "the general-curve engine does not take
   symbolic parameters". Section 10 supplies what the engine's arithmetic needs: native
   arithmetic over residue fields of Q(params). The missing piece is the integral basis
   over Q(params). There are two sound designs:
   - a van Hoeij basis over Q(p), by the same ffield ring;
   - a basis computed at a good specialisation and lifted. An answer from such a basis is
     checked exactly at the end, as every answer is. A certificate must come from the
     parametric trace certificate at a good specialisation (`paramTraceCertificate`), never
     from one specialisation alone.
2. **Form.** gc-06's logand over a cube root is written with an unreduced inverse of the
   RootSum variable (section 9). Reducing logand coefficients modulo the RootSum polynomial
   belongs to the RootSum presentation. Even quartic and binomial RootSums over Q(params)
   (section 14) are also left to that pass.
3. **Exceptional loci beyond Theorem C.** Answers with nested radicals, or with two or more
   radicals of parameters, are returned unconditioned even under
   `GenerateConditions -> True`. The torsion locus of certificates (section 13.4) is not
   computable as a finite list.
4. **The slow tail.** d-10/ab `D[Log[(x^2 + b) Sqrt[x^3 + a] + x^3 + 1], x]` takes 8.3 s
   against 0.17 s at its baseline (50x). It is the largest ratio left, and it has not been
   profiled.
