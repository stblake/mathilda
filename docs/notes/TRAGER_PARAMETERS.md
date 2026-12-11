# Trager over Q(params): audit and fixes

**Question.** Does `Integrate[f, x, Method -> "Trager"]` work as well on integrands with
symbolic parameters as on the same integrands with rational constants?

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

## 8. What is still open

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
