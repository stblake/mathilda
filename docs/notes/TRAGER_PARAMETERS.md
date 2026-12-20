# Trager over Q(params): audit and fixes

**Question.** Does `Integrate[f, x, Method -> "Trager"]` work as well on integrands with
symbolic parameters as on the same integrands with rational constants?

**After round 6 (section 33).** Certificates with algebraic constants beside parameters
now hold on general curves too (Theorem GC', 33.2): `1/((x - b) Sqrt[Sqrt[2] + Sqrt[x^3 + 1]])`
and its cube-root and pole-at-infinity variants are certified at a good point over Q(theta).
The trace certificate runs over Q(constants) (Lemma T0, 33.3; 36.8 s -> 3.9 s on the b = 4
specialisation). Constants are put in canonical form before they become parameters (33.4),
which answers section 27.5's integrand. The 300 s timeout of 32.3 is a combination of the
integrand's own logarithms, answered in 0.01 s (33.5). Still open (33.6): `I` as the constant
on a general curve, a special locus that the canonical form still meets (this needs the engine
over Q(theta)(p)), and the constant factors of the record and the presentation over Q(params).

**After round 5 (sections 27 to 32).** Algebraic constants beside parameters are certified
at a good point (p0, theta) over the number field Q(theta) (Theorem GC, section 27): the
canonical `1/((x - b) Sqrt[x^3 + Sqrt[2]])` and its I, cube-root, Root and nested-radical
variants. The general engine's eliminations and residue resultant over Q(params) run in
FLINT or factor by factor, and mp-05/abc is decided in 6 s (section 28). Kauers' heuristic
runs on general curves over Q(params), with Trager's construction behind it (section 29);
Lemma R'' holds in every degree (section 30); compositum answers are the integrand's own
logarithm (section 31). 378 of 380 parametric variants are decided in the audit, and the two
timeouts it found were fixed by the bound of section 30. What remains is listed in 32.3.

**After round 4 (sections 21 to 26).** The feature matrix of section 21 adds 44 integrands
(102 parametric variants) for every cell without a fixture. 378 of 380 parametric variants
are decided, against 366 at v0.7078, and all 223 answers verify. The two left are
`1/((x - b) Sqrt[x^3 + Sqrt[2]])`, a certificate that cannot transfer to the constant's
value (section 25.1), and mp-05/abc, a three-parameter general curve whose Round 2 runs
over Q(a, b) in the language (section 23.6). No verdict decided before has changed. What
closed the gaps:
- Theorem T4: torsion on general curves at a good specialisation;
- the Kummer exponent reduction (Lemma K') and the rational Kummer piece;
- Lemma R'' (parametric residue minimal polynomials) and Lemma B (denested even quartics);
- the constants taken as parameters (Proposition CP) and products of parameters (Lemma M);
- Kauers' heuristic over Q(params);
- a budget finding: the pinned entry's limits are cooperative (section 23.1), which caused
  the 48 s of n5-11/a.

**After round 3 (sections 16 to 20).** The general-curve engine runs over Q(params). Its
integral basis is computed by Round 2, the idealiser iteration, which is exact and needs no
specialisation (section 16.3). The residue polynomial is proved from a specialisation
(Lemmas R and R'). Certificates in positive genus come from the trace functionals at a good
specialisation (Theorem G). The audit corpus gains eleven integrands of the two classes that
used to decline: 13 parametric variants, none decided before and all decided now. RootSum
bodies are reduced modulo their polynomial (section 17), and the 50x case d-10/ab is now 7x
its baseline (section 18). No verdict that was decided before has changed.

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
   - Radicals of the parameters are handled as in section 13.5: a parameter's own radicals
     through p = kappa^n, several remaining radicals when they are multiplicatively
     independent.
   - Outside the scope (a nested radical of x, dependent radicals of the parameters) the
     condition request cannot be honoured. The generic answer is returned with the message
     `Integrate::gencond`, never silently as if it held without conditions. (Until the
     unreleased fix after v0.7329 it was returned bare.)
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
- (E3) Let P be the set of the numerators and denominators of the flat radicands b(x, p)
  that depend on x, together with the radical-free denominator of f. For each element of P:
  its leading and trailing coefficients in x. Let beta_1, ..., beta_k be a *gcd-free base*
  of P over Q(p): polynomials in x, each squarefree and primitive in x, pairwise coprime,
  such that every element of P is a factor free of x times a product of powers of the
  beta_j. For each beta_j: its leading coefficient and its discriminant in x. For each pair
  beta_i, beta_j: their resultant in x.
- (E4) For a RootSum[q, g] of F: the leading coefficient and the discriminant in Z of q.
  Also, for each atom h(Z, x) of the summand g, the resultant in Z of q with the leading
  coefficient in x of N and of D.

The locus E is the union of the zero sets of the irreducible factors that involve p. Each
factor is made primitive with a positive leading coefficient.

(E3) was first stated on the radicands themselves: the discriminant of each numerator and
denominator, and the resultants of distinct numerators. That form has two gaps, both
closed by the gcd-free base (M9, 2026-12-20):
- A radicand that is not squarefree, such as y^3 = (x - a)^2 (x - b), has discriminant
  identically 0. The 0 was dropped, and with it the collision a = b. On the base,
  (x - a) and (x - b) are two elements, and their resultant a - b is kept.
- Resultants of numerators alone miss radicands that differ only in their denominators.
  Sqrt[x/(x - a)] beside Sqrt[x/(x - b)] has numerator resultant Res(x, x) = 0, dropped,
  so a = b was never recorded. The base holds x, x - a and x - b, and gives a, b and
  a - b.

`Conditions.m` builds the base from the factors of the squarefree decompositions, then by gcd splitting
(`condGcdFreeBase`): a pair with a common factor g is replaced by its two cofactors and g,
until no pair has one.

### 13.3 Theorem C

**Theorem C.** Let f(x, p) be an algebraic function with flat radicals. Let F(x, p) be an
expression built from x, p, flat radicals, Log, ArcTan, ArcTanh and RootSum, with at most
one radical c(p)^(1/n) of the parameters. Suppose D_x F = f holds at the generic point, for
every x where both sides are defined. Let E be the locus of section 13.2, with (E3) taken
on a gcd-free base of the radicands' numerators and denominators and the radical-free
denominator of f. Then for every s in C^r off E, D_x F(x, s) = f(x, s) holds for every x
in the open dense set A_s defined in step 4 of the proof.

*Proof.* Fix s off E. We show that every atom of F and f, specialised at s, is a function
of x that is neither identically zero nor identically infinite, and that it is analytic in
(x, p) near (x0, s) for x0 off a nowhere dense set.

1. *The curves.* By (E3), each base element beta_j(x, s) has the degree of beta_j at
   generic p, is squarefree, and is coprime to every other beta_i(x, s). Every radicand is
   c(p) Prod beta_j^(e_j) with exponents e_j that do not depend on p, and c(s) != 0 by the
   leading coefficients. So every radicand b(x, s) keeps its squarefree profile: its
   roots, grouped by multiplicity, are the roots of the beta_j(x, s), with the generic
   multiplicities. Both facts the proof needs are read off that profile:
   - y^q - b(x, s) is irreducible over C(x) exactly when b is not a d-th power for a prime
     d | q (Capelli), that is when gcd(q, e_1, ..., e_k) = 1, as at generic p. The
     radicand need not be squarefree.
   - The Kummer group generated by the radicands modulo (C(x)^*)^q is given by their
     exponent vectors in the beta_j, modulo q. These are the same at s, so
     [C(x)(s_1, ..., s_m) : C(x)] = Prod q_i at s as at generic p: the radicals stay
     multiplicatively independent modulo powers. The poles of f are among the beta_j, so
     they stay apart from the branch points as well.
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

### 13.5 Radicals of the parameters

Chapter 15 of SI II found `Integrate[1/((x^2 + x + a) Sqrt[x]), x, Method -> "Trager",
GenerateConditions -> True]` returning the bare answer. Its presented form (the even quartic's
RootSum written out by Lemma B, section 24.2) holds three radicals of the parameter: `Sqrt[a]`,
and `Sqrt[1/(2 a^(3/2) - a)]` and `Sqrt[-1/(a + 2 a^(3/2))]`, nested over it. Both reasons for the
old scope applied: a nested radical, and more than one radical of the parameters.

Neither is essential. The proof of SI II Theorem `ch14:thm:locus` does not choose a path to s; it
shows that evaluation at s followed by ANY choice of roots is a ring homomorphism, which commutes
with D_x. That needs only that the radicals satisfy no relation besides their defining ones
(the degree hypothesis), and the radicals of the parameters can be treated the same way:

1. *A parameter's own radicals.* A parameter p with radicals p^(k/n) (n the least common
   denominator) is written p = kappa^n: p^(k/n) -> kappa^k, then p -> kappa^n. The principal
   p^(1/n) is one root of kappa^n = p, so the parameter field Q(p) becomes Q(kappa), rational
   again, and a radical nested over `Sqrt[a]` becomes flat: `Sqrt[1/(2 kappa^3 - kappa^2)]`.
2. *Independence.* The radicals t_j = c_j^(1/q_j) of the parameters that remain must satisfy
   [Q(p)(t_1, ..., t_r) : Q(p)] = Prod q_j. The valuations at the irreducible factors over Q of
   the c_j that involve the parameters give a lower bound for the degree over Qbar(p): the
   group generated by the exponent vectors (N/q_j) e_j modulo N = lcm q_j (a factor that splits
   over Qbar repeats its exponent, so the group is the same). When it has order Prod q_j the
   radicals are independent (`condIndependentQ`). In the example, over Q(kappa):
   c_1 = 1/(kappa^2 (2 kappa - 1)) and c_2 = -1/(kappa^2 (2 kappa + 1)) have vectors (0, 1, 0)
   and (0, 0, 1) on (kappa, 2 kappa - 1, 2 kappa + 1) modulo 2: independent. `Sqrt[c]` beside
   `Sqrt[1/c]`, or `Sqrt[a^2]`, are not, and stay out of scope (`Sqrt[c] Sqrt[1/c]` is -1 for
   c < 0).
3. *Norms.* An atom holding a radical t of the parameters is a polynomial P in t; its condition
   is the norm of P, the resultant in t with Den[c] t^q - Num[c], radical by radical. Nonzero at
   s, it makes P nonzero at every choice of the roots, the principal one included. An atom that
   depends on x and holds such a radical is read by one of its nonzero coefficients in x and
   the radicals of x, normed. The gcd of the coefficients is not enough there: coprime
   cofactors in two variables, a parameter and t, can vanish together.
   A condition in kappa is mapped back by the resultant with kappa^n - p, and p is kept.
4. With one radical of the parameters and no kappa step, Theorem C's path argument (section
   13.3) applies as before, and no independence is required.

The norm also repairs an old miss. An atom free of x that holds the one radical of the
parameters was read by its content in the radical's name, which is 1 for `Sqrt[a] - 1`:
`Log[x]/(Sqrt[a] - 1)` was conditioned on a alone, not a - 1. Its norm a - 1 is now kept.

The radical-free denominator of f in (E3) is the NORM of its denominator over the radicals:
f is written in the names (`condNamed`, every radical of x and of the parameters), and the
denominator D is normed name by name (`condNorm`, the resultant with Den[b] t^q - Num[b]). Its
zeros hold every pole of f on every sheet, which is what step 1 of the proof needs (the poles of
f are among the beta_j). It was first formed with every radical set to 1, a polynomial unrelated
to the poles. For `D[Log[x + Sqrt[a] + Sqrt[x^3 + 1]], x]` (SI II session ch14/kappa), with
a = kappa^2, that gave 1 + kappa + x: its resultant with x^3 + 1 is -kappa (kappa^2 + 3 kappa + 3),
whose norm a^2 - 3 a + 9 entered the locus with no reason, while the true pole polynomial
(kappa + x)^2 - x^3 - 1, whose resultant with x^3 + 1 is -(kappa - 1)^2 (kappa^2 + kappa + 1)^2,
was never seen: a^2 + a + 1 was missing. The answer is now conditioned on
`a != 0 && -1 + a != 0 && 1 + a + a^2 != 0 && 529 - 3780 a + 4446 a^2 - 2932 a^3 + 729 a^4 != 0`;
the quartic is the norm of the discriminant in x of the pole cubic (the pole stays simple).
The answer itself holds at all of these values (|D_x F - f| < 10^-23 at four complex points
each, at a = 1, at the two primitive cube roots of unity and at the roots of a^2 - 3 a + 9):
the locus is conservative, like the rest of it, but it is now the one Theorem C states.

On the example, `GenericConditions` gives {a, 4 a - 1}: the locus of the RootSum form, where the
quartic Z^4 + Z^2 + a degenerates (a = 1/4) or loses its constant term (a = 0). The generic
answer was checked numerically at a = 1, -2, 2, -1/3, 1/5, 3/16, I, -3 + I, 1/3, -1, 7 and
-7/4 (|D_x F - f| < 10^-40 at four complex points each). `1/(x^2 + Sqrt[a] x + 1)` (radicals
`Sqrt[a]` and `Sqrt[16 - 4 a]`) is now conditioned on a != 0 && a - 4 != 0.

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

Round 3 (sections 16 to 20) takes up items 1, 2 and 4. Item 3 stands.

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
## 16. Round 3: general plane curves over Q(params)

### 16.1 What declined, and where

Section 15 left two classes to the general-curve engine: a compositum whose Kummer split
leaves two monomials in one class, and a nested radical that Unnest cannot flatten. The
fixtures of this round (corpus ids gp-01 to gp-11) are of both kinds:

- nested radicals whose inner radical has genus 1, so that no rational change of variable
  flattens them: `1/Sqrt[a + Sqrt[x^3 + 1]]`, `D[Log[x + Sqrt[a + Sqrt[x^3 + 1]]], x]`,
  `1/((x - b) Sqrt[a + Sqrt[x^3 + 1]])`, `D[x^2 Sqrt[x + a Sqrt[x^3 + 1]], x]`;
- composita with two monomials in one Kummer class: `Sqrt[x] Sqrt[x^3 + a]` beside
  `Sqrt[x^4 + a x]`, `Sqrt[x - a] Sqrt[x^3 + 1]` beside `Sqrt[(x - a) (x^3 + 1)]`. Two such
  monomials differ by a locally constant sign, so the split cannot separate their pieces,
  and a non-elementary piece in such a class is no certificate (section 11.3).

All eleven declined at v0.7074 with "the general-curve engine does not take symbolic
parameters" (gp-06/b timed out). Their baselines (a = 2, b = 2) are all decided over Q.

Three things stopped the engine over Q(params), not one:

1. **The integral basis.** `generalCurveData` calls the van Hoeij kernel, which works over
   Q, GF(p) and number fields.
2. **The branch.** `curveFromRadicals` picks the irreducible factor of an eliminant that
   vanishes at the numerical value of the radicals at a sample point. With a symbolic
   parameter that value is not a number, so no factor was picked.
3. **The residue polynomial.** `generalResidueNorm` and `residueFromNorm` compute a
   determinant in (Z, x) and a resultant in x. Over Q(params) both carry the parameters,
   and on `D[Log[x + Sqrt[a + Sqrt[x^3 + 1]]], x]` they took 75 s and 42 s.

### 16.2 The choice between the two designs

Section 15 offered two designs for the basis:

- **(A)** an integral basis over Q(p), exactly;
- **(B)** a basis computed at a good specialisation and lifted, answers checked at the
  end, certificates only from the trace certificate at a specialisation.

The evidence decided for (A).

- **A lift is an interpolation.** A basis over Q from one point is not a basis over Q(p).
  The only canonical object to lift is the Hermite form of the integral closure as an
  F[z]-module, whose entries are polynomials in z with coefficients rational in every
  parameter. On the fixtures the denominators are factors of the discriminant over Q(p)
  (`a + z`, `a + z^2`), so a lift needs a multivariate rational reconstruction from many
  points, with no a-priori degree bound. The result is still unproven.
- **An unproven basis loses most certificates.** Design (B) has to give up every
  structural certificate of the engine: a pole of the Hermite remainder at infinity, a
  remainder with no residues, and the nonzero residual of a complete construction. All three
  presuppose the integral closure. Of the nine certified parametric variants of the
  fixtures, five are of these kinds (gp-01, gp-05, gp-08, gp-09, gp-11). Only gp-06 (three
  variants) and gp-07 need the trace argument.
- **(A) is cheap.** Round 2 (Trager's thesis, Ch. 2; the Pohst-Zassenhaus idealiser)
  needs only linear algebra over the residue fields k_q = Q(p)[t]/(q). Those are exactly
  the fields that round 2's native ffield ring supports (section 10). Van Hoeij's method
  would need Puiseux expansions over those fields, which the ring does not provide. On the
  nested quartic `(Y^2 - a)^2 - (z^3 + 1)` (after the shift) the basis takes seven Round 2
  steps and 1.2 s. The small fixtures take 0.01 s to 0.16 s.

So the basis is exact over Q(p), computed by Round 2 rather than by van Hoeij's
algorithm. Where a certificate needs torsion orders, which come from reductions modulo
primes and so are unavailable over Q(p), the trace certificate is read at a good
specialisation (section 16.6). That is the part of design (B) that is sound.

### 16.3 Round 2 over A = Q(p)[z]

Let k = Q(p), A = k[z], g in A[y] monic of degree n and separable, and L = k(z)[y]/(g).
An *order* is a subring O of L containing A[y] that is a free A-module of rank n. Its
discriminant is disc(O) = det(Tr(b_i b_j)) for a basis b. Write Obar for the integral
closure of A in L.

**Lemma 16.1 (index).** disc(O) = disc(Obar) [Obar : O]^2, the index taken as an ideal
of A. So if v_q(disc O) <= 1 for an irreducible q, then O is q-maximal.

*Proof.* The change of basis from Obar to O has determinant [Obar : O] up to a unit, and
the trace form transforms by its square. QED.

**Lemma 16.2 (the q-radical).** Let q in A be irreducible and J = {v in O : v^m in qO for
some m}, the radical of qO. Then J = {v in O : Tr(v u) in qA for every u in O}.

*Proof.* O/qO is a finite commutative algebra over the field kappa = A/(q), of
characteristic 0. For v, u in O, Tr_{L/k(z)}(v u) mod q is the trace of multiplication by
vbar ubar on O/qO, because O is free over A. If vbar is nilpotent, so is vbar ubar, and
its trace is 0. Conversely, let N be the nilradical. (O/qO)/N is a finite product of
finite field extensions of kappa, separable since the characteristic is 0, so its trace
form is nondegenerate. If Tr(vbar ubar) = 0 for every u, the image of vbar in (O/qO)/N
pairs to zero with everything, so it is 0, and vbar is in N. QED.

**Lemma 16.3 (the idealiser).** Let J be as above and O' = End(J) = {v in L : v J in J}.
Then O is contained in O', O' is contained in (1/q) O, and O' = (1/q) (qJ : J), where
(qJ : J) = {u in O : u J in qJ}.

*Proof.* J is an ideal of O, so O is in O'. Since qO is in J, q v is in vJ, which is in
J, which is in O. So v is in (1/q) O. Finally v = u/q with u in O satisfies vJ in J
exactly when uJ is in qJ. QED.

**Theorem 16.4 (Pohst-Zassenhaus).** O is q-maximal if and only if End(J) = O.

*Proof.* Cohen, *A Course in Computational Algebraic Number Theory*, Thm. 6.1.3. The proof
uses only that A is a principal ideal domain and A/(q) is perfect. If End(J) is larger
than O, it is an order (a ring, finitely generated over A), so O is not maximal at q.
Conversely, if O is not q-maximal, Obar contains an element v not in O with qv in O. The
proof there shows that some such v has vJ in J. QED.

**Algorithm (paramIntegralBasisData).**

1. Factor the numerator of disc_y(g) in Q[z, p]. By Gauss's lemma, its irreducible
   factors involving z are the primes of A dividing the discriminant.
2. Start from O = A[y]. For each prime q with v_q(disc g) >= 2, repeat:
   - If v_q(disc O) <= 1, stop (Lemma 16.1).
   - Otherwise reduce the trace matrix T = (Tr(b_i b_j)) modulo q, over
     k_q = Q(p)[t]/(q(t)). Its kernel, lifted to A, together with qO generates J
     (Lemma 16.2). Take the Hermite form.
   - Form the J-coordinates of b_i j_k. The kernel modulo q of the resulting n x n^2 system
     gives (qJ : J) (Lemma 16.3).
   - If (qJ : J) = qO, stop: O is q-maximal (Theorem 16.4). Otherwise replace O by
     (1/q)(qJ : J), in Hermite form, with its content removed.
3. Each replacement multiplies the index by a positive power of q, so the loop at q ends
   after at most v_q(disc g)/2 rounds.

The result is the integral closure, by construction, not by a specialisation. The power
sums s_m = Tr(y^m) come from Newton's identities on the coefficients of g, so
T = M S M^T/d^2. Here M is the basis matrix over the common denominator d and S is the
Hankel matrix of power sums.

`generalCurveData` returns this basis over Q(p) (`tragerOption["ParamIntegralBasis"]`,
src/internal/trager/ParamBasis.m). The rest of the record runs unchanged over Q(p):
normality at infinity, the inverse matrix, the multiplication tensor, the derivation and
the genus.

### 16.4 The branch over Q(params)

`curveFromRadicals` now reads the radicals at the sample point x0 = 37/17 together with a
fixed rational stand-in p0 for the parameters (`surfaceParamSample`). The curve is an
irreducible factor over Q[x, p] of an eliminant. The principal branch of the radicals is
analytic in (x, p) on an open set, and it lies on one factor there by the identity
theorem. Reading it at one point (x0, p0) of that set reads it on the whole set. As over
Q, the vanishing factor must be unique at the point, and the shape-position values must
agree with the radicals there. Otherwise the construction returns None.

### 16.5 The residue polynomial without the resultant

Over Q(p) both resultants of the residue computation carry a content in the parameters
that is most of their size. For radical curves this was also the 50x case of section 18.

**Lemma R (radical curves, `residueMinimalPolynomial`).** Let S(W) = Res_x(W E'^m - N^m G,
Bp). Let h = N^m G/E'^m in A = Q(p)[x]/(Bp), and let mu be its minimal polynomial. Let p0
be a point where Bp keeps its degree and stays squarefree and Res_x(E', Bp) does not
vanish. Let mu0 be the minimal polynomial of h(p0) in Q[x]/(Bp(p0)). If c in Q[W] is monic,
c = mu0, and c(h) = 0 in A, then c = mu, the squarefree part of S.

*Proof.* The roots of S are the values h(x_i) at the roots of Bp. A is reduced because Bp
is squarefree, so the squarefree part of S is mu. From c(h) = 0 we get mu | c. The
coefficients of mu are integral over the local ring of p0, since mu divides the
characteristic polynomial of multiplication by h, whose coefficients are defined at p0.
Also mu(p0)(h(p0)) = 0, so mu0 | mu(p0). Hence deg c = deg mu0 <= deg mu <= deg c. Both are
monic, so c = mu. QED.

The proof is the identity c(h) = 0, computed homogeneously as
Sum_k c_k (N^m G)^k (E'^m)^(d-k) = 0 modulo Bp. Two specialisations only screen out a
candidate whose coefficients depend on the parameters; such a candidate goes to the
resultant. Option: `tragerOption["ResidueBySpecialization"]`.

**Lemma R' (general curves, `generalResidueParam`).** Let S(Z) = Res_x(Norm(Z Dn' - G),
Dn) on a record whose basis is the integral closure O. Let p0 be a point where Dn keeps its
degree and stays squarefree, and let c be the monic squarefree part of S(p0). If c has
rational coefficients and c(h)^m = 0 in O/Dn O, with h = G (Dn')^(-1) mod Dn, then c is the
squarefree part of S.

*Proof.* S is, up to a nonzero factor, the characteristic polynomial of multiplication by
h on O/Dn O. That is a Q(p)-algebra of dimension m deg Dn, whose eigenvalues are the
values of G/Dn' at the places over the roots of Dn. c(h) nilpotent means c vanishes at
every eigenvalue, so sqf(S) | c. A resultant specialises when the leading coefficient of
Dn does not vanish, and specialising can only merge roots, so
deg c = deg sqf(S(p0)) <= deg sqf(S). Hence c = sqf(S). The nilpotency index on a fibre
is at most its dimension m, which gives the test c(h)^m = 0. QED.

The coordinates are reduced modulo Dn: the basis is integral, so the structure constants
are polynomials. Dn' is inverted modulo Dn by one linear system over Q(p) (`kInvMod`,
section 18).

The determinant of `generalResidueNorm` is a characteristic polynomial. Over Q(p) it now
goes to the native kernel over Q(p)[x] (`tragerOption["ParamResidueNorm"]`), as it already
did over Q and number fields. On gp-03 the norm left the profile (it was 75 s of a run stopped at 90 s), and the residue polynomial by Lemma R' took 2.3 s where the resultant took 42.5 s.

### 16.6 Certificates over Q(params)

With the basis proved to be the integral closure, the structural certificates hold over
Q(p) exactly as over Q:

- a pole of the Hermite remainder at infinity;
- a remainder with no residues, which is a nonzero holomorphic differential;
- the nonzero residual of a complete construction.

The engine's torsion orders come from reductions modulo primes, which a parameter does not
allow. In positive genus the engine therefore first tries the trace certificate at a good
specialisation.

**Theorem G.** Let B be the record over Q(p) of positive genus, r dz the Hermite remainder
with squarefree denominator Dn, and R its residue polynomial. Let p0 be a point where:

- (G1) the record over Q of the specialised curve g(p0) has the genus of B and dimL1 = 1;
- (G2) Dn keeps its degree and stays squarefree;
- (G3) the residue polynomial of the specialised remainder r(p0) dz is R(p0), squarefree of
  full degree, and its irreducible factors over Q have the degrees of those of R over Q(p).

If the trace certificate over Q (`generalTraceCertificate`) shows a trace divisor
D_lambda0 of r(p0) dz to have infinite order, then the integral is not elementary over
Q(p).

*Proof.* Suppose the integral were elementary. By Liouville's theorem and Trager's residue
criterion, for every Q-linear functional lambda on the Q-span V of the residues of r dz,
the divisor D_lambda = Sum_P lambda(res_P) P is torsion, say N D_lambda = div(u). This
divisor is intrinsic to the differential, since Hermite reduction adds an exact
differential.

By (G3) the residues specialise bijectively: s : alpha -> alpha(p0). Every Q-linear
relation among the residues specialises, so s : V -> V0 is Q-linear. For the functional
lambda0 of the certificate, lambda = lambda0 o s is Q-linear on V.

By (G2) the roots of Dn stay distinct, and by (G3) distinct residues stay distinct. So
the places of D_lambda specialise to the places of D_lambda0 without collision, and the
closure of D_lambda in the family has special fibre D_lambda0.

By (G1) the generic and special fibres have the same geometric genus and the same degree
n over the z-line. An equigeneric family of reduced curves over a normal base has a
simultaneous normalisation (Teissier; Chiang-Hsieh and Lipman). So the smooth models form
a smooth proper family over a neighbourhood U of p0.

On a smooth proper family over the local ring of p0, the relative Picard functor is
separated. A line bundle O(N D_lambda) that is trivial on the generic fibre is trivial on
the special fibre: N D_lambda0 = div(u0). That contradicts the certificate. QED.

The certificate holds for every parameter value outside a countable union of proper
subvarieties (section 13.1, item 3). The specialised record is built over Q from scratch.
The remainder is carried as an expression in the power basis, specialised, and read on the
specialised record. Any failure at a point, a degenerate point the checks did not see,
only makes that point unusable. Option: `tragerOption["ParamGeneralTraceCertificate"]`.
The check runs before the orbit construction: on gp-06 the orbit ideals over
Q(p)[t]/(q) spent 58 s in one ideal power.

### 16.7 Results

The audit (`tools/trager_param_audit.py`, 60 s, 3 jobs) of the round-3 fixtures. The before
run is v0.7074, with the main binary and a frozen `src/internal`. The raw records are in
`tests/data/trager_param_audit_v7074.json` (before) and `tests/data/trager_param_audit.json`
(the final run of round 3).

| variant | integrand | v0.7074 | round 3 | s | leaf | baseline | baseline s |
|---|---|---|---|---|---|---|---|
| gp-01/a | `1/Sqrt[a + Sqrt[x^3 + 1]]` | DECLINE | NONELEM (pole at infinity) | 1.2 | | NONELEM | 0.05 |
| gp-02/a | `D[x Sqrt[a + Sqrt[x^3 + 1]], x]` | DECLINE | ELEM | 1.5 | 17 | ELEM | 0.08 |
| gp-03/a | `D[Log[x + Sqrt[a + Sqrt[x^3 + 1]]], x]` | DECLINE | ELEM | 15.7 | 18 | ELEM | 0.14 |
| gp-04/a | `D[x^2 Sqrt[x + a Sqrt[x^3 + 1]], x]` | DECLINE | ELEM | 3.7 | 21 | ELEM | 0.13 |
| gp-05/a | `1/(x^2 Sqrt[a + Sqrt[x^3 + 1]])` | DECLINE | NONELEM (pole at infinity) | 3.2 | | NONELEM | 0.07 |
| gp-06/a | `1/((x - 2) Sqrt[a + Sqrt[x^3 + 1]])` | DECLINE | NONELEM (Theorem G) | 2.3 | | NONELEM | 0.76 |
| gp-06/b | `1/((x - b) Sqrt[2 + Sqrt[x^3 + 1]])` | TIMEOUT | NONELEM (Theorem G) | 1.4 | | NONELEM | 0.76 |
| gp-06/ab | `1/((x - b) Sqrt[a + Sqrt[x^3 + 1]])` | DECLINE | NONELEM (Theorem G) | 5.2 | | NONELEM | 0.76 |
| gp-07/a | `1/((x - 2) Sqrt[x + a Sqrt[x^3 + 1]])` | DECLINE | NONELEM (Theorem G) | 4.6 | | NONELEM | 0.88 |
| gp-08/a | `Sqrt[(x^3 + a)/(x + 1)]/x + Sqrt[(x^3 + a) (x + 1)]/(x (x + 1))` | DECLINE | NONELEM (pole at infinity) | 0.11 | | NONELEM | 0.03 |
| gp-09/a | `1/(Sqrt[x] Sqrt[x^3 + a]) + 1/Sqrt[x^4 + a x]` | DECLINE | NONELEM (no residues) | 0.17 | | NONELEM | 0.03 |
| gp-10/a | `D[Sqrt[x - a] Sqrt[x^3 + 1] + Sqrt[(x - a) (x^3 + 1)], x]` | DECLINE | ELEM | 0.42 | 35 | ELEM | 0.11 |
| gp-11/a | `D[Log[1 + x + Sqrt[x + 1] Sqrt[x^3 + a]], x] + 1/Sqrt[(x + 1) (x^3 + a)]` | DECLINE | NONELEM (complete construction, nonzero residual) | 2.0 | | NONELEM | 0.06 |

All 13 variants are decided, against none at v0.7074, and each verdict matches its
baseline. The four answers verify by PossibleZeroQ, and none is wrong at a random
point. Four special points fail, all at legitimate degenerations: a = 0 for gp-07, gp-08
and gp-09, and a = 1 for gp-08, where (x^3 + 1)/(x + 1) is a polynomial.

The whole corpus, before and after (two runs of the round-3 code: `after`, on a quiet
machine, and `final`, the committed code, under the load of the test suite):

| | v0.7074 | round 3 (after) | round 3 (final) |
|---|---|---|---|
| parametric variants decided | 265 / 265 | 278 / 278 | 278 / 278 |
| ELEM / NONELEM | 156 / 109 | 160 / 118 | 160 / 118 |
| answers verified by PossibleZeroQ | 156 / 156 | 160 / 160 | 160 / 160 |
| random-point inconsistencies | 0 | 0 | 0 |
| verdict changes on the 265 decided before | | 0 | 0 |
| time of the 265 (s) | 252.4 | 251.0 | 287.4 |
| time of the 126 baselines (s) | 39.8 | 41.9 | 48.5 |
| median parametric/baseline ratio | 1.79x | 1.73x | 1.76x |
| largest ratios | gc-03/a 363x, d-10/ab 50x, n5-11/a 35x | gc-03/a 355x, n5-11/a 36x, q4-01/b 26x | gc-03/a 377x, n5-11/a 35x, q4-01/b 25x |

The baselines take 22% longer in the final run, and the only code changes that can touch
them are presentation steps that do not run without parameters, so that is load. In the
final run n5-11/a first passed the 60 s limit, at 50 s before. Run again alone it took
47.9 s, against 51.0 s for the v0.7074 code, and it stays ELEM. Its record was merged
from that rerun. gc-03/a is 377x only because its base value a = 0 is the special
`x^(1/6)` (section 11.4).

Changes in form on the variants decided both times:

- gc-06, section 17.1.
- nr-07: the biquadratic RootSums are written out (section 17.2). The answers are real
  and larger: a 815 -> 1404, b 208 -> 343, c 370 -> 793, abc 1027 -> 1784.
- q4-11/base: leaf 220 in one run and 227 in the other, from a time-bounded presentation
  step under load. Run alone, both revisions give 220 in 1.3 s.

## 17. RootSum bodies in lowest form

### 17.1 The gc-06 logand

A RootSum is a sum over the roots r of its polynomial q. So its body is an element of
K[r]/(q), K = Q(p)(x, radicals), and every coefficient rational in r has one
representative of degree < deg q. The native field arithmetic of round 2 returned a
different associate of gc-06's logand:

  RootSum[#^3 - a + 2 &, # Log[(a - 2 - (a + x)^(1/3) #^2)/(a - 2)] &].

Here #^2/(a - 2) = 1/#, so the logand is ((a + x)^(1/3) - #)/(-#^2/(a - 2)): the logand
`(a + x)^(1/3) - #` times a factor free of x.

`rootSumReduceBodies` (src/internal/trager/LogToArcTan.m, in `presentLogsPre`, before
`rootSumNormalize`) does three things for each family RootSum[q, c(#) Log[A(#)] &]:

1. It makes the numerator and denominator of A monic in x and the radicals. Each is divided
   by its lex-leading coefficient l(#). The family changes by the constant
   Sum_r c(r) Log[l_D(r)/l_N(r)].
2. It reduces every coefficient modulo q: the denominator is inverted by the extended gcd
   in # over Q(p), the numerator is multiplied by the inverse, and the remainder is taken.
   This is an identity at every root.
3. It reduces the outer coefficient c(#) in the same way.

A family is replaced only when it gets no larger, and `presentLogs` verifies the result
again. A denominator that is a zero divisor modulo q (q reducible) leaves the family as it
was. Option: `tragerOption["RootSumReduceBodies"]`.

| variant | v0.7074 | round 3 |
|---|---|---|
| gc-06/a `(Sqrt[x] + (x + a)^(1/3))/(x + 2)` | 0.93 s, leaf 132 | 0.30 s, leaf 137 |
| gc-06/b `(Sqrt[x] + (x + 1)^(1/3))/(x + b)` | 1.02 s, leaf 153 | 0.30 s, leaf 153 |
| gc-06/ab | 0.67 s, leaf 154 | 0.40 s, leaf 153 |
| gc-06/base | 0.33 s, leaf 92 | 0.33 s, leaf 92 |

(Times are from the quiet `after` run.) The round-2 audit had measured 1.6 s and leaf 162
for gc-06/a. The time now goes to the integration, not to the presentation: presentable
took 0.65 s on the unreduced logand and takes 0.09 s on `(a + x)^(1/3) - #`. The real form
of gc-06/a is an ArcTan plus an ArcTanh, 5 leaves larger than the Log form at v0.7074;
`(a + x)^(1/3)/(x + 2)` alone goes from 136 to 118 leaves.

Only families over Q(p) are reduced. Over Q, `rootSumNormalize` already makes the logands
primitive, and normalising twice changed the later explicit forms (q4-12/a: leaf 3418 to
4056 in a trial run).

### 17.2 Even quartics over Q(params)

`RootSumPresent` wrote out binomials and quadratics over Q(p), but not biquadratics
c4 z^4 + c2 z^2 + c0. For example `1/((x^2 + x + a) Sqrt[x])` gives
`RootSum[1 + (1 - 4a) #^2 + a (1 - 4a)^2 #^4 &, ...]`.

Write w = z^2. The roots are +-r_+ and +-r_-, with r_(+-)^2 = w_(+-) = (-c2 +- s)/(2 c4)
and s^2 = c2^2 - 4 c0 c4. Any choice of the square roots gives the same root set: s and -s
swap w_+ and w_-, and both signs of r are listed. So, as for a binomial, no sign of the
parameters is assumed. The three radicals are formal symbols during the presentation. The
outer two are radicals of expressions in s, so `reduceRadicals` reduces the outer symbols
first and `backSubstitute` substitutes until no formal symbol is left. Switch:
`RootSumPresent`$ParamBiquadratic`.

The answers are real and verified, but large: leaf 626 for `1/((x^2 + x + a) Sqrt[x])`,
against 72 for the RootSum. By the user's rule (2026-12-11) a verified real form beats a
RootSum whatever its size.

Binomial RootSums over Q(p) (q4-01, q4-11) were already written out by v0.7074. None is
left in the audit.

## 18. The 50x case: d-10/ab

`D[Log[(x^2 + b) Sqrt[x^3 + a] + x^3 + 1], x]` took 8.3 s in the round-2 audit, against
0.17 s at its baseline. Profile (tools/trager_profile.m, RSS watchdog, 7.9 s in all):

| stage | s | calls |
|---|---|---|
| residuePolynomial | 5.88 | 2 |
| tragerLogTerms (residueData, kExtGCD) | 1.79 | 3 |
| presentable | 0.39 | 1 |

**The root cause.** `residuePolynomial` computes S(W) = Res_x(W E'^2 - N^2 G, Bp) in
Q[W, x, a, b] (FLINT's multivariate resultant). S has leaf count 68789, and it is
c(a, b) (4W - 1)^7. Its content is c = Res_x(E'^2, Bp), a polynomial of degree 18 in b with
an irreducible factor of degree 9, and that content is almost all of S. The resultant took
2.4 s, and it was computed twice: `componentResiduePolynomial` and `componentResidues` ask
for the same remainder.

**The fixes.**

1. Lemma R (section 16.5): the minimal polynomial W - 1/4 is read at two specialisations
   and proved by one identity modulo Bp, in 0.05 s.
2. A memo per descent (`residuePolynomialMemo`, `residueDataMemo`).
3. Inverses modulo a polynomial over Q(p) by one linear system (`kInvMod`,
   `fnCoprimeInverse`, `tragerOption["ParamCoprimeInverse"]`). The extended Euclidean
   algorithm over Q(p) (gr_poly_xgcd over fmpz_mpoly_q) builds large intermediate
   fractions: N^(-1) modulo a degree-7 Bp took 0.39 s, and E'^2 modulo Bp took 54 s. The
   system M s = e_1, with M the multiplication matrix modulo the monic Bp, built by
   companion steps, is solved fraction-free by LinearSolve in 0.014 s. It is nonsingular
   when it is at one rational point, which avoids a symbolic determinant that took 76 s on
   a degree-14 modulus in gp-03.

| | v0.7074 | round 3 |
|---|---|---|
| d-10/ab, audit | 7.67 s (50x) | 1.02 s (after), 1.36 s (final, under load): 7-9x |
| d-10/ab, profile | 7.9 s | 1.33 s |
| residuePolynomial | 5.88 s, 2 calls | 0.05 s, 1 call |
| residueData (12 calls, 2 distinct residues) | 0.96 s | 0.64 s |
| answer | `Log[...]/2`, leaf 75 | the same |

`tragerOption["ResidueBySpecialization"] -> False` together with
`["ParamCoprimeInverse"] -> False` gives the same answer by the former route. The
differential is in tests/test_trager_param_round3.c.

What is left of the ratio is the size of the generators over Q(a, b): the inverse
N^(-1) mod A of `residueData` has large coefficients. Those are inherent to the answer's
data, not an artefact of the algorithm.

## 19. The FriCAS comparison

Round 2 ran no FriCAS comparison. Round 3 runs `tools/trager_fricas_stress.py` once, at
the end, on the committed code, over both corpora (4 jobs, 60 s per case and system). The
reports are not checked in: `tests/data/trager_stress_report.md` and
`trager_general_report.md` are left as they were.

**FriCAS answers.** An earlier run had found FriCAS erroring on every case.
`/opt/local/bin/fricas` (FriCAS 1.3.6) was checked first, by hand and through the tool on
three cases, and it answers. Its ERROR outcomes in the runs below are its own
"integrate: implementation incomplete (trace 0)" on particular integrands (ratrad-004
`x^3/(x - 2) (x^4 + 3)^(-3/5)`, and others), not a harness failure. The counts are the
same as in the last checked-in reports: 19 in the radical corpus, 11 in the general one.

| corpus | cases | AGREE-ELEM | AGREE-NONELEM | MATHILDA-ONLY | FRICAS-ONLY | DISAGREE | WRONG | NONELEM-UNCONFIRMED | TIMEOUT |
|---|---|---|---|---|---|---|---|---|---|
| radical (`trager_stress_corpus.m`), Trager | 378 | 180 | 132 | 3 | 0 | **0** | **0** | 63 | 0 |
| radical, TragerKauers | 378 | 125 | 109 | 1 | 55 | **0** | **0** | 13 | 2 |
| general (`--general`), Trager | 282 | 137 | 20 | 89 | 0 | **0** | **0** | 35 | 1 |

**Zero WRONG and zero DISAGREE on both corpora.**

Against the last checked-in reports:
- Radical corpus (2026-11-22): identical for Trager. For TragerKauers, TIMEOUT went from
  3 to 2 and NEITHER from 72 to 73. The FRICAS-ONLY count of TragerKauers, 55, is below
  the tool's BASELINE of 58, so the ratchet can be lowered.
- General corpus (2026-12-09): MATHILDA-ONLY 81 -> 89, FRICAS-ONLY 1 -> 0, TIMEOUT
  16 -> 1, NONELEM-UNCONFIRMED 28 -> 35. That report predates several main-line changes
  as well as this round, so the difference is not this round's alone.

The FriCAS timeouts (46 and 114 cases) and errors are FriCAS's own. A NONELEM-UNCONFIRMED
case is a Mathilda certificate where FriCAS gave no verdict; it is not a disagreement.

## 20. What is still open

1. **Torsion on general curves over Q(params) without a trace certificate.** When the
   trace functionals at a good point give no verdict and a residue divisor is not
   principal, the complete construction needs its torsion order. On general curves that
   order comes from reductions modulo primes (TorsionGeneral.m), which do not take
   parameters, so the integral declines. The fix is section E4.4d's theorem on the
   general record: the order N at a good specialisation, then one principality test of
   N D over Q(p). No fixture of the corpus reaches this case.
2. **Speed of the general engine over Q(params).** gp-03/a takes 15.7 s against 0.14 s
   at its baseline. 5 s of that is one native Hermite form over Q(p) of a residue
   divisor ideal, and most of the rest is the ideal arithmetic over Q(p)[t]/(q). The
   nested `Sqrt[1 - a b x^2 + x Sqrt[a b x^2 - 1]]`, which declined at v0.7074, is
   answered in 12 s with leaf 6800.
3. **Parametric residues.** Lemmas R and R' prove only a minimal polynomial with rational
   coefficients. A residue polynomial whose coefficients involve the parameters still
   goes through the resultant, with its content.
4. **The biquadratic real forms are large.** `1/((x^2 + x + a) Sqrt[x])` has leaf 626,
   against 72 for its RootSum. The nested radicals Sqrt[(-c2 +- s)/(2 c4)] are not
   denested. When c0/c4 is a square in Q(p), they denest as Sqrt[u] +- Sqrt[v].
5. **The slow tail.** n5-11/a `((2 x + 1)/(x + a))^(1/6)` takes 48-50 s, 35x its
   baseline and close to the audit's 60 s limit, and q4-01/b is 25x. Neither has been
   profiled in this round.
6. **Exceptional loci beyond Theorem C** (section 15, item 3) are unchanged. The general
   engine's answers with nested radicals over Q(p) (gp-02, gp-03, gp-04) are returned
   unconditioned under `GenerateConditions -> True`, as Unnest's are.

## 21. Round 4: the feature matrix

### 21.1 The question

Round 3 closed the gaps the corpus showed. Round 4 asks the converse question: which
features of Trager have a parametric case in the corpus at all? The matrix below crosses
Trager's features with parameter support. Every cell was run with parameters. Cells with
no fixture got a new family in `tests/data/trager_param_corpus.tsv`: 44 integrands, 102
parametric variants and 44 baselines.

| prefix | cell | integrands | variants |
|---|---|---|---|
| tq | torsion orders 3, 4 and 5 on radical and general curves, genus 1 and 2 | 10 | 22 |
| kc | Kummer composita with a parameter in both radicands | 7 | 21 |
| ac | algebraic constants with parameters: `Sqrt[a]`, `a^(1/3)`, `Sqrt[2]`, `I` | 10 | 16 |
| mp | three parameters | 5 | 20 |
| hg | genus >= 2 beyond square roots (cube and fourth roots) | 5 | 11 |
| rp | the real presentation of parametric answers (biquadratics) | 5 | 9 |
| ns | a nested radical whose parameters enter as a product | 1 | 3 |

The expected verdicts:
- For the `D[...]` families the integrand is elementary by construction.
- For the torsion families the expected verdict comes from the torsion order. The point
  P = (a, a b) of y^2 = x (x^2 + (b^2 - 2a) x + a^2) has order 4 for every a and b. The
  tangent at P is y = b x, and y^2 - b^2 x^2 = x (x - a)^2, so div(y - b x) = T + 2P - 3 inf
  with T = (0, 0) of order 2. Hence 4P = 4 inf, and tq-03, tq-04 and tq-10 are elementary
  for all a, b. In the same way (0, b) on y^2 = x^3 + (a x + b)^2 has order 3, since the
  line y = a x + b meets the curve only there (tq-01, tq-05). On the other hand
  (0, b) on y^2 = x^3 + a x^2 + b^2 satisfies 2P = -(-a, b). It is not torsion for generic
  a, so tq-02/a and tq-02/ab are not elementary, while the base value a = 0 gives order 3.
- For the rest, the expected verdict is the baseline's at its specialisation. A
  difference is accepted only at a special base value, shown as such.

### 21.2 The matrix before round 4

The before run uses the main binary of v0.7078 and its `src/internal`
(`--home`, 60 s, 4 jobs). Kauers' engine was audited for the first time, through the new
`--worker 'Integrate`TragerKauers'` option of the audit tool, without the specialisation
runs (`--no-spec`).

| feature | Trager with parameters at v0.7078 | gap found |
|---|---|---|
| simple radical, genus 0 / 1 / >= 2 | decided (all 278 old variants; hg, tq radical families) | hg-05/b timeout |
| torsion order > 2, radical curves | decided: tq-01, tq-03, tq-08, tq-09 (orders 3, 4, 5) | none: E4.4d already applies |
| torsion order > 2, general curves | **declined**: tq-04, tq-10 (Internal gfModParameter, shown as "the general-curve engine does not take symbolic parameters") | item 1 |
| Kummer composita | decided except kc-01/ab, kc-03/ab (timeouts); kc-01/a 24 s against 0.2 s | item 2 |
| unnestable nested radicals | decided; ns-01/ab 14.6 s, a 6800-leaf answer with a RootSum | item 2 |
| general curves | decided; mp-05/abc timeout (three parameters) | item 2 |
| `Sqrt[a]`, `a^(1/3)` in the integrand | decided (ac-01 to ac-04, ac-10) | none |
| `Sqrt[2]` or `I` with parameters | **declined** when the constant is inside a radicand or a logand: ac-05, ac-06 ("symbolic parameters together with Q(i) or radical constants") | section 25 |
| several parameters | decided except mp-05/abc | item 2 |
| parameters only in the radicand / only in the rational part | both decided; hg-05/b (rational part only) timed out, its `a` variant took 0.5 s | item 2 |
| real presentation | real everywhere; rp-01/a leaf 626, rp-02/ab 836 against 79 at the base | item 4 |
| `GenerateConditions` | unchanged since round 2 (Theorem C) | section 26 |
| Kauers' engine | **228 of 380 parametric variants INTERNAL**, 189 of them `kInvNotScalar` | section 25 |

## 22. Torsion on general curves over Q(params)

### 22.1 What declined

The Q-basis construction of the general engine (`generalBasisLogPart`) needs the order of
a residue divisor that is not principal. That order comes from reductions modulo two good
primes (TorsionGeneral.m, `generalGoodPrimes`). Over Q(params) the reduction meets the
parameter and throws `gfModParameter`. Round 3 left this case open (section 20, item 1),
since the trace certificate runs first and no fixture reached it. A torsion divisor
reaches it whenever the integral is elementary, because the trace certificate never
certifies an elementary integral. tq-04,
`D[Log[Sqrt[x] Sqrt[x^2 + (b^2 - 2 a) x + a^2] - b x], x]/2 - 1/(4 x)`, is such a case. Its
residue divisor P - inf has order 4 for all a and b (section 21.1), and it is written on
the compositum `Sqrt[x] Sqrt[...]`, whose two monomials in one Kummer class send it to the
general engine.

Radical curves have no such gap. Their construction already reads the order at a good
specialisation (E4.4d, TorsionModP.m, `paramTorsionOrderSpec`), and the matrix confirms it:
tq-03 (order 4), tq-01 (order 3) and tq-08 (order 5 in genus 2) are answered with
parameters, and tq-07/a and tq-09/ab are certified. Section 22.2 carries the same theorem
to general records.

### 22.2 Theorem T4

Let B be a general record over k = Q(p) of positive genus, whose basis is the integral
closure (Round 2, section 16.3). Let r dz be the Hermite remainder with squarefree
denominator Dn and residue polynomial R. Let K = k[t]/(mu) be the field of all residues
alpha_1, ..., alpha_s, with delta_i the divisor of the places with residue alpha_i, and let
D = Sum_i c_i delta_i (c_i in Z) be a Q-basis divisor. Call a point p0 good when:

- (G1), (G2), (G3) of Theorem G hold (section 16.6): the same genus and dimL1 = 1, Dn of
  the same degree and squarefree, the residue polynomial R(p0) with the factor degrees of R;
- (K) mu(p0) is irreducible over Q of degree deg mu, and the residues alpha_i(p0) are
  distinct and nonzero;
- (P) at the two primes used for the order, each reduced divisor delta_i has the degree of
  delta_i (the check of `generalModPData`).

Let D0 = Sum_i c_i delta_i(p0) on the record over Q at p0. Then:

1. If D is torsion of order N, then D0 is torsion of order exactly N.
2. If D0 has infinite order, so does D, and the integral is not elementary.
3. If the two-prime rule gives N0 as the only possible order of D0, then N0 is the only
   possible order of D. So D is torsion if and only if N0 D is principal over k.

*Proof.* By (G1) the curves of the family have the same geometric genus and the same degree
n over the z-line. As in Theorem G (Teissier; Chiang-Hsieh and Lipman), their smooth models
form a smooth proper family C -> U over a neighbourhood U of p0, and the relative Jacobian
J -> U is an abelian scheme.

By (G2), (G3) and (K), the places of delta_i specialise to those of delta_i(p0) without
collision. The places of delta_i lie over the roots of Dn, which stay distinct. Their
residue alpha_i specialises to alpha_i(p0) in Q[t]/(mu(p0)), a field by (K), and distinct
residues stay distinct. So the closure of D in C has special fibre D0. This is the
argument of Theorem G, applied to one Q-basis divisor instead of a trace divisor.

For every N the N-torsion J[N] is a finite étale group scheme over U, since the
characteristic is 0. So J[N](eta) -> J[N](p0) is injective (eta the generic point), and
the specialisation of a class of order N has order exactly N. This proves (1); (2) is its
contrapositive.

For (3): [T] Ch 6 Sec 3 and (P) give that if D0 is torsion, its order is N0. If D is
torsion, then by (1) D0 is torsion of the same order, so ord D = N0. Hence N0 D is
principal when D is torsion. Conversely, if N0 D = div(u), then D is torsion. QED.

`generalParamBasisTorsion` (GeneralPipeline.m) implements the theorem.
- It rebuilds, at the candidate points p0 (`paramSpecializationPoint`), the record over Q
  (`generalCurve`), the remainder from its power-basis expression (`elementFromExpr`), the
  residue field (`paramSpecializedField`) and the specialised residues.
- It checks (G1)-(G3) and (K) and runs `generalGoodPrimes`, `generalTorsionOrder` and
  `generalTorsionScreen` over Q at the point. `generalModPData` checks (P).
- A NonElementary at p0 is a certificate over k by (2).
- Otherwise `principalGenerator` of Ij^N0 over K decides. A generator gives the log term,
  which is verified with the whole answer as always, and no generator is a certificate
  by (3).
- A point that fails a condition, or on which any step fails, is skipped. When no point
  is good, the integral declines.

Option: `tragerOption["ParamGeneralTorsion"]`; False restores the former failure.

| tq-04 through the general engine | v0.7078 | Theorem T4 |
|---|---|---|
| tq-04/a | DECLINE (gfModParameter) | ELEM, 0.8 s, leaf 42 |
| tq-04/b | DECLINE | ELEM, 0.8 s, leaf 43 |
| tq-04/ab | DECLINE | ELEM, 2.5 s, leaf 50 |

These are the general engine's own times. Since the Kummer exponents are reduced
(section 23.2), the full pipeline sends tq-04 and tq-10 to one radical first. tq-04/a
takes 1.0 s that way. With `tragerOption["KummerReduceExponents"] -> False` it reaches
the general engine and Theorem T4, and takes 2.1 s. So T4 is the backstop for a general
curve whose monomials do not reduce. The unit test exercises it directly
(`tragerIntegrateGeneralSurface`).

## 23. Speed of the parametric routes

### 23.1 The pinned entry's budgets are cooperative

`Integrate`Trager` (the entry of `Method -> "Trager"`, and the audit's call) runs the
package in a region where the asynchronous interrupt of `TimeConstrained` is deferred
(`integrate_trager_common`, integrate.c). Its CPU budgets fire only at the evaluator's
cooperative checks. A single kernel call that does not poll runs to its end. Under
`Trager`TragerIntegrate`, which the profiler called, the same budgets interrupt. So the
round-3 profiles did not show where the audit's slow tail went.
`tools/trager_profile.m` now has `TRAGER_PROFILE_PINNED=1`, which profiles the pinned entry.

n5-11/a `((2 x + 1)/(x + a))^(1/6)`: 61 s pinned against 4.9 s unpinned. Of the 61 s,
55 s are one `Simplify` in `collectArg` (LogToArcTan.m), on a log argument in x, a and a
formal radical of the presentation. Its budget, `collectArgTime[]`, is 0.5 s. The
collected form `collectRadicalArg[a]` is an identity with or without the Simplify, so over
parameters (any symbol of the argument other than x) the Simplify is skipped. n5-11/a takes
1.3 s, and its answer is now real (leaf 319). Within the 60 s limit, the presentation had
run out of time and left a RootSum of leaf 118. q4-01/b goes from 25 s to 1.6 s.

### 23.2 Kummer exponents in [0, 1)

**Lemma K'.** Let s_b = b^(1/q) be the principal root, and n = k q + r with 0 <= r < q.
Then s_b^n = s_b^r b^k as functions.

*Proof.* s_b^n = exp(n Log(b)/q) and s_b^r b^k = exp(r Log(b)/q + k Log(b)) =
exp((r + k q) Log(b)/q). QED.

The Kummer split (KummerRadicals.m) had kept, as monomials of one class, products that
differ by a rational factor: `Sqrt[a + x]/(2 + x)^(2/3)` and `(2 + x)^(1/3)/Sqrt[a + x]`,
whose quotient is `(a + x)/(2 + x)`. A class with two monomials is not split (section
11.3), so `D[Sqrt[x + a] (x + b)^(1/3), x]` went to the general engine: Round 2 over Q(a)
on a degree-6 curve, 24 s for `a` and over 60 s for `ab`. With
`KummerRadicals`$ReduceExponents` the exponents are reduced to [0, q_b) and the integer
part becomes a rational cofactor (Lemma K'). The two monomials are then one, alone in its
class, and the piece goes through one radical: 0.05 s and 0.08 s. Trager sets the flag
over Q(params) only (`tragerOption["KummerReduceExponents"]`). Over Q, and in
ParallelMixedTower and Bronstein, the split is unchanged.

The Kummer split's rational piece (monomial 1) carries the parameters in its coefficients.
`canonicalForm` rejected it as "not algebraic over Q(x)": it tested rationality with
algebraic-number coefficients only. Over Q(params) it now accepts any coefficient of the
constant field (`rationalInXYQ`), and the rational integrator takes the piece. On
`D[Log[Sqrt[x - a] + Sqrt[x - b] + x], x]` every other piece had been answered; this one
failure sent the integral to the general engine, where an ideal over Q(a, b) never
finished. It now takes 3 s.

### 23.3 Round 2's kernels

`kNullSpaceRight` (ParamBasis.m) took 26 s of the 30 s of kc-01/a, on the n^2 x n systems
of the idealiser step over Q(params)[t]/(q).

1. `kRowEchelon` built the m x m transform T, which a kernel does not need. On a 36 x 6
   system T was six times the work of the reduction itself.
   `kRowEchelon[F, A, False]` skips it.
2. **Lemma P.** Let P be an integer matrix with n + 2 rows. Then ker A is contained in
   ker(P A). If every vector of a basis of ker(P A) satisfies A v = 0, then
   ker(P A) = ker A.

   *Proof.* The inclusion is clear. If every basis vector of ker(P A) lies in ker A, then
   ker(P A) is contained in ker A. QED.

   So the kernel is computed on P A, which has n + 2 rows, and checked on A. If the check
   fails, the elimination runs on A itself.

Together, kNullSpaceRight takes 5.1 s where it took 26 s. Since the Kummer reduction above,
kc-01 no longer reaches Round 2; the gain remains for the composita that do.

### 23.4 The trace certificate at the cheapest good point

Every good specialisation gives a proof (Theorem G; E4.4d for radical curves), but the cost
depends on the point. The good primes of the specialised curve vary with it. For
1/((x - b) (x^5 + 1)^(1/4)) the certificate takes 15 s at b = 8/5 (primes 53 and 59),
14 s at b = 5/6, and 0.35 s at b = 3 (primes 3 and 19). The first candidate was 8/5. Both
certificates (`paramTraceCertificate`, Pipeline.m, and `generalParamTraceCertificate`)
now collect up to `tragerOption["TraceSpecializationPoints"]` (4) good points. They try
each under `tragerOption["TraceSpecializationBudget"]` (1.5 CPU s), and when every
budget runs out they run the first point without a budget, as before. A run that ends
without a verdict ends the certificate (no verdict), as before. hg-05/b goes from a
timeout to 2.1 s, gp-06/ab from 5.2 s to 3.6 s, and gp-07/a from 4.6 s to 2.6 s.

### 23.5 Parameters through one product

**Lemma M.** Let f(x; a, b, ...) = g(x; c, b, ...) with c = a b (or c = a/b) and g free of
b. Then f is elementary over Q(a, b, ...) if and only if g is elementary over Q(c, ...),
and the antiderivatives correspond by c -> a b.

*Proof.* Q(a, b) = Q(c, b), with b transcendental over Q(c). An antiderivative of g over
Q(c) is one of f. Conversely, an elementary antiderivative of f over (an algebraic closure
of) Q(c, b) involves b through finitely many constants. Specialising b at a value b0 where
all of them are defined gives an elementary antiderivative of g, since g does not involve
b. So a certificate for g is one for f. QED.

`tragerParamMonomial` (Pipeline.m) tests every ordered pair of parameters and both
substitutions, a -> c/b and a -> c b, as written. Times cancels b in (c/b) b x^2, and no
Together is applied, since Together can merge radicals across branches. The integral of g
is mapped back by c -> a b and verified. The point is Unnest's Euler step: it takes one
parameter of odd multiplicity as kappa^2 (round 1), never a product of two.
ns-01/ab `Sqrt[1 - a b x^2 + x Sqrt[a b x^2 - 1]]` (section 20, item 2) took 14.6 s and gave
a 6800-leaf answer with a biquadratic RootSum over Q(a, b). It now takes 1.8 s and gives
a real answer of leaf 779. Option: `tragerOption["ParamMonomial"]`.

### 23.6 What is left of the slow tail

Times measured alone; the audit's after run (section 26.1), under load, has n5-11/a 2.5 s,
hg-05/b 2.5 s, kc-03/ab 4.6 s, ns-01/ab 2.7 s and gp-03/a 23 s.

| variant | v0.7078 | round 4 | baseline | cause of what is left |
|---|---|---|---|---|
| n5-11/a | 47.9 s | 1.3 s | 1.4 s | |
| q4-01/b | 25 x | 1.6 s | | |
| kc-01/ab | TIMEOUT | 0.08 s | 0.2 s | |
| kc-03/ab | TIMEOUT | 3.1 s | 0.06 s | eight Kummer pieces, each verified |
| hg-05/b | TIMEOUT | 2.1 s | 1.2 s | |
| ns-01/ab | 14.6 s | 1.8 s | 0.23 s | Unnest over Q(kappa) |
| gp-03/a | 15.7 s | about 12 s alone | 0.14 s | see below |
| mp-05/abc | TIMEOUT | TIMEOUT | 0.5 s | see below |

gp-03/a `D[Log[x + Sqrt[a + Sqrt[x^3 + 1]]], x]` spends 12 s in `generalBasisLogPart`. Of
that, 9 s go to 44 Hermite forms of residue divisor ideals over Q(a)[z] (`hnfModDet`). The
residues are +-1, so the work is the ideal arithmetic over Q(a)[z] in a degree-4 record.
Over Q the same forms take milliseconds in FLINT's native kernels. mp-05/abc
1/((x - c) Sqrt[a + Sqrt[x^3 + b]]) stays in Round 2 over Q(a, b): `kc` takes 88 of its
100 s, 40 ms per call on trace matrices in a, b and z. Both are the same missing piece: the
general engine's linear algebra over Q(params)[t]/(q) is written in the language
(`kRowEchelon`, `hnf`), where over Q and number fields it runs in FLINT. The plan is the
FLINT `fmpz_mpoly_q` kernels of section 10 for the Hermite form and the row echelon over
k_q. That is C work in src/flint_*.c; this round changes no C.

## 24. Residues and RootSums over Q(params)

### 24.1 Lemma R''

Lemma R (section 16.5) proves a residue minimal polynomial with rational coefficients. A
candidate whose coefficients depend on the parameters went to the resultant
S(W) = Res_x(W E'^m - N^m G, Bp), with its content in the parameters.

**Lemma R''.** Let h = N^m G/E'^m in A = Q(p)[x]/(Bp), and let mu be its minimal
polynomial. Let d0 be the largest degree of mu0 = minpoly(h(p0)) over the good points p0
of Lemma R. Then deg mu >= d0. For d >= d0, let P_k = (N^m G)^k (E'^m)^(d - k) mod Bp
(k = 0, ..., d). If the linear system Sum_(k<d) c_k P_k = -P_d has a solution over Q(p),
then c = W^d + Sum c_k W^k is mu. If it has none, deg mu > d.

*Proof.* Lemma R gives mu0 | mu(p0), so deg mu >= deg mu0 at every good point. E'^m is a
unit of A, because E' is prime to the squarefree Bp. Dividing the system by (E'^m)^d gives
c(h) = 0, so mu | c, and deg c = d <= deg mu. Hence c = mu. If deg mu = d, mu itself
solves the system. So no solution means deg mu > d. QED.

`residueMinimalPolynomialParam` (Residues.m) runs d = d0, d0 + 1, ... and checks the
identity once more. The cost is a linear system over Q(p) of size deg Bp x d. It pays only
when mu is much smaller than the resultant. On a degree-7 mu over Q(a, b) the resultant
took 0.9 s and the systems 293 s; on degree 1 or 2 the systems are cheap and save the
content. So the route is bounded:
- d0 <= `tragerOption["ParamResidueMinimalPolynomialMaxDegree"]` (2) and d0 < deg Bp;
- anything else goes to the resultant, as before;
- `tragerOption["ParamResidueMinimalPolynomial"] -> False` restores the former route.

On the corpus the third-kind families take this route (g1-14/ab:
W^2 - (a + x^3)/(4 x^2) at x^2 = -b), with no change in time. Their resultants have no
large content.

The general engine keeps Lemma R' (rational coefficients) and otherwise the native
characteristic polynomial and the resultant. Its algebra O/Dn O is not reduced, so a
linear-system analogue would have to find the minimal polynomial of a nilpotent-perturbed
element, and the nilpotency test of Lemma R' does not bound its degree from below. No
fixture of the corpus is slow there.

### 24.2 Even quartics denested (Lemma B)

Round 3 wrote a biquadratic RootSum c4 z^4 + c2 z^2 + c0 over Q(p) with the roots +-r_+,
+-r_-, where r_(+-)^2 = (-c2 +- s)/(2 c4) and s^2 = c2^2 - 4 c0 c4 (section 17.2). The
answers were real but large.

**Lemma B.** Let q^2 = c0/c4, A^2 = h + 2q and B^2 = h - 2q with h = -c2/c4. Then for every
choice of the square roots, the four numbers +-(A + B)/2 and +-(A - B)/2 are the roots of
c4 z^4 + c2 z^2 + c0.

*Proof.* ((A + B)/2)^2 = (A^2 + B^2 + 2 A B)/4 = (h + A B)/2. Also (A B)^2 =
h^2 - 4 q^2 = (c2^2 - 4 c0 c4)/c4^2 = (s/c4)^2, so A B = +-s/c4 and
((A + B)/2)^2 = (-c2 +- s)/(2 c4), a root w of c4 w^2 + c2 w + c0. In the same way
((A - B)/2)^2 = (h - A B)/2 is the other root. The four numbers are +-r_+ and +-r_-. QED.

**Proposition D.** Let the quartic be irreducible over k = Q(p). Its roots can be written
with square roots of elements of k (radicals of depth 1) if and only if c0/c4 is a square
in k. Then Lemma B gives such a form.

*Proof.* If r_+ lies in k(Sqrt[d_1], ..., Sqrt[d_m]), then k(r_+) lies in a multiquadratic
extension, which is Galois with group of exponent 2. So k(r_+)/k is Galois with group V4,
of degree 4. An irreducible even quartic z^4 + (c2/c4) z^2 + c0/c4 has Galois group V4
exactly when c0/c4 is a square in k (Kappe and Warren). Conversely, with q in k, A and B
are square roots of elements of k. QED.

So in general (Galois group C4 or D4) depth 2 is unavoidable. The denested form takes the
inner radical to be Sqrt[c0/c4], whose radicand is a monomial ratio of the parameters,
instead of Sqrt[disc]. Three steps keep it small:
- q is written as U Sqrt[N D]/D, a radical of a polynomial (Sqrt[a]/a, not Sqrt[1/a]);
- each outer radicand is the smaller of h + c and (h^2 - 4 c0/c4)/(h - c), c = +-2q. The
  two are equal because (h + c)(h - c) = h^2 - 4 c0/c4, and the second cancels the
  factors the formal q hides:
  -1/(a (1 - 4a)) + 2/((1 - 4a) Sqrt[a]) = -1/(a (1 + 2 Sqrt[a]));
- the form is spelling 2 of `paramRoots`, beside the former spelling 1. Both are
  candidates, and the presentation keeps the smaller verified real form.

Switch: `RootSumPresent`Private`$ParamBiquadraticDenest`.

| integrand | round 3 (real) | round 4 (real) | RootSum |
|---|---|---|---|
| rp-01/a `1/((x^2 + x + a) Sqrt[x])` | 626 | 313 | 72 |
| rp-02/ab `1/((x^2 + b x + a) Sqrt[x])` | 836 | 345 | 91 |
| rp-03/ab, rp-05/a, nr-07/b | 214, 299, 343 | the same (spelling 1 is smaller) | |

The rest of rp-01's 313 leaves is the presentation, not the radicals: the outer
coefficient (A + B) is not cancelled against a denominator (A + B), and the ArcTanh
arguments 2 Sqrt[x]/(A (Sqrt[a] - 2a) + B (Sqrt[a] + 2a)) simplify only with branch
choices for A (Sqrt[a] - 2a). The classical form with k = Sqrt[2 Sqrt[a] - 1] has about
150 leaves.

## 25. Constants with parameters, and Kauers' engine

### 25.1 Radical constants and I with parameters

The engine runs over Q(params), or over a number field Q(theta), but not over
Q(theta)(params). TragerIntegrate declined the mix. `tragerConstantsAsParameters`
(Pipeline.m) takes each constant as a further parameter. Each atom theta = c^(1/q)
(c a positive rational) becomes s^k, where s is a fresh parameter, and I becomes a fresh
parameter in a + b I. Then g(x; p, s) with g|_(s = theta) = f is integrated over Q(p, s).

**Proposition CP.** If D_x G = g in Q(p, s)(x, y) and G is defined at s = theta, then
D_x G|_(s = theta) = f.

*Proof.* The identity is one of rational functions in s over Q(p)(x, y). Both sides are
defined at s = theta, so it specialises. QED.

The answer is checked by antiderivativeQ in any case. A certificate for generic s proves
nothing at s = theta. The set of values where a non-elementary family becomes elementary
is a countable union of proper subvarieties defined over Q-bar (Theorem C, section 13), and
theta may lie on one. So a NonElementary verdict on g is a decline for f, with that
reason. Option: `tragerOption["ConstantsAsParameters"]`.

- ac-06 `D[Log[x + b + Sqrt[x^4 + Sqrt[2] a]], x]`: declined -> ELEM (0.5 s, all three
  variants).
- `D[Log[x + I b + Sqrt[x^3 + 1 + I]], x]`, `1/((x^2 + b) Sqrt[x^2 + Sqrt[3]])` and
  `D[Log[x + 3^(1/3) a + (x^3 + 2^(1/3))^(1/3)], x]`: ELEM.
- ac-05/b `1/((x - b) Sqrt[x^3 + Sqrt[2]])`: still a decline, now with the precise reason.

**What the certificate direction needs.** This is a precise plan, not an impossibility.
Theorems G and T4 and Lemma E4.4 hold over any base field of characteristic 0. Their
proofs never use that the specialised field is Q. So a certificate at a good point p0 over
the number field Q(theta), which the engine already supports, transfers to Q(theta)(p).
What is missing is the generic side, which the good-point conditions compare against:
- the base field Q(theta)(p) as `fieldFn` with an extension (the field layer has it for
  residue fields);
- residue fields over it, a primitive element of the compositum over Q(p);
- the record over it.

ac-05's base and parametric verdicts agree (NONELEM at b = 2) and no wrong answer is
possible: the decline is the only cost.

### 25.2 Kauers' heuristic over Q(params)

The first Kauers audit found 189 of 380 parametric variants failing with the internal
error `kInvNotScalar`. `groebnerLex` (KauersLogTerms.m) called `GroebnerBasis[polys,
{x, Y, Z}]`, which takes the parameters as further variables of Q[x, Y, Z, params]: a
different ideal. On 1/((x - b) Sqrt[x^2 + 1]) the malformed call produced the polynomial
1 - 2 b^2 + b^4 = (b^2 - 1)^2, and the monic normalisation then divided by it. That polynomial
is an artefact of the malformed computation, not the elimination ideal: the residue ideal
(Y^2 - x^2 - 1, x - b, Y - Z E', (1 + b^2) Z^2 - 1), E = (x - b)(x^2 + 1), has the lex basis
{(1 + b^2) Z^2 - 1, Y - (1 + b^2) Z, x - b} in Q[b, x, Y, Z], and its elimination ideal in Q[b]
is 0, since a solution exists for every b with b^2 != -1. A correct instance of the pitfall is
the ideal of the wrong guess "residue 1", (Y^2 - x^2 - 1, x - b, Z Y - 1, Z - 1): the unit
ideal over Q(b), but {b^2, Z - 1, Y - 1, x - b} in Q[b, x, Y, Z], which eliminates to (b^2), a
condition on b (SI II, Section 14.7).

- Over Q(params) the basis is now computed with `CoefficientDomain -> RationalFunctions`,
  after the parametric denominators of the input are cleared (they are units).
- Each generator is made monic over Q(params).

The heuristic then ran, and the variants whose residue ideal is never principal spent the
whole budget on Groebner bases over Q(params) of growing powers. Kauers' heuristic
declines when it finds no power, so a cheap screen is sound for it:
`kauersSpecializedPower` searches the least principal power at a specialisation where every
generator keeps its degrees and the residue factor stays irreducible.
- No power there is a decline at once.
- A power k0 there skips the generic principality tests below k0.

The screen is a heuristic in the same sense as the method: a decline is never a wrong
answer, and every answer is verified by the exact residual. Option:
`tragerOption["KauersSpecializedScreen"]`.

## 26. Round 4: results

### 26.1 The parameter audit

The before run uses v0.7078: `tests/data/trager_param_audit_v7078.json` (the round-3
records of the 278 old variants) and `tests/data/trager_param_audit_v7078_round4_families.json`
(the new families, run with the v0.7078 code). The after run is
`tests/data/trager_param_audit.json`. Both use 60 s, 4 jobs and the specialisation runs.
The machine was shared with other sessions during the after run, and its baselines took
1.8x as long as round 3's (89.9 s against 50.8 s for the 126 old baselines). So absolute
times are inflated and only the ratios compare.

| | v0.7078 | round 4 |
|---|---|---|
| old parametric variants decided (278) | 278 | 278 |
| old ELEM / NONELEM | 160 / 118 | 160 / 118 |
| new parametric variants decided (102) | 88 (10 DECLINE, 4 TIMEOUT) | 100 (1 DECLINE, 1 TIMEOUT) |
| new ELEM / NONELEM | 52 / 36 | 63 / 37 |
| all answers verified by PossibleZeroQ | 212 / 212 | 223 / 223 |
| random-point inconsistencies (numeric and specialisation) | 0 | 0 |
| verdict changes on variants decided before | | 0 |
| median parametric/baseline ratio, old 278 | 1.86x | 1.88x |
| median ratio, new families | 2.07x | 2.03x |
| baselines decided (180) | 180 | 180 |

The verdict changes are all from a decline or a timeout to a decision: ac-06 (3 variants),
hg-05/b, kc-01/ab, kc-03/ab, tq-04 (3) and tq-10 (3). Each decision matches its baseline.
Of the special points found, none is wrong at a random point.

The changes in form (leaf, with real against RootSum) on variants decided both times:

| variant | v0.7078 | round 4 | |
|---|---|---|---|
| n5-11/a | 118, RootSum | 319, real | budget of section 23.1 |
| ns-01/ab | 6800, RootSum | 783, real | Lemma M |
| rp-03/b | 56, RootSum | 339, real | Lemma B |
| rp-01/a, rp-02/a | 626 | 313 | Lemma B |
| rp-02/ab, rp-02/b | 836, 598 | 345, 203 | Lemma B |
| n5-10/a | 1135 | 528 | |
| kc-03/a, b | 19 | 194 | the Kummer pieces instead of the general engine (section 23.2) |
| kc-06/a, b, ab | 21 | 94, 192, 210 | the same |
| n5-09/a | 79 | 101 | |

No parametric answer of the after run holds a RootSum; three did at v0.7078. kc-03 and kc-06
are the cost of the faster route: every piece of the Kummer split is answered and verified,
and the sum is real but not combined into the single logarithm that the general engine wrote
(kc-03/ab: timeout -> 4.6 s, leaf 222). Combining the pieces' logarithms over the Kummer
ring is a presentation step left open (26.4).

Variants still over 10x their baseline:
- the general-curve fixtures gp-01 to gp-05 and gp-11 (18-45x);
- kc-03 and kc-06 (24-48x);
- the nested radicals nr-01/abc, nr-06/abc, nr-07/a, nr-07/abc and nr-08/abc (13-25x);
- gp-03/a (128x: 23 s under load, 15.7 s in round 3).

Their cause is the one of section 23.6: linear algebra over Q(params)[t]/(q) in the language,
where over Q it runs in FLINT. The documented reason for each is the residue-divisor ideal
arithmetic (gp, nr) or the per-piece verification (kc).

### 26.2 Kauers' engine

`--worker 'Integrate`TragerKauers'`, without the specialisation runs, 3 jobs, 60 s. The
records are `tests/data/trager_param_audit_kauers_v7078.json` (before) and
`tests/data/trager_param_audit_kauers.json` (after).

| parametric variants (380) | v0.7078 | round 4 |
|---|---|---|
| ELEM (all verified) | 54 | 139 |
| NONELEM | 24 | 24 |
| DECLINE | 77 | 177 |
| INTERNAL | 189 | **0** |
| TIMEOUT / RSS | 35 / 1 | 40 / 0 |
| baselines ELEM / NONELEM / DECLINE / TIMEOUT / INTERNAL (180) | 82 / 14 / 79 / 3 / 2 | 82 / 14 / 81 / 3 / 0 |

Against the baseline:
- 137 variants are answered at a base that is answered;
- 20 are certified at a certified base;
- 4 are certified where the base is answered, at the special base values of Trager's audit;
- 2 are answered where Kauers declines at the base.

The declines are the heuristic's own, by kind:
- 139 have no principal power at a specialisation (the screen of section 25.2);
- 25 are composita and 8 nested radicals, where Kauers' general-curve log part
  (`generalKauersLogPart`) does not run over Q(params);
- 5 have constants with parameters whose generic integral is not decided.

The general-curve Kauers part over Q(params) is the remaining Kauers gap. It is the
heuristic's Groebner construction on the general record, and with the coefficient domain of
section 25.2 it needs no new mathematics.

### 26.3 The FriCAS comparison

`tools/trager_fricas_stress.py`, both corpora, 4 jobs, 60 s, on the committed code. The
reports are written to the scratch area; the checked-in reports are not changed.

| corpus | cases | AGREE-ELEM | AGREE-NONELEM | MATHILDA-ONLY | FRICAS-ONLY | DISAGREE | WRONG | NONELEM-UNCONFIRMED | NEITHER | TIMEOUT |
|---|---|---|---|---|---|---|---|---|---|---|
| radical, Trager, round 3 | 378 | 180 | 132 | 3 | 0 | 0 | 0 | 63 | 0 | 0 |
| radical, Trager, round 4 | 378 | 180 | 132 | 3 | 0 | **0** | **0** | 63 | 0 | 0 |
| radical, TragerKauers, round 3 | 378 | 125 | 109 | 1 | 55 | 0 | 0 | 13 | 73 | 2 |
| radical, TragerKauers, round 4 | 378 | 125 | 109 | 1 | 55 | **0** | **0** | 13 | 68 | 7 |
| general, Trager, round 3 | 282 | 137 | 20 | 89 | 0 | 0 | 0 | 35 | 0 | 1 |
| general, Trager, round 4 | 282 | 133 | 20 | 92 | 0 | **0** | **0** | 35 | 0 | 2 |

**Zero WRONG and zero DISAGREE on both corpora.** Both corpora are over Q, so round 4 changes
little there. The only changes that reach Q are the Simplify condition of section 23.1, now
skipped over the presentation's formal radicals, and the shared Kummer flag, which is off
over Q.

The differences come from the load:
- FriCAS timed out on 118 general cases against 114, so four AGREE-ELEM became
  MATHILDA-ONLY;
- the second Mathilda general timeout, `1/((x^6 + 1) Sqrt[(x^6 + 1)^(1/3) - x^2])`, takes
  74 s with both the v0.7078 and the round-4 `src/internal` (rerun side by side), and was a
  timeout in the 2026-12-09 report as well;
- TragerKauers has seven timeouts: goursat-014 and -021, torsion-006, -007, -011 and -012,
  and random-010. Five more than round 3 moved from NEITHER to TIMEOUT, so the heuristic
  decides none of them either way.

### 26.4 What is still open

1. **The certificate direction for constants with parameters** (section 25.1).
   `1/((x - b) Sqrt[x^3 + Sqrt[2]])` declines. This is not an impossibility, and the plan
   is precise: a base field Q(theta)(p) as `fieldFn` with an extension, residue fields
   over it, then Theorem G and T4 read at a good point over the number field Q(theta).
   Their proofs hold over any field of characteristic 0.
2. **The general engine's linear algebra over Q(params)** (sections 23.6 and 26.1).
   mp-05/abc times out, and gp-03/a and the nested radicals are 13-128x their baselines.
   The cause is measured: Round 2's row echelon and the residue ideals' Hermite forms over
   Q(params)[t]/(q) run in the language, at 1-40 ms per field operation. The plan is the
   FLINT kernels of section 10 (fmpz_mpoly_q over k_q) for `kRowEchelon` and `hnf` over
   `fieldFn`. That is C work; this round changes no C.
3. **Kummer pieces combined.** The answers of kc-03 and kc-06 are sums of the pieces'
   logarithms (leaf about 200 against about 20). A presentation step can multiply the
   logands of equal coefficients in the Kummer ring and recognise the original logand.
4. **Lemma R'' in degree > 2** is slower than the resultant, so it is bounded (section
   24.1). A modular or evaluation-interpolation minimal polynomial would remove the bound.
5. **Exceptional loci** (section 20, item 6) are unchanged. The new routes (Lemma M,
   constants as parameters) return generic answers. Under `GenerateConditions -> True`
   they carry Theorem C's conditions only where the inner integration attached them.

### 26.5 The feature matrix after round 4

| feature | v0.7078 | round 4 |
|---|---|---|
| simple radical, genus 0 / 1 / >= 2 | decided; hg-05/b timeout | decided (hg-05/b 2.5 s) |
| torsion order > 2, radical curves | decided | decided |
| torsion order > 2, general curves | declined | decided (Theorem T4; Kummer route first) |
| Kummer composita | 2 timeouts, 24 s cases | decided, all under 5 s |
| unnestable nested radicals | decided; ns-01/ab RootSum, 14.6 s | decided, real, 2.7 s |
| general curves | decided except mp-05/abc | the same: mp-05/abc timeout (26.4, item 2) |
| `Sqrt[a]`, `a^(1/3)` | decided | decided |
| `Sqrt[2]`, `I` with parameters | 4 declines | answers decided; certificates decline (26.4, item 1) |
| several parameters | decided except mp-05/abc | the same |
| parameters only in the radicand / only in the rational part | decided; one timeout | decided |
| real presentation | real, large biquadratics; 3 RootSums | real everywhere; biquadratics halved |
| `GenerateConditions` | Theorem C | unchanged (26.4, item 5) |
| Kauers' engine | 228 of 380 INTERNAL, 54 answers | 0 INTERNAL, 139 answers, all verified; the general-curve part declines over Q(params) |

## 27. Round 5: algebraic constants beside parameters (Theorem GC)

### 27.1 The gap

Round 4 integrated f(x; p, theta), theta an algebraic constant, as g(x; p, s) over Q(p, s)
with f = g|_(s = theta) (Proposition CP, section 25.1). Answers specialise. A certificate
for generic s does not: theta may lie on the special locus of g. So
`1/((x - b) Sqrt[x^3 + Sqrt[2]])` declined although its specialisation b = 2 is certified
over Q(Sqrt[2]) at once.

### 27.2 Three points

Let eta be the generic point of Spec Q[p, s] (field Q(p, s), where the engine computes),
xi the generic point of Z = {s = theta} (field Q(theta)(p): the integral we are asked
about), and P0 = (p0, theta) with p0 rational (field K = Q(theta), where the number-field
engine runs). eta specialises to xi and xi to P0.

### 27.3 Theorem GC

Let c Y dz on Y^m = G be a component of g over Q(p, s) of positive genus, with shifted
record B, Hermite remainder r = (N/E) w1 dz, residue polynomial R and branch-free
denominator Bp. Call P0 good when, over K:
- (C1) every denominator of G, N, E is nonzero at P0; G(P0) has the degree and the
  squarefree profile of G, and the genus computed over K is that of B;
- (C2) E(P0) has the degree of E, and r(P0) is not zero;
- (C3) when R != 1: R(P0) has the degree of R, is squarefree, has no zero root; Bp(P0) has
  the degree of Bp, is squarefree and prime to G(P0) and E'(P0); the residue polynomial
  computed at P0 is R(P0) up to a unit. When R = 1, it is 1 at P0.

If at a good P0 the remainder r(P0) dz on the record over K (i) has a pole at infinity, and
so has r over Q(p, s), or (ii) has no residues, or (iii) has a residue divisor D_lambda0 of
infinite order, lambda0 a Q-linear functional on the span V0 of its residues, then the
integral of f is not elementary over the algebraic closure of Q(theta)(p).

*Proof.* Each condition of (C1)-(C3) is the non-vanishing at P0 of an element of Q[p, s]
(a leading coefficient, a discriminant, a resultant) or the equality at eta and at P0 of a
number that can only drop under specialisation (a degree, the multiplicities of a
squarefree decomposition). A function nonzero at P0 is nonzero at xi, which specialises to
P0; a degree equal at eta and at P0 is equal at xi, which lies between. So (C1)-(C3) hold
at xi, r(xi) = r|_(s = theta) is the Hermite remainder of the component of f on the
specialised record (the identity f = dA + r specialises, its denominators being nonzero at
xi), and its residues, the roots of R(xi), specialise bijectively to those of R(P0).

By (C1) the curves over the closure of xi near P0 have one genus and one degree over the
z-line. As in Theorem G (section 16.6) their smooth models form a smooth proper family over
a neighbourhood U of P0 in Z, and xi lies in U, since U is open and xi specialises to P0.
The local ring of Z at P0 is regular (Z is an affine space over K).
- (iii) lambda = lambda0 o s is Q-linear on the span V of the residues at xi: every
  Q-linear relation among them specialises. The places of D_lambda lie over the roots of
  Bp(xi), which stay distinct, and distinct residues stay distinct, so the closure of
  D_lambda has special fibre D_lambda0. If N D_lambda were principal, O(N D_lambda) would
  be trivial on the generic fibre of the family over Spec O_(Z, P0), hence on the special
  fibre, and N D_lambda0 would be principal. By Trager's residue criterion the integral at
  xi is not elementary.
- (ii) R = 1 at eta (its degree is 0 at P0 and at eta), so r(xi) has no residues; it is
  nonzero because it specialises to r(P0) != 0. A Hermite remainder without residues is a
  nonzero holomorphic differential, which has no elementary integral ([T] p.71).
- (i) G keeps its degree, so the places at infinity correspond, and the order of r at a
  place can only rise under specialisation: the pole of r(P0) is a pole of r(xi), and
  [T] Ch 4 Sec 3 Theorem 1 applies. QED.

A residual certificate at P0 (every divisor torsion, the remainder minus the logarithmic
part nonzero) is not taken: its transfer would need the log terms to specialise. Such a
point gives no verdict.

### 27.4 Implementation

`tragerConstantsAsParameters` (Pipeline.m), on a generic NonElementary, integrates g once
more with `tragerConstPoint` = {s -> theta, ...}. `integrateComponent` then calls
`constPointCertificate` (ConstPoint.m) after the Hermite reduction. It tries points
(p0 from `paramSpecializationPoint`, theta fixed), checks (C1)-(C3) with exact zero tests
of algebraic numbers (`constPointZeroQ`: Together, then RootReduce), and runs the
number-field construction at P0 with the constants declared (`constPointBlock`:
`tragerAlgConstants`, `tragerConstantI`, `tragerGeneralConstants` for Root objects and
nested radicals). Every NonElementary thrown inside `tragerLogTerms` at P0 is a Q-basis
coordinate divisor of infinite order, kind (iii). The first good point decides: a point
without a certificate, a decline or its budget (`tragerOption["ConstPointBudget"]`, 20 CPU s)
ends the search with no verdict.

The certificate is taken only on g, or on images whose verdict holds at s = theta as well
(`constPointImage`): Lemma M's c = a b (Q(theta)(a, b) = Q(theta)(c, b)), a parameter
written kappa^n (an algebraic extension of the constants does not change elementarity), an
x-free factor, and the single piece of a one-class Kummer split (an identity):
`1/((x - b) Sqrt[x] Sqrt[x^3 + Sqrt[2]])` is certified that way. Kummer
pieces of several classes, the coordinates of `paramLinearSplit` and unnested images are
decompositions over Q(p, s) whose classes may merge, or whose powers of s may collapse, at
s = theta: a certificate there is not taken.

Root objects and radicals of algebraic numbers are now taken as parameters as well
(`tragerOption["ConstantsAsParametersGeneral"]`), outermost first.

### 27.5 Soundness

`b/(x Sqrt[x^3 + (1/(Sqrt[2] - 1) - 1 - Sqrt[2]) x^2 + b^2])`: the coefficient of x^2 is
0, so (0, b) has order 3 on y^2 = x^3 + b^2 and the integral is elementary. For a generic s
in place of Sqrt[2] the coefficient is (2 - s^2)/(s - 1) and the point has infinite order.
The generic run says NONELEM; at every P0 = (b0, Sqrt[2]) the number-field construction
finds the divisor torsion, so no certificate is thrown and the integral declines.

### 27.6 What is left

- The general-curve engine has no analogue of the hook yet: the record over Q(theta) at
  the point (constNF[] as the base) and its Q-basis construction, accepting divisor
  certificates only. `1/((x - b) Sqrt[Sqrt[2] + Sqrt[x^3 + 1]])` declines.
- An integral elementary only because theta lies on the special locus (27.5) declines: an
  answer needs the computation over Q(theta)(p) itself (the base field
  `fieldFn[params, {t, mu, theta}]`, residue fields as composita over Q(p) by a primitive
  element, and the principality test of T4 there).

## 28. Round 5: the general engine's linear algebra in FLINT

### 28.1 Profile

mp-05/abc `1/((x - c) Sqrt[a + Sqrt[x^3 + b]])`, pinned, 150 s limit (`tools/trager_profile.m`,
`TRAGER_PROFILE_PINNED=1`): TIMEOUT. `generalBaseStage` 85.6 s, of which `kRowEchelon`
82.8 s over 12 calls (2662 `kc` calls, 30 ms each, over Q(a, b, c)[t]/(q)); then
`residueFromNorm` running for 65 s+ when the limit came.

### 28.2 `FLINT`FieldRowReduce`

The reduced row echelon form over the field K of `FLINT`PolynomialHermiteForm`'s options:
Q, GF(p), Q(theta), and Q(params)[t]/(mu) through the ffield ring (ff_fnx). The reduced form
is unique, so the transform-free `kRowEchelon` returns it as its own. With FLINT's default
`gr_mat_rref` (LU) the 12 calls took 13.2 s; with `gr_mat_rref_fflu` 1.5 s: over Q(params)
every division is a gcd of multivariate polynomials, and fraction-free elimination defers
them. Option `tragerOption["NativeRowReduce"]`.

### 28.3 Lemma F

**Lemma F.** Let Dn = c Prod_i D_i be squarefree, D_i irreducible in Q[params][x]. Then the
squarefree part of S = Res_x(nrm, Dn) in Q(params)[Z] is the lcm of the squarefree parts of
S_i = Res_x(nrm, D_i).

*Proof.* Res_x(nrm, Dn) = c^(deg nrm) Prod_i Res_x(nrm, D_i), and the squarefree part of a
product of polynomials over a field is the lcm of the squarefree parts of the factors. QED.

On mp-05/abc deg_x nrm = 16 and Dn has degree 5 with factors of degrees 1, 1 and 3: the
joint resultant ran past 160 s, the factor-wise ones and their squarefree parts take 0.5 s.
Option `tragerOption["ResidueNormByFactors"]`.

### 28.4 Results

| case | before | after |
|---|---|---|
| mp-05/abc | TIMEOUT (150 s) | NONELEM, 6 s (the basis 2.9 s) |
| gp-03/a | 16.6 s | 0.01 s (section 31) |
| C09 `D[Log[y + a x]]` on y^3 + a x y + x^3 + 1 | DECLINE integralBasis | ELEM, 0.8 s |

C09 was not a speed problem: `TragerIntegrateCurve` never declared the curve's parameter,
so van Hoeij's basis over Q met a symbol. It now declares the parameters of the curve and
the integrand as `TragerIntegrate` does.

Still slow: `2 D[Log[x + y]] + D[Log[y - x^2]]` with y = Sqrt[a + Sqrt[x^3 + 1]] (over
120 s): the general engine's Q-basis construction over Q(a) with two log terms; not profiled
in this round.

## 29. Round 5: Kauers' heuristic on general curves over Q(params)

`generalKauersLogPart` declined over anything but Q. It now runs over Q(params): the residue
resultant factor by factor (Lemma F), the least principal power read at a specialisation
(`kauersSpecializedPower`), the Groebner bases over the coefficient field (`groebnerLex`),
the candidate verified exactly. No new mathematics: the heuristic declines when it finds no
power, and every answer is verified.

The measured limit is the Groebner basis over Q(params): on `D[Log[x + y]]` over
(y^2 - a)^2 = x^3 + 1 the first basis did not finish in 100 s (the specialised screen found
k0 = 1 in 0.02 s). So over Q(params) the heuristic runs within `tragerOption["KauersBudget"]`
and Trager's construction takes the component when it declines or runs out
(`tragerOption["ParamGeneralKauersFallback"]`), as `kauersOrTragerLogPart` has done on
radical curves since v0.7088. Four elementary general curves over Q(a): TIMEOUT -> answered
in 4.5-7.7 s. A faster Groebner basis over Q(params) (a block order over Q[params] and
interreduction over Q(params)) would let the heuristic itself answer; it is the remaining
Kauers work.

## 30. Round 5: Lemma R'' in every degree

The proof of Lemma R'' (section 24.1) never uses d <= 2. The bound was the cost of
`LinearSolve` over Q(params). The system Sum_(k<d) c_k P_k = -P_d is now solved by the
reduced row echelon form of the augmented matrix (`residueParamSolve`, native through
`kRowEchelon`): the solution is the last column when the pivots are exactly 1..d, and none
exists otherwise (at the minimal d the columns 1, h, ..., h^(d-1) times the unit (E'^m)^d
are independent, so a solution is unique). The route runs to degree 12
(`tragerOption["ParamResidueNativeMaxDegree"]`, below deg Bp as before).

Above degree 2 the route is taken only when 2 d0 <= deg Bp: mu is then at most half the
resultant's degree, the resultant a power of mu times content, the case the route saves.
Without that bound the round-5 audit timed out on nr-08/abc: d0 = 3 of deg Bp = 4, a system
over Q(a, b, c) that took 45 s (the integral 37 s against 8.8 s with the route off). With
it, the old and new packages take the same time side by side (14.4 s and 14.35 s).

Above degree 2 the resultant is tried first under 1.5 CPU s: its squarefree part is the same
monic polynomial (Q(params)[x]/(Bp) is reduced), and on content-light cases it is faster
(degree 5: 0.04 s against 0.4 s). Only the time depends on the budget. Tests: an even h on
Bp = q(x^2) gives mu of degree deg q = 3, 4, 5 with parametric coefficients; each agrees
with the squarefree part of the resultant with the resultant given no time.

## 31. Round 5: compact Kummer answers

The answer of a compositum over Q(params) is the sum of its Kummer pieces' answers. For
f = c L'/L, L = x + Sqrt[x - a] + Sqrt[x - b], the piece of each class M is c/4 times the
logarithmic derivative of the partial norm of L, so the sum is
Sum_M (c/4) Log[N_M(L)] - (c/2) Log[N(L)] (kc-03: leaf 222; kc-06: 210). The integrand
itself names L, the radical factor of its denominator. `kummerOwnLogand` screens
f/(L'/L) for a rational constant at two numeric points and keeps c Log[L] when
`antiderivativeQ` proves it, before the pieces are integrated and once more on their sum.
Over Q(params) only.

| case | round 4 | round 5 |
|---|---|---|
| kc-03/ab | 4.1 s, leaf 222 | 0.5 s, leaf 21 |
| kc-06/ab | 4.5 s, leaf 210 | 0.01 s, leaf 21 |
| gp-03/a | 16.6 s, leaf 18 | 0.01 s, leaf 18 |


## 32. Round 5: results

### 32.1 The parameter audit

`tools/trager_param_audit.py`, the whole corpus (560 records: 380 parametric variants and 180
baselines), 60 s, 2 jobs, with the specialisation runs. The before record is round 4's
checked-in `tests/data/trager_param_audit.json` (v0.7080); the after run is the round-5
package before the Lemma R'' bound of section 30. The machine was shared with other sessions,
and the load moved during the run (the baselines of the gp, nr and tq families took 3-4
times their round-4 times, those of q4 half), so only verdicts and leaf counts compare.

| | round 4 | round 5 |
|---|---|---|
| parametric variants ELEM / NONELEM / DECLINE / TIMEOUT | 223 / 155 / 1 / 1 | 221 / 157 / 0 / 2 |
| answers verified by PossibleZeroQ | 223 / 223 | 221 / 221 |
| numeric check of the answers at random points | 0 failures | 0 failures |
| answers with a RootSum | 0 | 0 |
| baselines decided | 180 / 180 | 180 / 180 |

Verdict changes: ac-05/b DECLINE -> NONELEM (Theorem GC), mp-05/abc TIMEOUT -> NONELEM
(4.8 s, sections 28.2-28.3), and nr-07/abc, nr-08/abc ELEM -> TIMEOUT. The last two were the
unbounded Lemma R'' (section 30); with the bound both answer again with their round-4 answers
(leaf 1784 and 744), in the time of the round-4 package run beside them. No verdict became
wrong, and no decided verdict changed between ELEM and NONELEM.

Leaf counts: kc-03/a, b, ab 194, 194, 222 -> 19, 19, 21; kc-06/a, b, ab 94, 192, 210 -> 21
(section 31); tq-05/a 73 -> 42. gp-03/a 23.3 s -> 0.03 s and kc-03/kc-06 2.2-4.6 s -> 0.03 s.

### 32.2 The feature matrix after round 5

| feature | round 4 | round 5 |
|---|---|---|
| `Sqrt[2]`, `I` with parameters | answers decided; certificates decline | certificates by Theorem GC on radical curves and one-class composita; Root and nested constants taken |
| general curves over Q(params) | mp-05/abc timeout | decided (6 s); C09 (curve parameters in `TragerIntegrateCurve`) fixed |
| Kauers on general curves over Q(params) | declined | heuristic within its budget, then Trager's construction |
| residue minimal polynomials over Q(params) | degree <= 2 | any degree where mu is at most half the resultant |
| Kummer composita | real but 200-leaf answers | the integrand's own logarithm, leaf 21 |

### 32.3 What is still open

1. **Certificates with constants on general curves.** A nested radical or a compositum of
   several Kummer classes with a constant beside a parameter
   (`1/((x - b) Sqrt[Sqrt[2] + Sqrt[x^3 + 1]])`) declines: Theorem GC holds there too, but
   the general engine has no hook building the record over Q(theta) at the point.
2. **Constants on the special locus** (27.5) decline; an answer needs the computation over
   Q(theta)(p) itself.
3. **Kauers' Groebner bases over Q(params)** do not finish on general curves; Trager's
   construction answers instead.
4. **Speed of the general engine over Q(params)** beyond mp-05/abc: the nr and gp families
   are still 5-20 times their baselines, and `2 D[Log[x + y]] + D[Log[y - x^2]]` with
   y = Sqrt[a + Sqrt[x^3 + 1]] takes over 120 s.

## 33. Round 6: the three blockers

Round 6 takes the three items of 32.3 that stood between the engine and full support of
integrands over Q(theta)(p)(x) (item 3, Kauers' bases, is not one: Trager's construction
answers there). Tests: `tests/test_trager_param_round6.c`.

### 33.1 Notation

As in section 27.2: f(x; p, theta) is the integrand, theta a tuple of algebraic constants;
tragerConstantsAsParameters writes it g(x; p, s) with f = g|_(s = theta). Three points of
Spec Q[p, s]: eta, the generic point (field Q(p, s), where the engine computes); xi, the
generic point of Z = {s = theta} (field Q(theta)(p), where the question lives); P0 =
(p0, theta), p0 rational (field K = Q(theta), where the number-field engine runs). eta
specialises to xi and xi to P0.

### 33.2 Theorem GC' (general curves)

The general engine (GeneralPipeline.m) works on the shifted plane curve g(z, Y) = 0 over
Q(p, s): record B (integral basis normal at infinity), algebraic part v and Hermite remainder
r dz, Dn the squarefree denominator of r (taken primitive in z over Q[p, s]), R(Z) its
residue polynomial.

**Definition (good point).** P0 is good when
- (C0) the denominators of g, r, v (as expressions in z and Y), Dn and R are nonzero at P0;
- (G1) g(P0) has the degrees of g in z and Y, and its record over K, built from scratch,
  exists (z = infinity is an ordinary point: `generalCurve` checks it), has the genus of B
  and dimL1 = 1 (g(P0) is absolutely irreducible);
- (G2) Dn(P0) has the degree of Dn and is squarefree; the denominator of r(P0) on the record
  over K is squarefree and divisible by Dn(P0);
- (G3) R(P0) has the degree of R, is squarefree and has no zero root, and the residue
  polynomial of r(P0) dz computed over K is R(P0) (both monic).

**Lemma S (specialisation through xi).** Let h in Q[p, s] and let d be a degree, a genus or
the multiplicity profile of a squarefree decomposition attached to the data. If h(P0) != 0
then h(xi) != 0; if d(eta) = d(P0) then d(xi) = d(eta).

*Proof.* The closure of xi contains P0, so a function vanishing at xi vanishes at P0. Each d
of the list is lower semicontinuous along specialisation (it can only drop: a leading
coefficient or a discriminant may vanish, a genus drops under degeneration of a family of
plane curves of fixed degree), and xi lies between eta and P0: d(eta) >= d(xi) >= d(P0). QED.

**Theorem GC'.** If at a good point P0 the remainder r(P0) dz on the record over K
(i) has a pole at infinity, and so has r over Q(p, s); or (ii) has no residues, and neither
has r; or (iii) has a residue divisor D_lambda0 of infinite order for a Q-linear functional
lambda0 on the span V0 of its residues, then the integral of f is not elementary over the
algebraic closure of Q(theta)(p).

*Proof.* By Lemma S, (C0)-(G3) hold at xi. By (C0) the identity f = dv + r over Q(p, s)
specialises to xi (a ring homomorphism from the localisation of Q[p, s] at the denominators),
so r(xi) dz differs from f(xi) dx by an exact differential, and they have the same residue
divisors. The rest is Theorem G (section 16.6) with xi in place of the generic point: by
(G3) the residues specialise bijectively, s : alpha -> alpha(P0), and every Q-linear relation
among them specialises, so lambda = lambda0 o s is Q-linear on V; by (G2) the places over
the roots of Dn stay distinct and distinct residues stay distinct, so the closure of
D_lambda in the family has special fibre D_lambda0; by (G1) the fibres over xi and P0 have
the same geometric genus and degree n over the z-line, so the smooth models form a smooth
proper family over a neighbourhood of P0 in Z (simultaneous normalisation of an equigeneric
family over the regular local ring O_(Z, P0), Z an affine space over K); the relative Picard
functor is separated, so N D_lambda principal on the generic fibre gives N D_lambda0
principal, against (iii). Kinds (i) and (ii) are those of Theorem GC: the order of r at a
place can only rise under specialisation, and a nonzero holomorphic differential has no
elementary integral. Finally f is g(x, y0) on the curve F(xi) (y0 the primitive element of
the radicals at s = theta, by continuity of the principal branches), and an integral
elementary over the field of all the radicals is elementary over its subfield Q(theta)(p)(x,
y0) (Liouville, the trace down a finite extension). QED.

A residual certificate at P0 (the remainder minus the logarithmic part nonzero) is not
taken: its transfer would need the log terms to specialise. Such a point gives no verdict.

**Implementation.** `generalConstPointCertificate` (ConstPoint.m), called by
`integrateGeneralCurve` after the base stage and by `generalBaseStage` before its pole
certificate, whenever `generalConstPointActiveQ` (the second run of
tragerConstantsAsParameters, on one of its integrands, positive genus). The point search is
`constPointSearch`, shared with Theorem GC: points p0 from `paramSpecializationPoint`, theta
fixed, each under `tragerOption["ConstPointBudget"]`; the first good point decides. Over K
the record is built in K's generator (tragerBaseOverride, as the K0 path of
`integrateGeneralCurve`) and read back; kind (iii) is `generalLogPart` over K, of which only
the certificates "residue divisor of infinite order" are taken. Each failed condition is
traced at level 2 ("constant point (general): not good"). Option
`tragerOption["ConstPointGeneral"]`.

Two traps found on the way. The content of Dn in z can vanish at s = theta (on
`1/((x - b) Sqrt[x + Sqrt[2] Sqrt[x^3 + 1]])` it is -16 s^2 (s^6 - 14 s^4 - 40 s^2 + 128),
zero at s = Sqrt[2]): Dn is defined up to a unit, so its primitive part is specialised. And
over a number field the coordinates keep their denominators in Q[z] (`rc` rationalises by
the norm), so the denominator of r(P0) over Q(2^(1/3)) is the norm of Dn(P0), a multiple by
conjugate factors whose places carry no residue: (G2) asks for divisibility, not equality.

### 33.3 The trace certificate over Q(constants)

On a general curve over K0 = Q(theta) (no parameters), the field of all residues can be
large: on `1/((x - 4) Sqrt[Sqrt[2] + Sqrt[x^3 + 1]])` the residue polynomial is irreducible
of degree 4 over Q(Sqrt[2]), and the Q-basis construction over its splitting field took
36.8 s (28 s to build the field). `generalTraceCertificate` declined over constants, "where
the trace is not Q-valued".

**Lemma T0.** Let K0 be a number field, R in K0[Z] squarefree, q an irreducible factor of
R over K0 with root gamma, K = K0(gamma), L the Galois closure over Q of the splitting field
of R. For j >= 0, lambda_j(alpha) = Tr_(L/Q)(alpha gamma^j) is a Q-linear functional on the
Q-span of the roots of R, and for a root alpha of an irreducible factor f of R over K,
lambda_j(alpha) = ([L : K]/deg f) Tr_(K/Q)(gamma^j sigma_1(f)), sigma_1(f) the sum of the
roots of f.

*Proof.* Tr_(L/Q) is Q-linear, and Tr_(L/Q)(alpha gamma^j) = Tr_(K/Q)(gamma^j Tr_(L/K)(alpha))
since gamma is in K. L is Galois over K, so Tr_(L/K)(alpha) = ([L : K]/deg f) times the sum
of the conjugates of alpha over K, the roots of f. QED.

So the divisor of lambda_j is Sum_f lambda_j(f) Delta(f), defined over K, as over Q: the
existing construction runs with K built absolute (`fieldOfRoot` under
`tragerAbsoluteFields`, so that `kTrace` is the trace to Q) and the factors of R over K. A
failure inside (a field or a reduction the layer does not take) is no verdict.
`1/((x - 4) Sqrt[Sqrt[2] + Sqrt[x^3 + 1]])`: 36.8 s -> 3.9 s. It is also the certificate
Theorem GC' reads at its points. Option `tragerOption["GeneralTraceConstants"]`.

### 33.4 Constants in canonical form (Blocker B, the spelling half)

Section 27.5's soundness example, `b/(x Sqrt[x^3 + (1/(Sqrt[2] - 1) - 1 - Sqrt[2]) x^2 + b^2])`,
declined: with s for Sqrt[2] the coefficient is (2 - s^2)/(s - 1), and s = theta lies on the
special locus of the generic integral. The coefficient is 0. `constCanonicalForm`
(Pipeline.m) writes the integrand in the canonical form over Q(theta) before the constants
become parameters: the numerator and denominator of the integrand and of every radicand,
collected in x, the parameters and the inner radicals, each coefficient reduced to the basis
of Q(theta) by `kcConstQ`. Every radicand keeps its value, so the form is the same function
on every branch. It is taken only when it has fewer constant atoms; with none left the
integrand is one over Q(p), integrated as such and the answer verified against f. The
example is now answered (`-Log[x^3/(2 b^2 + x^3 - 2 b Sqrt[b^2 + x^3])]/3`, 0.09 s).
Option `tragerOption["ConstantsCanonical"]`.

What this does not reach: a special locus that the canonical form still meets. On
y^2 = x^3 + A x^2 + C x + b^2 the point (0, b) has order 3 exactly when A = C^2/(4 b^2).
With A = 2 and C = 2 Sqrt[2] b, both canonical, the condition is 2 - s^2 = 0, true at
s = Sqrt[2]: there the divisor (0, b) - (0, -b) is torsion, and for a generic s in place of
Sqrt[2] it is not. *Correction (adversarial review R3, D07):* the integrand
`b/(x Sqrt[x^3 + 2 x^2 + 2 Sqrt[2] b x + b^2])` this note named is NOT elementary even at
s = Sqrt[2]: torsion of the residue divisor is necessary, not sufficient, and
D[Log[(y - b - Sqrt[2] x)/(y + b + Sqrt[2] x)]/3, x] = b/(x y) + Sqrt[2]/(3 y) leaves the
holomorphic part -Sqrt[2]/(3 y) dx, exactly the residual the engine reports. The elementary
member of the family is `(3 b + Sqrt[2] x)/(3 x Sqrt[x^3 + 2 x^2 + 2 Sqrt[2] b x + b^2])`.
It declined, never with a wrong verdict; it is now answered by the lift from the constant
points (`tragerParamConstantsLift`, Pipeline.m: the number-field engine at b = v, the pieces of
the answer reconstructed as rational functions of b, the candidate proved by
antiderivativeQ), `Log[...]/3` in 2.6 s.

### 33.5 Speed of the nr and gp families (Blocker C)

Measured per process (`./Mathilda -file`, one integrand each, the machine shared with three
other sessions, so times are indicative; the round-4 baselines of section 32.1 in brackets):

| case | time | where it goes |
|---|---|---|
| nr-01/a | 2.8 s (0.44) | presentation |
| nr-07/a | 11.6 s (0.73) | integration 1.0 s; presentation 10 s: `tragerParamPresent` 2.4, `presentLogs` 3.2, `PresentRootSums` 3.9 (318 -> 793 leaves: the parametric biquadratic RootSum written out), the back-substituted pass 1.8; five `antiderivativeQ` of a 1400-leaf parametric answer, 1.2 s each |
| nr-08/a | 3.6 s (0.41) | presentation |
| gp-01/a, gp-05/a | 1.5-1.8 s (0.07-0.10) | the record over Q(a): Round 2 (`paramRound2Step`, 7 steps, 1.4 s), of which `kc` over Q(a) is half (2691 calls, 683 distinct) |
| gp-02, 04, 06, 07 /a | 1.8-3.9 s (0.13-1.0) | the record, then Theorem G at its specialisations |
| `2 D[Log[x + y]] + D[Log[y - x^2]]`, y = Sqrt[a + Sqrt[x^3 + 1]] | over 300 s | the residue polynomial by specialisation (`generalResidueParam`, 26 s: a residue norm of 84000 leaves specialised, and the proof c(h)^m = 0 over Q(a)[z]/(Dn)); the trace certificate at seven points (each N = 1, no verdict, 17 s); the residue divisor ideals over Q(a)[z] (`residueDivisorIdeal`, 74 calls, 29 s in `hnfModDet`); then the construction past the limit |

So the Q(params) arithmetic does not blow up in one place. In the nr family the integration is
1 s and the rest is the presentation and verification of a parametric answer five times the
size of its baseline. In the gp family the record over Q(a) (exact Round 2, section 16.3) costs
about 1.5 s against the van Hoeij kernel's 0.05 s over Q. In the timeout, the residue data and
divisor ideals over Q(a)[z] are the cost.

**The own logarithms.** The timeout is a rational combination of the logarithmic derivatives
of the integrand's own radical denominators. Section 31's `kummerOwnLogand` took one such
logarithm; `kummerOwnLogandCombination` (Pipeline.m) takes two to four: the coefficients
solve a k x k linear system at k numeric points (the parameters fixed), two further points
check them, they must be small rationals, and `antiderivativeQ` proves the answer. It runs in
the general surface route over Q(params) before the engine (`tragerIntegrateGeneralSurface`).
A screen that fails decides nothing. The timeout is answered in 0.01 s (43 leaves:
`2 Log[x + y] + Log[y - x^2]`), and so is `D[Log[x + y]] - 3/2 D[Log[1 + x y]]`.

**Tried and dropped.** A memo of `kcFn` per descent (three calls in four repeat an argument)
made gp-05/a 5x slower (1.7 s -> 9.3 s): each update of a Block-scoped association copies it.

### 33.6 What is still open

1. **I as the constant on a general curve.** `1/((x - b) Sqrt[I + Sqrt[x^3 + 1]])`: the
   construction at the point (b0, I) over Q(i) does not finish in 300 s (the trace
   certificate over Q(i) builds absolute fields of degree 8); it declines.
2. **A special locus the canonical form meets** (33.4): an answer needs the engine over
   Q(theta)(p) -- the base field `fieldFn[params, {t, mu, theta}]` (the field layer has it),
   the specialisations of Theorem T4 landing in Q(theta) rather than Q, and the principality
   test of N0 D there. At a good point the number-field engine gives N0, the only possible
   order (specialisation is injective on torsion); what is missing is the ideal arithmetic and
   the torsion screens over Q(theta)(p) through the whole pipeline.
3. **The record over Q(params)** (Round 2 in the language, `kc` per coefficient) and **the
   presentation of large parametric answers** (several exact verifications of a 1400-leaf
   answer) keep the gp and nr families 10-20 times their baselines. Neither is a blow-up of the
   arithmetic; both are constant factors of the language over native kernels.


## 34. Adversarial review R4: outside the class (R4-C08), recorded

Nothing in this section changed in the R4 round (docs/notes/TRAGER_ADVERSARIAL_R4.md, workstream 9);
it records where each case stops and what would close it.

1. **The log part over Q(a) for a nested radical.** `Together[D[Log[1 + Sqrt[x + Sqrt[x^3 + a]]], x]]`
   is still running at 120 s; with a = 1 it takes 0.15 s. The trace stops after `generalBasisLogPart`
   over Q(a): the Q-basis construction over the splitting field of R(Z) over Q(a), where over Q the
   orbit route answers. Direction: the minimal-field orbits over Q(a)(gamma) first, as over Q
   (`tragerOrbitLogTerms` with the parameter field `fieldFn`), and the residual specialised at two good
   points before the exact one (`paramResidualZeroQ`, which the general engine does not use yet).
2. **A compositum over Q(params).** `1/(x (x^3 + a)^(1/3) Sqrt[x + 1])` reports "implementation
   incomplete" after 21 s (Validate.m: more than one radicand over Q(parameters)). The Kummer split
   applies only when the two radicals' exponents reduce to one class; here they do not, and the
   general engine does not take symbolic parameters. Direction: the general engine over
   `fieldFn[params]` (the record, Hermite and residues already run there for one radical); the torsion
   by Theorem T4's good specialisations, as the radical engine does.
3. **Pi together with E** (`Trager:radicand-not-rational`) stays outside: their algebraic independence
   is open, so Q(Pi, E) cannot be taken as Q(a, b).
4. **A radical of a parameter multiple** (`Sqrt[2 a]`, `Trager:algebraic-constant`): `Sqrt[a]` alone is
   a new parameter (tragerParamRadicals); `Sqrt[2 a]` = `Sqrt[2] Sqrt[a]` needs constants together with
   parameters (`Trager:parameters-with-constants`), i.e. item 2 of 33.6.

The R4 multiplicative radical basis (`radicalBasisReduce`, Pipeline.m) is the natural front end for item
2 once the engine takes parameters: radicands sharing factors over Q(a) are then one compositum with
locally constant units, as over Q.

Item 2 is now certified (section 35): `Trager`TragerIntegrate` called outside Integrate gets the
general engine, which takes the compositum over Q(a) (81 s; the same as the pinned Integrate).

## 35. M9: Theorem C on a gcd-free base, decline reasons, public twins

Found while writing the chapter on parameters of the Symbolic Integration II book (sessions in
`Trager`` public names only).

1. **Theorem C, (E3).** The conditions on the radicands are taken on a gcd-free base of all
   radicand numerators and denominators and the radical-free denominator of f (13.2, 13.3). A
   radicand that is not squarefree (y^3 = (x - a)^2 (x - b)) and two radicands that share a
   numerator (Sqrt[x/(x - a)], Sqrt[x/(x - b)]) now record a = b; both were lost before. Through
   `Integrate[f, x, GenerateConditions -> True]` the second gives `a != 0 && b != 0 && a - b != 0`.
2. **The direct entry.** `Trager`TragerIntegrate[f, x]` outside every Integrate runs the general
   engine, as `Integrate[f, x, Method -> "Trager"]` and `Integrate`Trager[f, x]` at the prompt do
   (`generalCurvesQ` reads the new `Integrate`InsideQ[]`). The Automatic cascade's early Trager
   stage is inside an Integrate frame and still leaves the engine to stage 16a, which was the
   reason R4-C05 narrowed the claim instead. `1/((x - 2) Sqrt[2 + Sqrt[x^3 + 1]])` is certified in
   1.7 s, `1/((x - b) Sqrt[a + Sqrt[x^3 + 1]])` in 2.6 s, `1/(x (x^3 + a)^(1/3) Sqrt[x + 1])` in 81 s.
3. **Decline reasons.** "nested radicals" and "more than one radicand" say why the general engine
   gave no answer only when that is so (`generalCurvesWhy`): it is off (`Trager`$GeneralCurves`,
   or the cascade's early stage), or it has no integral basis over Q(params). "The general-curve
   engine does not take symbolic parameters" is gone otherwise: it does. The certificate at a
   constant point names Theorem GC on radical curves and GC' on general curves.
4. **Symbols.** The kappa of `Trager`UnnestRadicals` (Unnest's p = kappa^2/r) and of
   `tragerParamRadicals` are `kappa`, `kappa1`, ... in the package's context, not
   `Global`kappaN`. A public value names the symbols its call made with Unique without their
   session counters (`Z`, `t`, not `Z8`, `t9`; `tragerPublicStableName`). The names are a
   session-wide bijection (`tragerPublicTwinName`, `tragerPublicTwin` / `tragerPublicBack`):
   a symbol keeps its first twin, and a twin stands for one symbol, so the second distinct
   generator of a session is `t1`. (As first shipped in v0.7328 every call took `t` afresh;
   a value passed back then reached the implementation as the last symbol to take the name,
   and the divisor of `dx/((x - 5) Sqrt[x^3 + 4])` tested principal at every multiple modulo
   29.) `$GoodPrimeRecord` is
   on the shifted model x = a + 1/z: its variables are `Trager`z` and `Trager`Y`, and its key
   "Back" maps them to the integrand's x and y.
5. **GroebnerLex.** The public `Trager`GroebnerLex[polys, vars]` takes the symbols outside vars
   as parameters (the field Q(params)) when none are declared, as the engine does under
   `WithParameters`: `{(1 + b^2) Z^2 - 1, ...}` gives `Z^2 - 1/(1 + b^2)`, not a division by
   the non-unit 1 + b^2 over Q[b].
6. **Public twins.** `Trager`$ParamPointLog` (the candidate points of the specialisation searches
   with the reason each was rejected), `Trager`LogRoutes[]` (the log-part routes of the last
   outermost integration) and `Trager`ParamRadicalsImage[f, x]` (the rules p -> kappa^n, the map
   back and f(kappa)).
