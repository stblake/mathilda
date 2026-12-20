# Trager integrator: adversarial review, round 4 (findings R4-A01 ... R4-E08)

Reviewed at v0.7282 (main 19e1d1cbc, rebuilt at HEAD), 2026-12-15, macOS, shared machine
(load 3-10, five reviewers in parallel), so times are indicative; ratios were measured back to back.
Five independent reviewers, one area each:

| reviewer | area | probes |
|---|---|---|
| A | soundness of NonElementary certificates (constructed-elementary integrands) | ~250 |
| B | wrong antiderivatives: function field vs principal-branch radicals | ~150 |
| C | completeness inside and outside the claimed class; cascade; cost cliffs | ~110 |
| D | code-level audit of verdict-producing logic, caches, C kernels | ~80 |
| E | answer form and performance vs FriCAS, sibling methods, minimal forms | ~150 |

Every probe ran as its own `./Mathilda -file` process under `timeout` with a 6 GB RSS
watchdog. Antiderivatives were checked independently of PossibleZeroQ: |D[F, x] - f| at
5-14 complex points (all quadrants, both lips of the negative axis, both sides of branch
points) at 40-60 digits; definite integrals against NIntegrate at 20-30 digits; real
continuity on grids. Elementarity was by construction (f = D[g], g elementary), so a
NonElementary verdict on those inputs would be provably false. FriCAS 1.3.6 was the second
opinion. The headline reproducers (D01, B01, C01, C03, E04, A01) were re-run independently
by the coordinator before this report was written.

Raw probes and outputs: the session scratchpad `r4/{A,B,C,D,E}/` (not kept in the repo).

Severity order: wrong answer > false certificate > crash/internal failure/hang > decline where
decidable (inside the claim) > discontinuity > bloat > perf.

---

## Verdict

**No wrong antiderivative and no false NonElementary certificate in ~740 adversarial probes.**
The soundness design holds up under attack:
- every presentation pass re-verifies its output (D audited each: presentReal, tidyCoefficients,
  rootConstantsRadical, complexStretchForm, logDerivativeRecombine, ldPresent, presentCurveAnswer,
  constRadicalTidy);
- the Lagrange (h cl = 0) and Hasse-Weil guards turn every wrong class number into an internal
  error, which D01 below demonstrates end to end;
- the two-prime order logic, the Weil-bound loops and the weak Popov absence certificate are
  exact as read;
- an outer TimeConstrained/MemoryConstrained propagates through the inner budgets and is never
  taken for a verdict;
- the final PossibleZeroQ check caught the one real branch mis-model (B01) and turned it into an
  internal failure rather than a wrong answer.

**The completeness claim (TRAGER_PLAN.md "The claim") does not hold yet.** Inside the claimed class
there are internal failures (A01, D02, D03), an internal failure that depends on what was integrated
earlier in the session (D01), hangs (A02, A03, C01, C03), and declines where the engine already
has the deciding route (C02, C04, C05, B02). Most of them come from one structural cause:
**the radical engine's certificate routes and its fallbacks work over Q only, while the general-curve
engine has constant-aware versions of the same routes.** The second cause is that the radical route
**integrates each component a_i y^i separately** (E01, E02), which costs both time and answer size.

---

## Findings

### Crash / internal failure / hang (inside the claimed class)

#### R4-D01. The class-number memo is keyed by the unreduced curve, so the result depends on what ran before in the session
```
Integrate[1/Sqrt[x^3 + 1], x, Method -> "Trager"];             (* loads the package *)
F = y^2 - x^5 - Sqrt[2] x - 1;
Trager`TragerIntegrateCurve[1/((x - 2) y), {F, y}, x]          (* over Q(Sqrt[2]) *)
Trager`TragerIntegrateCurve[2^(1/4) x/((x - 3) y), {F, y}, x]  (* over Q(2^(1/4)) *)
```
- The second integral alone: `{"not elementary", "... orders modulo 7 and 31 disagree"}`.
- After the first: `{"failed", "internal: generalTorsionLagrange"}` (reproduced by the coordinator).
- Hang variant: `1/((x^2 - 2^(1/4)) y)` takes 1.5 s alone, but over 500 s after `1/((x - 3) y)`.

**Cause.** `generalClassNumberMemo[g, y, z, p, genus, f]` (TorsionGeneral.m:335) is
session-global, and its key g still carries literal constants. `gfMod` maps Sqrt[2] through
`gfConstImage`, which depends on `tragerExtension[]`: under Q(Sqrt[2]) it is a root of t^2 - 2,
and under Q(2^(1/4)) it is r^2. The two reductions are twists with different class numbers. At
p = 7 the cached h = 81, and the true h is 33. Measured for g = Y^2 - Z - Sqrt[2] Z^5 - Z^6:

| p | first field: h | second field: h |
|---|---|---|
| 23 | Q(√2): 428 | Q(√2,√3): 576 |
| 89 | Q(√2,√5): 9033 | Q(√2,i): 8340 |

**Fix.** Key the memo on the reduced curve `gfMod[g, p]`, or add {constant field, image of each
constant mod p} to the key. `generalRationalModel` and `generalTuitmanBound` are keyed the same
way. Add a session-order test that runs both integrals in both orders. The Lagrange guard is what
kept this from being a false verdict: keep it.

**Status: fixed (w1, test group d01).** `generalClassNumberMemo` is keyed on the reduced curve
`gfMod[g, p]` (table `generalClassNumberTable`), so a curve over Q(Sqrt[2]) and the same spelling over
Q(2^(1/4)) are two keys. Both orders give the certificate; the hang variant takes 1.2 s after
`1/((x - 3) y)`. Audit of the other memos: `generalRationalModel`, `generalTuitmanBound` and
`generalCurveBoundMemo` are pure functions of their arguments (no constant-field state is read), as are
`gfConstField`, `gfConstRoot[p, gens]`, `constInField`, `canonicalRadicalGenerators` and
`$goodPrimeInvariants`; `gfConstImageMemo`, `residueDataMemo` and `generalBaseMemo` already carry the
field. Two keys gained it defensively: `residuePolynomialMemo` (scoped to one descent) and
`kauersFieldMemo` (`tragerExtension[]` instead of `tragerAlgConstants`, which missed I).

#### R4-A01. Curves that split over a constant field into components of degree 1 in y: the "invariant" site is reachable
- `TragerIntegrateCurve[1/(x (y+1)), {Expand[(y + x^2 - 1)^3 - 2 x^3], y}, x]` gives
  `internal: ConjugateComponentsLinear` after 24 s (reproduced by the coordinator).
- `TragerIntegrateCurve[1/(x y), {-1 - x - x^2 + 2x^3 + x^5 - x^6 + y + 4xy - x^4 y - 2y^2 - 3xy^2 + y^3, y}, x]`:
  the components are lines over the field of t^3 - t - 1. The same internal failure, 25 s.
- `TragerIntegrateCurve[1/(x (y+1)), {y^3 - 2 x^3, y}, x]` and `{(y-1)^3 - 2x^3, y}` with
  1/(x y): over 200 s. The radical spelling `1/(x ((2x^3)^(1/3) + 1))` takes 0.007 s.

The integrand is rational on each component. The comment at GeneralPipeline.m:1160 declares the
None branch dead, on the grounds that "the interpolation in gamma(x, y) is exact". The pattern
across the reproducers: the integrand's pole is at the point where all the conjugate lines meet.
There gamma(x, y) (for example y/x) is 0/0, so fewer than d records are built. The same curves
with the pole elsewhere pass.

**Direction.** For components of degree 1 in y, integrate r(x) once over Q(c) and map c -> gamma,
rather than building one record per root and interpolating.

**Status: fixed (w3, test group a01).** `linearComponentsOnce` (GeneralPipeline.m): with c replaced by a
symbol s, f(x, r(x, s)) is integrated once over Q(s)(x) (Bronstein's rational algorithm), RootSums over
polynomials in s are written out by their roots (degree <= 2, symmetric in the square root, so they
follow every conjugate), and s becomes gamma(x, y). The proof is exact and three-part: gamma is constant
on the curve, y = r(x, gamma) on it, and D_x A = f(x, r(x, s)) is an identity in s whose denominators are
nonzero modulo the minimal polynomial of c (so it holds at every conjugate). All four reproducers answer
in under 0.1 s, with |D F - f| < 10^-40 on every branch, complex points included. (A first version
integrated over Q(c) with the presented answer and substituted c -> gamma: its `Sqrt[-2/(1 - c)]` does
not follow c onto the complex conjugates, residual 7.98 at a complex point; the generic identity in s is
what makes the substitution sound.)

#### R4-D02. Curves irreducible over Q(constants) but reducible over Qbar, with constants in the equation
Each of these is elementary by construction: on each component y = c Sqrt[x^3 + 1].

| input | result |
|---|---|
| `TragerIntegrateCurve[1/(x y), {y^4 - 3 Sqrt[2] (x^3+1)^2, y}, x]` | internal `GeneralConstantFieldNotFound` |
| `{y^6 - Sqrt[2] (x^3+1)^3, y}` | internal `ConstantOutsideResidueField` |
| `{y^4 - I (x^3+1)^2, y}` | decline `integralBasis` |

Controls: `{y^4 - 2 (x^3+1)^2, y}` (over Q) and `{y^2 - Sqrt[2] (x^3+1), y}` are answered correctly.

**Cause.** `generalConstantField` / `integrateGeneralCurveK0` (GeneralPipeline.m:1060-1154) call
`FactorList[Fxy, Extension -> gens1]` with the new constant only, not with the curve's own
constants. Add these curves to tests/test_trager_completeness.c.

**Status: partly fixed (w3).** `generalConstantField` works over the curve's own constant field
K = constNF[] when the equation carries constants: the record over K, the characteristic polynomials
read back and factored over K, the roots of mu over K in radicals, the points of the curve numerically,
and the component's field K(c) with K's generators kept. New verdicts where such curves were internal
failures: `TragerIntegrateCurve[1/y, {y^4 - Sqrt[2] (x + 1)^2, y}, x]` = `y^7/(x + 1)^3`; `y/(x^3 + 1)`
on `y^4 - Sqrt[2] (x^3 + 1)^2` not elementary (test group a01). **Open:** the three reproducers.
`1/(x y)` on `y^4 - 3 Sqrt[2] (x^3 + 1)^2` now finds K0 = K(Sqrt[3 Sqrt[2]]), but its log part on a
component has residues in K0(Sqrt[c]), beyond K0, so it takes the conjugate interpolation, whose check
fails (internal `ConjugateComponentsAnswer`, 85 s); the sextic gives `ConstantOutsideResidueField`;
Q(i) in the equation still declines at the integral basis. Next step: the generic-symbol argument of
A01 for components of higher degree (the general engine on F1 over Q(s, K) with s a parameter, then
s -> gamma), which needs parameters together with constants in the general engine.

**Status: fixed (v0.7296).** All three reproducers answer in under 1 s (0.6, 1.0 and 0.7 s; 119, 119
and 107 leaves), each checked at points of every component (test group d02).

- **Route** (`genericComponentAnswer`, GeneralPipeline.m), after the steps above:
    1. A primitive element theta of K0 over Q (c + j g, g the curve's own constants) becomes a parameter s.
    2. F1 and f are written over Q(s), and the general engine integrates once over Q(s).
    3. `thetaFn = gamma + j g` replaces s.
- **Proof:**
    - The answer has its constants in Q(s). Every denominator, logand, RootSum leading coefficient and
      RootSum discriminant is nonzero modulo the minimal polynomial of theta. So the identity holds at
      every conjugate theta_k, by Galois.
    - Modulo the curve, `thetaFn` is constant, a root of the minimal polynomial, and a zero of F1(s).
      So on each component it is that component's theta_k.
    - A generic NonElementary verdict is not used, since s = theta may lie on the special locus.
- **Two fixes on the way:**
    - The general engine over Q(params) read back its Q-basis log terms with the residue generator
      left in (`t21 Log[...]`, a `generalCurveVerification` failure on `{y^2 - s (x^3 + 1), y}`). They are
      now averaged over the embeddings as one RootSum.
    - The sextic's `ConstantOutsideResidueField` came from the complex conjugate components:
        - Their c was the `Solve` spelling `(-1)^(2/3) 2^(1/6)`. The evaluator splits it in every power, so
          F1 carried `2^(5/6)`, which is not in K0.
        - c is now a `Root` object, and F1's coefficients are written in it.
        - The conjugate interpolation then answers, slowly; the new route runs first.
- **Remaining limit:** a RootSum of degree >= 3 in its root over Q(s) is not written out in
  `thetaFn`, so the route defers to the conjugate interpolation there.

#### R5-pre. `kLCM` over a number field (found 2026-12-16, after R4)
Found while building a witness for the high-genus gap: a curve whose genus drops because of an
algebraic constant (a node at x = Sqrt[2]). Every curve over a number field with a singular point at an
irrational point was an internal failure, `generalCurveDerivationDenominatorNotSquarefree`, at any genus.
`{y^3 + y^2 + (x^2 - 2)(x - Sqrt[2]), y}` failed in 0.08 s, while the Q analogue
`(x - 1)^2 (x + 1) (x^3 + 1)` was decided.

**Cause.** `kLCM` over Q[t]/(mu) called `PolynomialLCM` over Q[z, t], which ignores mu. So
lcm(z - t, z^2 - 2) with t^2 = 2 came out as their product, and the derivation denominator E was not
squarefree. `commonDenominator` (Hermite.m) had the same fault for base stages over `constNF[]`.

**Status: fixed (v0.7297).**
- `kLCM` over an extension field takes the pairwise `a b / kGCD`; `commonDenominator` uses it there.
- The other direct `PolynomialLCM`/`PolynomialGCD` sites were audited and are unaffected. They act on data
  over Q or Q(params) without an extension, on prime-field denominators, or on specialised data.
- One site matters only for the guarantee, not for any answer: `generalCurveBound` (TorsionGeneral.m)
  takes a squarefree part with `PolynomialGCD` on a record with constants. A miss there yields
  "no classification" (None), not a wrong bound. It is left as it is.
- Test group nflcm.

#### R4-D03. `FieldOfRootToNumberField` on the curve entry when the residue field is large
`TragerIntegrateCurve[1/((x - 3^(1/3)) y), {y^2 - x^5 - Sqrt[2] x - 1, y}, x]` gives an internal
failure in 1.3 s; with `2 Sqrt[5]` the same failure takes 51-81 s. The radical spelling of the same
integrand is decided (NonElementary).

**Cause.** In `fieldOfRoot` (Residues.m:427-438), ToNumberField gives up on the absolute degree,
and `primitiveFieldByNorm` returns None. Take the `primitiveFieldByNormK0` path over constNF.

**Status: fixed (w3, test group d03).** When ToNumberField gives up and the constants are not powers of
one rational base, `fieldOfRoot` builds the absolute field by `primitiveFieldByNormK0` over constNF[].
The reproducer is certified in 3.8 s; the `2 Sqrt[5]` variant in 122 s (cost, R4-D04).

Related, perf only: `1/((x - Sqrt[3] - I) y)` on the same curve exceeds 150 s, while its neighbours
take 1-30 s (R4-D04).

**R4-D04 status: fixed (M7, test group d04).** The `2 Sqrt[5]` variant of D03 now takes 3.6 s (it was
fixed in passing before this round). The `Sqrt[3] + I` witness was killed at 600 s at v0.7321, in both
spellings. The profile put all of that time in `residueField` of the Q-basis construction (I in the
constants: `generalConstantsQ[]` is False, so the Q-basis route comes first), before the tower or any
torsion work. The time was spent building the Root objects of the residues for ToNumberField:
`gaussianRootObjects` took the norm over Q one resultant per radical atom. The residue factor
`c Z^2 - (a + b Sqrt[2] + c' Sqrt[3] + d Sqrt[6])` has Sqrt[6] as a fourth atom, independent to that
loop. Its norm had degree 256, with factors of degree 16, 16, 32, 64 and 128, each isolated at 60 digits.
The norm is now one resultant over K0 = `constNF[]` (degree 8), so it has degree 16 and takes 0.13 s.
This is the route a general constant field already took (`tragerOption["ConstantFieldNorm"]`).
After it, ToNumberField still gives up on the degree-16 field and `residueFieldTowerK0` builds it in 1.1 s.

| case | before (v0.7323) | after |
|---|---|---|
| `TragerIntegrateCurve[1/((x - Sqrt[3] - I) y), {y^2 - x^5 - Sqrt[2] x - 1, y}, x]` | > 200 s (killed; > 600 s at v0.7321) | 15.1 s, not elementary (orders mod 73, 313) |
| `TragerIntegrate[1/((x - Sqrt[3] - I) Sqrt[x^5 + Sqrt[2] x + 1]), x]` | > 200 s (killed) | 5.0 s, not elementary |
| D03 `1/((x - 3^(1/3)) y)` on that curve | 3.4 s | 3.5 s |
| D03 radical spelling (`TragerIntegrate`) | 1.2 s | 1.1 s |
| `2 Sqrt[5]` variant of D03 | 3.6 s | 3.6 s |
| `1/((x - Sqrt[3] - I) Sqrt[x^3 + 1])`, both spellings | 0.14 s / 0.86 s | 0.14 s / 0.82 s |
| genus 12, √3 in the curve: `{y^4 + Sqrt[3] y + x^9 + 1, y}`, pole at 2 | 81.2 s | 81.3 s |
| C07 d = 10 / d = 14 over Q | 0.31 s / 0.89 s | 0.30 s / 0.86 s |

Every row was run in a fresh process, at load 3–8. "Before" is the same tree with the option off.
The genus-12 row is not a residue-field cost: 117 s of its 144 s (under load) is the L-polynomial of
the first good prime (`generalLPolynomial`).

#### R4-C01. The trace certificate is switched off when the integrand has an algebraic constant, and the Q-basis fallback does not finish
- `Integrate[1/((x^3 - x - Sqrt[2]) Sqrt[x^3 + 1]), x, Method -> "Trager"]` is still running at
  120 s (coordinator: still running at 60 s). Over Q it takes 0.07 s. The general engine certifies
  the same curve in 0.41 s: `TragerIntegrateCurve[1/((x^3 - x - Sqrt[2]) y), {y^2 - x^3 - 1, y}, x]`.
- The same with I or 2^(1/3) in place of Sqrt[2]; with x^d for d = 3, 4, 5, 6, 8; and with a cube
  root, `1/((x^2 - x - Sqrt[2]) (x^3+1)^(1/3))`.

**Cause.** Pipeline.m:235-239: `traceCertificate` returns Null when `tragerConstantI` or
`tragerAlgConstants =!= {}`.

**Direction.** Port `generalTraceCertificate`'s absolute-field trace (TRAGER_PARAMETERS §33.3), or
hand such integrands to the general engine.

**Status: fixed (w3, test group c01).** Over a constant field other than Q, after the minimal-field orbit
attempt and before the Q-basis construction over the splitting field, the component's remainder goes to
the general engine on the same curve (`constantGeneralLogPart`, through `TragerIntegrateCurve`, which
declares the constant field of its data): a certificate there is one for the component, an answer is
taken whole. The reproducer: 0.8 s (was > 120 s). Variants: I 2.1 s, 2^(1/3) 7.1 s, x^4 11.8 s, x^5
52 s, the cube root 0.6 s; all certified.

#### R4-C03. A disguised genus-0 integrand hangs: `xPowerReduce` only tries k = 2..6
- `Integrate[1/(x (x^7 + 1)^(1/11)), x, Method -> "Trager"]` does not finish in 120 s (coordinator:
  still running at 60 s). Automatic answers it in 0.0 s.
- The times grow with k: `1/(x (x^7+1)^(1/k))` takes 0.12 s at k = 2, 8.6 s at k = 5, 36.5 s at
  k = 8, and over 60 s at k = 11, 13 and 29.

**Cause.** Pipeline.m:1585-1595. **Direction.** Take the gcd of the exponents of x and try its
divisors.

**Status: fixed (w5, test group c03).** `xPowerCandidates`: k runs over the divisors (largest first) of the
gcd of the exponents of x in x f, no longer over 6..2. `1/(x (x^7 + 1)^(1/11))` answers in 6.6 s
(223 leaves, verified; was > 120 s), the 1/13 variant likewise.

**Follow-up (unreleased): the size of the answer.** v0.7320's canonical logands made it 252 leaves, and
1/(x (x^24 + 1)^(1/24)) 1503 (540 at v0.7319): the radical engine's orbit generators on y^m = u + 1 are
the conjugate forms Σ_i γ^(m−1−i) y^i / u. `linearRadicandRootSum` (Pipeline.m) now builds, for one
radical of a linear radicand whose poles in t = radical are the roots of a binomial t^m − c₀, one
RootSum of logands t − γ, taken when the usual answer has a RootSum or more than 256 leaves:
`RootSum[#^11 - 1 &, Log[(x^7 + 1)^(1/11) - #]/# &]/7` (33 leaves). See TRAGER_PLAN.md, "One radical of a linear radicand". Tests: group c03.

#### R4-A02. A rational part the rational integrator cannot finish
The integrand is `RootSum[t^4 - 2, (t/5) dlog(t x^2 + (x + t) y - 1)]` with y = Sqrt[x^5 - x + 1]
(reviewer A's `h1f.m`). `Method -> "Trager"` gives no answer in 1200 s. The trace stops after the
canonical form: the rational part a0 (`a0.m`) alone takes over 600 s in plain `Integrate[a0, x]`,
although its resultant factors as (5000 Z^4 - 1)^6 in 0.009 s. **This is a rational-integration
defect** (Lazard-Rioboo-Trager over a repeated residue factor), not a Trager defect, but Trager
inherits it.

**Status: open (w6, measured).** a0 alone: its residue resultant factors as (5000 Z^4 - 1)^6 in
0.018 s, and `Integrate[a0, x, Method -> "BronsteinRational"]` passes 60 s. The time is not in the
subresultants: a sample of the run is in src/poly/nfrat.c, `nr_make_monic` -> `nr_const_inv` ->
FLINT `nf_elem_inv` (`_fmpz_poly_xgcd_modular`), i.e. the number-field Together/Cancel over
Q(alpha), alpha^4 = 1/5000, normalising pieces to be monic, with leading coefficients whose height
explodes. Direction: keep the log argument non-monic over K (Rioboo's S_6(alpha, x) is only defined
up to a constant), or take the content in Z[alpha] before inverting; and for a residue polynomial that
is a perfect power, take the subresultant once over Q[Z]/(q) instead of the generic route.

#### R4-A03. Building the generator of an order-1 divisor over Q(sqrt(-3)) hangs at genus 4
y = (x^3 (x^2 + 1))^(1/6), `f = D[Log[(x + y)^2 - 3 x^3], x]/3 + D[y/(x + 2), x]`: no answer in
1500 s. Each part alone takes 0.02-0.3 s. The trace stops after "log part: the minimal field first"
has found N = 1. A related integrand, `D[Log[1 + x^2 + x y]]/3 + D[y/(x+2)]`, takes 121 s.

**Status: open (w6, not reached).** Not measured in this round; the profile should use timestamped
prints (tools/trager_profile.m misses in-flight calls).

### Decline where decidable (inside the class)

#### R4-C02. The fallback to the general engine is disabled when constants are present
`Integrate[1/((x^2 - x - Sqrt[2]) Sqrt[x^9 + 1]), x, Method -> "Trager"]` ends with "failed:
radical torsion ... beyond the budget". The general engine certifies it in 1.4 s; over Q
(`... - 3`) it takes 0.13 s.
- **Cause.** The order search passes its budget at p = 199 (TorsionModP.m:380), and then
  `generalTorsionFallback` returns None whenever there are constants (Pipeline.m:1183).
- **Not visible to the completeness ratchet.** This is a `throwDecline`, not a counted site. The
  same holds at Jacobian.m:330/344. The ratchet should count budget declines inside the class.

**Status: fixed (w3, test group c02).** `generalTorsionFallback` takes constants: the radical is read with
the integrand's constant field declared, and the curve q Y^n - p goes through `TragerIntegrateCurve`
(constant-aware). The reproducer is certified in 14 s (12 of them the radical search up to its budget).
The decline that remains when neither engine decides is the counted site `TorsionModP:radical-budget`
(BASELINE_M of tools/check_bronstein_completeness.py; no witness known), no longer a silent decline;
the search-bound declines of Jacobian.m:330/344 reach the same site.

#### R4-C04. The Automatic cascade loses a verdict the pinned method reaches
`Integrate[1/((x^2 - x - Sqrt[3]) Sqrt[x^7 + 2]), x]` stays unevaluated, with no message, after 20 s.
Pinned Trager certifies it in 13 s. In integrate.c, `try_trager_constants` treats the expiry of
`$TragerCascadeBudget` as final; the over-Q and nested stages resume. This is fixed by R4-C01/C02
(the decision becomes fast) or by resuming the stage.

**Status: fixed (w3, test group c04).** Both: the decision is fast now (C01/C02), and
`try_trager_constants` (integrate.c) defers on expiry: after Roach and the G&R table, the stage is resumed
with no budget at the outermost Integrate, as every other budgeted decider stage is. The reproducer:
Integrate::nonelem in 12.7 s under Automatic, and also with `$TragerCascadeBudget = 1/1000`.

#### R4-C05. `Trager`TragerIntegrate` is named in the claim but cannot reach the general engine
`generalCurvesQ[]` (Pipeline.m:1284) is True only under a pinned Method or at the nested cascade
stage, so a direct `TragerIntegrate` call on a compositum or nested radical reports "implementation
incomplete":
- `D[Sqrt[(x^3+2)^3+1] + Log[x + (x^3+2)^(2/3)], x]` (pinned: 1.25 s);
- `Together[D[Log[1 + Sqrt[x + Sqrt[x^3+1]]], x]]` (pinned: 0.15 s).

Either enable the engine there or drop `TragerIntegrate` from the claim.

**Status: fixed (w5) by narrowing the claim.** The direct `Trager`TragerIntegrate` entry is also the
Automatic cascade's early Trager stage, which by design keeps the general engine out (it runs at stage
16a, inside its budget); enabling it there would move every such integrand to the early stage. The
claim (TRAGER_PLAN.md, "The claim") now names `Integrate[f, x, Method -> "Trager"]` and
`TragerIntegrateCurve`, and `Trager`TragerIntegrate` with `Trager`$GeneralCurves = True`.

#### R4-B02. Radicals that agree up to a root of unity are not reduced, and the decline reason is misleading
Each of these is elementary, and each is declined as "more than one radicand (a radical compositum)":

| integrand | time |
|---|---|
| `1/(1 + Sqrt[-x] + Sqrt[x])` | 0.3 s |
| `(-x)^(1/3)/(x (x^(1/3) + 1))` | 0.3 s |
| `1/(1 + Sqrt[-2 x] + Sqrt[x])` | 0.4 s |
| `1/(1 + Sqrt[x] Sqrt[x - 1] + Sqrt[x^2 - x])` | 0.3 s |
| `1/(1 + x^(3/2) + Sqrt[x^3])` | 1.5 s |
| `Sqrt[x] Sqrt[x-1] Sqrt[x+1]/(Sqrt[x^3 - x] (x^(1/3) + 1))` | 30 s |

The real cause, from the verbose trace, is that the general engine builds an absolutely reducible
curve (y^4 + 4 x^2 for the first). Assumptions do not help.

The user's integrand lies on one component of the radical tower, but which component changes from
region to region. Surface.m reads only the component at the sample point x0 = 37/17.

**Status: fixed (w5, test group b01).** `radicalBasisReduce` (Pipeline.m), after the routes decline:
radicands that share irreducible factors over Q are rewritten over those factors, each with a locally
constant unit u (u^q = c, taken as a parameter: u' = 0); the generic answer over Q(u) is taken when it
verifies, otherwise every tuple of unit values is integrated and the answers joined by Lagrange
interpolation in the units (`radicalBasisInterpolate`; on x < 0, `Sqrt[x^3] = -x^(3/2)` and
`1/(1 + x^(3/2) + Sqrt[x^3])` is 1 there, which no specialisation of the generic answer gives). A
certificate is taken at the units' values near a generic point (f equals f1(x, u(x0)) on a
neighbourhood). All six reproducers answer, verified (|D F - f| < 10^-30 at six complex points):
0.13-1.7 s. Not rerun: the 30 s product `Sqrt[x] Sqrt[x-1] Sqrt[x+1]/(Sqrt[x^3 - x] (x^(1/3) + 1))`.

**Direction.** Reduce the radicands to a multiplicative basis modulo q-th powers and constants. Each
user radical then becomes a locally constant root of unity times a monomial in the basis radicals:
`perfectPowerRadicals`' locally constant parameter (Pipeline.m:1493), generalised.

#### R4-B01. Radicands b and 1/b are identified, which is false for b < 0
- `Integrate[1/(Sqrt[1/x] + Sqrt[x]), x, Method -> "Trager"]` gives `internal:
  AntiderivativeCheckFailed` (reproduced by the coordinator).
- `1/(1 + Sqrt[1/x] + Sqrt[x])` and `1/((1/x)^(1/3) + x^(1/3))` fail the same way. Automatic
  returns all three unevaluated.

Validate.m:61/74 treat Sqrt[1/x] as 1/Sqrt[x]. The final check catches it, which is good, but the
integral is elementary (with u = Sqrt[x] Sqrt[1/x] = ±1, f = Sqrt[x]/(u + x)). Same remedy as B02.

**Status: fixed (w5, test group b01).** Validate.m no longer identifies the radicand 1/b with b (that
was the wrong answer the final check caught); such an integrand is a second radicand, and
`radicalBasisReduce` takes it with the unit u = Sqrt[1/x] Sqrt[x]. All three reproducers answer,
verified.

#### R4-C06. Root objects in x are not taken as algebraic functions
For `Root[#^5 + x # + 1 &, 1]`:
- pinned Trager says "not an algebraic function of x" (Validate.m:118-129);
- Automatic says "implementation incomplete" (bronstein/Tower.m:71).

`TragerIntegrateCurve[y, {y^5 + x y + 1, y}, x]` answers it in 0.06 s. The front end should turn a
Root[poly(x, #)] into a curve. As with B02, the branch, here the root index, is locally constant
only between discriminant zeros.

**Status: fixed for Method -> "Trager" (w5, test group c06).** An integrand rational in x and one
`Root[p(x, #), k]` goes to `TragerIntegrateCurve` on p(x, y) = 0 and y is mapped back; the answer is
checked on the curve (an identity at every point of it), so it holds wherever the Root is analytic.
`Integrate[Root[#^5 + x # + 1 &, 1], x, Method -> "Trager"]` = `Log[y] + 4/5 x y` (y the Root). Open:
the Automatic cascade still says "implementation incomplete" (bronstein/Tower.m:71), and `D` does not
differentiate a Root of x implicitly, so a user's own check of the answer needs the curve.

### Discontinuity (presentation)

#### R4-B03. Jumps on the real line from a stray locally constant factor in the algebraic part
- `Integrate[Sqrt[x - 2 Sqrt[x - 1]], x]` jumps by -2/3 at x = 2. With s = Sqrt[x - 1],
  `Sqrt[x - 2 s] (s - 1) (2 s + 1)/3` verifies and is continuous.
- `1/(x ((x + 1)^3)^(1/3) + 1)` (the perfectPowerRadicals route) jumps at x = -1.
- `Sqrt[(1 - x)/(1 + x)] + 1/Sqrt[(1 + x)/(1 - x)]` is real on [-1/2, 3], but the answer jumps by 2 Pi.

The definite integrals are correct.

**Status: open (w7).** Presentation; not reached in this round (the round went to soundness and
completeness). Recorded in TRAGER_PLAN.md, "Completeness audit (current)", R4 update.

**Status: fixed (unreleased, after v0.7329; test group b03).** The cause is the one SI II names in
section 13.4 (Proposition `ch13:prop:units`): a product of principal radicals equals the radical of
the product only up to a locally constant unit eps, eps^q = c. Every route that takes such a unit
out integrates with eps as a constant, so the answer has ONE constant of integration for all the
intervals of the real line on which eps keeps its value, and it jumps where eps changes value. The
routes: a component whose generator has a perfect-power factor (`rho`, Reduce.m), the Kummer pieces
(M = kappa P), `perfectPowerRadicals` and `radicalBasisReduce`. The repair (`unitConstants`,
`unitContinuity`, Pipeline.m) chooses the constants per unit to match the principal branch on each
real interval: F + Sum c_k eps_k, with J(x0) + Sum c_k (eps_k(x0+) - eps_k(x0-)) = 0 at every real
zero or pole x0 of the radicands where a unit changes value and the integrand is real and finite on
both sides. J is the jump of F (one-sided limits, exact, checked numerically); the units' values
are exact, read at a rational point of each interval. The answer is verified again, and must stay
real wherever F was.

| reproducer | before | after |
|---|---|---|
| `Sqrt[x - 2 Sqrt[x - 1]]` | 44 leaves, jump -2/3 at x = 2 (0/0 there) | `(s - 1)(2 s + 1) Sqrt[x - 2 s]/3`, s = Sqrt[x - 1]: 39 leaves, continuous, 0 at x = 2 |
| `Sqrt[(1 - x)/(1 + x)] + 1/Sqrt[(1 + x)/(1 - x)]` | 80 leaves, jumps 2 Pi at x = 1 and Pi at x = -1 | 146 leaves, continuous on the whole line (Pi on x > 1; x = -1 is an integrable singularity) |
| `1/(x ((x + 1)^3)^(1/3) + 1)` | 129 leaves | 97 leaves (the form in u tidied: positive content out of the radicals of u, logands factored) |
| `Sqrt[x^2 (x + 2)]`, `Sqrt[(x - 1)^2 (x^2 + 1)]`, `Sqrt[x - 2 Sqrt[x - 1]]/x` | jumps at 0, 1, 2 | continuous and real (c times the unit added) |

The cube-root unit cannot be dropped. It is 1 on the real domain x > -1, but `Exp[-2 Pi I/3]` on
x < -1, where the integrand is complex. An answer with u = 1 would be wrong there, and so would the
definite integral over [-3, -2], which Newton-Leibniz reads off the antiderivative.

Still open:
- `Sqrt[(x - 1)^2 (x^2 + 1)]/(x^2 + 2)`: the presented answer is complex on x > 1 (an `ArcTanh`
  argument beyond 1 adds `I Pi` on that side). No unit constant makes it real on both sides, and the
  repair refuses to move a real answer off the real line.
- A unit taking one value on two intervals separated by a jump it cannot absorb (the linear system
  has no solution) is left as it is. Explicit steps would be the remaining repair, but
  `StepCertificate` cannot certify a step at a branch point of a radical yet.

### Junk in the answer

#### R4-E04. `TragerKauers` emits `ArcTanh[ComplexInfinity]`
`Integrate[(3x - 3(1 + x^3)^(1/3))/(2 (1 + x^3)^(2/3)), x, Method -> "TragerKauers"]` gives
`... - ArcTanh[ComplexInfinity]/2` (reproduced by the coordinator). The answer has no value at any
point, and the definite integral stays unevaluated. The same happens with x^3 + 2. `arcTanhPair`
(LogToArcTan.m:761-767) does not check that the reduced N + D is nonzero.

**Status: fixed (w7, test group e04).** `arcTanhPair` takes the ArcTanh form only when both
N + D and N - D are nonzero modulo the relations (and the argument is finite). Both reproducers now
give a finite, verified answer (141 leaves).

### Bloat and cost (answer form)

#### R4-E01. Radical index m >= 3 with irrational residues: per-component log parts
`f = -12 (5 + x^2)/(5 (3 + x^2)^(4/5) (2x^2 - (3 + x^2)^(2/5)))`, which is
D[Sqrt[2] Log[(y + Sqrt[2] x)/(y - Sqrt[2] x)]] with y = (x^2+3)^(1/5):

| method | time | leaves |
|---|---|---|
| Method -> "Trager" | 40-46 s | 35,100 |
| Automatic | 1.7 s | 1,213 |
| TragerIntegrateCurve | 0.14 s | 89 |
| FriCAS | 0.06 s | 57 |
| minimal | | 27 |

- In m, on (x^2 + 3)^(1/m): m = 3 takes 2.9 s (343 leaves), m = 6 7.5 s (4,893), and m = 7 over 90 s.
- On (x^3 + 1)^(1/7), Trager and Automatic both time out at 100 s; the curve engine takes 0.35 s.
- **Cause.** Pipeline.m:1702-1731 integrates each a_i y^i separately. Each component's residues
  lie in Q(zeta_m, sqrt 2), each pays the trace certificate first (50 of the 60 s), and the log
  parts are never recombined. The M1 minimal-field claim holds per component, not end to end.

**Status: fixed (w4, test group e01).** A radical of index n >= 3 with at least two components that have
irrational residues goes to the general engine on the whole curve y^n = g (`wholeCurveIntegral`, gated by
`wholeCurveGateQ`): one residue polynomial, one log part, the trace certificate after the constructive
attempt; the answer is recombined, its logands stripped of constant factors, presented and verified; a
decline falls back to the components. Measured (Trager, this machine, before -> after): m = 3 3.2 s /
413 leaves -> 0.46 s / 81; m = 5 > 100 s -> 0.30 s / 114; m = 6 7.5 s / 4,893 -> 0.86 s / 116; m = 7 > 90 s
-> 0.57 s / 147. Routing every integrand with an irrational residue (one component too) was measured
first: it broke 14 suites on form (curated minimal-field and presentation answers, route tags) for no
gain, since a single component's log part already is the whole log part.

#### R4-E02. Square roots: a_0 integrated separately (Pipeline.m:1711), two RootSum families over one polynomial never merged
- Residue polynomial Z^4 - Z - 1: 390 leaves; the curve engine gives 40, the minimum is 31.
- At residue degree 10 the answer is 1,935 leaves.
- Z^3 + 2: 1,106 leaves, against FriCAS 663 and the curve engine 36.

**Status: open (measured, w4).** For n = 2 there is one component, so the whole-curve gate does not
apply. Measured with the same route (wholeCurveIntegral, presented): Z^4 - Z - 1 390 -> 48 leaves
(1.05 -> 0.21 s), Z^3 + 2 1,106 -> 223 (2.7 -> 1.2 s). The cost is in the presentation of the
component route (two RootSum families over one polynomial, a_0 apart), W7's merge pass; enabling the
whole-curve route for n = 2 is the alternative, to be decided against the n = 2 form suites.

**Status: fixed (M1, test group e02).** A square root goes to the whole-curve engine when a_0 and
the component a_1 y both have an irrational residue (`wholeCurveGate2Q`, Pipeline.m: the
Rothstein-Trager resultant of a_0, squarefree denominator, and the component's residue polynomial
each have an irreducible factor of degree >= 2), so the two families are one family over the curve's
residue polynomial; one family, or a rational a_0, keeps the component route. Witness
f = 6 y'/(2 - y^3) = (3 + 9 x^2)/(2 y - y^4), y = Sqrt[x^3 + x + 1] (genus 1): 6,832 leaves, 23 s,
arguments with up to 198 radical occurrences -> 162 leaves, 1.6 s, one radical per argument. The
whole-curve answer is RootSum[#^3 + 2 &, # Log[# + y] &] (26 leaves); the 162 is its real form
(-2^(1/3) Log[y - 2^(1/3)], the conjugate pair as one Log and one ArcTan), which the presentation
prefers to a RootSum by policy. Its logand (y^2 + 2^(1/3) y + 2^(2/3))^2, a square over Q(2^(1/3)),
is written y^2 + ... once (canonicalLogands, square roots in K[x]). Schultz p.7 (corrected),
(x + 1 + y)/(x^2 + x) on y^2 = x^2 + x, was Log[x (1 + 2 x + 2 y)] and is 2 Log[x + y] (E05 below).

**Follow-up (D11, unreleased).** With the trace integrals of v0.7321 on the radical engine only, the gate
sent elementary integrands whose residues need them to the general engine's splitting field:
D[RootSum[Z^4 + Z + 1, # Log[y - 5 - #(x - 3)] &]] on y^2 = x^3 - 2 took 537 s and 28,103 leaves.
The general engine now has the trace integrals as well (`generalTraceIntegralLogPart`): 5.6 s and 704
leaves; this witness stays at 162 leaves (TRAGER_PLAN.md, "The general engine too").

#### R4-E03. The real form of a cubic residue field repeats the Cardano constant ~100 times
Z^3 - Z - 1: `PresentRootSums` takes 289 leaves to 5,496 and spends 8.1 of the 9.0 s. The real root
should be named once and shared.

The welz integrand `x^6/((2 + x^4)(2 x^4 - 3)^(3/4))` regressed to 347 leaves and 3.4 s (TRAGER_PLAN
records 123 leaves, 0.7 s). Related: `(x^4 - Sqrt[3])/((x^4 + Sqrt[3]) (x^4 + 1)^(1/4))` is 743
leaves pinned and 379 under Automatic (TRAGER_PLAN records 171; reviewer C).

**Status: open (w7).** Presentation; not reached in this round (the round went to soundness and
completeness). Recorded in TRAGER_PLAN.md, "Completeness audit (current)", R4 update.

**Status: fixed (M8, test group e03).** The real root is named once: `presentable` offers the real
roots of the raw answer's RootSum polynomials of degree >= 3 (`constFieldRealRoots`) to
`constFieldPresent` as generators after the integrand's, so the real form's constants are written over
`Root[-1 - #1 + #1^3 &, 1]` instead of repeating ((3 + Sqrt[23/3])/6)^(1/3). The witness
`D[RootSum[#^3 - # - 1 &, # Log[y - 5 - #(x - 3)] &]]`, y = Sqrt[x^3 + 1] (the derivative written as the
RootSum of the derivatives): 3,357 -> 1,628 leaves, 13.3 -> 14.0 s, verified. The other two rows at
v0.7322, before this change: welz 111 leaves, 1.5 s (TRAGER_PLAN's 123); `(x^4 - Sqrt[3])/((x^4 +
Sqrt[3]) (x^4 + 1)^(1/4))` 111 leaves, 7.4 s (TRAGER_PLAN's 171): both recovered earlier.

#### R4-E05. A logand that is a perfect square modulo the curve is not recognised (the most common shape, 1.5-2x)
Trager gives `-Sqrt[2] Log[(1 + 2x^2 + x^3 - 2 Sqrt[2] x y)/(1 - 2x^2 + x^3)]` where TragerKauers
gives `2 Sqrt[2] ArcTanh[Sqrt[2] x/y]`. The ArcTanh candidate is not cancelled in Q(√2)[x, y]/(F),
so the "keep only when smaller" test rejects it. Also seen in `1/(x Sqrt[x^5 + 1])` and
`Sqrt[x^2 + 1]/x`.

**Status: open (w7).** Presentation; not reached in this round (the round went to soundness and
completeness). Recorded in TRAGER_PLAN.md, "Completeness audit (current)", R4 update.

**Status: fixed (M1, test group e05).** In the canonical-logand pass (`canonicalLogands`,
LogToArcTan.m, see E08) a logand Q = a + b y on a square-root tower is tested for Q = r(x) h^2 from
its norm: N = a^2 - b^2 B a square m^2 gives (a +- m)/2 = r s^2 and h = s + (b/(2 r s)) y, accepted
when r (s^2 + t^2 B) = a (`clSquareCandidates`; over a field of constants K = Q(atoms) the square
roots are taken in K[x], `clSquareCandidatesK`/`clPolySqrt`). Then c Log[Q] = 2 c Log[h] + c Log[r],
h canonicalised again, the sign whose rational part cancels most in the answer's rational logs
taken. When the rational logs then hold c/2 Log[Norm h], the pair is c ArcTanh[b y/a] (oriented to be
real). The reproducer gives `2 Sqrt[2] ArcTanh[(Sqrt[2] x)/Sqrt[1 + x^3]]` (50 -> 24 leaves);
`1/(x Sqrt[x^5 + 1])` `-2/5 ArcTanh[1/Sqrt[1 + x^5]]` (25 -> 14); `Sqrt[x^2 + 1]/x`
`Sqrt[1 + x^2] - ArcTanh[1/Sqrt[1 + x^2]]` (35 -> 22); Schultz p.7 `2 Log[x + Sqrt[x + x^2]]` under
Trager, TragerKauers and GeneralisedGunther (19, 38, 20 -> 14). Schultz's order-29 logand p + q y is
h^2/(2 x) with h = g15 + h12 y (the form Bertrand finds) and N(h) = c x, so `2 ArcTanh[h12 y/(x g14)]`
(166 leaves) is an antiderivative too; its imaginary part jumps where x g14 changes sign on the real
line, which Log[p + q y] does not (p + q y has a constant norm), and the pass rejects a rewrite that
adds such jumps (`clImJumps`: they make a definite integral's Newton-Leibniz step decline), so the
answer is Log[p + q y].

#### R4-E06. `tidyCoefficients` never looks inside function arguments
`1/(x (x^3 + 1)^(1/3))` gives `ArcTan[-7/(12 - 7 Sqrt[3]) + ...]`, which equals (1 + 2y)/Sqrt[3]:
130 leaves, against 71 for Automatic and 86 for FriCAS.

**Update (M1).** The canonical-logand pass rationalises a denominator in the constant atoms
(`clReduce[u, td, rels, True]`, one of the spellings `clRespell` compares), so the argument is
`(1 + 2 y)/Sqrt[3]` and the answer 71 leaves; Integrate's final pass writes it
`1/Sqrt[3] + 2 y/Sqrt[3]` (one radical). The general item, tidying inside other functions'
arguments, stays open.

**Status: open (w7).** Presentation; not reached in this round (the round went to soundness and
completeness). Recorded in TRAGER_PLAN.md, "Completeness audit (current)", R4 update.

#### R4-E07. Greedy presentation misses two-step simplifications
D[Sqrt[3] ArcTan[(x + 2 (x^3 + 1)^(1/3))/(Sqrt[3] x)]] comes back as two ArcTans (107 leaves)
instead of one (31). (x^4 + 1)^(-1/4) gives 85 leaves instead of 33. In both, the merge or
half-angle step is rejected because its intermediate form is larger.

**Status: open (w7).** Presentation; not reached in this round (the round went to soundness and
completeness). Recorded in TRAGER_PLAN.md, "Completeness audit (current)", R4 update.

#### R4-E08. Answer form: no canonical logand in K[x,y]/(F); compact generator merged as a product
Schultz 2015's order-29 example, `(29 x^2 + 18 x - 3)/Sqrt[x^6 + 4 x^5 + 6 x^4 - 12 x^3 + 33 x^2 - 16 x]`
under Trager, is -Log of a quotient of seven factors: radical factors to the powers 8, 8, 4, 2, and x,
(x - 1)^4, (x + 1)^8. It is correct and the same function as Schultz's Log[p + q y], with p of
degree 29 and q of degree 26, p^2 - q^2 F = 2^54 (Schultz's printed x^21 coefficient 4500490 is a typo
for 45004902). Causes: N = 29 > DirectPowerMaxOrder (12), so the generator comes from the Jacobian
class route as a compact product; `combineGenerator` multiplied it out only for Total[Abs[e]] <= 6;
`combineLogs`/`mergeLogGroup` recombined the terms into Log[Prod f^E] with y a free symbol; the
LeafCount-minimal choices and collectArgMaxLeaves[] = 400 kept the product. In short, there was no
canonical logand in K[x, y]/(F). Benchmark 265 (a 38-case sample of the elementary corpus): 33 of 67
Trager arguments non-canonical (15 of 37 answers), 25/58 for GeneralisedGunther (11 answers), 20/81
for GeneralisedGoursat (12 answers).

**Status: fixed (M1, test group e08).** `canonicalLogands[F, f, x, verify]` (LogToArcTan.m) writes
every Log, ArcTan and ArcTanh argument as one element Sum q_i(x) y^i of the radical tower of f
(`towerData`/`towerReduce`, the answer's radicands first written as f's, constant radicals and Root
objects atoms reduced by their own relations), each radical power once, over at most a polynomial
denominator d(x): c Log[u] = c Log[P/g] + c Log[g] - c Log[d] (g the content of P over the basis
monomials) for a real numeric c, the rational logs factored and merged with the answer's others; a
quotient whose norm is not found within 2 CPU s, or whose reduced numerator would be larger than
the numerator and denominator reduced apart, is written c Log[N] - c Log[D]; a non-real c keeps one
logarithm (the split would put jumps in the real part); E05's squares and ArcTanh pairs follow; an
ArcTan/ArcTanh argument gets the same reduction (the same value), its denominator rationalised or
kept as a monomial c y^k. Verified with the caller's verifier, no size test; switch
`"CanonicalLogands"` (default True). Callers: Pipeline.m `presentable` (after presentLogs; complexStretchForm
may still split logands on the complex stretches of an odd root, a documented exception), and so
GeneralisedGunther; the u = (x + c)^k route; GeneralisedGoursat's `ggPresent` on the selected
candidate, after its continuity repair (the repair reads the spelling; the respelling keeps every
value, so the repaired answer stays continuous). `combineGenerator` now multiplies the compact generator out in the function field up to
Total[Abs[e]] <= `"CompactGeneratorMaxOrder"` (128) and strips its rational content. Integrate's
final pass (intsimp.c `it_keep_radical_quotient`) no longer distributes an inverse-trig argument when
that repeats a radical. A rewrite that adds jumps to the imaginary part on the real domain of f
(`clImJumps`) is replaced by the respelling alone (every logand P/d in place, nothing split off: the
same value term by term); an answer with pinned cuts (UnitStep) is left as it is; the parameter-lift routes integrate
their sample points without the pass. Results: the witness is Log[p + q y] with Schultz's p and q
(302 leaves; one argument, one radical, where the product had four radical factors); Chebyshev's x/Sqrt[x^4 + 10 x^2 - 96 x - 71] keeps Log[p8 + q6 y]/8 (76) and
Schultz (3.5) its 2 ArcTanh (28). Benchmark 265 sample, base -> new side by side: non-canonical
arguments Trager 33/67 -> 8/75, GeneralisedGunther 25/58 -> 6/57, GeneralisedGoursat 20/81 -> 0/76
(the rest: large cube-root answers past the per-argument norm budget or a stage budget); median
LeafCount change 0; every answer verifies (TRAGER_PLAN.md, "Completeness audit (current)", M1 update).

#### R4-B05. Quartic Root constants inside logands where radicals suffice
- `Sqrt[2 - Sqrt[3] x]/(x + 1)`: 2 Sqrt[b] - 2 Sqrt[2 + √3] ArcTanh[Sqrt[b]/Sqrt[2 + √3]] suffices.
- `1/(1 + (I x)^(1/3))`: 2.8 s, and the answer carries several quartic Root constants.

**Status: open (w7).** Presentation; not reached in this round (the round went to soundness and
completeness). Recorded in TRAGER_PLAN.md, "Completeness audit (current)", R4 update.

**Status: fixed (M8, test group b05).** The constant field is denested first. The log part over K0
builds each residue field absolute over Q, so a constant of the answer was a polynomial in a
primitive element of K0(gamma), a Root object, and its ToRadicals a nested radical. `constFieldPresent`
(Constants.m) runs at the start of the presentation and again in `rootConstantsRadical`:
- a Root object goes to a radical over the integrand's field when it is a root of a factor of degree 1
  or 2 (or a binomial) of its minimal polynomial over Q(integrand's constants), or a real n-th root of
  an element of it (`constRootRadical`, each candidate proved by RootReduce);
- the answer's constants, with the integrand's own atoms listed first, go to the kernel's
  constant-field tower (`Internal`ConstantFieldReduce`), so they are written over the integrand's
  generators; a radicand's positive rational content is taken out and the content-free radical added
  as a generator (`constRadicandContent`);
- each Log, ArcTan and ArcTanh argument is collected in x and its radicals, coefficients reduced.

The rewrite is exact term by term, so branches and real-line continuity are unchanged; it is kept when
no larger and verified again, and skipped on answers with pinned cuts (UnitStep). Before -> after
(LeafCount, time):

| input | before | after |
|---|---|---|
| `Sqrt[2 - Sqrt[3] x]/(x + 1)` | 140 (quartic Roots) | 75, `2 Sqrt[2 - Sqrt[3] x] - Sqrt[2 + Sqrt[3]] ArcTanh[...]` |
| `1/(1 + (I x)^(1/3))` | 47 (no Root at v0.7322) | 47 |
| ch13 D1: `D[Log[x - Sqrt[2] + y] + Sqrt[3] Log[x - Sqrt[3] + y]]`, y = (x^3 + 1)^(1/3) | 191, 5.5 s | 45, 5.0 s: `Log[-Sqrt[2] + x + y] + Sqrt[3] Log[-Sqrt[3] + x + y]` |
| the same with y = Sqrt[x^3 + 1] | 164, 70 s | 90, 66 s |
| ch13 D3: `1/((x - Sqrt[2]) Sqrt[x^2 + 1])` | 64 | 32: `-ArcTanh[(Sqrt[2] + 2 x)/(Sqrt[6] Sqrt[1 + x^2])]/Sqrt[3]` |
| ch13 D3: `1/((x - Sqrt[3]) Sqrt[x^2 + Sqrt[2]])` | 393 (degree-8 Root, 40-digit rationals) | 76, radicals only (Sqrt[3 - Sqrt[2]], Sqrt[7]) |

What remains: a new generator outside the integrand's field is the one the kernel's tower picks
(`Sqrt[3 - Sqrt[2]]/Sqrt[7]` for `1/Sqrt[3 + Sqrt[2]]`); the half-angle form of the first reproducer
(`2 Sqrt[2 + Sqrt[3]] ArcTanh[Sqrt[b]/Sqrt[2 + Sqrt[3]]]`, about 30 leaves) is not found.

### Cost cliffs (perf)

#### R4-C07. Super-polynomial growth
| axis | input | growth |
|---|---|---|
| residue-field degree (genus 1) | `1/((x^d - x - 1) Sqrt[x^3+1])` | d = 8: 1.3 s, 10: 9.1 s, 12: 35-39 s, 14: over 120 s. **Now** d = 8: 0.21 s, 10: 0.31 s, 12: 0.49 s, 14: 1.05 s, 16: 1.76 s, 20: 4.92 s (same session, former code: 0.95, 6.1, 41.4 s, over 150 s) |
| residue-field degree, elementary (genus 1, 2) | `D[RootSum[q, # Log[y - 5 - #(x - 3)] &]]`, y^2 = x^3 - 2 | q = Z^4 + Z + 1: 134.7 s (Q-basis over the splitting field, degree 24); Z^5 - Z - 1: over 900 s; genus 2 (y^2 = x^5 - x + 1, Z^4 + 2 Z + 2): 377.9 s. (210525, 387486 leaves). **Now** 3.4-4.5 s (2293 leaves), 10.7-12.1 s (5099), 8.1-11.1 s (5255): the trace integrals |
| degree in y | `TragerIntegrateCurve[1/((x-2) y), {y^n + x y + x^3 + 1, y}, x]` | n = 7: 11.5 s, n = 8: over 120 s |
| constants in the equation | `{y^4 + Sqrt[3] y + x^9 + 1}` (genus 12) | over 120 s, against 9.6 s over Q |
| (re-timed, D10) | `TragerIntegrateCurve[1/((x - 2) y), {y^4 + y + x^9 + 1, y}, x]` over Q | 15.3-16.7 s with the binary of 2026-12-19 and the .m trees of 2336ae65a (where 9.6 s was recorded), 74889a92f, 8e97b40de, e62478da7 (v0.7319), d2eafe513 (v0.7320), 501d68ccd, 4b9df64d1 (v0.7322) alike: no regression in the package; the 9.6 s was another machine state or binary |
| constants in the equation | `{y^3 + Sqrt[2] y + x^20 + 1}` (genus 19) | over 120 s, against 62-68 s over Q |

There is no cliff in genus alone (about g^1.5; g = 40 takes 58 s), in coefficient height (up to
10^1000 in under 0.1 s), or in the number of radicals.

**Status: residue-degree axis fixed (Combot 2021 review); the other axes open (w6).** The d = 10 witness
spent 5.6 s of 5.7 s in the trace certificate's `factorOverField` of R (degree 2d) over Q(gamma) (degree
2d): a norm of degree 4d^2.  `traceFactorsOverField` (Residues.m) splits R by its predicted pattern
(Z - gamma, Z + gamma and a cofactor of degree 2d - 2) and certifies the cofactor irreducible by factor
degrees modulo primes of degree 1, falling back to `factorOverField` for a piece without a certificate;
the factors are the same. The factorisation went from 13.9 s to 0.17 s (factoring Bp over Q(gamma)
instead, Combot's step 1, took 0.96 s), the witness from 5.7 s to 0.33 s wall on a quiet machine (CPU seconds in one loaded session: 10.4 to
0.51). Combot's family `(x^n + x - 3)^-1 (x^2 + 118)^(-1/3)`, n = 4..7, from 0.53, 0.60, 2.44, 9.30 s to
0.22-0.28, 0.25, 0.22-0.35, 0.50-0.76 s (CPU in the same session, former code: 0.32, 0.82, 3.28, 12.8). See
TRAGER_PLAN.md, "Combot 2021". Tests: `trager_adversarial_r4_c07_tests`.

The elementary half of the same axis went through the Q-basis construction over the splitting field whenever
the orbit construction failed (residues with Q-linear relations across orbits): the R4-C07 integrands themselves
are certified by the trace certificate first and are unchanged, but an elementary integrand whose residue factor
has degree d paid for a field of degree up to d! (table, second row). The trace integrals (Combot Thm 1,
`TraceIntegrals.m`, between the orbits and the Q-basis) take the generators of the trace divisors over the field
of one residue and combine them by a rational linear system, verified by an exact zero residual: 30-47x faster
on the quartic witnesses (over 70x on the quintic, whose splitting field did not finish in 900 s), the answers
15-90x smaller; cubic factors keep the Q-basis
(`"TraceIntegralMinDegree"`). Not over Q(parameters) (TRAGER_PLAN.md, "The log part from the trace integrals").
Tests: `trager_trace_integrals_tests`.

Before that change: The residue-degree axis and the y-degree axis run through the
general engine's residue fields and ideal arithmetic; the constants axis through constNF records
(the 2-12x over-Q cost of TRAGER_PARAMETERS 33.5).

#### R4-A04 / A05. An algebraic part beside a log part is the expensive combination
- A genus-25 cube-root curve with torsion of order 39: `dlog/13` alone takes 1.3 s (832 leaves).
  `dlog/13 + D[x y^2]` takes 395 s and gives 67,546 leaves, 208 s of it in `complexStretchForm`.
- `D[Log[1 + x y]]` plus an algebraic part, on 5th and 6th roots: 45-80 s, against about 0.1 s
  without the log.

**Status: open (w6).** Not reached; `complexStretchForm` should get a cost guard tied to the answer's
size (208 s of 395 s on A04) before any algorithmic change.

### Definite integrals (minor)

#### R4-B04
- `1/((x - 1)^(2/3) x^(1/3))` on [-2, 3] stays unevaluated after 7.8 s. The true value is
  -0.134881467469... - Pi I.
- `Sqrt[x] Sqrt[x - 1]/(x^2 + 1)` on [-3, 3] stays unevaluated.
- `Sqrt[1 + 1/x]/(x + 2)` on [-1, 1] stays unevaluated and leaks `Power::infy` and `Infinity::indet`.

  **Status: the leak is fixed (w8, test group b04).** It came from King's rule (integrate_king.c),
  whose midpoint probe f(x) + f(a + b - x) at x = (a + b)/2 = 0 is a pole; the probe and its samples
  are muted (Quiet and the arithmetic mute, so neither the terminal nor an enclosing Check sees them).
  The Newton-Leibniz numeric samples and limit probes got the same mute. The value still declines.
- `Sqrt[x^3]/(x + 1/2)` on [-3, 2] diverges, but is returned unevaluated with no `Integrate::idiv`.
- Under `Method -> "Trager"`, `Sqrt[x - Sqrt[x^2 - 1]]/x` on [-3, -1/2] aborts at 40 s, and
  `(x - Sqrt[x^2 - 1])^(1/3)/x` on [-4, -1/2] stays unevaluated. Automatic answers both correctly
  in about 0.25 s.

**Status: open (w8) except the leak.** The first case is a jump at two branch points: the antiderivative
`-Sqrt[3] ArcTan[1/Sqrt[3] + 2 (x/(x - 1))^(1/3)/Sqrt[3]] - Log[...] + Log[...]/2` gives
F(3) - F(-2) = -0.1349 + Pi I against the true -0.1349 - Pi I: Newton-Leibniz must add the jumps at
x = 0 and x = 1 (total -2 Pi I), where `Limit` from both sides is what it needs and declines.
`Sqrt[x^3]/(x + 1/2)` on [-3, 2] now says `Integrate::idiv`.

**Status: fixed (unreleased, after v0.7335).** All four remaining cases evaluate and agree with
NIntegrate, split at the branch points, to 1e-39 or better. The Newton-Leibniz jump
correction now runs for every method. Its pieces end at the branch points of f. At each
branch point the jump `F(p+) - F(p-)` comes from exact one-sided values computed node by node
(`nl_side_value`), and the cross-check is split there. Details are in the changelog of the
week of 2026-12-14. Tests: `tests/test_integrate_branch_jumps.c`.

### Outside the claimed class (needed for completeness over Qbar(params)(x))

#### R4-C08
- `Together[D[Log[1 + Sqrt[x + Sqrt[x^3 + a]]], x]]` hangs: still running at 120 s, twice. With
  a = 1 it takes 0.15 s. The run stalls after `generalBasisLogPart` over Q(a).
- `1/(x (x^3 + a)^(1/3) Sqrt[x + 1])` spends 21 s before reporting incomplete (a compositum over
  Q(params), Validate.m:62).
- Pi together with E gives `Trager:radicand-not-rational`; `Sqrt[2 a]` gives
  `Trager:algebraic-constant`. Both are as documented.

**Status: recorded (w9).** Design note in docs/notes/TRAGER_PARAMETERS.md, section 34. Nothing here
changed in this round.

---

## Soundness hardening (no failing input; cheap and worth doing)

Reviewers A and D independently flagged the first item.

1. **The holomorphic-residual certificate is not self-checking.** Pipeline.m:390 and
   GeneralPipeline.m:628/750 declare "the remainder minus the log part is a nonzero holomorphic
   differential" after checking only that it is nonzero. A bug in a principal generator, or residues
   that fail to cancel at the fibre over x = c (the orbit route), would become a false NonElementary
   instead of an internal error. **Assert integrality at every finite place and at infinity before
   throwing.**

   **Status: fixed (w2, test group hardening).** `assertHolomorphic` (Pipeline.m) runs before every
   "nonzero holomorphic differential" certificate (radical: no residues, quadratic orbit, Q-basis,
   orbit; general: no residues, orbit, Q-basis). With Dn the least denominator of the residual's
   coordinates on the integral basis, a dx is holomorphic at the finite places exactly when Dn is
   squarefree and G = Dn a vanishes at every place over a root of Dn (tested as G^n in Dn O); at
   infinity `regularAtInfinityQ` / `differentialRegularAtInfinityQ`. A failure is the internal error
   `CertificateResidualNotHolomorphic`. It found a false certificate at once: `TragerIntegrateCurve`
   accepted an integrand that is not a function on the curve (a radical of x beside y,
   `(1 + x^3)^(3/2)` on y^2 = x^3 + 1) and said "not elementary" for an elementary integrand. Such
   integrands are now declined (`curveRationalFunctionQ`).
2. **`curveAntiderivativeQ` for answers containing a RootSum** (Pipeline.m:765) is the only
   non-exact verifier on an answer path: 3 points, every branch, 1e-25. Replace it with an exact
   check (the RootSum derivative collapses; the degree >= 8 collapse is follow-up (f)), or add
   points and precision.

   **Status: fixed (w2).** `rootSumTrace` replaces a RootSum whose summand is rational in its root by its
   exact trace (inverse modulo q, Newton power sums), so the zero test modulo the curve is a proof. It is
   bounded (degree <= 6, 2 CPU s: the extended gcd over Q(x, y) of a degree-8 summand did not finish in
   60 s); past that the point test runs at 6 points, 60 digits, below 10^-40 (was 3, 40, 10^-25).
3. **`generalOrderModPGiven`** reads the Weil bound's residue degree as `Lookup[md, "f", 1]`. A
   record that lacks "f" would silently use the bound for q instead of q^f. Assert that the key
   exists.

   **Status: fixed (w2).** Both readers (`generalOrderModPGiven`, `generalModPClassNumber`) assert it.
4. **`residuePolynomialMemo`** is keyed without the constant field. It is scoped to one descent, so
   this is probably harmless, but check it against the D01 lesson.

   **Status: fixed (w1).** Keyed with `tragerExtension[]` as well.

## What held up (the next round can go elsewhere)

- **Certificates.** No false NonElementary on any input built to be elementary:
  - Abel/Pell units on hyperelliptic curves of genus 2-14, orders 5-29, including a forced rational
    root of D (the reduced-frame route), Kedlaya at p = 23 and 29, constant multiples, and an added
    exact part;
  - superelliptic units with m = 3, 4, 5, up to order 39 at genus 25 (Gaudry-Guerel), and the same
    unit on a sheared plane-curve model (the Tuitman range);
  - residue fields of degree 4-8, including residues at branch places;
  - constant-field-extension curves over Q(√2), Q(i), Q(√-3) and a sextic field;
  - Hermite certificates on 8 non-monic or singular-at-infinity curves;
  - elementary plus holomorphic parts;
  - 25 fuzzed general curves with constants;
  - bad small primes (the search correctly skipped to 59/73 and 79/83).
- **Branches.** Products and quotients of radicals: Sqrt[x] Sqrt[x-1], (x^3)^(1/3), Sqrt[x^2],
  Sqrt[1/x] alone, Sqrt[-2x], (I x)^(1/3), Sqrt[2 x^2]/x. Also Unnest.m denestings checked in all
  quadrants, integrands that are zero or rational on one branch only, elementary composita, and 25
  definite integrals (across jumps, with complex endpoints, and correct idiv refusals).
- **Input forms.** AlgebraicNumber, Surd, Exp[Log[x]/3], Sqrt[x]^3, ((x^2)^(1/2))^(1/3),
  (x + Sqrt[x])^(2/7) (NonElementary, as Chebyshev's criterion predicts), 10^300 coefficients, five
  radicals, Root constants of degree 9-12, (1+2I)^(1/3), triple-nested constant radicals.
- **Scaling** in genus, coefficient height and number of radicals. Kubert torsion orders 5-9 at
  large heights take 0.3-0.6 s. Most textbook integrals come out at FriCAS's size or smaller.
- **Session dependence** within one constant field (24 integrands over Q(√2) in one session).

Notes for the next round:
- A bare c dlog(u) is answered by the LogDerivative screen before any torsion code runs; add an
  exact part or a second log to reach the certificates.
- Together on answers with Root constants can show a spurious ~1e-6 residual from cancellation;
  check the raw derivative.

---

## Roadmap to a complete implementation (prioritised)

Ordered by severity times reach. Each workstream names its findings and the test to add.

1. **Caches keyed by meaning, not by spelling** (R4-D01). Key `generalClassNumberMemo`,
   `generalRationalModel` and `generalTuitmanBound` on the reduced curve (or on the constant field
   and the images of its constants). Audit every `f[...] := f[...] =` memo in src/internal/trager
   for the same fault. Test: both integration orders in one process. *Small; do first.*
2. **Self-checking certificates** (the hardening items above). Make the holomorphic-residual
   certificate assert regularity; make the RootSum verifier exact. *Small; closes the only
   remaining paths from a bug to a false verdict.*
3. **One constant-aware decision core** (R4-C01, C02, C04, D02, D03, A01). The radical engine's
   `traceCertificate`, `generalTorsionFallback` and `rationalResiduePrincipalQ` work over Q only;
   the general engine has constant-aware versions. Either delegate to them whenever constants are
   present, or port them. Also:
   - build K0 from the curve's own constants;
   - in `fieldOfRoot`, take the norm route over constNF;
   - for components of degree 1 in y, integrate once over Q(c) instead of interpolating.

   Count in-class budget declines (TorsionModP.m:380, Jacobian.m:330/344) in the completeness
   ratchet, so that a decline like C02 is visible.
4. **Log part on the whole curve, not per component** (R4-E01, E02; the M1 claim end to end).
   Keep Hermite reduction per component if that is cheaper, but compute one residue polynomial and
   one log part for the whole integrand, and run the trace certificate once, after the constructive
   attempt rather than before it. The general engine already does this and is 100-300x faster on
   E01. **Evaluate routing every superelliptic integrand with an irrational residue to the curve
   engine** before writing new code.
5. **Front end: radicals as a multiplicative basis** (R4-B01, B02, C03, C06, C05).
   - Reduce radicands modulo q-th powers and constants, with the root of unity between a user
     radical and its basis monomial carried as a locally constant parameter (the
     `perfectPowerRadicals` mechanism, generalised). This removes the false identification of b
     with 1/b and the "compositum" declines for Sqrt[-x] beside Sqrt[x].
   - Take k for `xPowerReduce` from the gcd of the exponents of x.
   - Turn `Root[p(x, #), k]` into a curve with a piecewise-constant branch.
   - Let `TragerIntegrate` reach the general engine, or narrow the claim.
6. **Cost cliffs** (R4-C07, A02, A03, A04, A05, D04).
   - A02 is in the rational integrator (Lazard-Rioboo-Trager on a repeated residue factor). Fix it
     there, since every method inherits it.
   - A03: profile the order-1 generator over Q(√-3).
   - A04: `complexStretchForm` takes 208 s of 395 s.
   - C07: residue degree 12-14 at genus 1, degree 8 in y, and constants in the curve equation
     cost 2-12x the over-Q time.
   - Use timestamped prints for profiling (trager_profile.m misses in-flight calls).
7. **Presentation** (R4-E03, E04, E05, E06, E07, B03, B05; R3 D10 is still open).
   - Name a shared real root once (E03).
   - Guard `arcTanhPair` against N + D = 0 (E04; a one-line bug).
   - Cancel the ArcTanh candidate modulo the curve before comparing sizes (E05).
   - Tidy inside function arguments (E06).
   - Allow a two-step lookahead in the merge and half-angle passes (E07).
   - Make the algebraic part continuous by dropping the stray locally constant multiple (B03).
   - Add a pass that merges RootSum families over the same polynomial. **Done (M8, test group
     merge):** `rootSumMerge` (LogToArcTan.m) in presentLogsPre writes a family over another's
     polynomial when a rational map of the roots (a coefficient of the other's body times a rational,
     checked exactly modulo its polynomial and injective on its roots) carries one root set onto the
     other; only for degree >= 4 (cubic and quadratic families are written out in radicals family
     by family, and a merged cubic body came out 35 times larger under GeneralisedGunther) and only
     when the integers shrink. The tower example `x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]])`: two degree-12
     families (one with 30-digit logand coefficients) -> one family over `Z^12 + 2 Z^11 - ...`,
     integers of at most 4 digits; 760 -> 871 leaves (the merged body carries both logands), 1,705 ->
     1,437 characters, 17.7 -> 2.3 s (the presented answer verifies in 0.5 s instead of 10 s).
   - Present the curve engine's own answers: they currently come out as norm/generator.
   - Recover the welz and (x^4 - Sqrt[3]) form regressions recorded in TRAGER_PLAN.
8. **Definite integrals** (R4-B04). Find out why Newton-Leibniz declines on these Trager answers;
   route `Integrate::idiv`; stop the `Power::infy` leak.
9. **Outside the class, for completeness over Qbar(params)(x)** (R4-C08, TRAGER_PARAMETERS):
   the log part over Q(a) for nested radicals, composita over Q(params), Pi together with E, and a
   radical of a parameter.

After workstreams 1-5 land, re-run this round's reproducers (the session scratchpad, or rebuild them
from the inputs above) as tests/test_trager_adversarial_r4.c, one ctest group per finding, as round 3
did.
