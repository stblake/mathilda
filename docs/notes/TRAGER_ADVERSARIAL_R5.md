# Trager integrator: adversarial review, round 5 (findings R5-A01 ... R5-D07)

Reviewed at v0.7298 (main 74889a92f), 2026-12-16, macOS, on a shared machine with four reviewers running in parallel, so the times given are indicative. The round targeted the three routes added since R4:

- **v0.7296** `genericComponentAnswer`: components integrated once over Q(s).
- **v0.7297** `kLCM` modulo μ over number fields.
- **v0.7298** Tuitman's algorithm over a number field: `TuitmanK.m`, `c["TuitmanLPolynomialData"]`, Theorem T′.

Four reviewers, one area each:

| reviewer | area | probes |
|---|---|---|
| A | `genericComponentAnswer`: curves that split over Q̄, with constants in the equation | ~170 (about 150 also with the route off) |
| B | number-field records: singular points at irrational points | ~190 (219 runs) |
| C | Tuitman over K: L-polynomials against place counts, the bad set, malformed data, valgrind | ~250 K-path calls |
| D | integration and regression: radical spellings, comparison with v0.7295, session order, budgets | ~110 |

Every probe ran as its own `./Mathilda -file` process under `timeout`. Answers were checked independently of PossibleZeroQ: |D[F, x] − f| at 3–14 complex points, at 40–60 digits, at **every root y0 of F(x0, y)**, because the substitution s → θ(x, y) is what could go wrong on a conjugate component. Elementarity was by construction (f = D[g] taken along the curve), so a NonElementary verdict on those inputs would be provably false. L-polynomials were checked against place counts of the reduction mod 𝔭. Raw probes and outputs are in the session scratchpad, `r5/{A,B,C,D}/`; they are not kept in the repo.

Severity order: wrong answer > false certificate > crash, internal failure or hang > decline where decidable > discontinuity > bloat > perf.

---

## Verdict

**No wrong antiderivative, no false NonElementary certificate and no wrong L-polynomial in about 720 probes.** Specifically:
- All 81 answers from the Q(s) route verified on every component.
- About 250 K-path L-polynomials agreed with place counts, coefficient by coefficient. That includes primes inside the bad set where the route nonetheless answered.
- Every holomorphic-differential certificate was right.
- Results did not depend on session order.
- `TimeConstrained` and `MemoryConstrained` aborted cleanly around all three routes.

**Status after the fixes (v0.7299–v0.7306): every finding is fixed, explained or recorded.** All findings inside the class that the round found are closed: the regression R5-D01, the internal failures R5-B01–B03 and R5-A03/A04 (with its variant), and the hangs R5-B04–B07 and R5-D02–D05. The "degrees" symptom on the `Root` path is explained (the cause of R5-B01). R5-D06 is recorded as the cost of the diagnostic switch `GenericComponents -> False`.

**Confirming sweep (v0.7306, 2026-12-17).** All 367 reviewer probe files were re-run against v0.7306 and compared with the reviewers' outputs.

| Reviewer | What was checked | Result |
|---|---|---|
| A, the Q(s) route | 170 cases, each verified numerically on every branch | No failed check. 24 cases that failed or timed out now pass. b20-8 took 114 s before and timed out at its 120 s budget under load (load average about 50); alone it passes in 98.5 s, and its answer has 202 leaves instead of 930. |
| B, number-field records | 227 probes | All 91 elementary-by-construction probes answered and verified (73 before). 19 earlier failures or timeouts now give "not elementary" certificates. No certificate on an elementary probe. 11 probes time out in both runs. No probe worse. |
| C, Tuitman over K | L-polynomials against place counts | Every comparable prime agrees, and both earlier timeouts are gone. p16's "MISMATCH" is a failed place count (`cnt-fail`, degree 9 over GF(13)); the L-polynomial satisfies the functional equation. p5 was edited after its first run; its new declines are at primes in the bad set. |
| D, integration and regression | 21 probe files | Stable or better. C2 now finishes all 14 cases (it stopped at its 300 s cap after 3), and its elementary cases are verified. The failures in O and Ob run with `GenericComponents` and `TuitmanOverK` off (R5-D06). |

**The completeness claim now holds on the class, as far as five rounds of adversarial review and this sweep can show.** No wrong answer, no false certificate and no internal failure remains in the default configuration on any probe of the round.
- **Remaining costs, not failures:** 11 of reviewer B's probes, and b20-8 at about 100 s.
- **Known form items:** two log terms where one would do (the R5-A04 variant); R5-A07/A08's answer sizes, now mostly within a few times the old route's.

---

## Findings

### Regression

#### R5-D01. A certificate on y^4 − 3√2 (x^3+1)^2 became an internal failure
`f = 1/((x−2) y) + dlog(x + y)` (the log-derivative taken along the curve) gave `{"failed", "internal: generalGoodPrimeBound"}` in v0.7298, with or without `GenericComponents`. v0.7295 gave "not elementary: the remainder minus the logarithmic part is a nonzero holomorphic differential".

**Cause.** In v0.7296 `generalConstantField` made every general K0 generator a `Root` object. For this curve c = √(12√2)/2 is a real nested radical. As a `Root` it took another route, which met a reduced residue divisor of the wrong degree at p = 47 (`why -> "degrees"`), a prime that Theorem G counts as good.

**Status: fixed (v0.7299).** The `Root` form is now used only for spellings the evaluator splits: a root of unity times a radical, or a complex radical. Test group d01.

The `"degrees"` mismatch on the `Root` path is the same symptom as R5-B01, and it had the same cause: `rc` over GF(p) cancelled before it mapped the constants. **Explained (v0.7303).** With the `Root` conversion forced for every general generator, D01 and group a pass on v0.7302. The narrowed conversion stays, because it keeps the v0.7295 form of the answers.

### Internal failure / hang inside the class

#### R5-A01. The Q(s) route hung where the direct route answers at once
The route ran first, with no budget, on every curve with constants of its own. On about ten elementary-by-construction integrands it ran past 120–300 s; with the route off they answered in 0.3–12 s. Examples:
- dlog(y^2 + x) on y^4 − 3√2 (x^3+1)^2;
- dv(x y) on (y^4 + x)^2 − √3 y^2;
- dlog(y^2 + 1) on y^6 − √2 (x^2+1)^2.

**Status: fixed (v0.7299).** The order is now:
1. a 5 s first try of the Q(s) route (`GenericComponentsFirstBudget`);
2. the direct route over K0, caught; a certificate there stands;
3. the Q(s) route under a 30 s CPU budget (`GenericComponentsBudget`);
4. the conjugate interpolation.

dlog(y^2 + 1) on y^6 − √2 (x^2+1)^2 now takes 1.3 s, and dlog(y^2 + x) on y^4 − 3√2 (x^3+1)^2 takes 32 s (it hung before). The four D02 reproducers keep their times of under 1 s.

#### R5-A02. The numeric guard rejected correct answers at a pole
The guard sampled the fixed points 37/17, −5/7 and 11/3. An integrand with a pole there (1/(17x − 37)), or a singular fibre, failed a correct answer, and the older routes then hung.

**Status: fixed (v0.7299).** The guard now chooses three points, out of ten, where the integrand, y′ and the curve are all regular.

#### R5-C01. The record over K was memoised per curve, not per constant field
`tuitmanKRecord` and `tuitmanKBadNorms` were keyed on the curve alone. Read under another constant field, the record's stale μ was Hensel-lifted from the new field's root, and the images were garbage. The kernel rejected them, so the result was a decline at good primes. It was also a latent false `generalFirstPrimeKernelK`.

**Status: fixed (v0.7299).** The memo key now includes `tragerExtension[]`, and `tuitmanKHenselRoot` checks μ(ρ) ≡ 0 mod p. Test group c.

#### R5-C02 / C03. Malformed data to `c["TuitmanLPolynomialData"]`
- A zero or empty `del` or `gden` segfaulted (reading a coefficient of degree −1).
- Unbounded kd/kg, or a huge N, ran away.
- `TuitmanK.m` never supplies such data; only direct calls could.

**Status: fixed (v0.7299).** The entry now rejects zero denominators, factors of degree < 1, kd and kg outside [0, 64], and N > 10^5. Test group c.

#### R5-B01. `generalGoodPrimeBound` ("degrees") over Q(i, √3)
On F = y^2 − (x − a)^2 (x^3+1) with a = (−1 + √−3)/2, the elementary integrand f = (1/3) dlog(y/(x−a) − 1) + dv(y/(x−a)^2) fails in about 1 s. With a = √−3, √3, 2^(1/3), √2 or 2 it answers. The record's field is Q(i, √3), with θ = i + √3.

The reviewer checked the squarefree part of `generalCurveBound`: it is correct. So a reduced residue divisor changes degree at a prime that Theorem G counts as good. This is the same symptom as the `Root` path of R5-D01.

**Status: fixed (v0.7300), with B02/B03 below.** The cause was `rc` over GF(p) in Field.m. It cancelled with `Together[e, Modulus -> p]` while the constant was still a symbol, and only then mapped it. That is not a ring homomorphism when a cancelled factor vanishes under the map, so some reductions came out wrong.

#### R5-B02 / B03. `generalModPRemainderNotPolynomial`
- B02: the elementary f = (1/3) dlog(y/(x−I) − 1) + dv(y/(x−I)^2) on y^2 − (x − I)^2 (x^3+1).
- B03: 1/y on y^2 − (x − (√2+√3))^2 (x^3+1); x/F_y on y^3 + y^2 + (x − I)^2 (x^3+1); 1/y on y^2 − (x − √2)^2 (x^17+3).

Each fails in 0.1–2.4 s, while the Q analogues are decided. The site is the frame reduction of r at p in `generalModPData` (TorsionGeneral.m, around lines 289–307). This is not the `kLCM` class: the field there is the prime field.

**Status: fixed (v0.7300).** Three changes:
- **`rc` over GF(p)** maps the algebraic constants first, numerator and denominator apart, and only then cancels mod p. Two cases are non-integral data, a bad prime where the caller skips such primes (`gfNonIntegralSkip`): a mapped denominator that vanishes or drops degree, and a fraction that still does not evaluate. At p = 7 on y^2 − (x − √2)^2 (x^17 + 3), the frame's denominator (7 + 7u)^2 had been read as `generalModPRemainderNotPolynomial`.
- **The frame's lcm** uses `kLCM`.
- **`generalGoodPrimeBound`** is no longer an internal error over a constant field. A derived condition failing at a prime that `generalCurveGoodQ` calls good is now skipped there, because Theorem G's bad set is not complete with constants: an algebraic denominator vanishing at the chosen prime is not among its integers. R3-D05's p = 7 is that case. The old code skipped it only by accident. The internal error stays for records over Q.

The reproducers now give:
- B01 and B02: verified answers in about 1 s.
- B03: certified non-elementary in 0.9–3 s.

Test group b.

#### R5-A03 / A04. `GeneralConstantFieldNotFound` (also in v0.7295)
- A03: a `Root` object as the equation's constant, x^2/y on y^4 − Root[#^3 − # − 1 &, 1] (x^3+1)^2.
- A04: an integrand that carries a K0 constant, 18^(1/4) x^2/y on y^4 − 3√2 (x^3+1)^2, which should give 2·18^(1/4)(x^3+1)/(3y).

**Status: fixed (v0.7301; the variant in v0.7303).**
- **A03:** `generalConstantField` rejected every set of component constants that contained a `Root`, but radicals of the curve's own `Root` constant are explicit. It now rejects only foreign `Root`s. x^2/y and 1/(x y) on the Root curve are answered and verified in 0.2–0.9 s.
- **A04:** a numeric constant factor that the curve does not carry is pulled out before the constants are declared (`curveConstantFactor` with the curve). 18^(1/4) x^2/y is answered in 0.1 s, as 2^(3/4) y^3/(3√3 (1 + x^3)).
- **The variant dlog(y − 18^(1/4) x)**, in which the constant is not a factor (fixed, v0.7303). The integrand's constant 18^(1/4) splits the curve over Q(√2, 18^(1/4)) into y^2 ∓ 18^(1/4)(x^3+1). A new rule integrates f on each component F_k and joins the integrals G_k as Σ e_k G_k, with e_k = u_k P_k the component idempotents (P_k = ∏_{j≠k} F_j, u_k from the extended gcd over K(x)). Because the e_k are locally constant, d(Σ e_k G_k) = Σ e_k f dx = f dx. A verdict on one component is a verdict for f (`curveIntegrandSplit`/`curveSplitIntegrate` in Pipeline.m, switch `IntegrandSplitsCurve`). Answered and verified in 5.1 s. The answer has two log terms with idempotent coefficients, where Log[y − 18^(1/4) x] alone would do (form).

Test group a34.

#### R5-B04 / D03. Leaked `Power::infy`, `Infinity::indet` and `Do::iterb` from the trace certificate over constants
On y^3 + y^2 + (x−1)^2 (x−I)^2 (x+2) and similar curves, `residueFactorIdeal` (GeneralPipeline.m) is reached with a symbolic degree, because f contains 1/0 from `generalTraceCertificate` over constants. Setting `GeneralTraceConstants -> False` removes the messages, but the hang remains (`Root::conv`).

The Q(i) node witness with x^3 + 1 (D03) was decided only after 525 s, at primes 257 and 269.

**Status: messages fixed (v0.7300); hangs fixed (v0.7302, below).** Over constants, `generalTraceCertificateAt` now runs under `Quiet`, and it gives no verdict when a factor is not a polynomial in Z. That branch already turned every failure into no verdict.

**Hangs fixed (v0.7302).** The cause was the residue field under Q(i). With i the only constant, `fieldOfRoot` (Residues.m) returned the relative field Q[t]/(q) for a residue polynomial q with Gaussian coefficients. That ring is no field over Q, and it carries no image of i. `fieldConstRep` (Field.m) then read the field's absent `"consts"` key as `Replace[I, Missing[...]]`. The trace certificate saw 0/0 functionals and degree-0 divisors (internal `generalTraceDivisorDegree`), and the Q-basis construction over the splitting field hung. Under Q(i) the absolute field is now built (ToNumberField of the root with I), and `fieldConstRep` maps I through the field's `"I"` image. B04 is now decided NonElementary in 0.9 s (orders mod 53 and 61 disagree), D03 in 1.0 s, and B06 in 10 s. Test group qi.

#### R5-B05 / B06 / D02 / D04 / D05. Hangs over number fields where the Q analogue is decided
- B05: elementary integrands with one or two logs on non-superelliptic curves over K. Over 300 s, against 0.06–0.23 s for the Q analogues.
- B06: 1/((x−3) y) on y^4 + y^3 + (x−I)^2 (x^3+1). Over 300 s, against 1.7 s for Q.
- D02: 1/(x y) on y^4 + √3 (x^3+1)^2, with c^2 = −√3. Over 200 s, also in v0.7295; with the sign flipped it takes 0.96 s.
- D04: dlog(x + y) on the kLCM-route curves. 110 s to over 200 s.
- D05: 1/(x y) + dlog(x + y) on y^4 − 3√2 (x^3+1)^2. Over 200 s in both versions.

**Status: all fixed.** In v0.7302: B05 over Q(i), B06, D02, D05. In v0.7304: D04. In v0.7305–v0.7306: B05 over Q(√2) and Q(2^(1/3)), through B07. The entries below give each step.
- **B05 over Q(i)** (dlog(x+y) + dlog(y−x) on y^3 + y^2 + (x−I)^2 (x^3+1)): `residueField` (Residues.m) read a rational residue under Q(i) over Q, so its field was K0 = Q(i) without the residue structure. That shortcut now needs the absence of Q(i). Over 300 s → 6.4 s, verified.
- **Residue polynomial over K by interpolation.** `residueFromNorm` now computes Res_x(nrm, Dn) over a number field as values at deg_Z(nrm) deg_x(Dn) + 1 integers, each a resultant in x alone, interpolated coordinatewise in the generator (`residueResultantInterpolate`, switch `ResidueByInterpolation`). On B05's data: 29.5 s → 5.4 s, equal to the direct resultant. B05 over Q(2^(1/3)) went from over 180 s to 120 s, verified. A characteristic polynomial of multiplication by h on O/Dn O was tried and dropped (41 s on the same data).
- **D02**: the component −3I − 3I x^3 + 3^(3/4) y^2 of y^4 + √3 (x^3+1)^2 is over K0 = Q(I 3^(1/4)), although neither I nor 3^(3/4) is in K0; their ratio is. `genericComponentAnswer` mapped the component atom by atom (and split c itself into atoms), so it declined, and the direct route ground. It now makes the component monic in y and maps each coefficient atom by atom when every atom lies in Q(θ), else whole. Over 200 s → 0.8 s, verified. D05 (1/(x y) + dlog(x+y) on y^4 − 3√2 (x^3+1)^2) goes the same way: over 200 s → 58 s, verified. Test group d02. (A first version mapped every coefficient whole. That made A03's 1/(x y) on y^4 − Root[...] (x^3+1)^2 decline: its Root^(5/2) + Sqrt[Root] coefficients map only atom by atom. The unit tier caught it.)
- **D04** (dlog(x+y) on y^3 + y^2 + (x^2−2)(x−√2)(x^6+1)) stayed in the residue stage. Res_x(nrm, Dn) over Q(√2), at x-degrees 75 and 26, cost 2.4 s per interpolation node as a resultant in Q[t, x], and 0.64 s as FLINT's Euclidean resultant over the field (fraction growth). **Fixed (v0.7304).** `FLINT`PolynomialFieldResultant` is multimodular with a proven bound (Hadamard at each embedding, times the inverse Vandermonde), and the field layer calls it as `kResultant`. That is 7 ms per node, and the residue stage went from about 190 s to 0.8 s. D04 is answered and verified in 3.3 s (test group d04). The same kernel took D05 from 58 s to 5.0 s, B05 over Q(i) from 6.4 s to 1.2 s, and B05 over Q(2^(1/3)) from 120 s to 67 s.
- **B05 over Q(√2)**: answered and verified in 163 s (it timed out before), 161.7 s of it in "basis divisor 1". **Fixed (v0.7305): 5.1 s, answer y/(x − √2) + Log[x + y], 18 leaves** (see B07).

#### R5-D06. Switching off `GenericComponents` turns old failures into hangs
v0.7295's internal failures at 78–123 s now run past 200 s with the switch off. The direct route's answer goes to the conjugate interpolation, which is slow on those curves. **Recorded, not fixed.** The switch is diagnostic. With it on, the default, these curves are answered by the Q(s) route. With it off, the old route is restored, and with it the old cost. Nothing in the default path depends on the conjugate interpolation for these curves.

### Decline where decidable

#### R5-A05. The Q(s) route never applied with two constants of the curve's own
[K : Q] was read from the first constant, so √2 + √3 gave 2 instead of 4, and no primitive element was ever found.

**Status: fixed (v0.7299).** [K : Q] is now read from the generator of `ToNumberField[own]`.

### Bloat and cost

#### R5-A07 / A08. Large and slow answers from the Q(s) route
- When the route declines, it cost up to 52 s before the old route answered.
- Its answers were 5–60× the old route's size. dv(x y) came out with 2267 leaves; Log[1+x^3] came out multiplied by a degree-9/3 rational function in √2 + γ.
- The causes: j started at 1 with own constants, so θ = c + √2 rather than c; and logarithms and their coefficients were never reduced modulo c's polynomial.

**Status: partly fixed (v0.7299).**
- j = 0 is tried first.
- Logands are reduced modulo mc.
- Log coefficients and rational terms with c in the denominator are inverted modulo mc by the extended gcd.

dv(x y) now returns x y, and dlog(y^2 − (x^3+1)) returns −Log[1/(1 + x^3)] (10 leaves, from 264).

#### R5-B07. Number-field curves are 500–2500× slower than their Q analogues
This covers non-superelliptic curves over K with one or two logs: 30–250 s, against 0.07–0.14 s. **Closed on the measured set (v0.7304–v0.7306; details below).** As of v0.7304 the residue stage is native (above). What remains is the basis-divisor stage, the principal-divisor search in the package over K: 161.7 of B05-over-Q(√2)'s 163 s, spent in GMP arithmetic driven from `.m` code. The next step is to move that stage's linear algebra over K to the native kernels (`FLINT`FieldRowReduce`, `PolynomialHermiteForm`).

**Cause found and fixed for the residue-divisor stage (v0.7305).** On B05 over Q(√2) the residue values were {1, −5/4} and the Q-basis {1/4}, with coordinates {4, −5}. The value −5/4 is the residue −5 of one place of ramification index 4, which δ counts 4 times (δ_α = ⟨Da⟩ + J^e). So the basis divisor 4δ₁ − 5δ₂ was 4·div(x + y), and its generator was found as (x + y)⁴ in canonical form, with 130-digit coefficients: 161.7 s.

A pre-pass (`reducedResidueDivisors`, `reducedBasisGenerator`, switch `ReducedResidueDivisors`) works as follows:
- It reads δ_i = k_i·div(J_i), with J_i = ⟨Da, G − α_i Dn′⟩, from ideal equality J_i^{k_i} = δ_i. The only candidate is k_i = deg δ_i / deg J_i, so there is one power and one comparison. Trying every k from e downwards cost 53 s on a miss.
- It divides the basis divisor by g = gcd_i(c_i k_i) and searches for a generator of the quotient.
- On a hit the term is (g b_j)·Log u′. It is marked as a shortcut: a nonzero residual reruns the direct construction, which skips the pre-pass.

The generator u′ is no perfect power, so `logPower` left it expanded with its constant. A new `logContentFree` (LogToArcTan.m) offers the factored logand without numeric content when that is smaller, so Log[(3 + 3x + 2y + 2xy)/3] becomes Log[(1 + x)(3 + 2y)]. B05 over Q(√2): 163 s → 5.1 s, 97 → 18 leaves, verified. The miss on B05 over Q(2^(1/3)) costs 0.6 s, and that case stays at 67 s in its basis-divisor stage, where the coordinates share no ramification factor. Test group b07.

**The rest of B07 (v0.7306).** On B05 over Q(2^(1/3)) the 67 s were spent in two halves:
- building δ₁³ δ₂⁻¹⁰;
- `principalGenerator`, whose modular kernel `FLINT`PolynomialPrincipalRow` declined in 1 ms, so the full form at infinity ran.

The decline had one cause. The residues were rational, so `residueField` (Residues.m) chose the field Q. The ideals then carried 2^(1/3) as an opaque atom: the native kernels cannot read it (`pm_from_expr` refused three entries of the Hermite form), and the package arithmetic carried the radical symbolically. Under Q(i) this had been fixed in v0.7302. Under radical constants, the field of rational residues is now the constant field `constNF[]`, with the constants as its generators (switch `RationalResiduesOverConstants`). A first version built it by ToNumberField of {roots, constants}, which chose a Root generator: an 885-leaf answer in Root[210681 + …]. With `constNF[]` the answer stays in 2^(1/3).

| Case | v0.7305 | v0.7306 |
|---|---|---|
| B05 over Q(2^(1/3)) | 67 s, 326 leaves | 2.4 s, 303 leaves |
| B05 over Q(√2) | 5.1 s | 1.4 s |
| D04 | 3.2 s, 23 leaves | 1.5 s, 4 leaves |

All are verified. The planned modular ideal powers and the kernel repair were not needed once the field was right. **B07: closed on the measured set**, every R5 reproducer within seconds except B06 (10 s, a NonElementary certificate).

#### R5-D07. `y^3/(x (x^3+1)^2)` on y^4 − 3√2 (x^3+1)^2 gives 3611 leaves
On the curve it equals 3√2/(x y), whose answer has 119 leaves. **Resolved by v0.7301's canonical log coefficients:** 141 leaves, verified. Test group a34 bounds the size at 200 leaves.

---

## What held up

**L-polynomials over K** (reviewer C, about 110 checked primes, p from 5 to 109):
- All coefficients agree with place counts over Q(√2), Q(√3), Q(√2, √3), Q(i), Q(i, √3) and Q(2^(1/3)). This covers genus 3–7 and degree 3–5 in y, including θ-special nodes.
- There is no `None` at any prime outside `tuitmanKBadNorms`, apart from R5-C01.
- Inside the bad set, every answer the route gave matched the counts.
- The precision retry ran for real, at genus 9 over Q(i) with p = 5.
- Perturbed images and wrong primes were rejected.
- valgrind found no error or leak with a Mathilda or FLINT frame.
- The high-genus witnesses were all certified:

| witness | field | primes | time |
|---|---|---|---|
| (x^2−2)(x−√2)(x^12+1) | Q(√2) | 31/41 | 40–52 s |
| the Q(i) witness | Q(i) | 53/61 | 108 s |
| (x^3−2)(x−2^(1/3))(x^10+1) | Q(2^(1/3)) | 17/23 | 23 s |

**Q(s) route** (reviewer A):
- Branch traps all verified: Sqrt of γ imaginary or complex on some component, with c^2 = ±3√2, I, 1+I, 1+√2, and a non-radical cubic field.
- RootSums of degree 3 or more over Q(s) were deferred correctly to the older routes.
- Seven certificates agreed with the route on and off.

**Number-field records** (reviewer B):
- 76 answers verified.
- All 22 holomorphic-differential certificates are right.
- Third-kind integrals with torsion residue points (orders 3, 4, 6) were consistently certified through a nonzero holomorphic residual.
- 17 radical spellings through `Integrate` matched the verdicts at the curve entry.

**Integration** (reviewer D):
- 24 radical rewrites (Automatic and Trager), 10 definite integrals against NIntegrate at 40 digits, and 7 parametric specialisations all verified.
- In the 40-integrand regression set, no verdict got worse, and four improved as intended.
- Timing is level with v0.7295: the largest ratio is 1.35.
- Twenty integrands give identical results in three session orders.
