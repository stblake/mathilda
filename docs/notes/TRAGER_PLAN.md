# Plan: Trager's algorithm (simple radicals) and Kauers' heuristic as `.m` Integrate methods


## Context

`packages/trager/` is an implementation (in the same language Mathilda uses) of Trager's 1984 algorithm for integrating algebraic functions over a simple radical extension `y^n = g(x)`, `g ∈ Q[x]`. It was written with Claude 4.6.

- It loads in Mathilda today and closes simple cases such as `1/y` on `y² = x² + 1`.
- It is not at Mathilda's testing, performance or soundness standard.

We will port it into Mathilda as native `.m` code under `src/internal/trager/`. It is exposed as two methods:

- **`Integrate[f, x, Method -> "Trager"]`**: the complete algorithm. Divisor construction, principal generators, and a torsion order decided by reduction mod p (Trager Ch 6 §2–3).
- **`Integrate[f, x, Method -> "TragerKauers"]`**: the same Phases 0–4 (validation through residues), with Kauers' 2008 Gröbner heuristic for the logarithmic part. It is fast and incomplete; any residue factor it cannot close makes the method decline.

**Excluded:**
- All Miller work (`MillerKauersLogTerms.m`, `IdealDecomposition.m`) and all Schultz work (`Schultz*.m`). Nothing from them is ported.
- The only helper Kauers borrowed from Miller, `millerBlockOrder`, is replaced by Mathilda's elimination-order `GroebnerBasis`.
- The package's `"Auto"` cascade, which runs Trager, then Miller, then Kauers, is dropped.

**Not in the Automatic cascade.** Neither method joins Integrate's Automatic cascade in this work. They are explicit methods only.

**Decisions already made by the user:**
1. The torsion order is bounded by reduction mod p (faithful to the thesis), not by the package's `k ≤ 12` search.
2. The two log-part engines are separate methods.

**References:**
- Trager thesis. Printed page = PDF page − 1.
- Bronstein's tutorial, §2.1–2.5 and examples 3–6.
- Kauers, ISSAC 2008. This is not in either PDF; the algorithm is taken from `packages/trager/src/KauersLogTerms.m` and must be checked against the paper.

## Ground truth from exploration

**Package review.** The pipeline is Phase 0 (validate, reduce, genus) → 1 (integral basis `w_i = y^i/d_i`, `d_i = Π p_j^⌊i e_j/n⌋`) → 2 (shift x = a + 1/z) → 3 (Hermite, diagonal congruences) → 4 (double-resultant residues and a Q-basis) → 5 (divisors / HNF over K[z] / normalize at ∞ / principal generator / torsion) → 6 (reassemble, LogToArcTan). Bugs to fix during the port:

| # | Bug | Where | Fix |
|---|---|---|---|
| B1 | Branch-place power raised to `n` rather than the ramification index `n/gcd(n,e_j)` | `Divisor.m:286` | Use the ramification index; per Trager pp.62–63 there is no residue at a branch place when all `e_j < n`, so assert this |
| B2 | `(-8)^(1/3)` misread as non-rational | `Reduce.m` | Use exact root extraction (`IntegerRoot`/`Power` on Rational with a sign check) |
| B3 | `normalizeAtInfinity` can produce fractional powers of z; it also uses `/. Infinity -> 0` | `Normalize.m` | Require integer exponents (scale columns by `n`) and handle infinite orders explicitly |
| B4 | A `$Unknown` verifier result is accepted as a generator | `PrincipalGen.m`, `Torsion.m` | Accept only rows integral at ∞ (the Ch 6 §1 theorem is exact, so no heuristic verifier is needed); check the log-derivative identity at the end |
| B5 | Places are enumerated over Q only | `PlaceOrder.m` | Not needed: the exact Ch 6 §1 test replaces place enumeration, so `PlaceOrder.m` is dropped |
| B6 | `residueQBasis` silently falls back to an identity basis when `ToNumberField` fails | `Residues.m` | Make this an explicit decline, never a silent identity |
| B7 | Kauers uses `First[G]` as the eliminant | `KauersLogTerms.m` | Select the element free of x and y |
| B8 | Kauers builds `Root[Function[t, gg], k]` for parametric `gg` | `KauersLogTerms.m` | Use `RootSum` for irreducible factors of degree ≥ 2 |
| B9 | Rule A is applied to a fixed point before rule B, never interleaved | `LogToArcTan.m` | Apply the two rules to a joint fixed point |
| B10 | `guard` is redefined on every call | `IntegrateTrager.m` | Make it a module-level helper |
| B11 | Surface form does not recognise Mathilda's `Power[_, 1/2]`; `x^(1/2)` with `x^(1/4)` is rejected | `Surface.m` | Unify radicals with the same radicand to the LCM of their indices |
| B12 | `zeroQ` runs `RootReduce` everywhere; `Simplify` sits in hot loops (multiplicity loop, `afValueAt`) | `Common.m`, `Residues.m` | Rational paths use `Together`/`PossibleZeroQ`; `RootReduce` only when there are algebraic coefficients; `Simplify` removed from loops |
| B13 | Multiplicity via repeated `D` + `Simplify` | `Residues.m` | Read multiplicities from `FactorSquareFreeList` |
| B14 | `afNorm` (`Det`) recomputed in the lucky-integer loop; A grows as A^k over torsion steps | `Divisor.m` | Compute the norm once via the resultant; reduce h mod A after each step |

**Mathilda state (v0.6081).**
- Present and working: Catch/Throw, Reap/Sow, Association/Lookup, ToNumberField/AlgebraicNumber, MinimalPolynomial, RootReduce, Resultant, `Factor`/`FactorList` with Extension, FactorSquareFreeList, RowReduce/NullSpace/LinearSolve, OptionsPattern/OptionValue, Check/Quiet/Message, ConstantArray, MapThread, UnitVector, `PolynomialGCD[…, Extension -> Automatic]`, `PolynomialGCD[…, Modulus -> p]`, and GroebnerBasis (lex, elimination).
- Missing or diverging:
  - `Failure` and `FailureQ`.
  - `PolynomialExtendedGCD[…, Extension -> …]` stays unevaluated. Over algebraic coefficients it works without the option, so the port never passes it.
  - Matrix `MonomialOrder` is supported only in the plain form, so Kauers uses lexicographic elimination order.
- `mathilda-compat.m` is now obsolete: every shim hits `Protected`.

**Integrate glue** (C, minimal; `src/calculus/integrate.c`):
- `IntegrateMethod` enum :1340, `method_from_string` :1379, `Integrate::method` error string :2439, dispatch switch :2647–2722, `integrate_init` :2768, Integrate docstring method list :2818–2832.
- Pattern to copy: ParallelMixedTower. `pmt_lazy_load` :929 (`mathilda_load_module`), the thin builtin `builtin_integrate_pmt` (~:960, with `tc_async_defer_push` and `mth_msg_suppress_push`), and `try_parallelmixedtower` :1109 (decline rules).
- Definite integrals pass through to the indefinite method for free.
- Package convention: see `src/internal/mixed/ParallelMixed.m` (:60, :107, :3718). It uses `BeginPackage[..., {"Mathilda`"}]`, then `Begin["`Private`"]`, then `LoadModule["dir/X.m"]` for siblings **inside** Private, because short private *functions* do not resolve through `$ContextPath`.
- `makefile` install copies `src/internal/**/*.m` automatically. Add a comment at :676.

**FriCAS** is at `/opt/local/bin/fricas`. A non-interactive pipe works: `printf '…\n)quit\n' | fricas -nosman`. The pattern to reuse is `mixed/cas_compare.py:22–60`, which does `)set output algebra off`, `integrate(f,x)` and `unparse(r::InputForm)`.

## Design

### File layout: `src/internal/trager/`

Each file has a header block (purpose, thesis section and page refs) and a `::usage`-style docstring comment on **every** function: signature, inputs, output, invariants, thesis reference, complexity notes.

| File | Contents (ported from) | Thesis |
|---|---|---|
| `Trager.m` | `BeginPackage["Trager`", {"Mathilda`"}]`; usage for the public entry points `Integrate`Trager`, `Integrate`TragerKauers`; `Begin["`Private`"]`; `LoadModule` of siblings in order | — |
| `Common.m` | failure records (an internal `tragerFail[tag, info]` head, never leaked), predicates, `zeroQ` (tiered), coefficient-field record `{ext, modulus}` threaded through all polynomial ops | — |
| `Validate.m`, `Reduce.m`, `Genus.m` | Phase 0 (B2) | Ch 3 §3 p.39; Ch 2 §4 p.29 |
| `Basis.m`, `Arithmetic.m` | Phase 1. `afNorm` by resultant | Ch 2 §5 pp.30–31 |
| `Shift.m` | Phase 2: `a` avoids roots of the denominator **and** of disc(f) | Ch 4 §1 p.44 |
| `Hermite.m` | Phase 3 diagonal congruences; pole-at-∞ check wired in as a non-elementary certificate | Ch 4 §2–3 pp.44–50; Bronstein eq.12 |
| `Residues.m` | Phase 4: `R(Z)`, square-free multiplicities, Q-basis (B6, B13) | Ch 5 §2 pp.56–59 |
| `Normalize.m` | K[z]-HNF and normalize-at-∞, generic over the field record (Q, Q(α), GF(p)) (B3) | Ch 2 §3 pp.27–29; HNF p.25 |
| `Divisor.m` | descriptors (h, A), lucky integer, add/negate/scale (B1, B14) | Ch 5 §3–4 pp.59–63 |
| `PrincipalGen.m` | exact Ch 6 §1 principality test (B4) | Ch 6 §1 pp.64–65 |
| `TorsionModP.m` | **new.** Good-prime selection (no leading coefficient or denominator vanishes, integral basis and genus preserved, absolutely irreducible, residue minpoly has a root mod p); divisor good-reduction test (p.69 `d₁`, `q` construction, `g + c·p^k` model); order search over GF(p) for M = 1..(√p+1)^{2g}; two primes p and q; mismatched prime-to-pq parts → NonElementary; candidate `N = lcm` then one principality test of `N·D` over Q(α) | Ch 6 §2–3 pp.66–70; Bronstein p.19 |
| `TragerLogTerms.m` | Phase 5 (Trager): one divisor per Q-basis direction, then `TorsionModP` order, then generator | Ch 5–6 |
| `KauersLogTerms.m` | Phase 5 (Kauers): elimination GB for `R(t)`, a principal-power search per factor, `RootSum` output (B7, B8). Undetermined factor → decline | Kauers 2008 |
| `LogToArcTan.m`, `Reassemble.m` | Phase 6 (B9) | — |
| `Pipeline.m` | `tragerIntegrate[f, x, logEngine]`: phase driver; final check `D[result] − f ≡ 0` (exact, numeric fallback at 60 digits); returns a result, `nonElementary[...]`, or `decline[...]` (B10) | — |
| `Surface.m` | radical detection on Mathilda forms (B11); reduces `Integrate`Trager[f, x]` to the curve form | — |

**Dropped from the package:** `PlaceOrder.m` (B5, superseded), `Torsion.m` (replaced by `TorsionModP.m`), the `"Auto"`/`"Miller"`/`"Schultz"` options, the `"Parameters"` mode (parametric integrands decline in v1), and `mathilda-compat.m`/`load.m`.

`packages/trager/` itself is left untouched, as the reference.

**Field-generic polynomial layer.** HNF, normalize-at-∞, extended GCD and norms all take the field record. That lets `TorsionModP` reuse the exact same `Normalize.m` and `PrincipalGen.m` code over GF(p), passing `Modulus -> p`. The first step of that phase confirms which Mathilda polynomial builtins honour `Modulus`: `PolynomialRemainder`, `PolynomialExtendedGCD`, `Together`, `FactorList`, `Resultant`. A builtin that does not gets a small `.m` helper in `Common.m`, not a C change.

### Integrate glue (C, minimal)

In `src/calculus/integrate.c`:
- Add `METHOD_TRAGER` and `METHOD_TRAGER_KAUERS` to the enum, `method_from_string` and the `Integrate::method` string.
- Add `trager_lazy_load()` (`mathilda_load_module("trager/Trager.m")`).
- Add builtins `Integrate`Trager` and `Integrate`TragerKauers`. Give them Protected, docstrings, `tc_async_defer_push` and `mth_msg_suppress_push`, cloned from the PMT pattern.
- Add `try_trager(...)` with the PMT decline rules.
- A proven non-elementary integral emits `Integrate::nonelem` through `mth_message` and returns the integral unevaluated. Any other decline returns unevaluated silently.
- Update the Integrate docstring method list and the error string.
- Add a comment to `makefile` :676.

### Tests (an extensive suite per function)

A C harness in the `tests/test_parallelmixedtower.c` style. It uses `ASSERT_STR_EQ`, not the NDEBUG no-op. It loads `trager/Trager.m` once and calls `Trager`Private`` functions directly.

| Suite | Coverage |
|---|---|
| `test_trager_phase0.c` | `validateInput`, `reduceYDegree`, `reduceIrreducibility` (including `(-8)^(1/3)`, `y⁴ − 4x²`), `computeGenus` (table checked against Riemann–Hurwitz by hand, ≥ 25 cases) |
| `test_trager_basis_arith.c` | basis `d_i` and divisibility invariants; `afTimes`/`afD`/`afInverse`/`afNorm`. Properties: Leibniz, norm multiplicativity, `y·y^{n−1} = g`, inverse round trip, over random small curves |
| `test_trager_shift_hermite.c` | Shift invariants (genus preserved, polynomial radicand, `a` avoids the disc); Hermite: Bronstein Ex. 3 exactly, `D[algPart] + remainder == f`, squarefree remainder denominator, pole-at-∞ certificate |
| `test_trager_residues.c` | `R(Z)` for Bronstein Ex. 4 (`t¹⁶(t²−1)`), Ex. 5 (`729t⁶` → no residues), Ex. 6; Q-basis with Galois orbits; multiplicities |
| `test_trager_normalize_hnf.c` | HNF over Q, Q(√2), GF(p) (triangular, same module: a checked Bezout transform); normalize-at-∞ termination and `Σk = ord det`, integer exponents (B3) |
| `test_trager_divisor_principal.c` | descriptor arithmetic, lucky integer, principality of known principal and non-principal divisors (genus 0 is always principal; elliptic examples) |
| `test_trager_torsion.c` | good-prime selection and rejection; order of a divisor over GF(p) against brute force; known torsion orders 1, 2, 3, 4 (`(x⁴+1)^(−1/4)` order 4, Bronstein Ex. 6 order 3); infinite order → NonElementary (e.g. a genus-1 integrand with a non-torsion residue divisor) |
| `test_trager_logterms.c` | Trager and Kauers engines on shared fixtures; Kauers declines cleanly where it cannot close |
| `test_trager_arctan_reassemble.c` | LogToArcTan rules, the shift inverse, rescale inverses |
| `test_trager_integrate.c` | end-to-end through `Integrate[…, Method -> "Trager" / "TragerKauers"]`: every `TestIntegrate`/`GenusPositive`/`Rescale` case from the package plus the Bronstein examples, each verified by `D` (exact, then a numeric spot check); a `Integrate::nonelem` stderr capture on `1/Sqrt[x³+1]`, `x/Sqrt[1−x³]`; decline (unevaluated, silent) on a compositum or an `Exp[x]` integrand; definite pass-through; `Quiet`/`Check` behaviour |

Register each suite in `tests/CMakeLists.txt` (the explicit-sources convention). They are unit tier, so they run on every push.

**FriCAS stress test** (`nightly`):
- `tools/trager_fricas_stress.py` is modelled on `mixed/cas_compare.py`.
- Corpus `tests/data/trager_stress_corpus.m`: about 300 integrands.
  - Hand-picked families: `x^k/(x^m+c)^(1/n)`, `1/((x−a)·Sqrt[q(x)])`, Chebyshev/Goursat-type pseudo-elliptics, n = 2..6, genus 0..3.
  - Plus a seeded random generator, `R(x)·y^k`, with small coefficients.
- Each integrand runs through Mathilda (both methods, per-case timeout) and FriCAS (`fricas -nosman` pipe, timeout).
- Classification:
  - **AGREE-ELEM**: both close; each verified by numeric differentiation at 3 points to 1e−20.
  - **AGREE-NONELEM**.
  - **MATHILDA-ONLY** / **FRICAS-ONLY** (gap).
  - **DISAGREE**: one proves non-elementary while the other gives a verified antiderivative. This is a hard failure.
  - **WRONG**: a result fails the derivative check. This is a hard failure.
  - **TIMEOUT**.
- Writes `tests/data/trager_stress_report.md` and a JSON report, and records wall time per case for both systems.
- A ctest entry `trager_fricas_stress` (nightly label by name) runs the script. It fails on any WRONG or DISAGREE, or on a FRICAS-ONLY count above a checked-in `BASELINE`, which ratchets.

### Docs and release

- `docs/spec/builtins/calculus.md`: add both methods to the `Method ->` list (~:1509), with a `### Integrate`Trager` subsection describing the algorithm, scope (simple radical, Q coefficients), decline rules and examples.
- Changelog `docs/spec/changelog/2026-10-26.md`.
- Integrate docstring (`integrate.c` ~:2818).
- Book: add an index entry if the calculus chapter mentions methods.
- Bump `src/version.h` +0.0001 and tag each substantive commit.

## Design revision during implementation (2026-10-29)

Recorded here because it changes the module list above.

- **Per-component integration ([T] Appendix A).** `f = Σ a_i(x) yh^i` is split. Each `a_i yh^i` is integrated on its own reduced curve `Y^m = G` (`Reduce.m: componentCurve`), with `Y = yh^i/s`. When gcd(n, exponents) = d > 1, `Y = G^(1/m)` instead, times a locally constant factor `rho`, so no constant `c^(1/d)` is ever adjoined. On such a curve every residue at a branch place is zero ([T] pp.62–63), so the divisor of the residue-α places is exactly the ideal `(N Y − α E', Bp)` of O. **The package's D2/D3 branch hack and the "lucky integer" search (B1, B14) are gone.** `PlaceOrder.m` is not needed (B5).
- **Divisors are fractional ideals** (`Ideal.m`), stored as an HNF matrix over K[x] plus a prime-field denominator. They support product, power, and inverse via Trager Ch 2 §2.
- **Coefficient fields** (`Field.m`) are Q, Q(θ) = Q[t]/(μ), and GF(p), with exact canonical forms. HNF, normalisation at infinity, and the principality test run unchanged over all three, which is how `TorsionModP.m` reuses them.
- **Normalisation at infinity** uses Trager's integer x-adic formulation, with local integral basis `x^(−δ_j) w_j` and `δ_j = ⌈jM/m⌉ − deg d_j`. Exponents are always integers (B3).
- **Exact verification of the log part.** Trager's engine checks `r · Πu = Σ c_j u_j' Π_{k≠j} u_k` in K(x)(Y). Kauers' engine checks via traces over Q[Z]/(q). The final answer is checked with `PossibleZeroQ[D[F] − f]` (60-digit numeric fallback for PossibleZeroQ false negatives on nested radicals).
- **Real form** (`LogToArcTan.m`) takes the formal real part of the whole answer and keeps it only if it re-verifies.
- **Final module list:** Trager, Common, Field, Validate, Reduce, Genus, Basis, Arithmetic, Shift, Hermite, Residues, Normalize, Ideal, PrincipalGen, TorsionModP, TragerLogTerms, KauersLogTerms, LogToArcTan, Pipeline.
- **Test suites:** `test_trager_{field, phase0, basis_arith, shift_hermite, residues, normalize_ideal, torsion, logterms, integrate}.c`, sharing `tests/trager_test_utils.h`.

## Phases (execute continuously; tests gate each phase)

1. Write `docs/notes/TRAGER_PLAN.md` and `tasks/todo.md`. Probe `Modulus` support across the polynomial builtins used.
2. Phases 0–1 port (Common, Validate, Reduce, Genus, Basis, Arithmetic) plus the two suites.
3. Shift and Hermite, plus the suite.
4. Residues, plus the suite.
5. Normalize/HNF (field-generic), Divisor, PrincipalGen, plus the suites.
6. TorsionModP, plus the suite.
7. TragerLogTerms, KauersLogTerms, LogToArcTan, Reassemble, Pipeline, Surface, plus the suites.
8. C glue (methods, builtins, docstrings), plus `test_trager_integrate.c`. Commit; version bump.
9. FriCAS stress harness and corpus; triage every WRONG/DISAGREE to root cause; set `BASELINE`. Commit.
10. Docs, changelog, `tasks/todo.md` review section, lessons.

## Verification

- `make -j` builds clean.
- `make check-c99` and `make check-messages` pass. The C glue routes `nonelem` through `mth_message`.
- `cd tests/build && cmake .. && make -j test_trager_* && ctest -R trager -LE nightly` is all green.
- `ctest -R trager_fricas_stress` gives zero WRONG and zero DISAGREE. Report the agreement table and timings.
- REPL spot checks:
  - `Integrate[1/Sqrt[x^2+1], x, Method -> "Trager"]`, `Integrate[1/(x Sqrt[1-x^3]), x, Method -> "Trager"]` (Bronstein Ex. 6), `Integrate[1/(x^4+1)^(1/4), x, Method -> "Trager"]` (torsion 4), `Integrate[1/Sqrt[x^3+1], x, Method -> "Trager"]` (→ `Integrate::nonelem`, unevaluated).
  - The same set with `"TragerKauers"`.
- `valgrind --leak-check=full` over a short end-to-end script (no growth beyond the startup baseline).
- A broader ctest run over the Integrate suites (`ctest -R integrate`) to show the Automatic cascade is unchanged.

## General curves F(x, y) = 0 (plan of 2026-12-08)

The engine above covers simple radicals `Y^m = G(x)` (with Kummer composita and unnestable towers routed to it). This section extends it to an arbitrary absolutely irreducible curve F(x, y) = 0 over K = Q or Q(θ), following [T] Ch 2–6 in full. The simple-radical engine remains the fast path: the general engine runs only when the radical, Kummer and Unnest routes *decline* (a NonElementary proof from them is final).

### Decision: generalise, not rewrite

About half the package (Field, Constants, Common, PrincipalGen, LogToArcTan, Normalize, the number-field half of Residues, the ideal product/inverse/HNF, the two-prime torsion logic, the presentation layer) is already curve-generic. The radical-only code is ~500 lines: Validate, Reduce, Genus, Basis, Shift, the radical residue ideals, `goodPrime`/`factorIdeal`/`placeIdealAt`, and the Jacobian valuations. A curve record carries `"Kind" -> "Radical"` (the existing `curveBasis` Association, unchanged, because Bronstein, Bertrand, ParallelMixed and Goursat read it) or `"Kind" -> "General"`; the generic operations dispatch on it.

### The general record

`num`/`den` (w_i = Σ_j num_ij y^j / den_i, triangular), a sparse structure-constant tensor (w_i w_j = Σ_k c_ijk w_k, c_ijk ∈ K[x]), the derivative data E·w' = M·w ([T] p.47, E squarefree), `delta` (normal at infinity, [T] Ch 2 §3), genus ([T] Ch 2 §4) and dim L(1) ([T] Ch 3 p.33).

The basis comes from the van Hoeij engine in `src/alg_curves/` (`AlgebraicCurves`IntegralBasisData`), extended to Q(θ) and to GF(p), p > deg_y F.

### Pipeline

0. Validate: monic (ŷ = lc·y otherwise), irreducible, separable, absolutely irreducible (gcd(deg_x, deg_y) = 1, else dim L(1); if > 1, [T] Ch 3 finds K°).
1. Shift x = a + 1/z with a ∈ Z avoiding lc_y F, disc_y F and the integrand's denominator ([T] p.44). y is kept, so z = ∞ (x = a) is an ordinary point and the power basis {y^j} is a local integral basis there: `normalizeAtInfinity` on the coordinates of w in {y^j} (δ = 0) makes the basis normal at infinity with no local-basis algorithm.
2. Hermite: the coupled system A_i ≡ −k·U·V'·B_i + T·Σ_j B_j M_ji (mod V), T = UV/E ([T] eq. 11, p.48); its determinant is a unit mod V for k > 0. The part of V coprime to E decouples.
3. Residues: R(Z) = Res_z(det(Z·D'·I − Mult(G)), D) ([T] eq. 7, p.58) for the remainder G/D.
4. Divisors: δ_α below. 5. Principality ([T] Ch 6 §1) and torsion mod p ([T] Ch 6 §2–3) with a general good-prime test. 6. Back-substitution and presentation as now.

**Torsion on general curves (v0.7037, `TorsionGeneral.m`).**
- **Frame mod p.** z = b + 1/u over GF(p) with g(b, Y) irreducible of degree n, so u = ∞
  is ONE inert place P of degree n. With the basis normal at infinity,
  ord_P(Σ c_j w_j) = −max(deg c_j + δ_j) exactly, and weak Popov reduction gives the
  reduced classes [A − sP] (Hess 2002 Def 8.1 with reduction divisor P).
- **No BSGS.** P has degree n, so the reduced form is not unique and there are no
  canonical keys. The order is taken as a divisor of h = L(1) instead, with L from the
  place counts N_1..N_g (`ac_zeta.c`).
- **Two-prime rule.** As in TorsionModP: the prime-to-pq parts must agree, else infinite
  order.
- **Pitfall hit.** Module initialisers are parallel; `dd = kDeg[F, den, t]` with `t` a
  sibling local read an unbound t, and reduction silently did nothing (degree grew by n
  per addition). The Lagrange assertion (h·c = 0) caught it.

### Residue divisors at branch places: δ_α = ⟨D⟩ + J_α^n

On a simple radical curve no residue sits at a branch place ([T] pp.62–63), so `(N Y − α E', Bp)` is the residue divisor. On a general curve that fails, and [T] p.63 only suggests a random change of model X → X + mY. We use instead:

Let the Hermite remainder be G/D dx with G ∈ O (integral) and D ∈ K[x] squarefree, so D'(x₀) ≠ 0 at every root x₀ of D. Let p be a place over x₀ with ramification index r_p. Then

- ord_p D = r_p;
- the residue is res_p = r_p · (G/D')(p) ([T] Thm 2, p.57), so the roots α of R(Z) are the values (G/D')(p), and res_p = r_p α;
- ord_p(G − αD') ≥ 1 iff (G/D')(p) = α, else 0 (D'(p) ≠ 0).

Put J_α = ⟨D, G − αD'⟩ ⊂ O ⊗ K(α). Then ord_p J_α = min(r_p, ord_p(G − αD')), which is ≥ 1 exactly at the places with value α and 0 elsewhere (places off the roots of D have ord_p D = 0). Since r_p ≤ n,

    δ_α := ⟨D⟩ + J_α^n,    ord_p δ_α = min(r_p, n·ord_p J_α) = r_p · [ (G/D')(p) = α ].

Hence the residue divisor Σ_p res_p · p equals Σ_α α · δ_α. Writing α = Σ_j a_j(α) b_j over a Q-basis b_j of the span (which is the span of the residues, since r_p ∈ Z_{>0}), the log part is Σ_j b_j log u_j with (u_j) = Σ_α a_j(α) δ_α — the assembly `TragerLogTerms` already performs. All of this is finite-place data; infinity is ordinary after the shift. The answer is still certified by the exact log-derivative identity (`logSumResidual`) and the final `D` check, so an error here declines rather than produces a wrong result; Trager's X + mY change is the fallback if a fixture contradicts it.

### Scope of this work

Accepted: towers of nested radicals and composita that Unnest/Kummer decline (one curve via a primitive element and a lex Gröbner basis), and `TragerIntegrateCurve[f(x, y), {F, y}, x]` for arbitrary F. Declined cleanly: symbolic parameters on a general curve, mixed transcendental integrands, `Root` objects in x. The general route is explicit-method only (`Trager`$GeneralCurves`) until the stress run measures its cost in the cascade's stage 16a.

### Stress results and what they changed (P9, v0.7040)

`tools/trager_fricas_stress.py --general`: 157 general-curve integrands plus the 125
nested radicals of DDI Vol. 1 against FriCAS, with 0 WRONG and 0 DISAGREE (report:
`tests/data/trager_general_report.md`). The corpus forced four changes to the design
above:

- **Log part by orbits.** The Q-basis construction needs the splitting field of R(Z),
  of degree up to d!. As on radical curves, the log part is now built one Galois orbit
  at a time over Q(γ), with the degree-0 divisor n δ_γ − κ (z − c)₀. The places over
  z = c carry residue −(e_p/n) Σ γ κ_γ = 0. When every orbit divisor is principal the
  construction is complete, so a nonzero residual is a certificate. In genus 0 that
  always holds; in positive genus a non-principal orbit falls back to the Q-basis.
- **Divisors of whole factors.** Δ(f) = ⟨D_f, D′^d f(G/D′)⟩ for a factor f of R over Q(γ),
  where D_f = gcd(D, Res_Z(Norm(ZD′ − G), f)). It is δ_α summed over the roots of f,
  without their field. It serves the trace certificate (functionals Tr(α γ^j) over Q(γ))
  and the reduction mod p, which now carries polynomials instead of roots.
- **Screening N.** Two primes give the only possible order N. A third prime screens it
  before the exact test of N δ: if δ has order N, its order o₃ mod p₃ divides N with
  the same prime-to-p₃ part. Unscreened N up to 5676 were seen.
- **The frame mod p is the remaining structural limit.** An inert fibre needs an n-cycle
  in the monodromy mod p, which Kummer curves y^3 = G lack at p ≡ 2 mod 3 and
  biquadratic covers lack always. Next step: a frame over any single place at infinity
  (a totally ramified or mixed fibre, e·f = n), or Hess's reduction relative to several
  places at infinity.

### Constants, K0, Kauers and the cascade (P8b/P10, v0.7041)

- **Q(constants) as a number field.** The radical engine writes Q(c_1, ...) as Q with the
  constants left as radicals (kc through constNF[] each call). On a general curve the base
  stages are matrix work (determinants, adjugates, Hermite forms, the coupled Hermite
  system, the norm), and over radical expressions they did not finish. So they run over
  constNF[] itself (`tragerBaseOverride`), and the record is read back with
  `"NF" -> {K0, Bn}` for the log part.
  - Residue fields are always absolute (`tragerAbsoluteFields`): the relative
    K0[t]/(q) with literal radicals is correct, but it keeps every ideal product out of
    FLINT.
  - The orbit residual uses `relTrace` down to K0, not the trace to Q; the RootSum body
    uses `relToZ`.
- **Unneeded constants split by linearity.** f = Sum a^e f_e over Kc, with K = Kc(a_i),
  a_i = b_i^(1/q_i) and Prod q_i = [K : Kc]. If f is elementary, then so is
  Sum sigma(a^e) f_e for every embedding sigma of K over Kc (F is irreducible over K);
  the matrix (sigma(a^e)) is invertible, so every f_e is elementary. Hence a certificate
  for one piece is one for f.
- **[T] Ch 3.** dim L(0) = d > 1. gamma, a basis element with delta = 0 whose minimal
  polynomial mu has degree d, is a primitive element of K0. The engine runs on the factor
  F1 of F over Q(c), c = gamma(branch). Then c -> gamma(x, y) gives one function on every
  component, since gamma takes the value sigma(c) on sigma(F1). Log constants beyond K0
  do not follow gamma, and those answers decline.
- **Kauers in x, not in z.** After the shift z = 1/(x − a), the places over x = ∞ are
  affine (at z = 0) and z = ∞ has n places. A polynomial logand with exactly the residue
  divisor then rarely exists: 1/y on y^3 = y + x has none in z, but y in x. The ideal is
  formed from the remainder written as H(x, y)/D(x) dx and verified in the record.
- **Cascade.** The general engine runs at stage 16a only, inside $TragerCascadeBudget and
  never resumed: 4 DDI answers gained, declines bounded by the budget.

### Where the stress timeouts went (unreleased: Trager timeout optimisation)

The FriCAS-stress TIMEOUTs of v0.7042 were profiled one by one (`tools/trager_profile.m`,
`tools/intbasis_bench.m` "hard"). No answer changed; every change keeps its former route
as a reference (`tragerOption["ModularIdeals"] -> False`, `PlaceCounts` with
`Method -> "Enumerate"`), and the tests compare the two.

- **Ideal inverses were the "idealPower" cost.** A negative power inverts first, and
  `idealInverse` took two Hermite forms without a modulus over residue fields of degree
  6-12 (145 s of nested-cube-03). With d = det M, M contains d O, so M⁻¹ lies in d⁻¹ O.
  Adding d K[x]^m to the column span therefore changes nothing, and the first form is
  taken modulo d. The rows of the second form span nrm·den·M⁻¹, which contains
  nrm·den·O, and that form is taken modulo nrm·den.
- **Residue ideals ⟨D, h⟩ contain D·O**, so `idealFromGenerators[F, B, gens, D]` reduces
  modulo D (comp-random-01: 236 s of plain forms). The support gcd(D, Res_Z(nrm, f))
  equals gcd(D, Res_Z(nrm mod D, f) mod D) when lc_Z nrm is a unit mod D
  (`residueResultantModD`). `idealPowerPlusD` forms P J + D O in one form modulo D.
- **The class number** (`PlaceCounts`) counts by closed points: one distinct-degree
  factorisation per Frobenius orbit of x0, with Zech-logarithm fields up to 2^24, and
  y^(p^e) by the semilinear p-power map u ↦ Σ σ(u_i) A^i (A = y^p mod P). Mod 19,
  genus 4: 53 s became 0.4 s; 61^4 takes 79 s (354 MB of Zech tables at that size). Above
  2^24 (p ≥ 64 at genus 4) the fq_nmod route stays slow, with the same p-power map:
  41^4 took 139 s before and takes 103 s.
- **Large trace functionals.** On curve10-rand2, b = {5676, 12045, 9855, 6132, −5618}.
  The ideal ∏ δ_i^(b_i) mod p had degree ~ 4·10^4, and its one weak Popov reduction
  took 95 s per prime. The class of b is now Σ λ_k [u_k] over a basis u_k of the
  degree-0 lattice {v : v·deg δ = 0} (extended-Euclid steps), with multiples of small
  reduced classes: 0.2 s. The reduced representative may differ, but only the order is
  read, and the order is a class invariant.
- **The order mod p** is found one prime of h at a time: Q = (h/ℓ^e)·cl, then at most e
  multiplications by ℓ. Lagrange (h·cl = 0) is still asserted at every prime.
- **Without a frame mod p**, the small multiples Ij^N, N = 2..12, are formed
  incrementally (P ← P·Ij), not each from scratch.
- **Still open.** cheb_2-i/ii and inverse_function_2-iii time out in the lex Gröbner
  basis of `curveFromAtoms` (Surface.m), before any Trager stage. nested_17-ii and
  nested-cube-05 reach `PlaceCounts` at a second good prime above 2^24: 67^4 and 79^4,
  after 61^4 (96 s) and 31^4 (7 s). nested_19-vi spends its time in ideal
  products over residue fields of large degree; this is target (3), conditions over
  the relative field.

### The remaining stress timeouts (unreleased: Trager remaining timeouts)

The eight TIMEOUTs of v0.7043 were profiled again. The previous diagnosis was right
about where three of them stopped, but in each case the cure was a smaller object, not
a faster kernel. Every route below has a switch back to its former twin, and
`test_remaining_routes` (tests/test_trager_general_curve.c) compares the two.

- **The integrand's own field** (`curveFromIntegrandField`, Surface.m,
  `tragerOption["IntegrandField"]`). By Liouville's theorem an elementary integral of
  f lies in K̄(x)(f) plus logarithms of its elements, so the curve of f's minimal
  polynomial is enough, and a certificate on it is a certificate for f. The radical
  atoms of chebychev_2-i span degree 36. The integrand, (2s − 1)^(2/3)/s^(2/3) with
  s = √(x − 1)/√(x² + 1), has degree 6. inverse_function_2-iii drops from degree 54 to
  degree 9, with x-degree 1. The minimal polynomial is a factor of the resultant
  eliminant Res_t1(... Res_tk(den θ · y − num θ, rel_k) ..., rel_1). Here θ is the
  atom part of f = R(x) θ, with the exponents of the flat atoms reduced below their
  index. The factor is picked as the unique one vanishing at the numerical θ (principal
  branches), and that test is relative to the size of the terms. No Gröbner basis is
  needed and nothing is solved for the atoms: the integrand on the curve is R(x) y, and
  y ↦ θ maps the answer back. The route is taken only when deg θ is below the degree
  of Σ t_i (which also comes from resultants), so integrands that generate the whole
  tower keep their former curve. Results: chebychev_2-i takes 32 s, chebychev_2-ii
  26 s and inverse_function_2-iii 2.3 s, all elementary.
- **The class number only on demand** (TorsionGeneral.m,
  `tragerOption["LazyClassNumber"]`, `"EagerClassNumberMaxOrder"` = 10^6). A good prime
  with p^g above 10^6 no longer counts its places when it is accepted. The range test
  stays in place, so the same primes are accepted. Three consumers no longer need h:
  - the order at the first prime is first sought among the multiples k·cl,
    k ≤ `"SmallOrderSearch"` (12), and that answer is exact;
  - the second prime of the two-prime rule reads only the prime-to-pq part and the
    p-part of o_q. With M the prime-to-pq part of o_p and W = weilBound(q, g) ≥ o_q,
    the class S = q^a M cl with q^a > W has order o_q/gcd(o_q, q^a M). The p-part of
    o_q is the least p^b with p^b S = 0. Then n0q = M exactly when such a b exists
    and (M/ℓ) q^a p^b cl ≠ 0 for every prime ℓ | M. This gives the same N or the same
    certificate (`generalOrderModPGiven`);
  - the screening prime only needs N·cl = 0 and (N/ℓ)·cl ≠ 0 for every prime ℓ ≠ p3
    of N.

  nested-cube-05 never counts 79^4: it is NONELEM in 30 s. nested-cube-04 counts 41^4
  only, not 53^4: 51 s instead of 143 s.
- **Orbits first in positive genus** (GeneralPipeline.m,
  `tragerOption["GeneralOrbitsFirst"]`). The policy applies when the residues span a
  field larger than one residue's (crude > max deg). The orbit construction over
  Q(γ) is then tried before the trace certificate and the Q-basis, and it is kept only
  when every orbit divisor is principal outright. A success is complete, as before. A
  non-principal orbit falls through to the former order. nested_19-vi has one
  principal orbit over Q(2^(1/3)), where the Q-basis needed an order-6 multiple over a
  degree-6 field (110 s per basis divisor): 304 s became 21 s. nested_17-ii went from
  >400 s to 11 s.
- **Q-basis construction** (`generalBasisLogPart`), for what still reaches it:
  - the residue field generator is scaled: `scaledResidueField` gives t^6 + 243 for
    ToNumberField's t^6 + 2^30 3^5 7^30;
  - a basis divisor that is σ(D_j0) for an automorphism σ of the splitting field takes
    σ(u_j0) (`generalBasisAutomorphisms`, `generalBasisImage`). This holds because
    σ(δ_α) = δ_σ(α), the residue divisors being built from α by field operations;
  - the residual is checked as P (r − Σ c_j u_j'/u_j) with P = Π u_j (`logPartResidual`),
    with no element inverse: 15 s became 1.4 s on a degree-6 field. If the residual is
    nonzero after a Galois image was used, the construction reruns without images, so
    a certificate never rests on the shortcut.
- **The trace certificate's exact pre-check is off**
  (`tragerOption["TracePrincipalPrecheck"]`). A principal functional divisor has order
  1 modulo both primes, and so does any divisor whose only possible order is 1. The
  route returns no verdict for either, so the exact test changes no verdict. It cost
  110 s of nested_17-iv (ideal powers over a degree-6 Q(γ)).

**What did not pan out.**
- Native nmod_poly / fq_nmod_poly eliminations for the images of the multi-modular
  Hermite form (`ff_hnf_image`) gave no gain (3.17 s against 3.15 s). The images are
  not bound by the gr layer: a 42-row elimination of degree-24 entries is O(rows ·
  cols²) poly operations per factor field, about 90 ms per prime over a degree-6 field.
  The certificate is a further third of the time. Fewer rows would help (a two-generator
  form of one factor), but only in proportion.
- Small multiples of the orbit divisor of nested_17-iv over Q(3^(1/3)) are not principal
  for N ≤ 3. The products grow quickly: 45 s for N = 3 and 65 s for its generator.

**Still open.** nested_17-iv (TIMEOUT; resolved in "Principality from images" below).
Its orbit is not principal and the Q-basis divisor over the degree-6 splitting field
has to be normalised at infinity: the weak Popov form over the number field
(`FLINT`PolynomialWeakPopovForm`) takes 60 s per call, three calls. Two routes are left:
- a torsion order for the orbit divisor m δ_γ − κ (z − c)_0 modulo p. This needs
  (z − c)_0 as an extra reduced divisor, (u − 1/(c − b)) O in the frame;
- a multi-modular Popov form.

nested-cube-04 is near the limit (51 s under load), and 13-40 s of it is `PlaceCounts`
at 41^4. Residue fields without a degree-1 prime above small p are what push the first
good prime up to 41-61. Reducing the divisors over GF(p^f) would keep the place counts
over GF(p), since #J(GF(p^f)) follows from the same L-polynomial, but the package has
no GF(p^f) field type yet.

### Principality from images (unreleased: nested_17-iv)

The profile of nested_17-iv corrected the previous round's picture. There were not
three 60 s calls but a chain. The Q-basis divisor δ over the degree-6 splitting field
Q(t), t⁶ = −243, is not principal, and `generalGoodPrimes` finds no frame mod p, so the
small multiples N·δ were searched exactly (the no-frame branch of
`generalBasisLogPart`).
- **The Hermite forms grow:** those of δ, 2δ and 3δ have coefficients of 443, 885 and
  1328 digits.
- **The forms at infinity grow faster:** the weak Popov forms (`normalizeAtInfinity`,
  pair by pair) took 7.3 s, 148 s and 988 s.
- **The products:** the ideal powers took 47 s and 133 s. Their images over the factor
  fields take 23 s, and the certificate's 36 membership tests another 21 s, for 141
  primes.

Only 3δ is principal. The row of its form that is regular at infinity has 19-digit
coefficients, while the other rows reach 24690 digits. Three kernels follow from this,
all in `src/poly/ffield/ff_wpopov.c`.

- **The same form from images** (`"ModularWeakPopov"`). The images take the direct
  reduction's step sequence, so at good primes they are images of its result. This
  is not true of a weak Popov form in general, since the form is not unique.
  - Certificate: distinct leading columns, with the images' keys; every row in the
    input module, by back substitution through the triangular Hermite form; and
    Σ keys − Σ shifts = deg det M. So R = U M with det U constant.
  - Result: δ and 2δ take 0.17 s and 1.0 s, the same expression. 3δ needs more than
    the 2000-prime budget (24690 digits) and falls back to the direct reduction.
- **Absence modulo one prime, presence by one row** (`"ModularPrincipalTest"`,
  `principalRowModular`).
  - Absence: M and den are P-integral, the diagonal of M and den keep their degrees,
    and mu is squarefree mod p. Then a regular v over K, made primitive at P, reduces
    to a regular element of L(M mod P) (Gauss's lemma on c det M = v adj M). So
    "every key mod P exceeds deg den" proves non-principality, in milliseconds.
  - Presence: only the first regular row is reconstructed. It is certified by
    membership and its key, which makes it a generator.
  - Result: 3δ takes 0.45 s, the same row as the full form's (`wpf5` against the
    0.45 s row: identical).
- **The small multiples without ideal powers** (`"ModularSmallMultiples"`,
  `generalSmallMultipleModular`).
  - The search: at two primes, over one residue field each, the least N with a regular
    row of HNF(Iᴺ) mod P. The powers are taken as products and Hermite forms modulo
    det(M)ᵏ.
  - The generator: reconstructed from images of the chain. The chain commutes with good
    reduction (canonical Hermite forms, a fixed step sequence), and the element v/denᴺ
    equals the exact route's even though Iᴺ is not reduced by its denominator's common
    factors. HNF(g L) = g HNF(L) and WPF(g X) = g WPF(X).
  - Not a certificate. The residual of the logarithmic part is checked exactly, and a
    nonzero residual reruns without shortcuts (as for Galois images). "None at two
    primes" is a decline. The branch never yields a certificate, since without a frame
    mod p no order is derived.
  - Result: N = 3 in 2.5 s instead of 47 + 133 s of products and 988 s of forms.

- **Products with a two-generator factor** (`"TwoGeneratorProducts"`,
  `idealTimesTwoGenerator`). I = Π δᵢ^cᵢ is accumulated by products of a large ideal
  with a small one. Writing the small factor as (d, α) cuts the products from m² = 36
  to 2m = 12. This applies to the exact products, to the rows of every image, and to
  the generators the certificate must reduce.
  - The pair is checked exactly: the Hermite form of dO + αO modulo d must equal the
    factor's, with d = det (dO lies in the ideal) and α one of three row combinations.
  - Otherwise `idealTimes` runs. The product is the same canonical ideal.
  - Result: 9.0 s became 2.4 s on the largest product.

**Result.** nested_17-iv-inst is elementary in about 24 s (>900 s before). The answer
is identical to the run with `"ModularSmallMultiples" -> False` (211 s), and its
derivative checks numerically. What remains of the 24 s: the products that build
I = Π δᵢ^cᵢ (about 6 s), the orbit attempt (2.9 s), the trace certificate (4.3 s), and
the residue ideals (3.5 s).

**Stress** (`--general --check`, 4 jobs): 0 WRONG and 0 DISAGREE.
- TIMEOUT 1 → 0, FRICAS-ONLY 1 → 0, AGREE-ELEM 134 → 139, MATHILDA-ONLY 91 → 88.
- ddi euler 6-iii-n3 (genus 7, the former FRICAS-ONLY baseline) now finishes in 29 s
  under load. It took 41 s by the former routes, over the limit at 4 jobs.
- No case is slower by more than 1.5×.

**What did not pan out, or was not needed.**
- The full modular form for 3δ: its other rows are 24690 digits, beyond the prime
  budget. That is why the regular row is reconstructed alone.
- The torsion order of the orbit divisor mod p (route 1 of the previous round): it was
  not needed, since the Q-basis divisor's order is now found from images.
- A sound "None" from (I mod P)ᴺ: the image of HNF(Iᴺ) mod P is only known to contain
  (I mod P)ᴺ. A matching determinant degree does not make HNF(Iᴺ) P-integral with unit
  pivots, which is what the Gauss-lemma argument needs. So the small-multiples search
  stays a heuristic with an exact check of its result, and its None a decline.

## The claim: Trager's algorithm over Qbar(x) (unreleased: Trager scope)

**What is claimed.** An integrand that is an algebraic function of x over Qbar, with
algebraic-number constants, gets one of two answers from
`Integrate[f, x, Method -> "Trager"]` or `Trager`TragerIntegrateCurve[f, {F, y}, x]`
(and from `Trager`TragerIntegrate[f, x]` called outside Integrate, which takes the general
engine as a pinned call does; inside Integrate that entry is the Automatic cascade's early
Trager stage, which keeps the general engine for stage 16a; adversarial review R4-C05, M9):
- a verified antiderivative, or
- a certificate that none is elementary.

It does not get "implementation incomplete", with one exception, listed under
"Exceptions inside the class" below. The class is:
- the integrand: radicals in x (one, several, nested), or a function on a plane curve
  `F(x, y) = 0` that is irreducible over Q, or over Q(constants) when F has constants;
- the constants: explicit algebraic numbers, that is rationals, I, radicals (also of
  negative and complex numbers, nested), Root objects (any number, with or without a
  ToNumberField primitive element) and AlgebraicNumber. They may appear anywhere in
  the integrand or in F. Until the constants fix (C01/C02, 2026-12-13) this was not
  true: a constant the evaluator writes with a negative exponent (2^(2/3)/2 =
  2^(-1/3)) gave internal `kExactQuoRemainder`, an endless good-prime search, or a
  timeout; a constant in a cubic curve equation (`y^3 - Sqrt[2] x^3 - 1`) or a Root
  object in it or in a radicand gave internal `kExactQuoRemainder`,
  `generalResidueResultantZero` or `specFrameClassDegree`. The causes and the fixes
  are under "Constants: one generator per field, arithmetic in the number field"
  below. The curve itself must be irreducible: a reducible F is reported as such,
  and an F linear in y is a rational integrand.

**Verification and certificates.**
- An antiderivative is checked exactly: `PossibleZeroQ[D[F, x] - f]`, or `curveZeroQ`
  modulo the curve.
- A non-elementarity proof is one of Trager's certificates:
  - the Hermite remainder has a pole at infinity;
  - the remainder minus the log part is a nonzero holomorphic differential;
  - a residue divisor has infinite order.
- Infinite order is shown in one of three ways:
  - the orders modulo two good primes disagree in their prime-to-pq parts;
  - a trace functional's divisor has infinite order (over Q, or at a good
    specialisation of parameters);
  - the only possible order N fails at a further prime.
- Orders come from class numbers h = L(1):
  - by place counts inside `p^genus <= 4*10^7`;
  - by p-adic cohomology outside it: Kedlaya's algorithm (degree 2 in y), Gaudry-Guerel's
    (binomials `a_m y^m + a_0` with a squarefree model), its R-pole generalisation
    for models with mixed exponents, each prime to m (`kd_lpoly_mixed`), and Tuitman's
    algorithm for every other plane curve (`ac_tuitman.c`, v0.7066).

  Lagrange (`h cl = 0`) is asserted before an order is read, so an h that is not a
  multiple of the order cannot produce a certificate.
- The sites a bug would reach are `throwInternal`. They give "failed: internal ...",
  never a verdict.

**Exceptions inside the class** (v0.7068): one, narrow.
- The former exception -- `TorsionGeneral:no-good-primes` / `TorsionGeneral:class-number`
  on curves of genus >= 13 above the place-count range that are general plane curves or
  binomials with an exponent not prime to m -- is closed by Tuitman's algorithm (see
  "General plane curves: Tuitman's algorithm").
- The good-prime search is complete: it has no cap, and it provably ends ("The
  good-prime bound", Theorems G, T, S). (This is the general engine's search,
  `TorsionGeneral.m`. The radical engine's `goodPrimes`, `TorsionModP.m`, ends by
  the same density argument once every datum is reduced by one homomorphism of a
  canonical constant field -- which C01 showed was not always so -- and carries a
  defensive bound, `tragerOption["GoodPrimeSearchMax"]`, past which it is the
  internal failure `goodPrimeSearchBound`.) Every condition it tests holds outside an
  explicit finite set of primes (`generalCurveBound`, `c["TuitmanBadPrimes"]`), or on a
  set of positive density (Chebotarev). `TorsionGeneral:no-good-primes` is an internal
  invariant (`throwInternal`). A failure outside the bad set is an internal error
  (`generalGoodPrimeBound`, `generalFirstPrimeKernel`), never a decline.
- What remains is one case: a curve whose *equation* carries algebraic constants, is
  not of Kedlaya's shapes (degree 2 in y, a binomial), and has no good prime inside the
  place-count range (genus about 13 or more). Tuitman's algorithm works over Q, so it
  runs on a lift of the reduction, and a lift is a model of a different curve. There
  the search keeps a bound and reports `TorsionGeneral:class-number`. No audited input
  reaches it.
- `TragerGeneral:constantFieldAnswer` is gone: both places are internal invariants,
  `curveZeroQ` being complete for algebraic constants.

**The completeness claim now holds** for the class above: every algebraic integrand
over Qbar(x) with algebraic-number constants gets a verified antiderivative or a
certificate, up to time. The one exception is the case just described: a high-genus
curve whose equation has algebraic constants and is not of Kedlaya's shapes. For
integrands written with radicals, and for curves over Q, the statement is
unconditional: no search bound remains in the decision.

**Outside the class, and how it is reported.**
- Symbolic parameters (`Sqrt[x^3 + a]`). Phase 4.4 decides most of them. What it does
  not is "implementation incomplete" at a parameter site:
  `Trager:parameters-with-constants`, `Trager:logpart` (over Q(a)),
  `Trager:algebraic-constant` (Validate.m: a radical of a parameter),
  `Trager:not-algebraic`.
- Transcendental constants. One of Pi or E becomes a parameter. Both together report
  `Trager:radicand-not-rational` or `Trager:not-algebraic`.
- Constants given as values of transcendental functions (`Cos[Pi/7]`) are reported as
  a transcendental function, outside the class.
- Non-algebraic integrands (`x^Sqrt[2]`, `g[x]`, `Sin[x] Sqrt[x]`) are declined,
  pointing to Method -> "Bronstein" for Log/Exp towers.
- Reducible curves and zero divisors of reducible radicals are declined.
- `Trager:constants` is reached only by the Bertrand and Bronstein callers, which
  declare their own constant field.

**Costs.** A verdict can be slow. The known slow inputs are listed in the audit
section ("Still without a verdict") and the p-adic section (first primes large because
of residue fields). These are resources, not gaps. A cost that grows much faster than the
problem is a defect, though, and is fixed where it lives: see "A single radical of large index"
below (C03), where a genus-0 integrand timed out because of how the answer was represented.

### A single radical of large index (unreleased: fix C03)

The adversarial review found `(x + 1)^(1/n)/x` timing out at 60 s with Method -> "Trager"
for n = 10, 12, 16, 20 and 30, while n = 11 took 0.6 s. All of these are genus 0. Every stage traced
in under a second, and the stall came after "route: construction = Orbit". Measured at
v0.7090 (60 s limit): n = 10, 12, 14 and 16-24, 26, 28-30 timed out, as did
`(x^2 + 1)^(1/50)/x`, `1/(x (x^12 + 1)^(1/12))`, `1/(x (x^24 + 1)^(1/24))` and
`((x + 1)^2 + 1)^(1/k)/(x + 1)` for k = 10, 13, 20.

**Root cause.** The residue polynomial is `Z^n - 1`. For even n its cyclotomic factors pair
up as `q(Z)` and `q(-Z)` (`Phi_5`, `Phi_10`; `Z - 1`, `Z + 1`), and `orbitScaleGroups`
(Proposition 3 of the minimal-field log part) put each pair in one orbit class. The orbit divisor
`Delta(gamma) - Delta(-gamma)` has the generator `(Y - gamma)/(Y + gamma)` in the shifted
frame. Cleared of `1/(Y + gamma)`, that generator has all n coordinates nonzero. The exact
residual (`kauersResidual`) then inverted it by a symbolic `Det` of its n x n multiplication
matrix and n minors (`afInverse` over Q: 29 s at n = 10; `logDerivativeNF` over `Q(zeta_5)`:
did not finish). The presentation pass then ground on a 1221-leaf answer. Odd n has no such
pairs, which is why the cliff followed the divisors of n.

**What changed.**
1. *No scaled grouping in genus 0* (`tragerOrbitLogTerms`). The grouping exists for positive
   genus, where `Delta(gamma)` and `Delta(3 gamma)` can each be of infinite order while their
   combination is torsion. In genus 0 every degree-0 divisor is principal, so each factor
   alone succeeds, and its generator is the sparse `Y - gamma`.
2. *Inverses through `rationalElementInverse`* (`afInverse`, `logDerivativeNF`), the same
   element inverse as the rest of the package, plus two kernels:
   - `radicalBinomialInverse`: `a + b Y^j` on a radical record is inverted in closed form,
     `u Sum_{i<L} a^(L-1-i) (-b Y^j)^i = a^L - (-b)^L G^(j/g)` with `L = m/g`,
     `g = gcd(j, m)`. Its powers are reduced one step at a time, and `1/N` is formed once.
     A literal `(-b)^50` over a degree-20 field had cost 6.7 s.
   - `FLINT`PolynomialDetAdjugate` over a ring the specialised FLINT matrices do not cover
     (`Q(theta)[x]`, `Q(params)[x]`, `GF(q)[x]`). It used to expand cofactors: n^2 minor
     determinants. It now runs `pm_adjugate_fflu`: det, then `A X = den Id` by FFLU, then
     `adj = X det/den`. That took 4.5 s down to 0.1 s on a 20 x 20 matrix over `Q(i)[x]`.
3. *The reference `P^(-kappa)` in closed form* (`placeIdealTimes`). P is totally ramified,
   so `P^m = (x - a) O` and `P^k = (x - a)^q <x - a, pi^e>` for `k = q m + e`. That is one
   two-generator product of I, modulo the known determinant. It used to be `idealInverse`
   (m^2 columns) followed by `idealTimes`, 5-9 s per orbit at m = 30.
4. *`u = (x + c)^k` after a shift* (`shiftedPowerReduce`). The shift `c = R_(n-1)/(n R_n)`
   that removes the radicand's subleading term is the only one under which `R` can become a
   polynomial in `x^k`. `((x + 1)^2 + 1)^(1/13)/(x + 1)` becomes `(u + 1)^(1/13)/(2 u)`, a
   rational curve; without the shift it is integrated as given, where `Y^13 = (x + 1)^2 + 1`
   has genus 6. The radicands of the answer are expanded back to the integrand's spelling.

**Timings** (CPU seconds; before: wall seconds at v0.7090, 60 s limit). In the before
column, T is a timeout.

| integrand | before | after |
|---|---|---|
| `(x+1)^(1/n)/x`, n = 2..9, 11, 13, 15, 25, 27 | 0.3-36 | 0.2-4.2 |
| `(x+1)^(1/n)/x`, n = 10, 12, 14, 16-24, 26, 28, 29 | T | 0.9-6.3 |
| `(x+1)^(1/30)/x` | T | 9.7 |
| `(x^2+1)^(1/50)/x` | T | 11.7 |
| `1/(x (x^12+1)^(1/12))` | T | 1.2 |
| `1/(x (x^24+1)^(1/24))` | T | 6.0 |
| `((x+1)^2+1)^(1/k)/(x+1)`, k = 10, 13, 20 | T | 1.6-4.4 |

The certificate is unchanged. The residual `r - Sum (orbit log terms)` is still computed
exactly in `K(x)(Y)`, and every answer still passes `PossibleZeroQ[D[F, x] - f]`.
`test_trager_high_index` asserts an answer within 30 s of CPU time
(`Internal`CPUTimeConstrained`, independent of load), verified exactly and to 25 digits at
three complex points, for a few cases of each family (n = 10, 12, 20; index 12 after
`u = x^12`; k = 13 after the shift), with the kernels against their references.
`test_trager_high_index_stress` (nightly) sweeps n = 2..30 and k = 2..20, with
`(x^2 + 1)^(1/50)/x` and the index-24 case.

## Completeness audit (current)

**Update (M1, canonical logands; unreleased).** Every Log, ArcTan and ArcTanh argument of the
radical engine, GeneralisedGunther and GeneralisedGoursat is now one element Sum q_i(x) y^i of the
function field over at most a polynomial denominator, its rational factors split off into the
answer's rational logarithms (`canonicalLogands`, LogToArcTan.m; TRAGER_ADVERSARIAL_R4 E08), a
logand r(x) h^2 on a square-root curve written 2 Log[h] and a pair c Log[h] - c/2 Log[Norm h] as
c ArcTanh[b y/a] (E05); `combineGenerator` multiplies a compact generator out up to
Total[Abs[e]] <= 128; a square root whose a_0 and a_1 y residue families recombine goes to the
whole curve on positive genus (`wholeCurveGate2Q`, E02); a constant denominator of an argument is
rationalised (E06, its first reproducer). Targets, before -> after (LeafCount; radical occurrences
per argument): Schultz's order-29 witness 198, {4 factors} -> 302, {1} (Log[p + q y]; the shorter
2 ArcTanh[h12 y/(x g14)], from p + q y = h^2/(2 x), is refused: its imaginary part jumps on the real
line); Schultz p.7 19 -> 14, 2 Log[x + y] (Trager, TragerKauers,
GeneralisedGunther); f = 6 y'/(2 - y^3) on y^2 = x^3 + x + 1 6,832 (23 s), {0, 2, 0, 0, 198} -> 162
(1.6 s), {1, 1, 1} (the real form of RootSum[#^3 + 2 &, # Log[# + y] &]); Chebyshev's example 76 ->
76 (kept); Schultz (3.5) 30 -> 28 (kept, 2 ArcTanh). Benchmark 265, a 38-case sample of its
elementary integrands (`schultz_ex/sample.tsv` in the session scratchpad), base and new run side by
side: non-canonical arguments Trager 33/67 (15 of 37 answers) -> 8/75 (4), GeneralisedGunther
25/58 (11 of 29) -> 6/57 (1), GeneralisedGoursat 20/81 (12 of 38) -> 0/76; median LeafCount change 0
for all three; every answer verifies (PossibleZeroQ). The five answers left are cube-root answers of
2,700-7,000 leaves whose ArcTan arguments' norms take longer than clReduceTime[] (2 s; the
argument is kept) or whose pass ran out of GeneralisedGunther's presentation budget; their radical
occurrences per argument still fall from up to 186 to 4. Largest changes: Trager 5,689 -> 3,163,
6,579 -> 4,155, 1,675 -> 841, 3,027 -> 2,349, but 4,291 -> 6,835; GeneralisedGoursat 481 -> 748,
278 -> 459 (ArcTan arguments whose radical denominators are rationalised). Cost: the pass is bounded
by twice "RealFormTime"; the cube-root answers of thousands of leaves pay up to that (the
4,291-leaf case 28 -> 50 s).

**Update (adversarial review R4, unreleased).** docs/notes/TRAGER_ADVERSARIAL_R4.md marks each finding.
Sites: `TorsionModP:radical-budget` is new and counted (the radical torsion's budget decline when the
general engine, constant-aware since R4, gives no verdict either; no witness known); the ratchet is 57
sites + 25 RDE paths. Closed inside the class: the session-dependent class number (D01), the constant
field's trace certificate and torsion fallback (C01, C02), the cascade's constant stage (C04), the
absolute residue field over constants of several bases (D03), lines over a constant field (A01),
radicands sharing factors (B01, B02), u = x^k from the gcd of exponents (C03), Root objects of x (C06),
the whole-curve log part (E01). The claim no longer names the bare `Trager`TragerIntegrate` entry
(C05). **Still open inside the class:** D02's three reproducers (log constants beyond K0 on
components of degree >= 2 of a curve with constants in its equation: internal
`ConjugateComponentsAnswer`, `ConstantOutsideResidueField`, and a decline at the integral basis for
Q(i) in the equation); the cost cliffs A02 (rational integrator: nfrat.c inversions), A03, A04/A05,
C07, D04; the presentation items E03, E06 (beyond constant denominators), E07, B03, B05 (E02, E05
and E08 closed by M1); the definite-integral declines of B04.

**Update (unreleased, after v0.7329: units and conditions).** B03 is closed (TRAGER_ADVERSARIAL_R4.md,
test group b03): the constants of the locally constant units that the perfect-power, Kummer,
radical-basis and component routes take out are chosen to match the principal branch on each real
interval (`unitConstants`, `unitContinuity`), so `Sqrt[x - 2 Sqrt[x - 1]]` is
`(s - 1)(2 s + 1) Sqrt[x - 2 s]/3` and `Sqrt[(1 - x)/(1 + x)] + 1/Sqrt[(1 + x)/(1 - x)]` no longer
jumps by 2 Pi at x = 1. `GenerateConditions -> True` no longer returns a bare answer when the
exceptional locus is out of reach: radicals of the parameters are read over Q(kappa) (p = kappa^n)
and, when several remain, accepted when multiplicatively independent (TRAGER_PARAMETERS.md, 13.5);
what stays outside comes with `Integrate::gencond`.

**Update (2026-12-11, completeness round on v0.7060; unreleased).** The final state of
the sites: `TragerGeneral:constantFieldAnswer` is retired (dead -> internal);
`TorsionGeneral:no-good-primes` is closed for radicals with mixed multiplicities whose
exponents are prime to m, and stays open for general plane curves and for binomials
with an exponent not prime to m (Tuitman). The completeness ratchet is 57 sites + 25 RDE
paths. The table below is updated in place. **Update (v0.7068).**
`TorsionGeneral:no-good-primes` is an internal invariant (the good-prime search has no
cap, "The good-prime bound"); the ratchet is 56 sites + 25 RDE paths.

Every `throwUnimplemented` site of `src/internal/trager/*.m` was probed again at v0.7056
(unreleased: Trager completeness audit). The entry points were
`Integrate[f, x, Method -> "Trager"]`, `Trager`TragerIntegrate` and
`Trager`TragerIntegrateCurve`, with `throwUnimplemented` and `throwInternal` wrapped
to log their ids. About 190 probes, aimed at each site: Q(i), radicals of negative
and of complex numbers, nested radicals, Root objects (real and complex, alone and
together with I and radicals), AlgebraicNumber, constants inside the radicand,
curves splitting over Q(i) and Q(Sqrt[-3]), curves with constants in their
equation, rational residues at genus >= 13, and constructed elementary integrands
(D[Log[...]] with every kind of constant) to check that no certificate is false.
`tests/test_trager_completeness.c` (`test_audit_current`) asserts every verdict
below.

The v0.7045 audit's table is superseded; its fixes are recorded in the campaign
rounds that follow.

Classes: **user** (the final result is that site's report), **internal** (it fires,
then another route decides), **dead -> internal** (unreachable, with the argument;
now `throwInternal`), **not reached** (no probe found a way in). **IN** means inside
the claim (algebraic integrands over Qbar(x), algebraic-number constants), **OUT**
outside it (symbolic parameters, transcendental constants, non-algebraic data).

| site | where | class | witness | claim |
|---|---|---|---|---|
| Trager:algebraic-constant | Constants.m | **fixed** (item 3); not reached, kept behind `"ConstantPrimitiveElement" -> False` | `1/((x - r1 r2 r3) Sqrt[x^3 + 1])`, r_i Root objects of degrees 5, 7, 5 (no ToNumberField primitive element): not elementary in 30 s | IN |
| Trager:algebraic-constant | Validate.m | user | `1/((x - Sqrt[2 a]) Sqrt[x^3 + 1])`, `1/((x - Sqrt[2 Pi]) Sqrt[x^3 + 1])` | OUT: a radical of a multiple of a parameter or of a transcendental constant (a radical of a bare parameter or of Pi or E alone, `Sqrt[a]`, `Sqrt[Pi]`, is now a new parameter: tragerParamRadicals, docs/notes/TRAGER_PARAMETERS.md) |
| Trager:constants | Validate.m | not reached from the Trager entries; internal for Bertrand and Bronstein | TragerIntegrate sets tragerConstantI whenever the data hold I; TragerIntegrateCurve splits I off or declares it | OUT: those callers declare their own constant field |
| Trager:logpart | Pipeline.m (Q(parameters)) | not reached | the former witness `1/((1 + a + x^2) (1 + x^3)^(1/4))` is now certified not elementary; the site remains for the elementary half over a large splitting field over Q(a) | OUT: parameters |
| Trager:logpart | Pipeline.m (Q-basis first) | **fixed; dead -> internal** | `1/(x Sqrt[x^29 + 2 x + 1])`: rational residues, genus 14; the radical torsion's fallback decline was relabelled Trager:logpart | IN: the fallback decline is passed on (`"LogPartPassFallback"`), any other stop keeps its own id, `LogPartNoConstruction` is internal |
| Trager:not-algebraic | Validate.m (2 sites) | user | `x + a`, `Sqrt[x]/(x + Pi + E)` | OUT |
| Trager:radicand-not-rational | Validate.m | user | `1/Sqrt[x^3 + Pi + E]` | OUT: Pi and E together |
| Trager:parameters-with-constants | Pipeline.m | user | `(2 x + Sqrt[5])/((x^2 + Sqrt[5] x + a) Sqrt[x^2 + Sqrt[5] x + a])` | OUT: parameters |
| Trager:constant-outside-field | Field.m (residue field) | **fixed; dead -> internal** | `1/((x - (-3)^(1/4)) Sqrt[x^3 + 1])`, `(-2)^(1/6)`, `Sqrt[x^3 + (-3)^(1/4)]`; the K0 route on `{y^6 + 3 (x^3 + 1)^2, y}` | IN: `complexRadicalRoots`, `"GaussianConstantField"` |
| Trager:constant-outside-field | Field.m (gfConstImage) | **fixed; dead -> internal** | `1/((x - (1 + I)^(1/3)) Sqrt[x^3 + 1])` | IN: `complexRadicalRoots` |
| Trager:constant-outside-field | Constants.m (constToPoly) | **dead -> internal** | the generators are chosen greedily: an atom left out does not raise the degree, so it lies in Q(kept) | IN |
| TragerGeneral:constantField | GeneralPipeline.m | **dead -> internal** | the primitive element is searched among Sum_j k^j w_j up to the bound (r - 1) d (d - 1)/2 + 1, and the branch point through a bounded integer range: both searches are complete | IN |
| TragerGeneral:constantFieldAnswer | GeneralPipeline.m (2 sites) | **dead -> internal** (v0.7062) | the conjugate interpolation is exact and curveZeroQ is complete for algebraic constants (RootReduce on each coefficient of a leftover remainder); a degree-1 component's rational integral always exists | IN |
| TorsionModP:algebraic-constant | Field.m (2 sites) | **dead -> internal** | every caller takes p only with a degree-1 prime of the constant field; every entry declares its radical constants | IN |
| TorsionModP:complex | Field.m | **dead -> internal** | the callers skip p != 1 mod 4 under Q(i) | IN |
| TorsionGeneral:no-good-primes | TorsionGeneral.m | **dead -> internal** (v0.7068): the search has no cap and provably ends (Theorems G, T, S of "The good-prime bound"); a derived failure outside the explicit bad set is internal `generalGoodPrimeBound` / `generalFirstPrimeKernel` | `1/((x - 1) y)` on `y^2 = x (x - M)(x - 2M)(x + M)(x - 3M)`, M the product of the odd primes up to 283 (formerly this site): not elementary, orders mod 293 and 307, 2.3 s; the Tuitman witnesses unchanged | IN: closed |
| TorsionGeneral:class-number | TorsionGeneral.m (2 sites) | not reached | the lazy class number of an accepted prime (place counts declining at a good prime: not reached), and (v0.7068) a first prime above the place-count range on a curve whose equation has algebraic constants, not of Kedlaya's shapes: Tuitman's algorithm runs on a lift of the reduction, which Theorem T does not cover; bounded search (60 kernel failures) | IN: the one exception of the claim |

**In-scope failures that were not sites** (each was "failed" or a false verdict,
each fixed and asserted):
- **A false certificate.** `D[Log[Sqrt[x^4 + 1] + Root[3 + #^4 &, 4] x^2], x]`, which is
  elementary, was certified not elementary. The residues are +-1/2, so `residueField`
  returned the field Q. The divisors' places carry the Root, and the evaluator never
  reduces `Root[3 + #^4 &, 4]^4`, so the principal generator came out as 1. Under a
  general constant field the residue field is now K0 (`residueFieldTowerK0`). The
  same shortcut in `fieldOfRoot` (a residue factor over Q, internal
  `jacReduceNegativeDegree` on `1/((x - Root[#^3 - 2 &, 2]) Sqrt[x^3 + 1])`) and in
  the orbit construction's linear factors (`1/((x - I) (x - Sqrt[1 + Sqrt[2]])
  Sqrt[x^3 + 1])`) is closed the same way (`"GeneralConstantsAbsoluteRoot"`).
- **Complex radicals split by the evaluator.** `((-3)^(1/4))^2` evaluates to
  `I Sqrt[3]`, and `Sqrt[3]` is not in Q((-3)^(1/4)). TragerIntegrate now writes even
  roots of negative rationals other than -1, and radicals of non-rational complex
  numbers, as powers of Root objects. It maps the answer back exactly
  (`complexRadicalRoots`, `"ComplexRadicalRoots"`). This also removed internal
  `gaussianRootObjectsCount` on `Sqrt[1 + I]`.
- **`N[Root[...]]` did not converge** on a squarefree degree-16 polynomial with
  clustered roots (`Root::conv`), so the K0 tower's embedding failed (internal
  `ResidueFieldK0Embedding` on `(x - Sqrt[2])/((x^2 - 2 Sqrt[2] x + 3) Sqrt[x^4 + 1])`).
  Newton's stopping tolerance was 2^(-bits + 8) at working precision `bits`. The
  evaluation noise near a root of condition number kappa is about kappa 2^-bits, so it
  failed for every kappa > 2^8, and raising the precision moved the tolerance with it.
  The tolerance is now that of the answer, and the working precision rises below it
  (`src/root_numeric.c`).
- **The K0 route over Q(i) and Q(Sqrt[-3])** (`{y^4 + (x^3 + 1)^2, y}`, `{y^6 + 3 (x^3 +
  1)^2, y}`). A quadratic Root object evaluates to I and radicals again, so the
  constant was a literal I (decline `integralBasis`) or `I Sqrt[3]` (constant outside
  the residue field). The record now presents such a constant by its atoms: I through
  tragerConstantI, the radicals as radical constants, in a field containing K0. The
  general engine runs over `constNF[]` with I (`"GaussianConstantField"`).
- **Constants in a curve's equation, or Root/nested constants in the integrand of a
  curve** (`{y^2 - x^3 + Sqrt[2], y}`, `{y^3 - I x^3 - 1, y}`, `1/((x - Root[...]) y)`).
  These declined `integralBasis` or ran past 90 s. TragerIntegrateCurve now declares
  the constant field as TragerIntegrate does (`"CurveConstants"`). The real/imaginary
  split of a Gaussian integrand is limited to curves over Q (`curveOverQQ`): complex
  conjugation fixes only a real curve.

**Still without a verdict inside the claim** (re-measured in the completeness round of
2026-12-11, see "The slow cases"):
- (closed, v0.7066) TorsionGeneral above the place-count range on general
  plane curves and on binomials with an exponent not prime to m;
- timeouts, past 300 s and without a site:
  - `{y^6 - 2 (x^3 + 1)^3, y}` and `{y^4 - 4 y^2 (x^3 + 1) + 2 (x^3 + 1)^2, y}` with
    `1/(x y)` (the exact check of the third conjugate component);
  - `1/((x^3 - 2^(1/3)) Sqrt[x^3 + 2])`;
  - `1/((x - Sqrt[2]) (x - Sqrt[3]) (x^3 + 1)^(1/3))`.

  These are costs, not gaps: each is in the class the algorithm decides (a cost that
  grows much faster than the problem is a defect, as the n >= 10 cliff was: see "A single
  radical of large index", C03). Decided
  since: `1/((x - I) y)` on `y^3 = x^3 + (-2)^(1/3)` (215 s, not elementary),
  `(x^4 - Sqrt[3])/((x^4 + Sqrt[3]) (x^4 + 1)^(1/4))` (27 s, leaf 171),
  `D[Log[(x^2 + 1)^(1/3) + Root[#^5 - # - 1 &, 2]], x]` (0.01 s),
  `D[Log[Sqrt[x^4 + 1] + Root[#^3 - # - 1 &, 1] x^2], x]` (4.6 s).
- a constant given as a trigonometric value (`Cos[Pi/7]`). It is reported as a
  transcendental function, outside the class. A constant must be written as an
  explicit algebraic number: a radical, Root, AlgebraicNumber or I.

**Stress** (`--general --check`, 4 jobs): 0 WRONG and 0 DISAGREE; AGREE-ELEM 139,
AGREE-NONELEM 20, MATHILDA-ONLY 88, FRICAS-ONLY 0, NONELEM-UNCONFIRMED 35, TIMEOUT 0 --
the counts of v0.7045 (the corpora hold no algebraic constants; the runs check that
the changed routes leave the Q cases alone). The unit tiers (`alg_curves|trager|
bertrand|bronstein|flint_polymat|names` and the Root suites, 62 suites; `integrate`,
39 suites) pass. (Note, 2026-12-13, fix C10: these counts are of the run described
here and were not re-measured. The checked-in report `tests/data/trager_general_report.md`,
generated 2026-12-09 at 60 s per case and 6 jobs, has AGREE-ELEM 137, AGREE-NONELEM 19,
MATHILDA-ONLY 81, FRICAS-ONLY 1, NONELEM-UNCONFIRMED 28, TIMEOUT 16, and still 0 WRONG and
0 DISAGREE.)

**Checked, not a defect.** `TragerIntegrateCurve[I/((x - 2) y), {y^3 - y - x^2, y}, x]`
is NONELEM ("the Hermite remainder has a pole at infinity"), although the integrand has
no pole at infinity. The real integrand gives the same verdict, and it is right. The
differential has a double pole without residue at (0, 0). That is a second-kind class,
and in genus 1 no function can cancel it (L(P) = constants); the Hermite reduction moves
it to the shifted infinity.

### Torsion without an inert fibre (follow-up (d))

Two obstacles kept a prime from being good for the general torsion:
- **The frame mod p needed an inert fibre**, i.e. an n-cycle in the monodromy mod p.
  Kummer curves have none at p = 2 mod 3, and biquadratic covers never do.
- **The residue field needed a prime of degree 1 over p.** This was the commonest
  rejection: 14 of the 16 primes below 89 on curve10-rand2.

**Split frames** (`generalFrameModPSplit`, `jacUnitLeadingRow`;
`tragerOption["SplitFrame"]`). Take any unramified fibre z = b.
- The places over u = infinity are now several, P_1, ..., P_r, with D_inf = Sum P_i.
  The basis stays normal at infinity.
- So the shifted degree is min_i ord_P_i. The least s with L(D + s D_inf) != 0 is still
  read off the reduced rows, and the zero test (s = 0) is exact.
- Only the representation [A - d D_inf] could break: an h that attains s may leave a
  part Sum t_i P_i at infinity.
- So jacReduce takes an element whose leading vector at infinity is a **unit** of
  O_inf/v = GF(p)[y]/(g(b, y)) = Prod GF(P_i). Such an element has the same order at
  every P_i.

Such an element exists:
- The leading vectors at level K form a subspace (the predictable degree property).
- A subspace not inside one maximal ideal is not covered by the fewer than p + 1 of them
  (p > m), so it holds a unit, which a search along the moment curve finds.
- At the top level the span is all of O_inf/v, and the class 1 is solved for directly.

d may exceed the least s. That is harmless: d = 0 exactly when the class is zero,
because L(D) is then spanned by the inverse of a generator, whose leading part is a
unit.

Check: the order of one divisor in an inert frame and in a forced split frame
(`generalSplitFrameForce`), at the same prime, agrees on every case tried, with Lagrange
(h cl = 0) asserted.

**Residue fields over GF(p^f)** (`fieldGFq` in Field.m, `residuePrimeModP`;
`tragerOption["ResidueExtension"]`).
- The divisors are reduced at a prime of degree f of the residue field, into
  GF(p^f) = GF(p)[s]/(phi).
- The frame record is over GF(p), and its data are also elements of GF(p^f). An inert
  place of degree n splits into gcd(n, f) places over GF(p^f), so the split-frame
  reduction applies.
- The two-prime rule holds at any prime of good reduction of the residue field:
  J(K)[tors, prime to p] -> J(GF(p^f)) is injective.
- The group order comes from the **same L-polynomial**:
  #J(GF(p^f)) = Prod_i (1 - alpha_i^f) = Res_T(T^f - 1, L(T))
  (`generalLPolynomial`, `generalClassNumber[..., f]`).
- Checked against direct counts: N_f in genus 1, and (N_f^2 + N_2f)/2 - p^f in genus 2.
  The Weil bound for the second prime is taken over GF(p^f).
- Orders over GF(p), GF(p^2) and GF(p^3) agree (`generalResidueDegreeForce`).

GF(p^f) is **a fallback only**. It has no native kernel, and the package routines over
it are 50-100x slower than over GF(p): y^4 = x^4 + 4 took 97 s instead of 1.3 s with
these primes taken first. So generalGoodPrimes searches primes of degree 1 first. It
repeats the search with GF(p^f) only when fewer than two primes exist in range and the
caller allows it (`generalExtensionFallback`). Only the Q-basis construction does, as
its last resort.

**Order of the routes in the Q-basis construction.** This order keeps every v0.7045
answer at its v0.7045 speed:
1. the inert-frame primes (split frames blocked);
2. without them, the small multiples from images;
3. where v0.7045 declined, the split frames and GF(p^f) (mdsSplit).

The biquadratic `1/((x - 2) Sqrt[x^2 + Sqrt[x^4 + 1]])` stays at 29 s. With split
frames first it got a torsion order and then an exact power N delta over a large field,
which did not finish.

The trace certificate takes split frames at once, since they are measured faster there
(smaller primes):

| case | split frames | before |
|---|---:|---:|
| y^4 = x^4 + 4 | 1.3 s | 2.1 s |
| curve12-rand2 | 0.4 s | 0.7 s |
| Kummer y^3 = x^4 + 1 | 0.3 s | 0.9 s |

**Decline -> verdict.** These are biquadratic covers y = Sqrt[a] + Sqrt[b], on the
explicit curve y^4 - 2 (a + b) y^2 + (a - b)^2:

| integrand | a, b | v0.7045 | now |
|---|---|---|---|
| `1/((x - 2) y)` | a = x^3 + 1, b = x + 1 | "no good primes" | NONELEM, 0.7 s |
| `x/((x^2 + 3) y)` | a = x^3 + 1, b = x + 1 | past 120 s | NONELEM, 0.4 s |
| `1/((x - 2) y)` | a = (3 x^3 + 2)/2, b = (x^3 + 2 x^2 + 4)/2 | past 120 s | NONELEM, 5.5 s |
| `1/((x^2 + 2) y)` | a = (3 x^3 + 2)/2, b = (x^3 + 2 x^2 + 4)/2 | past 120 s | NONELEM, 1.5 s |

The radical engine confirms each on the Kummer split.

**Stress** (`--general --check`, 4 jobs): 0 WRONG and 0 DISAGREE. The counts equal
v0.7045's: AGREE-ELEM 139, AGREE-NONELEM 20, MATHILDA-ONLY 88, FRICAS-ONLY 0,
NONELEM-UNCONFIRMED 35, TIMEOUT 0 (BASELINE_GENERAL 0). No case is more than 1.5x slower
above 5 s.

**What remains for a complete general torsion.**
- **High genus.** The class number needs the place counts, up to p^genus <= 4*10^7, so
  genus >= 13 has no good prime (`TorsionGeneral:no-good-primes`).
- **A native GF(p^f) field** in the FLINT kernels (fq_nmod), so that the residue-field
  extension can come first instead of as a fallback.
- **The K0 route's residue primes under constants** (`{y^6 - 2 (x^3 + 1)^2, y}`).
- **Q(i) in the general record.**

### Completeness campaign, round 1 (unreleased: Trager completeness)

Four items from the audit's next steps:

- **(s) The K0 route under constants** (`{y^6 - 2 (x^3 + 1)^2, y}`). It was not a
  compatibility bug. The residue field has degree 12, and Q(Sqrt[2]) is inside it; at
  small p it has no prime of degree 1. The GF(p^f) fallback (`residuePrimeModP`) now
  admits residue fields that carry constants. It picks a prime of K above the degree-1
  prime of the constant field that reduces the curve's data (`gfConstRoot` /
  `gfImageI`): a factor of mu mod p at whose root every constant's representation takes
  that constant's image. Result: NONELEM via GF(17^2) and GF(23^2), in about 90 s. The
  radical engine agrees on the component.
- **(t) Q(i) on a general curve over Q** (`TragerIntegrateCurve`).
  - The split: f = fr + I fi with fr and fi over Q(x, y) (`gaussianParts`).
  - Why it is sound: complex conjugation is an automorphism of the function field over
    a curve with rational coefficients. So f is elementary iff fr and fi are, and a
    certificate for either part is one for f.
  - Result: the former internal error `kInvNotUnit` is now NONELEM in 0.1 s.
- **(v) Residue fields over Q(constants) past ToNumberField** (the former sites
  `Trager:residue-field-QI` / `-NF`).
  - The tower is built over K0 = constNF[] (`residueFieldTowerK0`), which carries I and
    the radical constants. `residueFieldTower` records neither.
  - For constants that only multiply, the split by linearity comes first
    (`constantLinearSplit`, `tragerOption["ConstantLinearSplit"]`). Write
    f = Sum_j gamma^j f_j over Q(gamma), with f_j over Q, when the denominator is free
    of the constants.
  - Why it is sound: every embedding sigma of Q(gamma) extends to an automorphism of C.
    That automorphism maps elementary integrals to elementary ones, and the matrix
    (sigma(gamma^j)) is invertible. So f is elementary iff every f_j is.
  - A coordinate without a verdict falls back to the usual route.
  - Results: `I/((x^9 + x + 1) Sqrt[x^3 + 1])` and the same with `Sqrt[2]` timed out
    over K0 (a huge splitting field); they are now NONELEM in 2 s.
    `1/((x - I) (x - Sqrt[2]) Sqrt[x^3 + 1])` is NONELEM in 1.5 s through the K0 tower.
  - The two site ids are deleted from BASELINE_M.
- **(u) The dim L(0) > 1 signal** is the tragerFail class "ConstantField", no longer the
  Unimplemented site `TragerGeneral:constantField`. TragerIntegrateCurve answers it by
  the K0 route. The site stays for the genuine gap (no constant field found).

- **(w) Transcendental constants** (`TragerIntegrate`, Pipeline.m).
  - **An x-free factor comes out** (`tragerConstantFactor`): Int c g = c Int g, and c g
    is elementary iff g is. This decides `Sqrt[Pi]/Sqrt[x^3 + 1]`,
    `Pi Sqrt[x]/(x + 1)`, `Sqrt[2]/Sqrt[x^3 + a]` and a product of three Root
    constants over a radical.
  - **One transcendental constant becomes a parameter** (`tragerTranscendentalParameter`).
    This applies to Pi or E, and E only outside an exponential of x. Why it is sound:
    Q(Pi) = Q(a) as fields, and elementary integrability is algebraic over the
    constant field. Examples: `1/Sqrt[x^3 + E]` is NONELEM, `x/Sqrt[x^4 + Pi]` is
    elementary.
  - **Pi and E together are not attempted.** Their algebraic independence is an open
    problem, and the result stays "implementation incomplete".
  - **Still open:**
    - a radical constant beside a parameter, not as a factor
      (`1/((x - Sqrt[2]) Sqrt[x^3 + a])`, Phase 4.4);
    - Root constants without a primitive element, not as a factor (Constants.m).

### Completeness campaign, round 3 (unreleased: Trager completeness round 3)

**(r) Native GF(p^f) kernels.**
- **What changed.** `src/poly/flint_polymat.c` gained the field kind `PM_FQ`: GF(p)[t]/(mu),
  selected by `Modulus -> p` with `Extension -> {t, mu}`. It is FLINT's fq_nmod
  through the gr layer (`_gr_ctx_init_fq_nmod_from_ref`; the gr context owns and frees
  the fq_nmod context). Hermite forms (products, determinant multiple, denominator),
  weak Popov forms, det/adjugate, division, gcds, structure constants and reduced
  coordinates all run over it on the generic gr code. Only three things are specific
  to it:
  - element conversion, with mu and the coefficients reduced mod p (a denominator
    divisible by p, or a mu reducible mod p, leaves the call unevaluated);
  - the denominator's common factor, a gcd over GF(p) of every t-coefficient
    (`pm_fq_common_factor`, the package's idealReduce);
  - the characteristic-0 multi-modular shortcuts, switched off.
- **The package side.** `fieldGFq` uses the kernels when
  `tragerOption["NativeGFq"]` is True (`nativeOpts`, `nativeQ`).
- **Checks.** Every kernel's result equals the package routine's over GF(49): hnf,
  hnfModDet, kExtGCD, kGCD, kDivRem and polyDetAdjugate (test_trager_completeness,
  test_flint_polymat). No leaks.
- **Result.** The K0-route witness `{y^6 - 2 (x^3 + 1)^2, y}` over GF(17^2) and
  GF(23^2) went from 93 s to 1.9 s. It moved back from the nightly suite into the unit
  completeness suite.
- **Extension-first was measured and is OFF** (`tragerOption["ResidueExtensionFirst"]`):
  - Even with the kernels, a prime of degree 2 costs more than a larger prime of
    degree 1. curve10-rand2 went from 3.4 s to 9.6 s, curve12-rand2 from 0.5 s to 1.6 s,
    and y^4 = x^4 + 4 from 1.6 s to 2.5 s. nested-cube-04 went from 16 s to over 180 s,
    because its degree-12 trace field runs at GF(p^2) and GF(p^3).
  - What remains on the package side over GF(p^f) is scalar work (kc/rc with
    PolynomialRemainder and Together per coefficient) in the residue supports and the
    divisor ideals.
  - The fallback order of round 1 stays (degree 1 first, GF(p^f) where that finds
    nothing), now about 50x faster.
  - Next step, if wanted: native residue supports (Res_Z and gcd over GF(p^f)[u]),
    then re-measure.
  - **Re-measured with native scalars (unreleased: native finite-field scalars).**
    A profile of curve10-rand2 at GF(7^2) placed the cost in the Jacobian order
    search, not in the residue supports. `kc` alone took 12 s of 20 s inclusive
    (22,455 calls). `FLINT`FiniteFieldReduce` (`src/poly/flint_ffreduce.c`) now does
    the scalar reduction, 6.6x faster with identical results. After that:
    - curve10-rand2 takes 3.0 s with extension-first, 2.4 s with degree 1 first;
    - nested-cube-04 takes 178 s with extension-first, 18 s with degree 1 first.
      12 s of the 18 s go to the L-polynomial (PlaceCounts) at the first prime.
    - The remaining gap is package overhead spread over `jacReduce`,
      `jacUnitLeadingRow`, `elementInverse` and the division wrappers: about 2-3x per
      class operation over GF(p^f) against GF(p).
    - Extension-first stays off. The scalar kernel speeds up both routes
      (`tragerOption["NativeScalars"]`).

**Constants that are not a factor.**
- **A radical constant beside a parameter.** This was `Trager:parameters-with-constants`;
  the site remains for constants inside the radicand.
  - `constantLinearSplit` now admits parameters. The embeddings of Q(params)(gamma)
    over Q(params) extend to automorphisms of the algebraic closure, which commute
    with d/dx, so the linearity argument holds.
  - With parameters, a denominator holding the constants is made free of them: by the
    cofactor of its norm, the first row of the adjugate of the multiplication-by-den
    matrix on 1, g, ..., g^(d-1). The identity den c = det is checked before use.
  - Without parameters it is not done, so the residue fields over Q(constants) keep
    their answers.
  - The coordinates run in the parametric engine under `"ConstantSplitParamBudget"`
    (20 s). On expiry the former route runs, which declines.
  - Results, each verified by differentiation:
    - `x/((x^2 - Sqrt[3]) Sqrt[x^2 + a])`, `1/((x - I) Sqrt[x + a])` and
      `(x + Sqrt[2])/Sqrt[x^2 + a]` are now elementary.
    - `1/((x - Sqrt[2]) Sqrt[x^3 + a])` does not finish its parametric torsion within
      the budget and stays incomplete. Before, it declined at once; now it declines
      after 20 s.
- **Root constants without a primitive element, not as a factor**
  (`1/((x - r1 r2 r3) Sqrt[x^3 + 1])`, r_i roots of quintics and a septic). Left open:
  - The constants enter through one algebraic number of degree up to 5 * 7 * 5 = 175.
  - The linear split would have 175 coordinates, each with a degree-175 norm
    denominator.
  - Any residue field contains that number.
  - No sound route costs less than the compositum.
  - *Measured (unreleased: Root constants note).* The compositum is not the obstacle:
    - `MinimalPolynomial` of r1 r2 r3 (degree 175) takes 0.035 s.
    - Isolating the right root numerically takes 0.08 s (NSolve at 60 digits; the
      nearest other root is 0.21 away).
    - The obstacle is the engine over a constant field of degree 175. With the constant
      written as that single Root, `TragerIntegrate[1/((x - c) Sqrt[x^3 + 1]), x]`
      does not finish in 280 s. So the site stays: an immediate decline is better than
      a five-minute one.
  - The specialisation argument of the parametric trace certificate does not carry
    over: c is one algebraic number, not a generic point, and torsion is exactly what
    special values create.
  - A route that might work: decide only the non-elementary half, by reductions at
    degree-1 primes of Q(c) (simple roots of the minimal polynomial mod p). No
    arithmetic in Q(c) itself, only the curve and the divisor mod p. That needs the
    Hermite reduction and the residues written once over Q(c) symbolically, then only
    reduced. Left as a design note.

**(i) K0 answers with constants beyond K0** (formerly `TragerGeneral:constantFieldAnswer`).
- The design: a sum over the conjugate components (`integrateGeneralCurveConjugates`,
  `tragerOption["ConjugateComponents"]`).
  - A curve over Q that is irreducible but not absolutely irreducible splits over K0 =
    Q(c) into the conjugate components F_k, on which the function gamma(x, y) of [T]
    Ch 3 takes the value c_k (the roots of c's minimal polynomial).
  - Each component is integrated on its own, with its own constants, giving ad_k. No
    constant has to be carried from one component to another.
  - The answer is F = Sum_k ad_k L_k(gamma(x, y)), with L_k(T) = Prod_(j != k)
    (T - c_j)/(c_k - c_j), the Lagrange basis on the roots.
- Why it is sound:
  - On F_k the weights are delta_jk, and they are constant along the curve. So
    F' = ad_k' = f on F_k, for every k.
  - F is checked exactly on F(x, y) = 0 by `curveZeroQ`. The remainder modulo F in y
    is reduced by a relation for each constant atom: s^q = r^p for a radical, and for
    a Root its minimal polynomial over the field of the radicals present. Exactly one
    irreducible factor of the Root's polynomial vanishes at it, since the factors are
    coprime. It is the one that is not bounded away from 0 at 50 digits, where the
    others are of size 1-10. A zero remainder holds at the actual constants.
- The rejected alternative: writing a constant beyond K0 as a root of a polynomial in
  gamma (`Root[q(gamma(x, y), #), k]`) is not sound. The root numbering does not
  commute with the embeddings.
- Components of degree 1 in y (`{y^2 - 2 (x^3 + 1)^2, y}`, formerly the internal error
  generalCurveDegree) take the same route: y = r_k(x), and each integrand is rational.
- Results:
  - `{y^4 - 2 (x^3 + 1)^2, y}` with 1/(x y) (was incomplete): elementary.
  - `{y^2 - 2 (x^3 + 1)^2, y}` with 1/(x y), `{y^3 - 2 (x^2 + 1)^3, y}` with 1/y, and
    `{y^2 - 2 x^2, y}` with x/y = y/2 (were internal errors): elementary.

**Outside the class: a decline, not "incomplete"** (item 4).
- **Not an algebraic function of x** (`nonAlgebraicDecline`, Validate.m): a power of an
  expression in x with a non-rational exponent (`x^Sqrt[2]`, `x^a`), or x inside a
  function other than Plus, Times and Power (`Sqrt[x] f[x]`). The result is
  `{"failed", "outside Trager's class: ..."}`. Through Integrate it comes back
  unevaluated without Integrate::incomplete. The site `Trager:not-algebraic` remains
  for what is neither: `x + a` reaching canonicalForm.
- **A zero divisor of the reducible radical** (`1/(Sqrt[x^2] - x)`). The denominator
  vanishes identically on the component y = x of y^2 = x^2, so the integrand is not a
  function on the curve, and no expression is an antiderivative on every component.
  It is a decline, and the site `Trager:reducible-radical` is deleted (ratchet 63 ->
  62). Reducible radicals without a zero divisor (`Sqrt[x^2 + 2 x + 1]`,
  `1/Sqrt[4 x^2]`, `x/((x + 1)^3)^(1/3)`) were already answered: their content comes
  out.
- **Not converted, a question for the user:** the transcendental functions
  (`Sin[x] Sqrt[x]`). They use the separate "Incomplete" class, whose documented
  meaning is "outside the class Trager decides", and Integrate reports it as
  implementation incomplete, pointing to Method -> "Bronstein". Turning that class
  into a decline changes Integrate's messages for every such input, so it is left as
  it is.
- **The log part over parameters with a large splitting field**
  (`1/((1 + a + x^2) (1 + x^3)^(1/4))`, Pipeline.m:109).
  - *Round 3:* left open. The trace functionals over Q(a) are Q(a)-valued, and a
    verdict at a specialisation of a says nothing about the generic integral.
  - *Now (v0.7055):* the non-elementary half is
    decided by a trace certificate at a good specialisation (`paramTraceCertificate`).
    The argument runs through divisors, not verdicts:
    - Let a0 be a good point (`paramGoodSpecialization`, as for the parametric
      torsion orders): the same curve, genus, branch-free denominator and E, and
      R(a0, Z) squarefree of the same degree with no zero root.
    - The specialisation s of the residues is a bijection of the roots of R, and every
      Q-linear relation among them specialises. So s is a well-defined Q-linear map
      V -> V0 between the Q-spans of the residues.
    - For a Q-linear lambda0 on V0, lambda = lambda0 o s is Q-linear on V. If the
      integral is elementary, Sum lambda(alpha_i) P_i is torsion over C = Q(a)-bar:
      with the c_j a Q-basis of V, it is Sum_j lambda(c_j) div(u_j).
    - That divisor specialises to D0 = Sum lambda0(alpha_i0) P_i0. Specialisation of
      the smooth model is injective on torsion (Lemma E4.4). So if the trace
      certificate over Q at a0 shows D0 of infinite order, the integral is not
      elementary.
  - The witness now gives "not elementary" in 0.15 s.
  - The elementary half, the logands over Q(a)(splitting field), still needs the
    Q-basis construction there or a parametric torsion bound. An elementary integral
    of this shape stays incomplete: no certificate can be produced for it, and none
    is claimed.

### Genus >= 13: design note (q)

**The limit.** The general torsion needs, at two good primes, the order of a reduced
class. That order comes either from the class number h = L(1) or from a small-multiple
search. h needs the place counts N_1..N_g over GF(p^k), k <= g, at a cost of about
p^g. That is capped at p^g <= 4*10^7, and p > n (the y-degree) is needed. So genus 13
already fails at p = 5.

**Options**, roughly by cost:
1. **L-polynomial by p-adic point counting.** Kedlaya's algorithm (hyperelliptic,
   p odd and small) and Harvey's average polynomial time (hyperelliptic) or
   Tuitman's algorithm (general plane curves, via Frobenius on Monsky-Washnitzer
   cohomology).
   - The cost is polynomial in g and log p, so genus 13-30 is feasible at small p.
   - It needs a Frobenius lift and a basis of H^1_MW: a substantial project, roughly
     the size of the van Hoeij engine.
   - Soundness: the L-polynomial is exact (precision bounds from Weil), and the
     functional equation and Hasse-Weil are checks.
2. **Orders without h**, by baby-step giant-step on canonical reduced forms.
   - The reduced divisor is unique when the frame has a place of degree 1 at infinity.
     Such a place exists for most curves at most primes, and the split frames already
     handle several places.
   - The cost is about sqrt(#J) ~ p^(g/2) class operations: 5^6.5 ~ 3*10^4 at genus 13
     and p = 5. That is feasible, where the place counts (5^13 ~ 10^9) are not.
   - The order found is exact (the least M with M cl = 0 by BSGS, then reduced
     prime by prime). So it is a sound input to the two-prime rule, and no class number
     is needed.
   - The ingredients are canonical keys (a Popov form at a degree-1 place,
     `jacKey`, as in the radical engine) and a jacReduce at that place.
3. **Bounding the order by a multiple of h without h** (e.g. #J(GF(p)) divides
   gcd over k of #J(GF(p^k))-related quantities). This gives no saving, since each
   still needs N_k.
4. **Larger primes are not a remedy.** p^g only grows.

**Recommendation.** Option 2 first: it reuses the frame and reduction machinery, and its
output is an exact order. Option 1 is a long-term project. Nothing is implemented this
round.

### High genus (unreleased: Trager high genus)

The design note above recommended baby-step giant-step on canonical forms. Measuring
it first changed the plan. At genus 13 the square root of the Weil range is about
4*10^6 class operations at p = 5, hours of work, while FriCAS takes 43 s. What was built
instead:

- **Only the first prime needs a class number** (`tragerOption["SecondPrimeUnbounded"]`).
  - The two-prime rule reads an exact order at the first prime p only. At the second
    prime q it needs the prime-to-pq part and the p-part, which `generalOrderModPGiven`
    gets from the Weil bound alone (q^a M cl and p^b, O(g log q) class operations).
    The screening prime needs no class number either.
  - So the cap p^genus <= 4*10^7 now applies to the first prime only, and later primes
    may be as large as the search goes.
  - The place-count limit r <= 12 became the work bound p^r <= 4*10^7, so 3^13 counts.
- **The record's own infinity as a frame** (`generalFrameModPInfinity`,
  `tragerOption["InfinityFrame"]`).
  - When no finite point b of GF(p) gives a frame (only three points at p = 3), z =
    infinity of the record serves. That is the shift point x = a, which is ordinary and
    carries no residue. It must stay ordinary mod p: the fibre
    Sum_j [z^(k (m - j))] c_j(z) y^j (y = yl z^k regular there, as for the finite
    frames) squarefree of degree m.
  - Inert or split frames are both handled.
  - Checked: orders equal those of the finite frames at the same prime
    (`generalInfinityFrameForce` in `test_trager_completeness_torsion`).
- **The radical engine hands over** (`generalTorsionFallback`,
  `tragerOption["GeneralTorsionFallback"]`, `"RadicalTorsionBudget"` = 20000).
  - Its order search at the first prime is baby-step giant-step, about Sqrt[order]
    class operations, and its prime choice is fixed (degree-1 residue primes). On a
    divisor of infinite order that is Sqrt[#J] ~ p^(genus/2): at genus 13 and p = 5 over
    300 s.
  - The search now runs first up to the budget. Torsion divisors, with small orders,
    are found exactly as before.
  - Past it, when the full search would cost more (p^(genus/2) > budget), the radical
    engine declines. TragerIntegrate then integrates the same f on the curve
    q Y^n - p = 0 (b = p/q) by the general engine and maps the answer back, verified.
    A certificate there is one for f, since it is the same function field.
  - When the general engine has no first prime either, its "implementation
    incomplete" is reported.

**Results:**

| Integrand | Before | Now | FriCAS |
|---|---|---|---|
| `1/((x - 2) Sqrt[x^27 + x + 1])`, genus 13 | over 300 s | 7.5 s, NONELEM | 43 s |
| the same on the explicit curve | no good primes | 1.6 s | -- |
| `1/((x - 2) Sqrt[x^15 + x + 1])`, genus 7 | over 300 s | 4.9 s | -- |
| `(27 x^26 + 1)/((x^27 + x + 1) Sqrt[x^27 + x + 1])`, elementary | radical engine | radical engine, unchanged | -- |

**Still open.** There is no first prime when p = 3 is bad and 5^genus > 4*10^7: genus
14 with bad residues at 3, or any curve with m >= 3 beyond genus 10.
- For those, the L-polynomial needs p-adic point counting (Kedlaya, Harvey for
  hyperelliptic curves; Tuitman for plane curves).
- Alternatively, the exact order at one prime by baby-step giant-step at about
  p^(genus/2): impractical beyond genus ~16 at p = 5.

### Genus >= 14: p-adic L-polynomials (unreleased: Trager p-adic L-polynomial)

The high-genus round left no first prime when p = 3 is bad and 5^genus > 4*10^7. The
witnesses were `x/((x^2 - 3) Sqrt[x^29 + 2 x + 3])` (genus 14),
`TragerIntegrateCurve[1/((x - 2) y), {y^2 - (x^41 + x + 1), y}, x]` (genus 20) and
`1/(x (x^15 + x + 1)^(1/3))` (genus 13, m = 3). Design note (q) option 1 is now built.

**The kernel.** `c["LPolynomial", Modulus -> p]` (`src/alg_curves/ac_kedlaya.c`).
- It handles curves of degree 2 in y, and binomials `a_m y^m + a_0` (superelliptic).
- The model mod p is w^m = F(z), with F squarefree and its factors' exponents
  reduced mod m.
  - For m = 2 any degree is taken. An even degree has two points at infinity, and the
    extra class carries eigenvalue (lc/p) p.
  - For m >= 3, gcd(m, deg F) = 1 is required. A degree divisible by m is first
    lowered by z = z0 + 1/u at a root of F in GF(p).
- Frobenius on H^1, with basis x^i y^(-j) dx:
  - Kedlaya's algorithm for m = 2, Gaudry-Guerel's generalisation for m >= 3;
  - one power of y per basis form, `H_j = Sum_k binomial(-j/m, k) E^k F^(p(K-k))`;
  - divide-and-conquer F-adic expansion;
  - y-reduction by d x d matrices (v = A F + B F');
  - x-reduction by d(x^k y^(m-j)).
- Arithmetic is exact mod p^W. Divisions by multiples of p are absorbed in a tracked
  scale p^S, and only units are inverted. The charpoly is computed exactly from the
  integer matrix and divided by p^(iS).
- Precision: the coefficients of the characteristic polynomial are conjugation
  invariant. So an error of valuation P on the basis lattice changes them by P - e
  only, e the index of the crystalline lattice, not by i e.
- Checks, any of which voids the answer:
  - every c_i is p-integral;
  - the functional equation holds for the coefficients above g;
  - the Weil bounds hold;
  - N_1 agrees with a direct count.
- The caller's soundness does not rest on these checks. Lagrange (h cl = 0) is asserted
  before an order is read off h, and that order is exact for any multiple of it.

**Validation.** Against the place counts, on 9 curves at p = 3 .. 101 (odd and even
degree, a non-monic leading coefficient, a model with a y-term), the L-polynomials are
equal wherever both apply (`test_trager_high_genus`, `test_kedlaya`). Where the
reduction drops genus, the length differs and generalLPolynomial reports a bad prime.

**Wiring** (`tragerOption["KedlayaLPolynomial"]`, `"KedlayaAbove"` = 4*10^7):
- `generalLPolynomial` takes the kernel above the place-count range;
- `generalGoodPrimesScan` admits a first prime beyond that range for a record of degree
  2 in y.

The place counts stay the reference inside their range, so every former verdict keeps
its route and its speed.

A first prime above the range must have its class number: the kernel can decline at a
prime (a superelliptic model of degree divisible by m with no root of F mod p, a failed
check). `generalGoodPrimesScan` then passes to the next prime. The class number is
memoised, so the order search reuses it.

**Results** (formerly "implementation incomplete" at TorsionGeneral:no-good-primes):

| integrand | genus | verdict | time |
|---|---|---|---|
| `x/((x^2 - 3) Sqrt[x^29 + 2 x + 3])` | 14 | not elementary (trace functional, primes 59 and 61) | 122 s |
| `TragerIntegrateCurve[1/((x - 2) y), {y^2 - (x^41 + x + 1), y}, x]` | 20 | not elementary (11 and 13) | 47 s |
| `1/(x (x^15 + x + 1)^(1/3))` | 13, m = 3 | not elementary (13 and 19) | 12 s |
| `TragerIntegrateCurve[1/((x - 2) y), {y^3 - (x^20 + x + 1), y}, x]` | 19, m = 3 | not elementary (5 and 11) | 10 s |
| `D[Log[Sqrt[x^30 + x + 1] + x^15], x]` | 14 | elementary, verified | 0.3 s |

The genus-13 witnesses of the high-genus round keep their verdicts. They now use primes
5 and 7, where they used 3 (GF(9)) and 5.

**Stress** (radical corpus, `--check`, 4 jobs): 0 WRONG, 0 DISAGREE, 0 Trager TIMEOUT.
Trager decides all 378 cases: 183 verified antiderivatives and 195 certificates.
FriCAS failed at startup on every case of this run (ERROR in 0.05 s; it ran standalone
afterwards), so the run has no cross-check. The run of the audit item (`--general`)
had one.

**What remains for the general torsion at high genus.**
- A curve that is neither of degree 2 in y nor a binomial in y has no p-adic kernel
  here. Tuitman's algorithm covers general plane curves. Above the place-count range
  such a curve still reports TorsionGeneral:no-good-primes.
- A superelliptic model with mixed exponents mod m has no kernel either, for example
  `w^3 = f^2 g`, the radical `((x^4 + 1)^2 (x + 2))^(1/3)`. Gaudry-Guerel needs
  w^m = F squarefree.
- The kernel's cost is linear in p. The first prime is the least good one, and residue
  fields can make it large (59 for the genus-14 witness, which is 100 s of its 122 s).
  The F-adic expansion is done once per basis form. Sharing it across the forms (one
  expansion of H_j, shifted by carries) would cut that by about the genus.

### Mixed multiplicities, and the kernel made fast (v0.7062)

**The gap.** Gaudry-Guerel's algorithm, like Kedlaya's, needs the model `w^m = F` with
F squarefree, because its pole reduction solves `v = A F + B F'`, which needs
`gcd(F, F') = 1`. A radical with factors of different multiplicity,
`w^3 = (x^2 + 1)^2 (x^13 + x + 1)` (genus 14), has no such model: no power `F^k`,
k prime to m, makes all exponents 1 when they differ mod m. Above the place-count range
it had no first prime (`TorsionGeneral:no-good-primes`).

**The construction** (`kd_lpoly_mixed`, `src/alg_curves/ac_kedlaya.c`). Let
`F = c Prod_e R_e^e` mod p, R_e squarefree, pairwise coprime and monic, e = 1..m-1 the
exponents mod m, each prime to m, and `gcd(m, D) = 1` for D = deg F. Put
`R = Prod_e R_e` (r = deg R) and `G = R F'/F = Sum_e e R_e' R/R_e`, a polynomial.

1. *Ramification.* Every root of R and the point at infinity is totally ramified (e and
   D prime to m), so Riemann-Hurwitz gives `2g = (m - 1)(r - 1)`.
2. *Eigenspaces.* Let U be the affine curve minus the points over the roots of R. On U,
   w is a unit. The automorphism `w -> zeta w` splits `H^1_MW(U)` into eigenspaces, w^(-j)
   carrying the character chi_j. Every removed point is fixed by mu_m, so the residue
   there of a form in a non-trivial eigenspace is 0: for j != 0 the chi_j part of
   `H^1(U)` is that of the complete curve. It is the de Rham cohomology of the rank-one
   connection `d - (j/m) F'/F dz` on P^1 minus r + 1 points, of dimension r - 1, with
   basis `z^i w^(-j) dz`, 0 <= i <= r - 2. (For F squarefree this is Gaudry-Guerel's
   basis.)
3. *Frobenius.* With the lift `sigma(w) = w^p (1 + E/F^p)^(1/m)`, `E = F(z^p) - F(z)^p`,
   `sigma(z^i w^(-j) dz) = p z^(p(i+1)-1) H_j F^(-N) w^(-j') dz`, where `j' = p j mod m`,
   `N = p K + (p j - j')/m` and `H_j = Sum_(k<=K) binomial(-j/m, k) E^k F^(p(K-k))`, as in
   the squarefree case. With `Z = Prod_e R_e^(emax - e)` one has `F Z = c R^emax`, so
   `F^(-N) = c^(-N) Z^N R^(-N emax)`: a pole of order `S0 = N emax` in R.
4. *Pole reduction in R.* `d(B R^(-s) w^(-j')) = (B' R - B G_s) R^(-s-1) w^(-j') dz`, with
   `G_s = s R' + (j'/m) G`. Modulo R_e, `G = e R'`, so `G_s = R' (m s + j' e)/m` there,
   and `v = A R + B G_s` is solved class by class:
   `B = Sum_e (m/(m s + j' e)) (t I_e v mod R)`, t = R'^(-1) mod R, I_e the idempotent
   of R_e (lifted by `e <- 3e^2 - 2e^3`). Then `v R^(-s-1) w^(-j') dz` is cohomologous to
   `(A + B') R^(-s) w^(-j') dz`. Precomputed r x r matrices (`beta_e'`, `quo(beta_e R', R)`,
   `quo(beta_e G, R)`) make each step a few matrix-vector products.
5. *Reduction in z.* `d(z^k R w^(-j')) = (k z^(k-1) R + z^k (R' - (j'/m) G)) w^(-j') dz` has
   leading coefficient `(m k + m r - j' D)/m` at `z^(k+r-1)`, never 0 because m does not
   divide `j' D`; it lowers the polynomial part to degree r - 2.

When every exponent is the same e, `F^k` with `k e = 1 mod m` is squarefree and the
same curve (`w' = w^k/Prod f_i^((k e) quo m)`); that model goes to the squarefree kernel.
The characteristic polynomial and its checks (p-integrality, functional equation, Weil,
N_1 against a count) are shared (`kd_finish`). The caller's soundness still rests on
Lagrange (`h cl = 0`) asserted before an order is read.

**Validation.** On six mixed curves (m = 3 and 5, exponents {1, 2}, {1, 2, 3}, a curve
whose degree is divisible by m and is moved by `x = x0 + 1/u` at a double root, and one
with all exponents 2) the L-polynomials equal the place counts at p = 7, 11, 13; on
squarefree models the R-pole kernel equals the squarefree one
(`tests/test_trager_kedlaya_mixed.c`). `tragerOption["KedlayaMixed"] -> False` restores
the former scope.

**Result.** `1/((x - 2) ((x^2 + 1)^2 (x^13 + x + 1))^(1/3))`, genus 14: "implementation
incomplete" before; now not elementary (a trace functional over Q(gamma), orders modulo
13 and 23 disagree), 18 s (29 s on the explicit curve before the speed-up below).

**The kernel made fast.** Profiling the genus-14 witness at p = 59 (108 s per
L-polynomial) put about 90% of the time in the F-adic expansion. Two changes:
- *One expansion per character.* The columns `z^(p(i+1)-1) H_j` differ by `z^p`, so the
  digits of column i + 1 are those of column i multiplied by `z^p`, with a carry of
  degree < p from each digit to the next (`kd_shift_digits`): one division of degree
  `deg F + p` per digit, instead of a divide-and-conquer expansion of the whole
  polynomial per column. 108 s to 16 s.
- *Lean working precision.* The state of a reduction was stored as `p^s` times its value,
  exact mod p^W, with s the sum of every valuation divided out along the chain, about
  60 of the W = 90 digits. By Kedlaya's lemmas (2001, Lemmas 2 and 3; the same bound
  holds for each local exponent of the rank-one connection) the value of a partial
  reduction of an integral form of pole order s0 has denominators at most
  `p^floor(log_p(m s0))`. So the stored value is divisible by `p^(s - lambda)` and that
  content can be divided out as it appears (`kd_content`). Dividing loses the top digits,
  an error of `p^(W - s)` in the value at that stage; that error is an integral form, and
  its further reduction loses at most `lambda_y + lambda_x` digits. So
  `W = P + lambda_y + lambda_x + sbud` covers every scale up to a budget sbud. A scale
  above the budget, or any failed check, repeats the run at the full scale, so the lean
  run can only save time. 16 s to 8.2 s (W = 90 to about 40).

| integrand | before | now |
|---|---|---|
| `x/((x^2 - 3) Sqrt[x^29 + 2 x + 3])`, genus 14 (p = 59, 61) | 122 s | 21.8 s |
| `TragerIntegrateCurve[1/((x - 2) y), {y^2 - (x^41 + x + 1), y}, x]`, genus 20 | 47 s | 6.7 s |
| `1/(x (x^15 + x + 1)^(1/3))`, genus 13 | 12 s | 6.9 s |
| `1/((x - 2) ((x^2 + 1)^2 (x^13 + x + 1))^(1/3))`, genus 14, mixed | incomplete | 18.3 s |

**General plane curves.** A curve that is neither of degree 2 in y nor a binomial in y
still has no p-adic kernel above the place-count range. That needs Tuitman's algorithm
(2016, 2017): a Frobenius lift of y by Hensel lifting in `Z_p[x, 1/r][y]/(Q)`, integral
bases at the finite and infinite places as p-adic matrices W0 and Winf, and the
reductions at finite and infinite poles through the connection matrix. Built in the
next section.

### General plane curves: Tuitman's algorithm (v0.7066)

**The gap.** Above the place-count range (`p^genus > 4*10^7` at every good prime) a
plane curve that is neither of degree 2 in y nor a binomial in y had no class number at
a first prime, so its general torsion ended at `TorsionGeneral:no-good-primes`. For a
curve of degree 3 in y that is every curve of genus 13 or more (p > 3 is needed, and
5^13 > 4*10^7); for degree 4, genus 11 or more.

**The kernel.** `c["LPolynomial", Modulus -> p]` now takes such a curve to Tuitman's
algorithm (J. Tuitman, *Counting points on curves using a map to P^1*, Math. Comp. 85
(2016) 961-981, and *... II*, Finite Fields Appl. 45 (2017) 301-322; the design of his
`pcc_p`), `src/alg_curves/ac_tuitman.c`. The kernel `"Tuitman"` forces it on any curve.

**Algorithm.** Let f(X, y) in Z[X, y] be absolutely irreducible of degree n in y, p an
odd prime, p > n.

1. *An unramified infinity.* Choose a in Z, |a| < p, with f(a, y) squarefree of degree
   n mod p. Put X = a + 1/x, F(x, y) = x^D f(a + 1/x, y) = Sum F_i(x) y^i, and
   Y = u(x) y with u = c Prod pi^(k_pi) the least scaling such that F_n divides
   F_i u^(n-i) (c the content of F_n, pi its prime factors). Then
   Q(x, Y) = Y^n + Sum_(i<n) (F_i u^(n-i)/F_n) Y^i is monic in Z[x][Y], and the n points
   over x = infinity are the points over X = a, unramified, with local basis
   y^k = (Y/u)^k.
2. *A normal integral basis.* b_0 = 1, ..., b_(n-1): van Hoeij's basis of the integral
   closure of Z_(p)[x], reduced at infinity (Trager's normalisation: while the leading
   matrix of the b_j in the basis y^k at infinity is singular, a combination
   Sum_d c_d x^(rho_i - rho_d) b_d replaces the row of largest weight rho_i). Then
   e_j = x^(-rho_j) b_j is a local basis at infinity, b_0 = 1 is the only row of weight
   0, and Sum rho_j = g + n - 1.
3. *The connection.* r = the squarefree part of disc_Y(Q). M = r G with
   d b_j/dx = Sum_k (M_jk/r) b_k is polynomial, and normality gives
   deg M_jk + rho_k <= rho_j + deg r - 1 with top coefficient lc(r) rho_j [j = k].
4. *H^1(U).* U = the curve minus the fibres over the roots of r and over infinity. Every
   form on U is cohomologous to w . b dx/r with w polynomial, the exact ones of that
   shape are phi(v) . b dx/r, phi(v) = r v' + v M, and the top of phi(v) at weight
   wt(v) + deg r - 1 is lc(r) wt(v) top(v). So
   H^1(U) = E_red = {w : deg w_j <= deg r - 2} + Q_p x^(deg r - 1) e_0, of dimension
   n (deg r - 1) + 1.
5. *H^1(X').* At a root x0 of r the residue matrix A = M/r' mod (x - x0) is
   diagonalisable with eigenvalues i/e (e the ramification index of a point above x0),
   and its 0-eigenspace is the value part, so the residues above x0 vanish iff
   (w mod r) E_0 = 0, E_0 the spectral projector. The kernel of that condition is
   H^1(X'), X' the curve minus the n points at infinity, of dimension 2g + n - 1.
6. *Frobenius.* sigma(x) = x^p, sigma(Y) the root of Q(x^p, .) congruent to Y^p (Newton's
   iteration in the basis b over Z_p[x, 1/r]), sigma(b_m) = (Sum_l A_ml(x^p)
   sigma(Y)^l)/del_m(x^p), and sigma(w . b dx/r) = Sum_j w_j(x^p) sigma(b_j)
   p x^(p-1) r/r(x^p) . dx/r. Each image is reduced: the poles at the roots of r by
   v = Sum_lam (z P_lam)/(lam - k) mod r (P_lam = E_lam/r'), the degrees at infinity by
   phi(c x^(mu - rho_j) e_j/(lc(r) mu)), into E_red, then read in the basis of H^1(X').
7. *The L-polynomial.* charpoly(Frob | H^1(X')) = P(T) Prod_(phi | f(a, y) mod p)
   (T^d - p^d)/(T - p), d = deg phi: the residues at the n points at infinity carry
   Frobenius as p times their permutation. P(T) = T^(2g) L(1/T) is the exact quotient.

**Precision** (Tuitman 2016, Section 4; the argument of `ac_kedlaya.c`). The
coefficients a_i, i <= g, are needed modulo p^Nt with p^Nt > 2 binomial(2g, i) p^(i/2)
(Weil); a_(2g-i) = p^(g-i) a_i. The characteristic polynomial is computed exactly from
the integer matrix, and its coefficients are conjugation invariant, so an error of
valuation P in the matrix on our lattice changes them only by P - e, e the index of the
crystalline lattice. The losses are logarithmic: the reduction of an integral form of
pole order s has denominators at most p^floor(log_p(e_max s)) at the roots of r and
p^floor(log_p(mu)) at infinity (Kedlaya 2001, Lemmas 2-3, extended by Tuitman 2016,
Props 3.4-3.6), and the stored state is divided by its content as it appears, so the
working precision is W = P + those losses + a scale budget. The series
1/r(x^p) = Sum_(k<K) (-p s)^k r^(-p(k+1)) is truncated with K > P, and every element is
kept to r-adic depth p (K + O(1)): a digit of depth l of an overconvergent function on U
has valuation >= l/p - O(1). The kernel runs first with lean margins (a few digits)
and repeats a failed run with generous ones.

**Hypotheses** (Tuitman 2016, Assumption 1, in this model), each checked; a failure is
"no answer", and the general torsion passes to the next prime:
- p > n, and an unramified fibre over a point of GF(p);
- the integral basis has p-integral data, a unit leading matrix at infinity mod p, and
  reduces to the integral basis mod p (the index degrees agree with
  `IntegralBasis[..., Modulus -> p]`);
- r has a unit leading coefficient and is squarefree mod p: the removed points stay
  distinct. This is the hypothesis most often violated, by branch points that collide
  mod p, and it does not mean bad reduction (Part II of Tuitman's paper removes it by a
  different choice of U; not built);
- over each irreducible factor of r the eigenvalue differences are p-units (always for
  p > n^2).

**Checks**, any of which voids the answer: the structure of M at infinity (exact, over
Q); Sum rho = g + n - 1; dim H^1(X') = 2g + n - 1; Newton's residual Q(x^p, sigma(Y)) = 0
mod p^P on the kept digits; the remainders of the divisions by del_m(x^p); that the
reduced images have zero residues; p-integrality; the exact division at infinity; the
functional equation; the Weil bounds; N_1, and N_2 when p^2 <= 4*10^4, against a direct
count of places. The torsion's soundness does not rest on these: Lagrange (h cl = 0) is
asserted before an order is read off h, and the order is exact for any multiple of it.

**Worked example.** f = y^3 + x y + x^4 + 1 (genus 3), p = 7. At a = 0, F = x^4 f(1/x, y)
gives F_3 = x^4, F_1 = x^3, F_0 = 1 + x^4, so u = x^2 (at pi = x: k = max(ceil(1/2),
ceil(4/3)) = 2) and Q = Y^3 + x^3 Y + x^2 (1 + x^4). The fibre at infinity is
f(0, y) = y^3 + 1, which splits over GF(7) (y = 3, 5, 6): three rational points, and the
factor at infinity is (T - 7)^3/(T - 7) = (T - 7)^2. The kernel returns
{1, 2, 4, 28, 28, 98, 343}:
N_1 = 7 + 1 + 2 = 10 and N_2 = 49 + 1 - (4 - 8) = 54, both equal to `PlaceCounts`
({10, 54, 412}), and a_6 = 7^3, a_5 = 7^2 a_1, a_4 = 7 a_2 (the functional equation).

**Validation** (`tests/test_alg_curves_tuitman.c`):
- against `PlaceCounts` on general curves of genus 1 to 6 (degree 3 and 4 in y, a plane
  quartic, y^2 terms), each at p = 5, 7, 13 or 7, 11: all equal;
- against Kedlaya's algorithm on y^2 = F written with x as the dependent variable
  (models of degree 5, 6 and 7 in it) at p = 7 to 13, and on curves of Kedlaya's scope
  forced through `"Tuitman"`: all equal;
- the declines: a bad prime (removed points colliding), a genus drop at p = 7 for
  y^2 = x^5 + x + 1, p <= n; all give no answer.

**End-to-end** (TragerIntegrateCurve; "before" = `tragerOption["TuitmanLPolynomial"] -> False`):

| integrand | curve | genus | before | now |
|---|---|---|---|---|
| `1/((x - 2) y)` | `y^3 + x y + x^14 + x + 1` | 13 | > 600 s (timeout) | 19.4 s, not elementary (trace functional over Q(gamma), orders mod 13 and 19 disagree) |
| `1/((x - 2) y)` | `y^4 + x y + x^11 + 1` | 15 | > 300 s (timeout) | 41.6 s, not elementary (orders mod 5 and 7 disagree) |
| `D[Log[y + x^7], x]` | `y^3 + x y + x^14 + x + 1` | 13 | 1.7 s | 1.8 s, `Log[x^7 + y]` |

The elementary witness is decided either way: its residue divisor is principal, found
among the small multiples before any class number is needed. A torsion divisor of
order > 1 on a general curve of genus >= 13 was not constructed this round, so the
elementary half above the place-count range is exercised only through the shared
code path (the same first prime and Lagrange assertion), not by a dedicated witness.

**Wiring** (minimal hook in `TorsionGeneral.m`): `tuitmanCurveQ[g, y, p]`
(`tragerOption["TuitmanLPolynomial"]`, default True; p > n) joins `kedlayaCurveQ` in
`generalKedlayaQ` and `generalKedlayaRecordQ`, so `generalGoodPrimesScan` admits a first
prime above the place-count range for any plane curve, and `generalLPolynomial` takes
the kernel ("Automatic", which also sends a binomial with an exponent not prime to m to
Tuitman).

### Constants: one generator per field, arithmetic in the number field (C01/C02)

**The failures** (adversarial review, 2026-12). Every one was a constant field
that the arithmetic did not treat as one field:
- `D[Log[x + Sqrt[x^3 + x/2^(1/3) + 1]], x]`: internal `kExactQuoRemainder`.
- `1/(2x) + (-6 + 2^(1/3) x)/(8x Sqrt[9/4 - 3 2^(1/3) x/2 - 11 2^(2/3) x^2/4 + 2x^3])`
  (torsion 4): every prime from 3 to past 98 000 rejected, no end.
- The same with `x/2^(1/4)`, `x/2^(1/5)`: timeouts.
- `{y^3 - Sqrt[2] x^3 - 1, y}`, `{y^3 - 2^(1/3) x^3 - 1, y}`: `kExactQuoRemainder`;
  `{y^3 - Root[#^3 - # - 1 &, 1] x^3 - 1, y}`: `generalResidueResultantZero`;
  `D[Log[x + (Root[#^3 - # - 1 &, 1] x^3 + 1)^(1/3)], x]`: `specFrameClassDegree`.

**Causes and fixes.**
1. *Several generators for one field.* The evaluator writes 2^(2/3)/2 as 2^(-1/3),
   so 2^(1/3), 2^(-1/3) and 2^(-2/3) were all "constants" of one integrand.
   `gfConstField` found no single one generating the others and took the
   primitive element Root[-16 + #^3 &, 1]. Elements read back as polynomials in
   that Root object, which is no constant atom: kc and the zero tests no longer saw
   them as constants. Fix: `tragerConstantsOf` returns canonical generators
   (`canonicalRadicalGenerators`, Common.m): each radical b^(p/q) becomes b^(1/q)
   (b^(p/q) = (b^(1/q))^p on the principal branch, and b^(1/q) = (b^(p/q))^s b^t
   with p s + q t = 1, so the field is unchanged), and a generator lying in the
   field of the others is dropped. A consumer that writes the constants in the
   primitive element must then map every atom, not only the generators
   (`constantLinearSplit`, which otherwise recursed on 1/((x^2 - 2^(2/3)) Sqrt[x + 1])). Parameter-agnostic: it
   sees constants only.
2. *A field whose primitive element is a Root object* (a caller declaring its own
   constants keeps them) is now read back in the tower basis of its generators
   (`gfConstField` adds "render"), never in the Root object. Without this, the
   three-generator field gave a FALSE non-elementarity certificate on the torsion-4
   integrand: the principality of N delta was missed.
3. *gfMod reduces every element of the field.* A Root object is mapped through
   `gfConstImage` (ToNumberField against the primitive element); an algebraic number
   left over is the internal `gfModUnreducedConstant`, never a variable of GF(p)[x].
   The frame root 3 Root[-16 + #^3 &, 1]^2/32 had reduced to 27 Root[...]^2, never a
   root of G mod p: that was the endless search.
4. *Division over Q(constants).* `kDivRem`, `kInv` and `kExtGCD` over the field Q
   with constants (the radical engine's convention) used PolynomialRemainder over Q,
   which takes a constant for an opaque coefficient: a remainder zero in Q(Sqrt[2])
   came back as -594 - 420 Sqrt[2] - (3462 + 2448 Sqrt[2])/(-3 - 2 Sqrt[2]). They now
   run in constNF[] (`qConstViaNF`, Field.m) and read back. So does the lcm of the
   Hermite remainder's denominators (`commonDenominator`): PolynomialLCM over Q
   squared z^3 + 1 + r, the residue resultant vanished.
5. *A Root object in the log argument only.* The orbit trace over Q[Z]/(q), q
   rational, carried r as a literal symbol through every norm (past 400 s);
   `kauersTraceRel` now builds the absolute field K0(gamma) then too. Its zero
   residual read as nonzero (Together over the extension does not reduce a Root's
   powers); the exact zero test in constNF[] decides before the orbit route is
   abandoned. And a RootSum summand taken apart wrote Root[#^3 - # - 1 &, 1] as
   Root[-1 - s + s^3 &, 1] (`slotSubstitute` leaves nested pure functions alone).

**Termination of the radical good-prime search.** Each condition `goodPrime` tests
either fails at the divisors of a fixed nonzero number (denominators, discriminants,
resultants, leading coefficients, the reduced genus) or asks for a degree-1 prime of
the constant field K and of the residue field F above the chosen prime of K: a set of
primes of positive density (Chebotarev in the Galois closure of F). With every datum
reduced by the homomorphism `gfConstRoot` fixes, the search therefore ends. The bound
`tragerOption["GoodPrimeSearchMax"]` (20000 primes) is defensive: reaching it means a
datum escaped that homomorphism, and it is reported as the internal failure
`goodPrimeSearchBound` (`Integrate::tragerfail` under the pinned method).

**Messages (C11).** A pinned Trager call that ends in `{"failed", reason}` now issues
`Integrate::tragerfail` through the funnel; the cascade's unpinned probes stay
silent.

### The good-prime bound (v0.7068)

**The question.** The general torsion (`TorsionGeneral.m`) reduces a residue divisor
modulo two good primes and compares the orders. Its prime search,
`generalGoodPrimesScan`, tried at most 60 primes and then reported
`TorsionGeneral:no-good-primes`. A cap of that kind is not a decision procedure: a curve
whose bad primes include the first 60 odd primes would be left undecided, although
good primes exist. This section shows that every condition the search tests fails
only on an explicitly computable finite set of primes, or holds on a set of positive
density. The search therefore needs no cap. A failure outside the computed set is a
bug of the derivation, and it is reported as one.

**Setting.** The general record is a curve `g(z, y) = 0` with `g` in `k[z, y]`, where k
is Q or the number field of the constants. The curve has degree n in y, is absolutely
irreducible and has genus γ. The Hermite remainder is `ω = r dz`, with `r` in the
record's integral basis over the denominator `Dn(z)`. Its residues are the roots of
`R(Z)`, and they lie in the residue field K. The residue divisors are δ_i, and δ_α is the
divisor of the places at which ω has residue α. A prime p is reduced at a degree-1
prime 𝔭 of k above p, the prime that `gfConstRoot` / `gfImageI` fix. "Nonzero mod p"
means "a 𝔭-unit". Put

    H = lc_y(g) · disc_y(g) · Dn,    h = the squarefree part of H,    P0 = max(n, deg_z h),

and let the bad set **B_G** be the primes p at which one of the following holds:
- a coefficient of g or of Dn is not 𝔭-integral;
- one of `lc_z(lc_y g)`, `lc_z(h)` or `disc_z(h)` is not a 𝔭-unit.

The search computes these data once per record, in `generalCurveBound`, and tests them
in `generalCurveGoodQ`.

**The conditions, by kind.** `generalModPData` tests each condition below at p and
records the reason for a rejection in `generalModPWhy`.

| condition | kind | where it fails |
|---|---|---|
| p > n | bound | p <= n |
| p = 1 mod 4 when I is a constant; a degree-1 prime of the constant field | density | the primes that are not split in Q(i) or in the constant field |
| a degree-1 prime of K compatible with the constants (`residuePrimeModP`) | density | the primes with no such prime |
| `r`, `R` p-integral; `disc R`, `R(0)`, `lc R` nonzero; the residue polynomials (or the trace factors f_k) p-integral, and reduced squarefree and nonzero at 0; `disc μ` nonzero | finite | divisors of these nonzero numbers (their norms to Q) |
| a frame: a point b in GF(p) over which the fibre is unramified, with `Dn(b) != 0` | derived (Theorem G (i)) | p in B_G, or p <= P0 |
| the reduction has the same genus and is absolutely irreducible (`Bp["genus"]`, `dimL1`) | derived (Theorem G (ii)) | p in B_G, or p <= P0 |
| the split-frame unit matrix T is invertible; the GF(p^f) frame | derived (G (ii)) | as above |
| every reduced residue divisor has its degree | derived (Theorem G (iii)) | as above, with the finite conditions |
| the class number at a first prime above the place-count range | derived (Theorem T) | p dividing an entry of `c["TuitmanBadPrimes"]` |

**Theorem G (good reduction of the record).** Let p > P0 with p not in B_G. Then:
1. Some b in GF(p) has `Dn(b) lc_y(g)(b) disc_y(g)(b) != 0`, so the fibre over b is
   unramified: a split frame exists.
2. `g mod p` has degree n in y, is absolutely irreducible, and its normalisation has
   genus γ.
3. If the finite conditions also hold, then every reduced residue divisor δ̄_i has
   degree `deg δ_i`.

*Proof.*
1. Since `lc(h)` is a unit, the roots of `H mod p` are the reductions of the roots of
   h. There are at most `deg h < p` of them. Any other b has `H(b) != 0`, and
   `disc_y g(b, y)` is the discriminant of the specialisation, because its leading
   coefficient does not vanish at b.
2. Let S be the set of roots of h together with ∞. The cover `z : C -> P^1` is étale
   outside S, because there `lc_y g` and `disc_y g` are both nonzero. The roots of h are
   𝔓-integral (`lc h` is a unit) and pairwise incongruent modulo every prime 𝔓 above
   𝔭 (`disc h` is a unit), so the points of S stay distinct modulo 𝔓. The monodromy
   group G of the Galois closure embeds in S_n, and p > n, so p does not divide |G|.
   By Beckmann's theorem (S. Beckmann, *Ramified primes in the field of moduli of
   branched coverings of curves*, J. Algebra 125 (1989), 236-255), the G-cover has
   good reduction at 𝔓. Its reduction is a tame G-cover of P^1 branched in the reduced
   S, with the same ramification data, so by Riemann-Hurwitz the quotient curve C_p
   has genus γ. Over a point z0 outside S, y is integral over the local ring
   (`lc_y g(z0)` is a unit), so its reduction ȳ is a function on C_p. It satisfies
   `g mod p`, and at z0 it takes the n distinct roots of `g(z0, y) mod p` as its values
   (the discriminant is a unit). Hence [k(z, ȳ) : k(z)] = n, so `g mod p` is
   absolutely irreducible with function field k(C_p). Its integral basis over GF(p),
   `IntegralBasis[..., Modulus -> p]`, therefore gives genus γ and `dim L(0) = 1`.
3. The poles of ω lie over the roots of Dn, which are in S, and ω has no pole along
   the special fibre because r is p-integral. So ω is a section of `Ω(D)` on the
   smooth model, where D is the closure of its polar divisor. D is étale over the base:
   by Beckmann, its geometric points stay distinct, both over distinct points of S
   and within one fibre. The residue map `Ω(D) -> O_D` therefore commutes with
   reduction: `Res_P̄ ω̄` is the reduction of `Res_P ω`. The residues reduce to distinct
   nonzero values (`disc R` and `R(0)` are units), and every pole of ω̄ is the
   reduction of a pole of ω. So `δ̄_α`, the divisor of the places of residue ᾱ, is the
   reduction of δ_α, and the two have the same degree. ∎

**Theorem T (Tuitman's hypotheses).** Let f in Z[X, y] be the primitive integral model of
the curve (`generalRationalModel`; it exists when the equation has rational
coefficients). Let a be the first shift (0, -1, 1, ...) at which `f(a, y)` is squarefree
of degree n over Q and the exact record is usable. Let q_1, ..., q_k be the list that
`c["TuitmanBadPrimes"]` returns (`ac_tuitman.c`, `tm_bad_list`):
- `lc_y f(a)` and `disc_y f(a, y)`;
- `lc(r)` and `disc(r)`;
- the lcm of the denominators of A, cst, M, Winv, gnum and of the leading matrix at
  infinity;
- the leading coefficients of del and gden;
- the numerator and denominator of the determinant of the leading matrix;
- `lc(disc_Y Q)`;
- the eigenvalue differences `i_l e_j - i_j e_l` over one factor of r.

Then at every odd prime p > n that divides no q_i, the record of shift a meets every
hypothesis of the kernel. Its checks pass whenever the computation is correct.

*Proof.*
- `tm_einf` holds: `f(a, y)` keeps its degree and stays squarefree.
- `r mod p` keeps its degree and is squarefree. So r' is invertible mod r, and the
  factors r_t of r stay coprime, which the idempotents need.
- Every `tm_q2p` and every leading-coefficient test reads a p-unit.
- The leading matrix at infinity is p-integral with unit determinant.
- The index degree. The cover x of the model is étale outside the roots of r and ∞.
  The roots of r stay distinct and finite (by `disc r` and `lc r`), and ∞ is unramified
  because `f(a, y) mod p` is squarefree. By Beckmann (as in G (2)) the reduction has
  genus g. Riemann-Hurwitz (tame, ∞ unramified) gives
  `deg disc(O_p) = 2g - 2 + 2n = deg disc(O)`, and `disc_Y(Q mod p)` keeps its degree,
  by `lc(disc_Y Q)`. So the index degrees
  `(deg disc_Y Q - deg disc O)/2` agree, and `tm_index_mod_p == sumdeg_vh`.
- The eigenvalue differences are units, and each e <= n < p is invertible.
- The projector identities hold mod p. `Prod(A - λ)` vanishes in `Q[x]/(r_t)`, and its
  entries lie in the lattice `Z_(p)[x]/(r_t)`, which is free because `lc(r_t)` divides
  `lc(r)`.

The remaining steps (Newton's iteration, the divisions by `del(x^p)`, the zero
residues of the reduced images, p-integrality, the exact division at infinity, the
functional equation, Weil, N_1 against a count) are verifications of a correct
computation (Tuitman 2016, Props 3.4-3.6). A failure of one of them at such a prime
is a bug of the kernel. ∎

The record of shift a is *pinned*, so `ac_tuitman_lpoly` tries it first at every prime,
whatever other shifts are cached. The kernel's candidate list (at most 6 shifts, 2 new
builds per call) is therefore no bound on the guarantee. The kernel is run on the
lift of the reduction first, as before, which keeps every former timing. Only when
the lift fails is it run on the rational model, which Theorem T covers. The two give
the same L-polynomial, the one of the reduction.

**Theorem T′ (Tuitman over a number field, v0.7298).** Let the curve's equation have coefficients
in a number field K = Q[t]/(μ) (`constNF[]`). Let 𝔭 be a degree-1 prime of K above p > n with
p ∤ disc(μ) and the denominators of μ (`gfConstRoot[p]`), so that O_K/𝔭 = GF(p) and K embeds in
Q_p by θ ↦ t_∞, the Hensel lift of the root ρ of μ mod p.
- **Model.** Let R be the record of `tuitmanKRecord`: the general record's model over K (x = a + 1/z,
  a monic Y, the basis normal at infinity, r, M, 1/Q_Y, the eigenvalues over the factors of r over K,
  and the exponents and quotients r^k/del).
- **Bad set.** Let q_1, ..., q_k be the integers of `tuitmanKBadNorms`:
  - the norms to Q of lc_z disc_Y Q, of disc_z r, of the determinant of the leading matrix at
    infinity, and of the discriminant of the fibre at infinity;
  - the rational denominators of every K-coefficient of R, and disc(μ);
  - the eigenvalue differences.

Then at every such p dividing no q_i, the images of R in Z/p^N (N ≥ the kernel's working precision)
meet every hypothesis of the kernel. Its checks pass whenever the computation is correct.

*Proof.* Theorem T's proof, read at 𝔭 instead of p.
- Each condition of Theorem T is the non-vanishing at 𝔭 of an element of K, or the 𝔭-integrality of
  a coefficient. An element is a 𝔭-unit when its norm is prime to p, and its image under θ ↦ ρ is
  then nonzero mod p. A coefficient with rational denominators prime to p is 𝔭-integral.
- The Beckmann and Riemann–Hurwitz steps (the genus, and the index degree of the reduction) are
  statements about the cover over the completion K_𝔭 = Q_p. They need only the branch points to stay
  distinct (disc r) and finite (lc r = 1), ∞ to be unramified (the fibre's discriminant), and
  p > n (tame).
- The kernel reads R only through its images. Every exact quantity it cannot form on images (the
  exponents k and the quotients r^k/del) comes from R exactly, and the precision guard
  (`tm_run` returns -2) supplies more digits when needed. ∎

The images are fed to `c["TuitmanLPolynomialData", data, p, N]`, where c is an integer lift of the
curve mod 𝔭; the kernel reads only c's reduction. The checks against Q (the kernel on a curve over Q
with K = Q(√2) declared: equal L-polynomials) and against place counts (curves whose genus drops by
θ, at primes in range, and N_1..N_3 at p = 41 above it) are in `test_trager_tuitman_k`.

**Theorem S (the search ends).** Assume the default options: split frames allowed, the
second prime unbounded, and the kernels `KedlayaLPolynomial`, `TuitmanLPolynomial` and
`KedlayaMixed` (the `"Automatic"` kernel, whose last resort is Tuitman's algorithm).
The curve's equation may carry algebraic constants: Theorem T′ then plays the role of
Theorem T (v0.7298). Then `generalGoodPrimesScan[ctx, k, p0]` returns k
reductions.

*Proof.* Let L be the Galois closure of K(constants, i) over Q, and let Σ be the set of
primes that split completely in L, exceed P0, n and p0, and lie outside B_G, the
finite set and the bad set of Theorem T (or T′). By Chebotarev, Σ has density 1/[L:Q] > 0, so
it is infinite. Take p in Σ.
- p = 1 mod 4 under I, since i is in L.
- The constant field has a degree-1 prime above p.
- Every prime of K above p has degree 1, and one of them lies above the constant
  field's chosen prime, so `residuePrimeModP` finds a compatible prime.
- The finite conditions hold.
- The derived conditions hold, by Theorem G.
- The class number exists: by place counts in range, and above it by Theorem T, or by Theorem T′
  when the equation carries algebraic constants.

So every p in Σ is accepted, or else the search raises an internal error. Under the
defaults the loop condition holds at every odd p > n (Tuitman's algorithm takes
every such prime), so the loop runs until k primes are found. ∎

An explicit bound follows from the effective Chebotarev theorem (Lagarias, Montgomery
and Odlyzko, *A bound for the least prime ideal in the Chebotarev density theorem*,
Invent. Math. 54 (1979)). The least prime that splits completely in L is at most
`d_L^c` for an absolute effective constant c. With the finitely many bad primes
added, this bounds the length of the search as an explicit function of the data. It
is not a small number, and the search never needs to know it.

**What the code does** (`TorsionGeneral.m`).
- `generalGoodPrimesScan` has no cap under the defaults. Every condition is still
  tested at every prime, so the bad sets are a filter, not a trust assumption.
- A derived condition that fails at a prime outside B_G with p > P0 is an internal
  error, `generalGoodPrimeBound`.
- A failure of the kernel's class number at a first prime outside Tuitman's bad set is
  an internal error, `generalFirstPrimeKernel`.
- Neither is raised once a TimeConstrained budget has run out.
- A prime in a bad set is still tried, because B is sufficient, not necessary. So the
  primes chosen, and every verdict, are those of the former search.
- The 60-prime cap survives only as `tragerOption["UnguaranteedPrimeTries"]`, in
  two places outside Theorem S:
  - in a restricted mode it counts every prime tried, so the former search is kept
    exactly, with the same primes and the same cost. There are two restricted
    modes: the inert-frame preference of the Q-basis construction
    (`generalSplitFrameAllowed = False`, whose fallback, the split frames, is
    complete), and the former-scope options;
  - under the defaults it counts only the rejections the theorem does not cover: a
    kernel failure on a lifted model, and place counts that decline in range (not
    reached).
- `TorsionGeneral:no-good-primes` is now `throwInternal`: under the defaults the
  search cannot end with fewer than k primes.
- A restricted mode that runs out reports Incomplete ("no good primes in the bounded
  search of a restricted mode"). It is retryable: the Q-basis construction falls
  back to the complete search, and the radical engine's hand-over (`Pipeline.m`)
  reports it as it reports an Unimplemented site.

**The one case outside Theorem S (closed in v0.7298 by Theorem T′).** The curve's equation carries algebraic constants
(`{y^3 - Sqrt[2] x y - x^14 - 1, y}`), no prime of the place-count range is good, and
the curve is not of Kedlaya's shapes. Tuitman's algorithm works over Q, so it is given
the lift of the reduction mod 𝔭. That lift is a model over Q of a different curve, and
when θ is a special member of the family `g(z, y; θ)`, every lift can have a larger
genus than the reduction. No model over Q of the curve exists to which Theorem T would
apply: that would need Tuitman's algorithm over a number field, or over the
completion Q_p = k_𝔭 with the constants as p-adic numbers. In that case the search
keeps its bound (60 kernel failures) and reports
`TorsionGeneral:class-number` ("no class number at a first prime above the
place-count range ... the lift ... failed its hypotheses at every prime tried").

**A witness, measured (2026-12-16, v0.7297).** The named curve `{y^3 - Sqrt[2] x y - x^14 - 1, y}` is
not one: √2 is not special for its family, so the integer lift has the same genus, and it is decided
(NONELEM, 56 s). A real witness needs θ to lower the genus:

    TragerIntegrateCurve[1/((x - 2) y), {y^3 + y^2 + (x^2 - 2)(x - Sqrt[2])(x^12 + 1), y}, x]

This curve has a node at x = √2 that no integer lift keeps. Its genus is 12, which is past the place-count
range, since 5^12 ≈ 2.4·10^8. Two things came out of measuring it:
- It first exposed an unrelated failure: `kLCM` ignored μ over a number field (fixed in v0.7297; see
  TRAGER_ADVERSARIAL_R4.md, "R5-pre").
- With that fixed, the record, Hermite reduction and residues take 0.4 s. Then every first prime from 31
  on is rejected with `TorsionGeneral:class-number`, at about 0.16 s per prime (the kernel on the lift
  fails). After the 60-failure bound the result is "implementation incomplete", after 864 s CPU.

So the case outside Theorem S is real and reachable. It is closed only by Tuitman's algorithm over K at a
degree-1 prime 𝔭: the exact phase over K (the general record already holds most of it), mapped to
Z/p^W by θ ↦ the Hensel root of μ.

**Closed (v0.7298).** With Theorem T′ the witness is decided, NONELEM at the primes 31 and 41, in 31 s.
The same shape over Q(i), `y^3 + y^2 + (x^2 + 1)(x - I)(x^12 + x + 1)`, is decided in 79 s. A K-path
failure at a prime outside T′'s bad set is the internal error `generalFirstPrimeKernelK`, as Theorem T's
is for Q, and the 60-failure bound is no longer reached on this path.

**The other prime searches.**
- `TorsionModP.m` `goodPrimes` (radical curves): unbounded already. Its conditions are
  density conditions (a root of G mod p for the frame, a degree-1 prime of the
  residue field) and finite ones (`goodPrimeInvariants`). Unchanged.
- `ac_tuitman_lpoly` tries at most 6 shifts and builds at most 2 new records per call.
  With the pinned record tried first, this is no longer a bound on the guarantee.
- `residuePrimeModP` limits the residue degree to `ResidueExtensionMaxDegree` = 4. It is
  used only by the extension scans, which Theorem S does not need (degree-1 primes
  have positive density). Unchanged.
- `bertrand/Torsion.m` `btGoodPrimes` (the Bertrand method, outside the Trager torsion
  code) stops after `btOption["MaxPrimeTries"]` = 2000 primes with an internal error.
  It is a backstop that turns a bug into an internal error, not a decline. Unchanged.

**Tests** (`tests/test_trager_prime_bound.c`).
- `1/((x - 1) y)` on `y^2 = x (x - M)(x - 2M)(x + M)(x - 3M)`, where M is the product of
  the odd primes up to 283. Its branch points collide modulo the first 60 odd primes,
  and the reduction has genus 0 there.
  - Formerly: `TorsionGeneral:no-good-primes`.
  - Now: not elementary, from the orders modulo 293 and 307, in 2.3 s. The complete search
    skips 60 primes, each in B_G.
- Theorem T against the kernel. At every p > n outside the bad set, Tuitman's
  algorithm answers, on seven curves (primes up to 13 in the suite). Two of them have
  removed points that collide modulo 3, 5, 7, 11 and modulo the primes of 30030.
  Measured once up to p = 37: 59 runs outside the bad set, all answered. Every one of
  the 11 primes in a bad set was also declined there, so on these curves the bad set
  is exactly the kernel's.
- The invariants (each with a stubbed reduction):
  - a derived failure outside B_G is an internal error;
  - inside B_G it is skipped;
  - a density failure is skipped up to p = 1009;
  - the inert-frame preference stays bounded and retryable.
- The genus-13 and genus-15 witnesses of Tuitman's algorithm keep their verdicts,
  with no rejection outside the bad set. Same machine, old and new search: 18.6 s ->
  18.2 s and 20.1 s -> 19.7 s.

### TragerGeneral:constantFieldAnswer (v0.7062)

The site had two places in `integrateGeneralCurveK0`, the route of a curve over Q that
is not absolutely irreducible. Both are now internal invariants (`throwInternal`):
- *Components of degree 1 in y.* Each component `y = r_k(x)` over `Q(c_k)` carries a
  rational integrand over a number field. Its integral is elementary and is returned;
  a failure there is rethrown as `ConjugateComponentRational`, not turned into `None`.
- *The conjugate interpolation.* Every conjugate component `F_k` is integrated by the
  complete procedure (a verified answer, or its own throw), and
  `Sum_k F_k Prod_(j != k) (gamma - c_j)/(c_k - c_j)` equals F_k on the component
  `gamma = c_k`. It is therefore an antiderivative on the whole curve.
- *The proof of it.* `curveZeroQ` reduced the numerator modulo F and the constants'
  relations, one relation per atom (`z^n - a` for a radical). Those need not generate every
  relation among the atoms (2^(1/4) beside Sqrt[2]), so a nonzero remainder was not a
  disproof, and that false negative was the only way to the site. The remainder is a
  polynomial in x and y with algebraic-number coefficients, so it vanishes on the curve
  iff every coefficient is 0, which `RootReduce` decides exactly
  (`tragerOption["CompleteCurveZero"]`). The test is now complete for algebraic
  constants.

With `tragerOption["ConjugateComponents"] -> False` both cases decline. Probes (curves
`y^4 = 2 (x^3 + 1)^2`, `y^2 = 2 x^2`, `y^3 = 2 x^3`, `y^4 = 2 (x^2 + 1)^2`,
`y^2 = 3 x^2`, `y^2 = 5 (x^2 + 1)^2` with logands beyond K0) answer, and no internal
fires. The completeness ratchet (`tools/check_bronstein_completeness.py`) drops from 58
to 57 sites.

### The slow cases (v0.7062)

Each case was profiled first (`tools/trager_profile.m`, which now also lists the stages
still running at a timeout, takes extra functions and tragerOption settings), the .m
phase before the C kernels.

**A memo that never hit.** `D[Log[Sqrt[x^4 + 1] + Root[#^3 - # - 1 &, 1] x^2], x]` spent
390 of 400 s in `gfMod`. Its constant field was rebuilt at every reduction mod p:
`gfConstField[gens] := gfConstField[gens] = ...` stored the key with the pure function
inside the Root re-sorted (`-1 - #1 + #1^3`), while an evaluated Root keeps the body as
written (`#1^3 - #1 - 1`), because the body of a Function is held. The stored left-hand
side was canonicalised by the rule store (`pattern_canonicalize`, `src/symtab.c`), which
descended into held arguments that the evaluator never touches in an input. It now
leaves HoldAll/HoldAllComplete/HoldFirst/HoldRest arguments as written, exactly
mirroring `evaluate_step`. Every memo keyed by a Root object (`constFieldDegree`,
`gfConstRoot`, `kauersFieldMemo` keys and others) had been recomputing. With the image
of each constant atom mod p memoised as well (`gfConstImage`), the case answers in 4.6 s.

**A component check.** On a curve over Q that is not absolutely irreducible, the
conjugate-component answer `F = Sum_k F_k Prod_(j != k) (gamma - c_j)/(c_k - c_j)` was
verified by differentiating F over the compositum of the c_k (118 s of 120 on
`{y^6 - 2 (x^3 + 1)^3, y}`). The same proof is local: on F_k, `gamma = c_k` exactly (a
`curveZeroQ` over Q(c_k)), so `F = F_k` there, and F_k is an antiderivative on F_k
(`tragerOption["ConjugateComponentCheck"]`). The case is still past 300 s: the check of
the third component (a complex cube root of 2) does not finish.

| integrand | before | now |
|---|---|---|
| `D[Log[Sqrt[x^4 + 1] + Root[#^3 - # - 1 &, 1] x^2], x]` | > 400 s | 4.6 s, elementary |
| `x/((a + x^2) Sqrt[1 + x^3])` | 126 s | 0.04 s, not elementary |
| `1/((x - I) y)` on `y^3 = x^3 + (-2)^(1/3)` | > 90 s | 215 s, not elementary |
| `(x^4 - Sqrt[3])/((x^4 + Sqrt[3]) (x^4 + 1)^(1/4))` | > 90 s | 27 s, leaf 171 |
| `D[Log[(x^2 + 1)^(1/3) + Root[#^5 - # - 1 &, 2]], x]` | > 300 s | 0.01 s (the rational curve, below) |
| `x/((x^2 - 3) Sqrt[x^29 + 2 x + 3])` | 122 s | 21.8 s (the kernel, above) |
| `{y^6 - 2 (x^3 + 1)^3, y}`, `{y^4 - 4 y^2 (x^3 + 1) + 2 (x^3 + 1)^2, y}` with `1/(x y)` | > 90 s | > 300 s |
| `1/((x^3 - 2^(1/3)) Sqrt[x^3 + 2])` | > 90 s | > 300 s |
| `1/((x - Sqrt[2]) (x - Sqrt[3]) (x^3 + 1)^(1/3))` | -- | > 300 s |

The last three rows remain costs, not gaps: each is in the class the algorithm decides,
and none of the three has been run to a verdict.

### Answer form over constant fields and composita (v0.7062)

**M1 over K0.** The minimal-field log part (above, "The minimal-field log part (M1)")
was used over Q only: over I and radical constants the orbit fields were relative
fields `Q[t]/(q)` with I and the radicals left as literals beside t, which keeps every
product out of the FLINT kernels (one division of degree 9 ran past 90 s on
`1/((1 + I Sqrt[3] + x) (8 + x^3)^(1/3))`). The orbit attempt now builds its fields
absolute over K0 (`tragerAbsoluteFields`, as the general engine does). Propositions 1-3
hold over any K: they concern Q-linear relations among the residues and the Galois
orbits over K.

*Soundness.* Over K0 the orbit attempt met a non-canonical zero of the constant field
(`2 + 2 I Sqrt[3] - 8/(1 - I Sqrt[3])`, internal kExactQuoRemainder on
`(x - 1 - I Sqrt[3])/((x + 1 + I Sqrt[3]) (8 + x^3)^(1/3))`). Its certificates are
therefore not relied on: only its answer is taken, verified exactly (the trace residual)
and again by differentiation. Any throw, a certificate included, and a run past
`MinimalFieldConstantsBudget` (25 CPU seconds) hand back to the former route, which
alone certifies, with its own orbit fallback intact. No new certificate is introduced.

**M6 for one radicand.** When every radical is a power of one radicand `a x + b` and at
least two radicals differ, the curve `t^N = a x + b` has genus 0 and the parametrisation
`x = (t^N - b)/a`, `y_r = t^(r N)` is a birational map to P^1. So `f dx = g(t) dt` with g
rational, and `Integral g dt` with `t = (a x + b)^(1/N)` is an antiderivative written in
the radicals of the integrand -- FriCAS's single primitive radical. It is verified
(`antiderivativeQ`) before it is returned. `compositum-log-07` goes from leaf 3693 in
15 s to `Log[7 + (x - 2)^(1/3) + Sqrt[x - 2] + 3 (x - 2)]`, leaf 22 (FriCAS 20). The
radical engine had treated the same curve `y^6 = x - 2` component by component, and
its five logarithms (one per component of the integrand in the basis y^j) never
recombine.

**Curves and radicands.** `TragerIntegrateCurve` answers go through the presentation
pass with the check modulo the curve (`presentCurveAnswer`): `curve03-log` becomes
`Log[(1 + x) (3 + 2 y)]`. The pass first writes radicals over the integrand's own
polynomial radicand, so two ArcTan terms with equal arguments written differently
merge; ArcTan terms in a coefficient ratio 2 or 3 are offered to the addition formula.

**Measured.** Benchmark 265, the 140 elementary integrands with I, 30 s per case, three
jobs: 49 answers smaller and none larger than v0.7060, 8 more answered, 2 fewer (the
orbit declines and the former route then runs out of the 30 s); the sum of leaf counts
1.76 M to 0.39 M; answers whose terms need a field of degree above 8, 56 to 7.
`1/((3 Sqrt[3] + x) (x^2 - 3)^(1/3))`: leaf 16713 to 42 (GeneralisedGoursat 198).

**The algebraic part in the tower (v0.7062).** The general
surface engine integrates on the plane curve of a primitive element theta of the
radicals, and returned `F(x, theta)` with theta written in the radicals: a polynomial in
them of high degree, never reduced (`(x^3 - Sqrt[1 - x^3])^(5/3)` terms) and with the
additive constant the curve construction carried (343/158 on both user fixtures, whose
denominators share the factor 12798 = 81 * 158 of the construction, not of the
integrand). The constant is harmless -- an antiderivative plus a constant -- but the
form is not. `towerNormalAlgebraic` writes the algebraic part in the basis
`{s_1^e_1 ... s_k^e_k : e_i < n_i}` of the tower Q(x)(s_1, ..., s_k), s_i^n_i = b_i(x,
s_1, ..., s_(i-1)) ordered innermost first: the relations are triangular, so reducing
the numerator by them from the outermost down gives the normal form when the
denominator lies in Q(x) (otherwise the answer is left as it is). Each coefficient is
put over its own denominator, and an x-free coefficient of the monomial 1 is dropped.
The surface engine's answer goes through the presentation pass (presentLogs), which
keeps a rewrite only when it is no larger and verifies it again (antiderivativeQ).

**Image radicals and checks.** `x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]])`
goes through Unnest's Euler parameter t = x + Sqrt[1 + x^2], and its image lives on
`w^2 = q(t)/t^2`. Since t + 1/t = 2 Sqrt[1 + x^2] and t^2 + 1/t^2 = 4 x^2 + 2,
`q(t)/t^2 = 4 (1 - x^2 - Sqrt[1 + x^2])`, so w is `2 Sqrt[1 - x^2 - Sqrt[1 + x^2]]` exactly.
`towerRadicands` finds such identities by reducing every foreign radicand in the
integrand's tower (`towerReduce`: the denominator inverted modulo the relations by the
extended Euclidean algorithm, outermost first, the Bezout identity checked; the
numerator reduced by the triangular relations) and comparing it with k^n times a
radicand of the integrand, k > 0 rational, so that both radicals are on the principal
branch. The 24 s were two exact checks of 12 s each (the literal back-substitution and
its presented form); the presented answer is now checked first and returned. The two
RootSum families are genuine: their polynomials (`94958271409 Z^12 - ...` and
`Z^12 + 2 Z^11 - ...`) are irreducible over Q, and the second is the Rothstein-Trager
resultant of the image's rational component, with the same residues as the first.
Merging the two families over that common residue polynomial is the next step. **Done (M8):** the
residues of the second family are exactly twice the first family's coefficients c(alpha), and
`rootSumMerge` (LogToArcTan.m, in presentLogsPre) writes it over the first family's polynomial
(alpha -> 2 c(alpha), proved modulo that polynomial), the powers of the root reduced, the logand's
rational content removed: one family over `Z^12 + 2 Z^11 - ...`, integers of at most 4 digits, 871
leaves (760 before, two families), 2.3 s (17.7 s: the merged answer verifies in 0.5 s).

**A slow elementary case** (user report). `(4 x^2 - 5)/((3 x^4 - 4)(x^2 + 1)^(1/4))` is
elementary: on the elliptic curve `w^2 = v^3 - v` (v = y^2, w = x y) the poles are the
eight nonzero 3-torsion points and every residue divisor has order 3. Trager runs past
120 s. The profile: `idealTimes` 72-104 s over 283 calls, `kc` 58-65 s of which the scalar
reduction mod p (`gfKc`, already on FLINT`FiniteFieldReduce) is 57 s at 16 ms a call; the
trace certificate (19-23 s), which proves nothing on an elementary integrand, runs
first, and with it switched off the orbit construction is still past 180 s. 3 of 205
primes tried were good. The residue field `Q(v0, w0)` has degree 8. The fix is the
arithmetic, not the search: reduce coefficients mod p and mod the minimal polynomial
as products are formed (or run the ideal products natively over GF(p^f)), and pick
primes by the splitting of the residue field first. Not done in this round.

**Still open in the answer form.**
- `G-s11-cbrt-symmetric-014` is leaf 1076 (v0.7060: 1134; the Q-basis route 611): an
  ArcTan of a large argument from a second orbit, which no addition formula shrinks.
  Choosing between the orbit and the Q-basis answer would need both, at twice the cost.
- The klein slowdowns of v0.7060 were not the orbit construction (0.8 s of 26 s on
  `G-s11-sqrt-klein-022`) but the final exact check: `PossibleZeroQ` of the derivative of
  the raw answer, whose logands have degree 12 in x (20.8 s). The radical engine now
  checks the presented answer, which is what it returns and is far smaller, and checks
  and returns the raw one only when that fails (`tragerOption["CheckPresented"]`):
  `G-s11-sqrt-klein-022` 17 s to 3.2 s (v0.7059: 2.6 s), `G-s2026-sqrt-klein-011`
  4.9 s to 1.9 s (v0.7059: 2.0 s).
- The internal non-canonical zero over K0 was a linear residue factor with constants
  left over Q with literal I and radicals (`baseField[]`) beside the absolute orbit
  fields; under `tragerAbsoluteFields` such a factor now gets the absolute field too, as
  under a general constant field. The answer-only rule stays: no certificate is read
  from the orbit attempt over K0.
- Smallest generators (logands linear in y/x, Goursat's form): not built.
- 78 benchmark-265 answers are one leaf larger than at v0.7060 (a radical written in a
  denominator, `12/b^(1/3)` for `12 b^(-1/3)`).
- The general engine's log part over the minimal field (item 6, second half): the
  orbits are still taken first only when every orbit divisor is principal outright.

### Root constants without a primitive element (unreleased: Trager primitive element)

**The site.** `Trager:algebraic-constant` in Constants.m. When `ToNumberField` gave up on
the compositum of the integrand's Root objects, the integrand was reported incomplete.
The witness is `1/((x - r1 r2 r3) Sqrt[x^3 + 1])`, with r1, r2, r3 Root objects of
`#^5 - # - 1`, `#^7 - # - 3` and `#^5 - 2 # - 1`. Two corrections to the earlier note:
- r3 = -1, since that quintic has the factor x + 1. So the constant is -r1 r2, of
  degree 35, not 175.
- `ToNumberField[{r1, r2}]` declines; `ToNumberField[{r1 r2}]`, one number of degree 35,
  does not.

**Trager's primitive element** (`constPrimitiveElement`,
`tragerOption["ConstantPrimitiveElement"]`). The field Q(gens) is built one generator
at a time, without ToNumberField.
- Let K = Q(theta) and let a be the next generator, with minimal polynomial mu_a.
- If mu_a has a linear factor over K that vanishes at a, then a is already in K.
- Otherwise take theta' = theta + k a, for the least k in 1, -1, 2, ... whose norm
  N(T) = Res_Y(mu_a(Y), mu(T - k Y)) is squarefree. mu' is the factor of N that
  vanishes at theta'.
- Then a is the root of gcd(mu_a(Y), mu(theta' - k Y)) over Q(theta'). The gcd is
  linear because N is squarefree; it is exact, computed by the FLINT kernels.
- The earlier representations move along through theta = theta' - k a.
- Each representation is checked at 60 digits, as an invariant.

**The field of the coefficients first** (`constCoefficientField`). Trager's theta for
the witness is r1 + r2, and its minimal polynomial has large coefficients. Over it, the
orbit route stalled in `residueIdeal` past 300 s. The integrand needs only the field
of its coefficients, as a rational function of x and its x-radicals. That field is
here Q(c), with c = -r1 r2: one number, whose minimal polynomial has degree 35 and
coefficients of at most 3 digits.
- So prepareConstantField takes the coefficients' field first: ToNumberField when it
  gives a primitive element, otherwise Trager's primitive element of the coefficients.
- Trager's element of the atoms is the last resort.

In every case prepareConstantField rewrites the integrand in a single Root object theta. Its
ToNumberField is trivial, so the engine runs over Q(theta). TragerIntegrate then maps
theta back to its expression in the atoms (`constPrimitiveBack`, an exact linear
identity). The site is no longer reachable from the Trager entries. It remains, behind
`"ConstantPrimitiveElement" -> False`, as the former route.

**The cost, and the residue-field shortcut** (`quadraticOrbitBasisLogPart`,
`"QuadraticOrbitBasis"`).
- Over Q(theta) of degree 35, the witness still took more than 240 s.
- The residues are +-gamma, gamma^2 = 1/(c^3 + 1) up to a constant. So the orbit
  divisor alone decides nothing (the residues are Q-dependent), and the complete Q-basis
  construction rebuilt the degree-70 splitting field by the K0 tower.
- When the residue polynomial over the constant field has one even quadratic factor,
  the field of all residues is the orbit field K0(gamma) that the orbit attempt has just
  built. The residues span Q gamma, with coordinates {1, -1}.
- The Q-basis construction now runs over that field directly, and the log part is
  verified exactly (logSumResidual), as before.

**Result.** `1/((x - r1 r2 r3) Sqrt[x^3 + 1])` is now "not elementary" in 30 s (orders
modulo 23 and 41 disagree). It was "implementation incomplete", and more than 240 s
with c written as one Root object. The tests are in
`tests/test_trager_primitive_element.c`.

**Stress** (radical corpus, `--check`, 4 jobs, FriCAS working). The counts are those of
the committed report of 2026-11-22. Trager: AGREE-ELEM 180, AGREE-NONELEM 132,
MATHILDA-ONLY 3, FRICAS-ONLY 0, DISAGREE 0, WRONG 0, NONELEM-UNCONFIRMED 63,
TIMEOUT 0. TragerKauers is within noise: NEITHER 73 against 72, TIMEOUT 2 against 3.
This run also covers the p-adic item's code, whose own run had no FriCAS.

**What remains.**
- Trager's element of the atoms is complete but can be slow: a constant field of large
  degree whose integrand's coefficients do not generate a smaller one.
- Residue polynomials that are not one even quadratic factor still rebuild the
  splitting field over K0.
- Rational residues under a general constant field are measured slow on one input:
  `D[Log[Sqrt[x^4 + 1] + Root[#^3 - # - 1 &, 1] x^2], x]` is past 200 s. The same
  shape with `Root[3 + #^4 &, 4]` takes 2 s. The cause is not yet profiled. This is
  the route the audit's false-certificate fix put on K0.
- The reduction-only route of the earlier note (orders from the data reduced at
  degree-1 primes of Q(c), with no char-0 residue field) is not built. With the
  coefficient field and the orbit-field shortcut, the measured witness did not need
  it.

## Answer form: Trager vs FriCAS vs Goursat (unreleased: Trager answer form)

Trager's algorithm decides elementarity, and when the integral is elementary it returns
an antiderivative. The decision is the theorem; the antiderivative is a by-product of
the proof, and the proof is free to write it over any field in which the construction
can be carried out. Two correct antiderivatives of the same integrand can therefore
differ enormously in size: in the constant field they need, in the number and shape of
their logarithms, and in how the algebraic part is written. This section measures that
difference against two other systems and classifies where it comes from. It is source
material for *Symbolic Integration II: The Integration of Algebraic Functions*.

### The measurement

`tools/trager_form_compare.py` regenerates every table below. For each case where the
integral is elementary it measures up to four answers:

| column | answer |
|---|---|
| Trager | `Integrate[f, x, Method -> "Trager"]` (on a plane curve `TragerIntegrateCurve`) |
| Trager0 | the same, with the options of the former route (the minimal-field log part and the presentation pass below switched off) |
| Goursat | `Integrate[f, x, Method -> "GeneralisedGoursat"]`, where it answers |
| FriCAS | FriCAS 1.3's `integrate`, as stored by the differential stress run (`tools/trager_fricas_stress.py`) |

Every Mathilda answer is checked again (`PossibleZeroQ` of the derivative difference,
modulo F on a curve); only checked answers are measured. The metrics
(`tools/trager_form_metrics.m`) are:

- **leaf**: `LeafCount` of the answer as the system writes it. Algebraic numbers are
  written out at each occurrence, as in the system's own input form. FriCAS's
  `rootOf(p, %%H0)` is translated to a named root whose definition is inlined.
- **fieldMax**: the largest degree over Q of the constant field that *one additive term*
  of the answer needs. A `RootSum[q, ...]` term needs one root of each irreducible
  factor of q. Explicit constants (radicals of rationals, I, `Root` objects, FriCAS's
  named roots and radicals of expressions in them) contribute the degree of the field
  they generate, which is that of `MinimalPolynomial` of a random integer combination.
  Where that is out of reach, the product of the generators' degrees is used as a bound,
  marked `+`.
- **log terms**: the number of `Log`, `ArcTan`/`ArcTanh` terms and `RootSum` families.
- **presentation**: *real* (no I, every `Root` real, no `RootSum`), *rootsum* (real
  apart from `RootSum` families) or *complex*.

Two corpora are used. The **FriCAS corpus** is every case on which Mathilda and FriCAS
both return a verified antiderivative in the two stress reports
(`tests/data/trager_stress_report.json`, simple radicals, and
`tests/data/trager_general_report.json`, nested radicals, composita and plane curves):
313 cases. **Benchmark 265** (`benchmarks/265-goursat-stress/`) is 1183
pseudo-elliptic integrals `F(x)/R(x)^p` from the GeneralisedGoursat corpora. It has no
FriCAS column, but it is where the constant fields grow. The full FriCAS run is not
repeated: the stored answers are re-measured, and `--fricas-rerun id,...` re-asks FriCAS
for single integrals.

### Findings on the FriCAS corpus (the former route)

| system | answered | median leaf | fieldMax 1 / 2 / 3-4 / 5-8 / 9-16 / 17-64 / >64 | presentation real / rootsum / complex |
|---|---|---|---|---|
| Trager0 | 313 | 53 | 215 / 57 / 34 / 7 / 0 / 0 / 0 | 273 / 36 / 4 |
| Goursat | 57 | 37 | 32 / 13 / 11 / 1 / 0 / 0 / 0 | 45 / 11 / 1 |
| FriCAS | 313 | 53 | 215 / 61 / 13 / 11 / 3 / 4 / 6 | 309 / 0 / 4 |

Pairwise, on the cases both answered:

| A vs B | cases | A smaller leaf | B smaller leaf | tie | A smaller fieldMax | B smaller fieldMax |
|---|---|---|---|---|---|---|
| Trager0 vs FriCAS | 313 | 110 | 152 | 51 | 30 | 11 |
| Trager0 vs Goursat | 57 | 24 | 25 | 8 | 11 | 1 |

The medians are equal, and the field degrees are small on both sides: the stress corpus
was built to exercise the decision procedure, not the size of the residue field. FriCAS
writes the smaller answer in about half the cases, Trager in a third. The 130 cases
where FriCAS's answer is more than 1.2 times smaller fall into four groups:

| group | cases | examples (leaf ratio Trager0 / FriCAS) |
|---|---|---|
| no logarithm at all: the algebraic part alone | 78 | `deriv-alg-15` (2.5), `cheb-034` (2.2), `nested-deriv-05` (4.1) |
| logarithms of a nested radical or a compositum | 34 | `compositum-log-07` (196), `nested-log-02` (18), `classic-12` (14) |
| logarithms over one radical | 12 | `random-001` (2.9), `ratradicand-018` (2.0), `cheb-014` (1.9), `third-022` (1.8) |
| logarithms on a plane curve | 6 | `curve03-log` (2.2), `curve02-holo` (1.9) |

The 87 cases where Trager's answer is more than 1.2 times smaller are mostly the other
side of FriCAS's representation of algebraic numbers (24 of them have a larger FriCAS
field), and logarithms FriCAS leaves uncombined.

### Why FriCAS's form is smaller, mechanism by mechanism

**M1. The field of one residue, not of all residues.** FriCAS factors the residue
resultant over the current constant field and introduces one `rootOf` per irreducible
factor. It splits further only when a later step needs a root of a factor over the
field built so far (a nested `rootOf(p(%%H1, rootOf(q(%%H0))))`): the splitting is
lazy. Trager0 followed Trager's thesis literally: a Q-basis of the span of *all* the
residues, and the divisors over the field they generate, which is the splitting field of
R(Z), of degree up to `Prod deg(q_i)!`. In genus 0 it did so when the field was a small
multiquadratic one (two quadratic factors give a quartic compositum); in positive genus
whenever the field had degree at most 5040. `random-001`, `2 x^2/((-2 x^2 + 3 x - 1)
Sqrt[x + 2])`, is the typical genus-0 case. Its residues are square roots of rationals from
two quadratic factors. Trager0 wrote two logarithms with coefficients in
`Q(Root[998001000000 - 2322000 #^2 + #^4 &, 4])` (leaf 280). FriCAS wrote two logarithms,
each logand over one quadratic field, `Q(Sqrt[3])` and `Q(Sqrt[5])` (leaf 98). On the FriCAS corpus this mechanism
accounts for only a handful of cases, because the residue fields are small there. On
benchmark 265 it is the dominant one (see "Before and after" below): the welz case
`x^6/((2 + x^4)(2 x^4 - 3)^(3/4))` needed a degree-32 Root with 70-digit coefficients,
where the residues lie in two quartic fields.

**M2. Logands without the construction's reference divisor.** Trager's logand is a
generator of a divisor *relative to a reference*: a degree-0 divisor needs a degree-0
completion, and the construction completes it with the places over the shifted infinity
`x = a` (`(x - a)^k` in the denominator of every logand) or with the fibre over an
ordinary point. Those factors carry no information: inside a `RootSum` they multiply the
trace of the residues, which is 0 for a residue set closed under negation, and between
two logarithms with the same coefficient they cancel. FriCAS integrates without the
change of variable at the level of the answer and its logands carry no such factor.

**M3. A pair of conjugate logarithms is one ArcTanh or ArcTan.** Residues come in pairs
`+-gamma` on every curve `y^2 = G` (the automorphism `y -> -y` negates them). The pair
contributes `gamma (Log[u(gamma)] - Log[u(-gamma)])`, and `u(-gamma)` is the conjugate of
`u(gamma)` under `Sqrt[d] -> -Sqrt[d]` or `y -> -y`. FriCAS writes the quotient as one
logarithm, Goursat as `ArcTanh`; Trager0 wrote the two logarithms separately, or, when
the two members of the pair came from different factors, a quartic compositum (M1).

**M4. The logand of the divisor, not of a multiple of it.** On `y^2 = x^4 - 1`,
`1/(x y)` integrates to `ArcTan[y]/2` (FriCAS) and to `-ArcTan[(2 - x^4)/(2 y)]/4`
(Trager0). The second argument is `tan 2t` for `t` the first: the divisor Trager tested
was the residue divisor minus its reference fibre, and the generator it found is, up to
a function of x, the square of the generator of the residue divisor alone. The same
happens on `y^2 = x^3 + 3`, where Trager0's logand was `x^3 + 11/2 + Sqrt[10] y`, which
is `(y + Sqrt[5/2])^2` on the curve.

**M5. The algebraic part written with the radical factored out.** FriCAS writes
`(2 x^2 + x + 2) (3 x^5 - 2 x^4 + x^2 - 3 x - 2)^(1/6)`; Trager0 wrote
`2 y + x y + 2 x^2 y`, the product expanded. This is the largest group (78 cases, and
part of most of the others): the algebraic part comes out of Hermite reduction as
coordinates on the integral basis and was printed as a sum of basis elements.

**M6. One primitive radical for a compositum.** `1/(Sqrt[x] + x^(1/3))` is a rational
function of `x^(1/6)`; FriCAS integrates over that one radical and writes
`-6 Log[x^(1/6) + 1] + ...` (leaf 32). Mathilda splits a compositum by Kummer theory or
unnests a tower, integrates the pieces, and substitutes back, which leaves logarithms of
the pieces with constants such as `(-1)^(1/3)` (leaf 447 before, 380 after this work).
`compositum-log-07` is the extreme case (leaf 3929 against 20: the integrand is the
logarithmic derivative of its own denominator). This is a matter of the route that
reaches Trager, not of Trager's log part, and is left open below.

**M7. Where FriCAS is larger.** FriCAS never writes a sum over the roots of a
polynomial. It writes every conjugate term explicitly, with nested `rootOf`s and
radicals of expressions in them, and those expressions are repeated at every
occurrence. `1/(x^2 ((x + 1)/(x - 1))^(1/5))` is one quartic `RootSum` in Trager
(leaf 133). FriCAS's answer has leaf 3334, with radicals of expressions in a degree-12
tower (fieldMax `24+`). Thirteen FriCAS answers need a field of degree above 8. Five of
those degrees are exact (12, 12, 16, 18, 32). The other eight are bounds, for towers
of radicals of algebraic numbers (`4^(1/3)`, `9^(1/3)`, `(-1)^(1/3)`, `81^(1/5)`) where
`MinimalPolynomial` was out of reach. That is why FriCAS's mean fieldMax is meaningless
and the distribution is given instead. No Trager0 or Goursat answer needed a bound.
Trager's `RootSum` is the compact form of FriCAS's lazy splitting: it names the factor
and lets the sum stand for its roots.

**Goursat.** GeneralisedGoursat answers only the pseudo-elliptic integrals it was made
for, 57 of the 313. Where it answers, it is about as large as Trager0 (24 against 25)
and almost always over the smaller field (11 against 1). Its form is the one the
pseudo-elliptic literature uses: the logands are linear in `y/x^k` and the coefficients
lie in the field of one residue, presented as one `RootSum` over a product of the
residue factors.

### What generalises

M1 is a change to the construction (the next subsection). M2-M5 are identities in the
answer and are applied as a presentation pass that keeps every answer verified. M6
concerns the routes before Trager and M7 is FriCAS's choice; neither is adopted here.

### The minimal-field log part (M1)

**Setting.** Let `r` be the Hermite remainder on a curve over the constant field K, with
simple poles only, and let `R(Z) = Prod q_i(Z)` be its residue polynomial factored over
K. Write A for the set of all residues (the roots of R in Kbar), and for `alpha` in A
let `Delta_alpha` be the divisor of the places where `r` has residue `alpha`, counted
with ramification, of degree `kappa_alpha`. The residue divisor is
`D = Sum_alpha alpha Delta_alpha`.

**The class map.** Fix a K-rational divisor class P of degree 1 with `m P` linearly
equivalent to a fibre `(x - c)_0`. On a radical curve this is the place over a root of G
of multiplicity prime to m, or `(x - c)_0/m` taken with rational coefficients. Put
`c(e_alpha) = [Delta_alpha - kappa_alpha P]` in `J(Kbar) (x) Q`, and extend linearly to
`c: Q^A -> J (x) Q`. Two facts:

1. The sum of all the `Delta_alpha` is the divisor of zeros of the denominator `D(x)`
   of the remainder, and `(D)_0 - deg(D) (x - c)_0` is the divisor of
   `D(x)/(x - c)^deg D`. Hence `c(1) = 0`, where 1 is the all-ones vector.
2. **Trager's criterion** ([T] Ch 5): let `phi: Q^A -> Kbar` be `e_alpha -> alpha`, with
   kernel the Q-linear relations among the residues, and let `W = (ker phi)^perp`. The
   integral is elementary iff the remainder minus the log part is zero, and a log part
   with the right residues exists iff `c` vanishes on W.

   *Proof sketch.* A Q-basis `beta_j` of the span of A gives `alpha = Sum_j b_alpha,j
   beta_j`. Trager's basis divisors are `delta_j = Sum_alpha b_alpha,j Delta_alpha`, and
   the columns of `(b_alpha,j)` span exactly W.

Trager's construction tests `c` on a basis of W and needs the field of all residues,
because the `delta_j` mix the conjugates. The splitting field of R has degree up to
`Prod deg(q_i)!`.

**The orbit construction** tests instead, for one root `gamma` of each `q_i`, whether
`delta_gamma = Delta_gamma - kappa P` is torsion. That divisor is defined over
`K(gamma)`, of degree `deg q_i`. Galois conjugation maps it to `delta_gamma'` for every
conjugate, with the same order k. If every `delta_gamma` is torsion,
`k delta_gamma = div(u_gamma)`, then

    Sum_i (1/k_i) RootSum[q_i, # Log[u_#] &]

has residue `alpha` at every place of `Delta_alpha`. At P its residue is
`-Sum_alpha alpha kappa_alpha = 0` by the residue theorem, so it is a log part, and the
answer is `RootSum` over the factors of R over K. This was already the route in genus 0
and for large splitting fields. It is now the first construction whenever the field of
all residues is larger than the field of one (`tragerOption["MinimalFieldLogPart"]`).
It applies over the constant field Q. Over I, radical or Root constants the orbit
fields are absolute fields over K0, and on
`1/((1 + I Sqrt[3] + x)(8 + x^3)^(1/3))` the orbit attempt took over 150 s where the
Q-basis takes 22 s. There the former order stays; with general constants the orbits
already came first. In positive genus the trace certificate (which also needs only the
field of one residue) still runs before it. Most non-elementary integrands are decided there, and
an orbit attempt is not paid for. A decline inside the orbit attempt is no verdict
either: the general torsion without good primes in range on `y^6 = G` was one in the
stress run before this order was fixed.

**Proposition 1 (when the orbits are complete).** Let U be the span of the vectors on
which `c` is known to vanish. By fact 1 it contains 1. On a radical curve `y^m = G` it
also contains the indicator of every `mu_m`-coset `{zeta gamma}`: the automorphism
`y -> zeta y` multiplies the residues by roots of unity, so `Sum_zeta Delta_{zeta gamma}`
is a sum of whole fibres, again principal against `m kappa P`. The orbit construction
tests `c = 0` on all of `Q^A`, which is the same as on `W + U`. So an orbit divisor that
is not torsion proves non-elementarity exactly when `W + U = Q^A`, that is, when
`ker phi ∩ U^perp = 0`. In words: **every Q-linear relation among the residues is a
combination of the residue theorem and the whole-fibre relations
`Sum_{zeta in mu_m} zeta gamma = 0`**. Generically, for an irreducible residue
polynomial with a full Galois group, there are no others. For prime m this covers every
radical curve whose residue fields are generic.

**Proposition 2 (symmetrisation).** Suppose `R(Z) in K[Z^e]`, so that A is stable under
the e-th roots of unity, with e composite. On `y^4 = G` the residues are `gamma`,
`i gamma`, `-gamma`, `-i gamma`, and `gamma + (-gamma) = 0` is a relation on a half
fibre, which U does not contain. Put `N_d Delta_gamma = Delta(Z^d - gamma^d)`, the divisor of the places whose
residue is a root of `Z^d - gamma^d`. It is defined over `K(gamma)` (`factorIdeal`:
`<Bp, Ep^d f(N Y/Ep)>`). Put

    delta_gamma = Prod_{p | e} (p - N_p) Delta_gamma = Sum_{d | rad e} (rad e/d) mu(d) Delta(Z^d - gamma^d).

It has degree 0. Every `N_d` term sums over complete `mu_d`-cosets, so
`Sum_gamma gamma delta_gamma = rad(e) D`. The vector `Prod (p - N_p) e_gamma` is
orthogonal to every coset relation `Sum_{zeta in mu_p} e_{zeta beta}`, and its conjugates
span the joint orthogonal complement of those relations. So the symmetrised orbit
construction is complete when **the only relations are the residue theorem and the
cyclotomic ones**. For prime e it is torsion-equivalent to the plain divisor, which is
therefore tried first (`tragerOption["SymmetrisedOrbits"]`).

**Proposition 3 (orbit classes).** Two factors whose roots are rational multiples of one
another, `q_2(Z) = c^d q_1(Z/c)`, give residues `gamma` and `c gamma` in the same field
`K(gamma)`, and the relation `c e_gamma - e_{c gamma}` in `ker phi`. Benchmark 265's
`G-s11-sqrt-order3-006` has `176 Z^2 - 81` and `176 Z^2 - 9`, with residues `3 gamma` and
`gamma`. Grouping such factors (`orbitScaleGroups`) and testing
`Sum_j L c_j Delta(c_j gamma)`, with L the common denominator of the `c_j`, absorbs
these relations (`tragerOption["ScaledOrbits"]`), in positive genus only: in genus 0 every
orbit divisor is principal by itself, and the grouped divisor `Delta(gamma) - Delta(-gamma)`
has a dense generator (C03, "A single radical of large index"). On that case the answer went from a
degree-16 compositum (leaf 10795, 7 s) to one ArcTanh and one quartic `RootSum` (leaf 125,
1 s; GeneralisedGoursat: leaf 314 over a degree-36 field).

**When the splitting field is necessary.** Exactly when the residues satisfy a Q-linear
relation that is not generated by the residue theorem, the cyclotomic relations of their
root-of-unity symmetry, and rational scalings between factors. Then an orbit divisor can
have infinite order while the combinations Trager's basis divisors form are torsion. A
relation among conjugates of one factor that no automorphism of `K(gamma)` explains
(`gamma_1 + gamma_2 = gamma_3 + gamma_4` for a quartic with a small Galois group), or a
relation across two factors with different fields, cannot be expressed by divisors over
the field of one residue. There Trager's Q-basis over the splitting field is the
construction, and it remains the fallback. An orbit divisor that is not shown torsion is
therefore never a certificate. The route records `"OrbitFailed"` and continues as
before: trace certificate, then the Q-basis construction.

**Soundness.** No new certificate is introduced.
- An orbit failure is not a verdict.
- When every orbit divisor is torsion, the log part has exactly the residues of `r`. A
  nonzero remainder is then a nonzero holomorphic differential: the difference of two
  log parts with equal residues is 0, since their logands differ by constants in each
  Q-coordinate. That is the certificate the orbit route already gave, under its
  existing exactness whitelist (`residualCanonicalQ`).
- Every elementary answer is verified exactly by the trace residual, and again by
  differentiation in `Integrate`.
- The former order is restored by `tragerOption["MinimalFieldLogPart"] -> False`.
- `Trager`Private`tragerLogRoutes` records which construction answered.

### The presentation pass (M2-M5)

`presentLogs` (LogToArcTan.m) runs last in `presentable`, after the real form and the
collection of logands (`collectLogArgs`). It is enabled by
`tragerOption["LogPresentation"]`. Every step is an identity in the answer, exact up to
an additive constant. The result is kept only when it is no larger (LeafCount) and
`antiderivativeQ` verifies it again; otherwise the input is returned. The steps, in
order:

0. **Algebraic part** (M5). The terms free of logarithms are written as one fraction
   collected in the powers of the integrand's radicals, with factored coefficients
   (`collectAlgebraic`, the existing `collectRadicalArg`). `x^5 (3 x^2 + 2)^(3/2)`
   integrates to `((2 + 3 x^2)^(5/2) (32 - 120 x^2 + 315 x^4))/8505`.
1. **RootSum content** (M2). In `Sum_q c(gamma) Log[h(x) u(gamma)]`, a factor h of the
   logand free of the root leaves the family as `(Sum_q c(gamma)) Log[h]`. That sum is
   a power sum of q, and it is 0 for a residue set closed under negation; the reference
   poles `(x - a)^k` disappear (`rootSumContent`).
2. **Combination** (M2). Logarithms whose coefficients are rational multiples of one
   another, `c r_i Log[u_i]`, are merged into `(c/L) Log[Prod f^E_f]` over the
   squarefree factors f of the numerators and denominators of the `u_i`, with
   exponents summed, so common factors cancel without expanding (`combineLogs`,
   `mergeLogGroup`). The reference fibre then cancels between the two members of a pair
   `+-gamma`. ArcTan and ArcTanh terms are first given a canonical sign (both are odd),
   equal arguments are summed, and terms whose coefficients agree up to sign are merged
   by the addition formulas (`mergeArcGroup`). The orbit construction writes the two
   members of a conjugate pair as separate terms where the Q-basis wrote one, and this
   recombines them: `G-s2026-sqrt-klein-004` goes from leaf 181 to 90 (Q-basis 94).
3. **The logand in the radical alone.** On `y^n = alpha x^k + beta`, a logand that
   involves x only through `x^k` is rewritten in y with `x^k = (y^n - beta)/alpha`, and
   cancelled in `Q[y]` (`radicalOnlyArg`). On `y^4 = x^4 + 1` the logand
   `(2 + x^4 - 2 y + 2 y^2 - 2 y^3)/x^4` of `1/(x y)` becomes `(y - 1)/(y + 1)`.
4. **Logarithm of a power.** `Log[v^k] = k Log[v]` when the numerator and denominator
   are perfect k-th powers (`logPower`).
5. **ArcTanh** (M3).
   - A pair `c Log[(A + r B)/(A - r B)]`, with r a square root of a rational or the
     radical of x, becomes `2 c ArcTanh[r B/A]` (`arcTanhPair`).
   - Any `c Log[N/D]` becomes `2 c ArcTanh[(N - D)/(N + D)]` when that is smaller.
6. **Half angle** (M4). `ArcTanh[P/Q] = 2 ArcTanh[(Q -+ h)/P]` when `Q^2 - P^2 = h^2`,
   and `ArcTan[P/Q] = 2 ArcTan[(-Q +- h)/P]` when `Q^2 + P^2 = h^2`. Both orientations
   are tried: `ArcTan[a] = -ArcTan[1/a]` and `ArcTanh[a] = ArcTanh[1/a]` up to
   constants. The square root h is looked for before and after reduction modulo the
   radical's relation, and the step repeats at most three times (`halfAngle`).
   - `-ArcTan[(2 - x^4)/(2 y)]/4` becomes FriCAS's `ArcTan[y]/2`.
   - On `y^2 = x^3 + 3` the pair over `Q(Sqrt[10])` becomes GeneralisedGoursat's
     `-Sqrt[2/5]/3 ArcTanh[Sqrt[5/2]/y]`.
7. **Orientation.** `ArcTanh[t]` becomes `ArcTanh[1/t]` when `|t| > 1` on every
   interval where t is real, so the answer is real where the integrand is
   (`arcTanhOrient`, by the exact per-interval rule of "Real, defined and continuous on
   the real domain" below; it was a majority vote of 13 sample points).

The real form now keeps the summands free of logarithms whole and expands only the
logarithmic ones (`presentTerms`, then `Expand` on the logarithmic summands). Expanding
the whole answer distributed the algebraic part over its numerator, one fraction per
monomial: `G-s7-cbrt-mixed-001` went from leaf 1681 to
2238, beyond the size the pass would touch, and with the split removed it is 827. The
pass takes answers up to three times the real form's size limit.

A quadratic `RootSum` family is expanded with the quadratic formula rather than Solve,
so that complex roots come out as `I Sqrt[d]`, which the real form rewrites, and not as
`(-1)^(1/3)`, which it leaves alone. `1/(x (x^2 + 1)^(1/6))` was a pair of logarithms
with coefficients `(-1)^(1/3)` and `(-1)^(2/3)` (leaf 200). It is now one ArcTan and
two ArcTanh terms, all real (leaf 79).

*Pitfall.* The pass is package code that runs on the user's expressions. A `Do`
iterator, a pure-function parameter or a pattern name that the user also uses as the
integration variable captures it once `Trager`Private`` is on the context path, as it
is in the test suites. `Integrate[1/Sqrt[t^2 + 1], t, Method -> "Trager"]` came back
unevaluated because a `Do[..., {t, terms}]` captured t. The pass therefore uses
distinctive names (`rsTerm`, `lgTerm`, `arcAcc`, `atArg`, `roPoly`).

The pass also runs on the answers of the Kummer split and of Unnest, after their own
verification, because both substitute back an answer that was presented in the image's
radicals. `1/(Sqrt[x] + x^(1/3))` goes from leaf 447 to 298 (FriCAS: 32, see M6).

The reproducers, after this pass:

| integrand | before | after | GeneralisedGoursat |
|---|---|---|---|
| `x^6/((2 + x^4)(2 x^4 - 3)^(3/4))` | degree-32 Root, leaf 10473, 15.5 s | two quartic RootSums, leaf 123, 0.7 s | one RootSum over the octic `(Z^4 - 7/2)(Z^4 - 2)`, leaf 54 |
| `x/((x^3 - 1)^(1/3)(1 + x^3))` | `Root[#^6 + 14693280768 &]`, I, Sqrt[3], (-1)^(1/6), 2^(1/3); leaf 282 | `RootSum[-1/54 + #^3 &, Log[(x^3 - 1)^(2/3) + 6 x #] # &]/2`, leaf 34 | cubic RootSum, leaf 44 |
| `(1 + 3 x^3)/(Sqrt[3 + x^3](x + 2 x^4))` | quartic Root generating `Q(Sqrt[10], Sqrt[3])`, leaf 277 | `-Sqrt[2/5]/3 ArcTanh[Sqrt[5/2]/Sqrt[3 + x^3]] - 2/(3 Sqrt[3]) ArcTanh[Sqrt[3]/Sqrt[3 + x^3]]`, leaf 55 | the same, leaf 55 |
| `1/(x (x^4 + 1)^(1/4))` | `(ArcTan[...] + Log[...])/4`, leaf 77 (FriCAS 43) | `(ArcTan[y] - ArcTanh[1/y])/2`, leaf 29 | - |
| `1/(x Sqrt[x^4 - 1])` | `-ArcTan[(2 - x^4)/(2 y)]/4`, leaf 25 | `ArcTan[y]/2`, leaf 14 (FriCAS 14) | - |

**Not adopted.**
- M6 (one primitive radical for a compositum, logands of the original denominator)
  belongs to the routes that reach Trager: the Kummer split and Unnest. Their
  back-substitution is where `compositum-log-07` and `classic-12` grow.
- The welz case shows one more mechanism. GeneralisedGoursat's logands are linear in
  `y/x`, because it works on the curve in the variable `y/x^k`. Trager's second quartic
  family has a cubic logand in y. Finding the smallest generator of a principal divisor
  is a lattice problem (a reduced basis of the Riemann-Roch space), not a rewriting
  identity, and is left open.

### Real, defined and continuous on the real domain (unreleased: SI II ch15 real form)

The goal: where the integrand is real on a real interval, the presented answer is real,
defined and continuous there, and at a finite end of the real domain its value is the
one-sided limit from inside. Three defects found while writing SI II chapter 15 broke it.

1. **ArcTanh orientation** (`LogToArcTan.m`: `arcTanhOrientation`, `arcTanhOrient`,
   `realArcTanhForm`, `arcTanhRealForm`).
   - `1/(x Sqrt[x^5 + 1])` gave `-2/5 ArcTanh[1/Sqrt[1 + x^5]]`, which is
     `-0.967 + 0.628 I` at x = -1/2. The real domain is (-1, 0) U (0, Infinity), and
     |t| < 1 on x > 0 but |t| > 1 on (-1, 0). The 13-point majority vote saw mostly
     x > 0. `RealJumps` measures jumps, not realness, so it reported nothing.
   - The rule now used (Lemma ch15:lem:orient). On an interval where t is real and
     1 - t^2 has no zero, |t| - 1 has one sign. The intervals are cut at the exact
     critical points of t: the real roots of the norms of D - N, D + N and D (t = N/D,
     the radicals of x as symbols, resultants with their relations) and of the
     radicands. The poles are included only so that no sample falls on one: the one
     sample of (-Sqrt[2], Sqrt[2]) for `Sqrt[2/3] y/x` was its pole 0. One sample per
     interval decides it.
   - A nested radical, or more than 1 CPU second (`arcTanhOrientTime[]`), falls back
     to a sample of 41 points. Two real samples on either side of |t| = 1 still prove
     that no orientation is real at both.
   - In `realArcTanhForm` only the intervals where f is also real count.
     `x Log[x] Sqrt[1 + x]` is real only on x > 0, where `|Sqrt[1 + x]| > 1`, so it
     keeps `ArcTanh[1/Sqrt[1 + x]]`.
   - If every real interval has |t| < 1, ArcTanh[t] is kept. If every one has |t| > 1,
     it becomes ArcTanh[1/t]. If both occur, no ArcTanh spelling is real on the whole
     domain, and the term becomes `ArcTanh[2 t/(1 + t^2)]/2`. Since tanh 2a =
     2 tanh a/(1 + tanh^2 a), this has the same derivative, and its argument lies in
     (-1, 1) for every real t with |t| != 1.
   - The conversion is done by `realArcTanhForm`, a new last pass of `presentable`, and
     kept when `antiderivativeQ` verifies it.
   - The first spelling tried was `Log[((1 + t)/(1 - t))^2]/4`. It was given up because
     the logarithm passes after it split it into `Log[A]` and `Log[-B^2]`, which are
     complex by a constant. `1/(x Sqrt[x^3 + 8])`, integrated in u = x^3, came back
     `+0.185 I` everywhere. A single ArcTanh survives those passes.
   - **Substituted variables.** In the u = x^k route the pass is held
     (`$realArcTanhHold`). After the back-substitution it runs in x, with the user's f.
     `1/(x (x^4 + 1)^(1/4))` is mixed only in u = x^4 < 0, which x never reaches, so it
     keeps `ArcTanh[1/(1 + x^4)^(1/4)]`.
   - Results:
     - `-ArcTanh[2 Sqrt[1 + x^5]/(2 + x^5)]/5`;
     - `ArcTanh[2 Sqrt[1 - x^3]/(x^3 - 2)]/3`;
     - the ArcTanh pair of `(1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4))`, which had the
       same defect on x < 0;
     - Schultz's (3.5);
     - `1/(x Sqrt[Sqrt[2] + Sqrt[x^3 + 1]])`, complex on (-1, 0) before, now real
       through the nested-radical fallback.
   - `Integrate[Sqrt[1 + E^x], x, Method -> "ParallelMixedTower"]` is decided in
     u = E^x and gets the doubled form. That is real, but larger than the
     `-2 ArcTanh[1/Sqrt[1 + E^x]]` that x alone allows; the default `Integrate` is
     unchanged.
   - Not covered: `Integrate` without a method answers `1/(x Sqrt[x^5 + 1])` through
     DerivativeDivides, outside the package. Its C cleanup (`it_realify_arctanh`,
     `src/calculus/intsimp.c`) probes only x > 0 and still returns the ArcTanh.
2. **Removable 0/0** (`removableForm`, `removableArg`, `relInverse`,
   `removablePoints`; the last pass of `presentable`).
   - The default answer for `(3 - x^2)/((1 - x^2)(x^4 - 6 x^2 + 1)^(1/4))` had the
     ArcTan argument `w^3 (1 + x^2 - w^2)/(2 x w^4)`, with w the radical. That is 0/0
     at x = 0, inside |x| < Sqrt[2] - 1: `F /. x -> 0` was Indeterminate, with
     messages.
   - An argument N/D of ArcTan, ArcTanh or Log is tested at the real roots of the norm
     of D where f is real on both sides. If N and D both vanish at one of them, the
     argument is respelled two ways: N times its conjugate cofactor (from
     PolynomialExtendedGCD against the relations, so N becomes its norm, free of the
     radicals), or the same for D. The common factor then cancels. A point where f
     itself has a pole is skipped. There the 0/0 is a logarithmic singularity, not a
     point of the domain: Euler's `1/((1 + x)(2 x^2 - 1)^(1/4))` at x = -1. The pass takes the
     smaller respelling with no such point, and the answer is verified again.
   - Result: `ArcTan[4 x/((1 + x^2) w + w^3)]`, which is 0 at x = 0 (leaf 151 -> 126).
3. **Value at an end of the domain** (`RootSumPresent.m`: `domainEnds`,
   `endpointTermJumps`, `endpointSteps`, `EndpointJumps`, and the end branch of
   `StepCertificate`).
   - E1, `x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4)`. Its continuous answer had a two-argument
     ArcTan whose argument lies on the negative axis at both branch points ±1. It is
     approached from above at x = 1 (value = limit) and from below at x = -1. So
     F(-1) = -0.0123, against a left limit of -0.1299: off by 2 Pi c, with
     c = (2 Sqrt[3] - 3)^(1/4)/(18 Sqrt[6]).
   - No rotation of that summand helps. Its argument covers every direction on the
     domain, and the levels near ±Pi only in windows of width 10^-3 beside the ends.
     Pinning the cut in such a window works but costs more than it gains: the step is
     at -806/805, and the rotation constants made RealJumps on the answer take over the
     8 s budget.
   - Instead, `endpointSteps` adds `-J UnitStep[x + 1] + J UnitStep[x - 1]`. This is 1
     at x = -1 and on the gap (-1, 1), outside the domain, and is undone at x = 1,
     where the domain resumes. So the component x >= 1 is unchanged.
   - `StepCertificate` proves a step at an end of the domain, meaning a radicand with a
     simple zero there and the domain on the side where it is positive. It uses the
     value at the end minus the limit from inside. For `ArcTan[u, v]` on its cut, that
     is 2 Pi when v tends to 0 from below. The sign comes from the leading Puiseux
     coefficient: with x = q + s t^n, the term (x - q)^i Y^j has order n i + j, one
     term per order.
   - Steps at ends are not jumps for `RealJumps`. The new diagnostic
     `RootSumPresent`EndpointJumps[f, F, x]` compares the value at each rational end
     with the limit from inside, both to 30 digits.
   - Result: F(-1) = -0.12994 = the left limit, and F(1) = -0.01232 as before (leaf
     1973 -> 2027).
   - The companion `(4 x^2 - 5)/((3 x^4 - 4)(x^2 + 1)^(1/4))` is real on the whole
     line. At its steps (0, ±3/4) the value equals both one-sided limits, and it is
     unchanged.

Tests: `tests/test_trager_continuity.c`, groups `test_realform_*`. Each answer is
checked for realness at sample points of each component, definedness, continuity
(NIntegrate against F(b) - F(a) on a grid of each interval, split at the poles), the
value at the ends, and `PossibleZeroQ[D[F, x] - f]`. Every one of these assertions
fails on the code before the change.

### Before and after (unreleased: Trager answer form)

Both corpora were re-measured with the final code. Trager0 is the former route (all
four options off), Trager the new one, in the same runs. The reports are
`tests/data/trager_form_compare.md` (FriCAS corpus) and
`tests/data/trager_form_compare_265.md` (benchmark 265, 30 s per run, three jobs on a
loaded machine).

**FriCAS corpus** (313 agreed-elementary cases):

| | Trager0 | Trager | FriCAS | Goursat (57) |
|---|---|---|---|---|
| median leaf | 53 | 41 | 53 | 37 |
| Trager smaller / larger than FriCAS (leaf) | 110 / 152 | 168 / 67 | - | - |
| Trager smaller / larger than Goursat (leaf) | 24 / 25 | 30 / 12 | - | - |
| fieldMax 1 / 2 / 3-4 / 5-8 / 9-16 / 17-64 | 215 / 57 / 34 / 7 / 0 / 0 | 214 / 59 / 34 / 6 / 0 / 0 | 215 / 61 / 13 / 11 / 6 / 5 | 32 / 13 / 11 / 1 / 0 / 0 |
| presentation real / rootsum / complex | 273 / 36 / 4 | 273 / 37 / 3 | 309 / 0 / 4 | 45 / 11 / 1 |
| total time (s) | 25.7 | 39.6 | - | - |

- Against Trager0, the new answer is smaller in 144 cases and larger in none.
- The cases where FriCAS's answer is more than 1.2 times smaller fall from 130 to 43:
  - 20 with no logarithm: nested radicals through Unnest, and plane curves;
  - 14 nested radicals or composita with logarithms (M6);
  - 6 plane curves;
  - 3 over one radical.
  The algebraic part alone accounted for 78 of the 130.
- On this corpus the field degrees barely move: its residue fields are small. Two
  answers carry a constant of degree 2 more than before, a `Sqrt` that an ArcTanh
  coefficient brings in.
- The time rises by 14 s. 12 s of it is one case, `compositum-log-07`, where the
  orbit constructions of the Kummer pieces in genus 0 cost more than the Q-basis over
  their quartic fields (2.4 s before, 14.5 s after, measured under load; the answer is
  a little smaller). The rest is the presentation pass, about 0.015 s per case, with up
  to 0.15 s on the nested radicals that Unnest maps back.

**Benchmark 265** (973 cases whose `expect` is not `nonelem`; 30 s per run):

| | Trager0 | Trager | GeneralisedGoursat |
|---|---|---|---|
| answered (verified) | 774 | 839 (+65, none lost) | 952 |
| median leaf | 113 | 95 | 120 |
| fieldMax 1 / 2 / 3-4 / 5-8 / 9-16 / 17-64 / >64 | 234 / 207 / 122 / 66 / 133 / 12 / 0 | 234 / 242 / 177 / 124 / 62 / 0 / 0 | 221 / 172 / 282 / 195 / 71 / 9 / 2 |
| presentation real / rootsum / complex | 444 / 8 / 322 | 471 / 240 / 128 | 406 / 427 / 119 |
| log part by orbits / Q-basis | 7 / 631 | 355 / 348 | - |
| smaller / larger leaf than Goursat | 152 / 540 | 389 / 335 | - |
| smaller / larger field than Goursat | 98 / 159 | 192 / 78 | - |

- On the 774 cases both routes answer, the new answer is smaller in 405 and larger in
  20 (sum of leaf counts 3.10 M to 1.88 M). Its field is smaller in 184 and never
  larger.
- The largest field any term needs fell from 32 to 12. The 62 answers still above 8
  are all integrands with complex or radical constants (60 with I), where the former
  order is kept.
- Time on the common cases: 3078 s to 1580 s in total. The median rose from 0.27 s to
  0.29 s; the presentation pass costs a few hundredths of a second per answer.
  - The welz and cube-root families gain most: `G-s2026-cbrt-mixed-015` went from 23.1 s
    to 0.54 s, and the welz cases 9-29 s to 0.3-0.7 s.
  - Four cases are more than 1 s slower. `G-s11-sqrt-klein-022` went from 2.6 to 16.9 s
    (an orbit logand of degree 12 in x over a quadratic field), and
    `G-s2026-sqrt-klein-011` from 2.0 to 4.9 s.
- The 20 larger answers are mostly sqrt cases where the orbit route writes the two
  members of a pair, or two orbits, that the Q-basis had combined into one logarithm of
  a quartic field, and the presentation pass does not recombine them (+63 to +95
  leaves).
  - The exception is `G-s11-cbrt-symmetric-014` (611 to 1134). There, three ArcTan terms
    from the orbits stay apart where the Q-basis wrote one.
- The 65 gains are cases the former route did not finish in 30 s: cbrt-symmetric 22,
  welz 21, cbrt-mixed 11, pseudoelliptic-cbrt 5, sqrt 5, examples 1.


**Correctness.**
- The FriCAS stress run of the radical corpus (`--check`, 2 jobs) reported 0 WRONG and
  0 DISAGREE.
- Three `y^6 = G` cases that FriCAS cannot decide (FriCAS times out) came back as
  TIMEOUT or NEITHER where they had been NONELEM-UNCONFIRMED. The orbit attempt had run
  before the trace certificate, and its decline had ended the log part. After the fix
  (the orbit attempt follows the trace certificate, and its declines are no verdict)
  they were re-run alone: NONELEM-UNCONFIRMED again, in 2.4, 9.4 and 3.0 s against
  11.5, 35.7 and 25.7 s before.
- With that, the counts equal those of v0.7059: AGREE-ELEM 180, AGREE-NONELEM 132,
  MATHILDA-ONLY 3, NONELEM-UNCONFIRMED 63.
- The stress run predates the later presentation commits, which every answer passes
  only after `antiderivativeQ`. Every answer in both comparison corpora was checked again
  by `PossibleZeroQ`, and none failed.
- Unit tiers: `alg_curves|trager|bertrand|bronstein|flint_polymat|names|integrate`, 96
  suites, all pass. These include `tests/test_trager_minimal_field.c` (21 assertions)
  and `tests/test_trager_presentation.c` (18).

**What is still open.**
- *M6, composita and towers.* The Kummer split and Unnest leave answers that FriCAS
  writes in one primitive radical (`compositum-log-07`: 3693 against 20). The 20 FriCAS
  cases with no logarithm that are still more than 1.2 times smaller are of this kind
  (nested radicals mapped back by Unnest) or plane curves.
- *Plane curves.* `TragerIntegrateCurve` answers are verified modulo the curve, not by
  `antiderivativeQ`, and are not presented. `curve03-log` keeps the logarithm of a perfect square, `Log[(3 + 3 x + 2 y + 2 x y)^2/9]/2` written out.
- *The general engine* (GeneralPipeline.m) takes its orbits first only when every
  orbit divisor is principal outright, with no torsion search. On its corpus the fields
  are small, so this was not changed.
- *Constants.* Over I, radical or Root constants the former order stays.
  `1/((3 Sqrt[3] + x)(x^2 - 3)^(1/3))` is still a degree-12 field and leaf 16713
  (GeneralisedGoursat: 198). An orbit construction that is cheap over K0 is the next step.
- *Smallest generators.* The welz case's second quartic family has a cubic logand in y,
  where GeneralisedGoursat's logands are linear in `y/x`. That needs a reduced basis
  of the Riemann-Roch space, not a rewriting identity.
- *Costs.* Two orbit constructions are slower than the Q-basis over a small field:
  `compositum-log-07` (genus 0 Kummer pieces, 2.4 to 14.5 s) and
  `G-s11-sqrt-klein-022` (2.6 to 17 s). A budget that hands back to the Q-basis would
  need the Trager stage's own time accounting, which the abort-safe deadline machinery
  (`tc_check_deadline`) does not yet expose inside the package.
- *SymmetrisedOrbit* is exercised only by its unit test. On both corpora, every
  composite symmetry (`y^4`, `y^6`) was answered by the plain orbit divisor, or by the
  trace certificate first.

## Fast ideal and divisor arithmetic: literature and design (v0.7065)

### The problem

`Integrate[(4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4)), x, Method -> "Trager"]` took over
300 s at v0.7062. The integral is elementary. With `y = (x^2 + 1)^(1/4)`, `v = y^2` and
`w = x y`, the curve covers the elliptic curve `w^2 = v^3 - v`, and the integrand is a
pullback from it. The poles of the remainder lie over the nonzero 3-torsion points, so
every residue divisor has order 3. The residues generate a field of degree 8 over Q.
Its minimal polynomial (scaled) is `z^8 + 5976072 z^4 - 6324912`.

The profile at v0.7062 (`tools/trager_profile.m`, inclusive times, 120 s timeout) put
72–104 s in `idealTimes` over 283 calls, and 57 s in `gfKc` over 3539 calls, about
16 ms per scalar reduction mod p. The order search never reached order 3. Before any
change, the literature on fast ideal and divisor arithmetic was surveyed. Then each
candidate was measured on this integrand.

### Literature

The survey below is organised by technique. Each part ends with what the technique
means for this implementation. Some sources could not be consulted directly. Each such
case is stated in the text and in the reference list, together with the source that was
read instead. Bracketed numbers refer to the references at the end of this section.

The implementation is as follows. A fractional ideal of the integral closure
`O = K[x]<w_0, ..., w_{m-1}>` is a `K[x]`-module in Hermite normal form (HNF) on the
integral basis, divided by a denominator polynomial over the prime field (Ideal.m).
Products are formed in C (`FLINT\`PolynomialHermiteForm` with `"Products"`,
src/poly/flint_polymat.c). The kernel builds the `m^2` products of basis rows from the
structure constants and reduces them to HNF modulo a multiple of the determinant
(src/poly/ffield/ff_hnf.c). Over `Q(theta)` this HNF is a certified multi-modular
computation. A two-generator form gives `2m` products instead of `m^2`. Torsion orders
are found by reduction modulo two good primes ([T] Ch 6). At each prime, classes in
`Jac(C_p)(GF(p))` are reduced along a place at infinity (a weak Popov form,
src/poly/ffield/ff_wpopov.c), and the order is found by baby-step giant-step on the
reduced representatives (Jacobian.m, TorsionModP.m). A final exact principality test of
`N delta` runs over the residue field.

#### Two-element representations and HNF modulo the determinant

In a Dedekind domain every fractional ideal can be generated by two elements. In
number fields, the standard algorithmic treatments are the two volumes of Cohen
[2, 3] and the book of Pohst and Zassenhaus [4]. None of the three books was consulted
for this survey. Cohen's algorithms are described here as Belabas presents and refines
them in his survey [1], which was read in full and gives section-level citations. Of
Pohst–Zassenhaus only the table of contents was seen, and nothing below is attributed
to it.

Belabas represents an integral ideal `a` of `O_K` by an HNF matrix on a fixed integral
basis with `w_1 = 1` [1, §5.3]. The positive generator of `a ∩ Z` is then the upper-left
entry. "The HNF of `A` modulo `z`" is the HNF of the augmented matrix `(A | z Id)`. This
is legitimate whenever `z` lies in the ideal, and it bounds every intermediate entry by
`z`. The HNF is canonical for a fixed basis, so ideals can be compared and hashed.

For a product, `a` is given in two-element form `a O_K + pi O_K` and `b` by its HNF
matrix `B` [1, §5.3.2]. Then `a b` is the HNF of the `n x 2n` matrix `(a B | M_pi B)`,
taken modulo `a b`, where `M_pi` is the matrix of multiplication by `pi` and
`(b) = b ∩ Z`. Belabas calls the direct route, the HNF of all `n^2` pairwise products,
"about n/2 times slower".

The second generator can be drawn at random and accepted when the HNF of `M_pi` modulo
`a` equals that of `a` (Cohen [3, Alg. 1.3.15], as cited in [1, §6.3]). Belabas
observes that this fails over fields with many prime factors of small norm, where `pi`
must avoid a proper subideal at each of them. He gives a deterministic variant through
local uniformisers [1, Alg. 6.15]. A recent preprint by Cheng [29] gives a deterministic
polynomial-time two-element algorithm for ideals whose norm is prime to the index; only
its abstract was read.

HNF modulo the determinant goes back to Domich, Kannan and Trotter [5]: the whole HNF
computation is carried out modulo the determinant of the lattice, to avoid
intermediate swell. That paper was not consulted. Its content is taken from the
description in Mulders–Storjohann [22], which was read. Hafner and McCurley [6] gave
asymptotically fast triangularisation over rings by fast matrix multiplication. Only
their abstract, as reproduced by indexing services, was read.

The polynomial analogue is what Trager needs. Mulders and Storjohann [22, §5] compare a
determinant-modular HNF over `F[x]`, at `O(m^3 (m d)^(1+eps))` field operations for an
`m x m` matrix of degree `d`, with the `O(m^3 d^2)` of their own method.

*For Mathilda.* Both ideas are already in place. `idealTimes` takes the HNF modulo
`det(I) det(J)` (`hnfModDet`, and `"DeterminantMultiple"` in the kernel). A divisor
added repeatedly in baby-step giant-step carries a verified two-generator form
(`jacWithGenerators`), so that each step costs `2m` products. Belabas's failure mode
does arise over `GF(p)`. `twoGenerators` therefore draws pseudo-random `GF(p)[x]`
combinations (`twoGenCoeff`) and falls back to the full product when eight tries fail.

#### Hess: Riemann–Roch spaces and reduced divisors

Hess's paper [7] and his dissertation [8] are the reference treatment of divisor
arithmetic in general function fields. Neither was consulted directly. What follows
comes from three works that describe Hess's methods in detail, all read in full:
Macri–Jacobson–Scheidler [19], Bauch [15] and Khuri-Makdisi [11]. The Magma handbook [9]
was also used; it credits Magma's class-group machinery to Hess's dissertation.

A divisor is a pair of fractional ideals, one of the finite maximal order and one of the
infinite maximal order, each in HNF [19, §4.1]. Riemann–Roch spaces come from a reduced
basis of a `K[x]`-lattice built from the two ideals, with no series expansions and no
adjoint curves. Bauch [15] points out that the "simplified lattice" of [7] only
approximates the successive minima of the true lattice.

Hess's reduction makes divisor arithmetic over finite fields effective. Fix a divisor
`A` of positive degree. `D'` is *maximally reduced along `A`* if `D' >= 0` and
`l(D' - s A) = 0` for all `s >= 1`. A maximal reduction of `D` is then
`D = D' - r A - div(a)`. By Hess's Proposition 8.2, quoted in [19], it is unique when
`deg A = 1`. In degree 0 this gives one representative per class of `Cl^0(F)`, with
`0 <= r <= g`.

Magma exposes this as `Reduction(D)` and `Reduction(D, A)` [9]. Macri, Jacobson and
Scheidler [19] reduce a sum of two reduced divisors by finding the least `r` with
`l(D + r A) = 1`. They try `r = g` first, which is the answer with probability close to
`1 - 1/q`, instead of Hess's binary search. They report about a threefold gain at
genus 100, with an implementation in SageMath. Derickx and Terao [20] (abstract read)
amortise many Riemann–Roch computations by a power-series precomputation.

*For Mathilda.* `jacReduce` is this reduction, with `A = P` the place over the frame's
centre. The frame is centred at a root of `G` of multiplicity prime to `m`, which is
totally ramified, so there is a single place `P` of degree 1 at infinity. The reduced
representative is therefore unique, and `jacKey` can hash it for baby-step giant-step.
That is why TorsionModP requires a frame root mod p. The general engine without an
inert or ramified fibre uses a split frame, whose representatives are not unique, and
takes orders from class numbers instead (TorsionGeneral.m).

The main lesson of this section is the next one, and it decided the design. *Every
intermediate divisor is kept reduced.* A divisor `b D` with large `b` is never formed
as an ideal. It is reached by doubling and adding classes of degree at most `g`, at
`O(log b)` class operations.

#### Khuri-Makdisi: divisors as subspaces

Khuri-Makdisi [10, 11] embeds the curve by a complete linear series of degree `O(g)` and
represents a divisor `D` as the subspace `W_D` of a fixed Riemann–Roch space that
vanishes on `D`. Addition, subtraction and equivalence become linear algebra on
subspaces through a precomputed multiplication map. In [10] (abstract read), group
operations cost `O(g^4)` field operations. In [11] (read in full), with small
generating sets of `W_D` and randomisation, they cost `O(g^(3+eps))`, or `O(g^2.376)`
with fast linear algebra.

His introduction compares the two families of methods [11, §1]. Hess's and Cantor's
arithmetic methods start from a degree-`n` map to `P^1`. They cost about `O(g^2)` while
the gonality stays bounded, and `O(g^4)` for a general curve. Over Q or a number field,
coefficient growth also has to be counted. Bruin [18] (read) builds splitting of
divisors, Frobenius and Kummer maps and `l`-torsion bases on this representation over
finite fields.

*For Mathilda.* Trager's curves are degree-`m` covers of the `x`-line with `m` small.
That is the bounded-gonality case, where the arithmetic approach wins. Khuri-Makdisi's
representation would pay only at genus much larger than `m`, which the high-genus work
reaches (genus 14, `m = 2`) but where the torsion orders now come from L-polynomials.
It is kept in view, not adopted.

#### Huang–Ierardi and Volcheck

Before Hess, the general methods were those of Huang and Ierardi [12] and Volcheck [13],
using a plane model and the Brill–Noether method of adjoints. Neither paper was
consulted. Their data come from the bibliography of [11] and from the publisher's
metadata for [13]. Khuri-Makdisi's assessment [11, §1] is that these methods need
"fairly elaborate computations with polynomials of degree `O(g)`", must handle
singularities, cost `O(g^7)` after precomputation, and were superseded by Hess.

*For Mathilda.* Of historical interest only. The integral basis already resolves the
singularities, so the adjoint machinery would add cost and nothing else.

#### Bauch, and Diem

Bauch [14] (abstract read) computes `p`-integral bases from the data of the Montes
algorithm. More relevant here is [15] (read in full). It treats a lattice over `k[t]`
with a real-valued length function, defines reduced bases as those that attain the
successive minima, and reduces any basis to one. This generalises Lenstra's reduction
to non-integral lengths, which arise when the places at infinity ramify. For a divisor
lattice it gives `L(D)` and the successive minima exactly, which repairs the flaw in [7].
The reduction costs `O(n^4 h + n^3 h^2)` operations for height `h`.

Diem's habilitation [16] is cited by Bruin [18] for uniformly random divisors. It could
not be obtained (the link on the author's page returned 404). Diem's journal paper [17]
(abstract and metadata only) concerns discrete logarithms in class groups and bears on
this work only indirectly.

*For Mathilda.* The weak Popov reduction at infinity (`reducedRows`, `ff_wpopov`, with
the shifts `delta_j` of the integral basis) is Bauch's reduction for integral lengths.
The radical frame is totally ramified at its centre with lengths in `(1/m) Z`. Scaling
by `m` (`"DegreeScale" -> m`) makes them integral, so no non-integral case arises.

#### Choosing primes: splitting of the constant field

The residue divisors are defined over the residue field `K = Q(theta)` (degree 8
here). For `p` prime to the discriminant, `K ⊗ GF(p) = Prod_i GF(p^(f_i))`, with one
factor for each prime of `K` above `p`. Stevenhagen and Lenstra [21] (read) state
Frobenius's theorem: the primes at which the minimal polynomial has decomposition type
`(f_1, ..., f_t)` have density `1/#G` times the number of `sigma` in the Galois group
`G` with that cycle type. Completely split primes have density `1/#G`. By the
orbit-counting lemma, primes at which `mu` merely has a root have density at least
`1/n` for any transitive `G` of degree `n`, since at least `#G/n` elements fix a root.

Trager's two-prime argument needs a prime of good reduction of the curve and of the
divisor at one prime `P` of `K` above `p`, not complete splitting. Reduction at `P` is
injective on torsion of order prime to `p` ([T] Theorem p.67). The component
`GF(p^(f_i))` belonging to `P` is enough. When the whole product is needed, as in a
multi-modular reconstruction over `K`, its idempotents split the work into one
computation per component.

*For Mathilda, measured.* TorsionModP already reduces at a single prime of degree 1
(`goodPrime`: one linear factor of `mu` mod p, then `rho`), never over
`GF(p)[t]/(mu)`. GF(p^f) arithmetic, with native `fq_nmod` kernels, exists only in the
general engine (`residuePrimeModP`, `tragerOption["ResidueExtension"]`). On the
motivating field, the decomposition types of `z^8 + 5976072 z^4 - 6324912` over the
207 primes from 7 to 1291 were:

| type | `(4,4)` | `(8)` | `(1,1,2,2,2)` | `(2,2,2,2)` | `(1^8)` | ramified |
|---|---|---|---|---|---|---|
| primes | 79 | 54 | 51 | 10 | 12 | 1 |

So `G` has order 16 (12/207 ≈ 1/16), and `mu` has a root at 63 of the primes (30%). The
radical frame then asks for a root of `G = x^2 + 1` mod p, so `p = 1 mod 4`. That leaves
exactly the 12 completely split primes, since `i` lies in the Galois closure. This is
why only 3 of 205 primes were good.

A frame at an unramified fibre (the split frame of the general engine) would admit the
63, at the price of non-unique representatives and therefore class numbers. After the
change below, the prime search costs 0.46 s of 3.5 s (423 `goodPrime` calls). No gain
was measurable, so the prime selection was left as it is.

#### Normal forms of polynomial matrices

Mulders and Storjohann [22] (author's preprint read) convert `A in F[x]^(n x m)` of rank
`r` and degree `d` to weak Popov form in `O(n m r d^2)` operations by simple
transformations. From it they derive the determinant, the Hermite form of a nonsingular
matrix in `O(m^3 d^2)`, and the Popov form. Asymptotically faster methods reduce to
polynomial matrix multiplication:
- Giorgi, Jeannerod and Villard [23] (metadata and abstract excerpt only);
- Neiger's shifted Popov form in expected `~O(m^omega d)` [25] (abstract read);
- the deterministic `~O(n^omega s)` Hermite form and determinant of Labahn, Neiger and
  Zhou [24] (abstract read).

FLINT's facilities were checked against the documentation of FLINT 3.7.0 [26]:
- `fmpz_mat` has a full HNF suite, including `fmpz_mat_hnf_modular(H, A, D)` for a
  multiple `D` of the determinant (there is no function named `hnf_mod_D`).
- `nmod_poly_mat` and `fmpz_poly_mat` offer fraction-free LU, rref over the rational
  function field, determinants (including by evaluation and interpolation), inverse,
  solve and nullspace. They have no Hermite, Popov or weak Popov form.
- There is no `fq_nmod_poly_mat`. `fq_nmod_mat` and `fq_nmod_poly` cover matrices over
  `GF(p^f)` and univariate polynomials.
- The generic `gr_mat` has no polynomial normal forms either.

*For Mathilda.* Because FLINT has none, the polynomial-matrix normal forms were written
in Mathilda earlier on FLINT's generic rings:
- `ff_hnf` (HNF modulo `D`, with the certified multi-modular version over `Q(theta)`);
- `ff_wpopov` (Mulders–Storjohann with shifts);
- `PolynomialPrincipalRow` (the regular row reconstructed from images);
- `PolynomialDetAdjugate`, built on `nmod_poly_mat` and `fmpz_poly_mat`.

They run over Q, GF(p), `Q(theta)`, `GF(p^f)` and `Q(params)`. The `~O(m^omega d)`
algorithms pay only at dimensions well beyond the `m <= 10` of Trager's curves.

#### Hyperelliptic curves: Cantor

For `y^2 = f(x)`, Cantor [27] (abstract only) gives composition and reduction in the
Mumford representation `(u, v)`. It is the `O(g^2)` special case of the arithmetic
approach. Macri–Jacobson–Scheidler [19] show that the reduced representatives of the
split model are a special case of Hess reduction.

*For Mathilda.* A dedicated `m = 2` path is a possible later speed-up. It does not apply
here (`m = 4`).

### Where the time went

The 120 s profile was read again with the stage still running at the timeout:
`traceCertificate → traceDivisorTest → torsionOrderSpec → orderModPSpec →
specFrameIdeal → factorDivisorIdeal → idealPower → idealTimes → kc → gfKc`. The
characteristic-0 construction was never reached. The time went into the trace
certificate (Pipeline.m), which tests the divisors `Sum_k lambda_k Delta(f_k)` of the
trace functionals `lambda(alpha) = Tr(alpha gamma^j)` mod p.

Their coefficients have the size of the residues' heights: `{758, -758, 0, -11, 11}` for
`j = 1`, and `{82670021294, -82670021294, 0, -1199192005, 1199192005}` for `j = 2`.
`specFrameIdeal` formed the ideal of that divisor before reducing it. That is an ideal
power of degree `|b_k| deg Delta(f_k)` (thousands for 758; for `8 10^10` it could never
finish), whose Hermite forms over `GF(p)[t]` grow with `b_k`. The 16 ms scalar
reductions were the reduction mod p of products and powers of polynomials, written
unexpanded (`D` of `idealTimes`, `Ep^d f(N Y/Ep)` of `factorIdeal`, the Hensel lifts).
`FLINT\`FiniteFieldReduce` expanded them over Q first and reduced afterwards.

So the measured bottleneck was not product arithmetic. It was the violation of the
principle of the reduced-divisor literature: an unreduced divisor of large degree was
being built.

### Design

**1. Reduced classes of large-coefficient divisors** (`specFrameClass`, TorsionModP.m;
`tragerOption["ReducedSpecClass"]`). The class map is a homomorphism, so

    [D] = Sum_k b_k [Delta_k - d_k P] + [D_0 - d_0 P],

with `d_k = deg Delta_k`, `D_0` the reference term, and the coefficient of `P` absorbed
by the degree-0 condition. This is checked: an internal error otherwise. Each
`[sign(b_k) Delta_k - ...]` is reduced once. `|b_k|` times it is formed by doubling and
adding (`jacMultiple`), so the cost is `O(log |b_k|)` additions of classes of degree at
most `g`. The reduced representative along the single degree-1 place `P` is unique
(Hess, Prop. 8.2), so the class, its `jacKey`, its zero test and every order read from
it are those of the whole-ideal construction exactly. The route is taken for a
coefficient of absolute value above 2. Below that the whole ideal is as cheap. It
serves `orderModPSpec`, the second prime of `torsionOrderSpec` and `torsionScreen`.

**2. Direct scalar reduction** (`FLINT\`FiniteFieldReduce`, src/poly/flint_ffreduce.c;
`tragerOption["DirectScalars"]`). Every leaf is mapped into `GF(p)` at once:
`Z_(p) -> GF(p)` is a ring homomorphism. Every product and power is reduced as it is
formed, modulo `mu` as well over `GF(p^f)`: reduction modulo the ideal `(mu)` is a
homomorphism, and the remainder by a monic univariate `mu` is the unique normal form.
The result is identical to the former route, which `"Direct" -> False` keeps. A leaf
whose denominator is divisible by `p` hands over to the former route, which can still
succeed when such denominators cancel over Q.

**3. Linearity in the parameters** (`paramLinearSplit`, Pipeline.m;
`tragerOption["ParamLinearSplit"]`). An integrand polynomial in its parameters, which
occur in the numerator only, is integrated one monomial coordinate at a time over Q.
The verified sum is returned only when every coordinate is elementary. Otherwise the
route over `Q(params)` runs as before, so no verdict comes from the split. The converse
holds too, since `d/da` commutes with `d/dx` and maps an elementary integral to an
elementary one, but it is not used.

The other candidates were measured, and none of them was the cost after (1).

- **(a) Prime selection.** See the decomposition table above. 0.46 s after (1).
  Unchanged.
- **(b) Native reduction during multiplication.** The ideal products already run in C
  over `nmod` coefficients. Only the scalar layer reduced late, which is fixed by (2).
- **(c) Two-element products.** These already existed (`jacWithGenerators`,
  `idealTimesTwoGenerator`). After (1), all 1397 `idealTimes` calls take 1.26 s.
- **(d) Repeated trace-divisor and screening work.** `goodPrimes` rescans from 2 on each
  call (6 calls, 0.5 s). This is not worth a cache yet.

**Soundness.** No certificate changed:
- `specFrameClass` computes the same class. A degree mismatch is an internal error, not
  a decline.
- The scalar reduction is the same map.
- The parameter split only returns answers checked by `antiderivativeQ`.
- The final exact verification of every antiderivative and the Lagrange/two-prime logic
  of `torsionOrderSpec` are untouched.

The former routes stay behind the three options as differential oracles:
- `tests/test_trager_fast_ideals.c` compares the classes of 25 small degree-0
  combinations of the captured trace divisors at two primes by both routes, plus one
  torsion order. It also checks FiniteFieldReduce against `"Direct" -> False` on random
  unexpanded products over `GF(p)` and `GF(p^3)`.
- `tools/trager_option_diff.py` integrates every Trager fixture of the test suites under
  both settings and compares the results.

### Before and after

"Former" is v0.7062, or the three options switched off, which is the same route. The
times are wall-clock times of one `Integrate` call after the package has loaded, on the
development machine, with other jobs running.

| integrand | former | now |
|---|---|---|
| `(4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4))` | > 300 s (the 120 s profile timed out) | 3.5 s, leaf 338 |
| same, only `"ReducedSpecClass" -> False` | -- | > 150 s (timeout) |
| same, only `"DirectScalars" -> False` | -- | 5.4 s |
| `1/((3 x^4 - 4) (x^2 + 1)^(1/4))` | 3.4 s (small trace coefficients) | 2.8 s, leaf 338 |
| `x^2/((3 x^4 - 4) (x^2 + 1)^(1/4))` | -- | 3.0 s, leaf 338 |
| `(2 x^2 + 3)/((3 x^4 - 4) (x^2 + 1)^(1/4))` | -- | 4.5 s, leaf 338 |
| `(8 x^2 - 10)/((3 x^4 - 4) (x^2 + 1)^(1/4))` | -- | 5.4 s, leaf 338 |
| `(a x^2 + b)/((3 x^4 - 4) (x^2 + 1)^(1/4))` | > 150 s (timeout, over `Q(a, b)`) | 5.2 s, leaf 679 |

The answer is a verified RootSum over `z^8 + 5976072 z^4 - 6324912` whose logand is
cubic in `y`. It is **not** the real form of the hand answer, which is a sum of eight
logarithms of ratios of flex lines on `w^2 = v^3 - v`.

A real form does exist. The RootSum's polynomial is quadratic in `z^4`, with roots
`z^4 = -2988036 ± 1725144 Sqrt[3]`, so the explicit roots plus `realForm` and
`presentLogsRaw` give a verified, fully real answer. But that answer has 5209 leaves,
15 times the RootSum, so the presentation gates rightly keep the RootSum.

The large coefficients come from the generator. Its divisor is
`3 (m L Delta(gamma) - kappa L (x - c)_0)`, completed to degree 0 by the fibre over an
ordinary point, because `G = x^2 + 1` has no rational root. They also come from the
basis of `Q(gamma)` in which the logand is written.

The small form needs two things:
- the divisor as a pullback from the quotient curve, whose generator is a line;
- the residue field presented as the tower `Q(Sqrt[3], v0, w0)`.

That is presentation work (the "smallest generators" item of the answer-form section),
not ideal arithmetic, and it is left open.

**Regression checks.**
- *Differential test.* `tools/trager_option_diff.py` ran 65 fixture integrands under
  the new and the former routes, and all 65 gave identical results.
- *Unit suites.* The `alg_curves|trager|bertrand|bronstein|flint_polymat|integrate|goursat`
  suites (99, including the new one) all pass.
- *Benchmark 265, correctness mode.* The run covered `Method -> "Trager"` on the
  families `sqrt-order3`, `sqrt-mixed`, `cbrt-mixed` and `cbrt-second-level` (300
  cases, 60 s each, a loaded machine). It found 0 wrong answers and 0 false
  certificates. Every case answered at v0.7028 (2026-12-08 run) is still answered;
  24 former timeouts are answered now, and 36 `cbrt-mixed` cases time out as before.
- *FriCAS stress run.* The run found 0 WRONG and 0 DISAGREE (Trager: 183 verified
  answers, 195 certificates). In this environment FriCAS returned an error or timed out
  on every case, so no case reached `AGREE`. That run checked Mathilda's own
  verification, not agreement with FriCAS.

### The other slow cases

All three were profiled again. None of them spends its time in ideal or divisor
arithmetic now.

- `1/((x^3 - 2^(1/3)) Sqrt[x^3 + 2])` and `1/((x - Sqrt[2]) (x - Sqrt[3]) (x^3 + 1)^(1/3))`
  are still past 240 s. They are inside `tragerBasisLogPart → componentResidues →
  residueField → factorOverField`, building the splitting field of the residues over a
  constant field of degree 3 or 4 (factorisation over number fields of growing degree).
  The orbit attempt before it takes under 2 s. Faster factorisation over number fields,
  or an orbit construction over `K0` that does not need the splitting field (the open
  item "Constants" above), is what they need.
- `{y^6 - 2 (x^3 + 1)^3, y}` with `1/(x y)` is past 240 s with 232 s in the single
  `curveAntiderivativeQ` of the conjugate-component interpolation. The torsion and
  ideal stages take under 6 s. The cost is the verification over the compositum of the
  components' constants (see "A component check", v0.7062).

### References

1. K. Belabas, "Topics in computational algebraic number theory", *J. Théor. Nombres Bordeaux* 16 (2004), 19–63. DOI 10.5802/jtnb.433. Read in full.
2. H. Cohen, *A Course in Computational Algebraic Number Theory*, GTM 138, Springer, 1993. Not consulted; via [1].
3. H. Cohen, *Advanced Topics in Computational Number Theory*, GTM 193, Springer, 2000. Not consulted; via [1] (Alg. 1.3.15, Prop. 1.3.10).
4. M. Pohst and H. Zassenhaus, *Algorithmic Algebraic Number Theory*, Cambridge University Press, 1989. Not consulted (catalogue record only).
5. P. D. Domich, R. Kannan and L. E. Trotter, "Hermite normal form computation using modulo determinant arithmetic", *Math. Oper. Res.* 12 (1987), 50–59. DOI 10.1287/moor.12.1.50. Not consulted; via [22].
6. J. L. Hafner and K. S. McCurley, "Asymptotically fast triangularization of matrices over rings", *SIAM J. Comput.* 20 (1991), 1068–1083. DOI 10.1137/0220067. Abstract only.
7. F. Hess, "Computing Riemann–Roch spaces in algebraic function fields and related topics", *J. Symbolic Comput.* 33 (2002), 425–445. DOI 10.1006/jsco.2001.0513. Not consulted; via [19], [15], [11].
8. F. Hess, *Zur Divisorenklassengruppenberechnung in globalen Funktionenkörpern*, PhD thesis, TU Berlin, 1999. Not consulted; via [11], [9].
9. Magma Handbook V2.19, "Global Function Fields: Divisors" (`Reduction`, `ClassGroup`, `ClassNumber`). Read (mirror of the documentation).
10. K. Khuri-Makdisi, "Linear algebra algorithms for divisors on an algebraic curve", *Math. Comp.* 73 (2004), 333–357. DOI 10.1090/S0025-5718-03-01567-9. arXiv:math/0105182. Abstract read.
11. K. Khuri-Makdisi, "Asymptotically fast group operations on Jacobians of general curves", *Math. Comp.* 76 (2007), 2213–2239. DOI 10.1090/S0025-5718-07-01989-8. arXiv:math/0409209. Read in full.
12. M.-D. Huang and D. Ierardi, "Efficient algorithms for the Riemann–Roch problem and for addition in the Jacobian of a curve", *J. Symbolic Comput.* 18 (1994), 519–539. Not consulted; via [11].
13. E. J. Volcheck, "Computing in the Jacobian of a plane algebraic curve", *ANTS-I*, LNCS 877, Springer, 1994, 221–233. DOI 10.1007/3-540-58691-1_60. Not consulted; via [11] and the publisher's metadata.
14. J.-D. Bauch, "Computation of integral bases", *J. Number Theory* 165 (2016), 382–407. arXiv:1507.04058. Abstract read.
15. J.-D. Bauch, "Lattices over polynomial rings and applications to function fields", arXiv:1601.01361 (2016). Read in full.
16. C. Diem, *On arithmetic and the discrete logarithm problem in class groups of curves*, Habilitationsschrift, Universität Leipzig, 2008. Not obtainable; via [18].
17. C. Diem, "On the discrete logarithm problem in class groups of curves", *Math. Comp.* 80 (2011), 443–475. DOI 10.1090/S0025-5718-2010-02281-1. Abstract and metadata only.
18. P. Bruin, "Computing in Jacobians of projective curves over finite fields", *Math. Comp.* 82 (2013), 1711–1756. DOI 10.1090/S0025-5718-2012-02650-0. arXiv:1003.2563. Read.
19. V. Macri, M. J. Jacobson Jr. and R. Scheidler, "Improvements to Jacobian arithmetic in global function fields", *WAIFI 2026*, LNCS 16611, Springer, 2026, 111–128. DOI 10.1007/978-3-032-27574-5_8. arXiv:2605.15323. Read in full.
20. M. Derickx and K. Terao, "Computing class groups and gonalities of algebraic curves over finite fields", arXiv:2602.17417 (2026). Abstract read.
21. P. Stevenhagen and H. W. Lenstra Jr., "Chebotarëv and his density theorem", *Math. Intelligencer* 18 (1996), no. 2, 26–37. DOI 10.1007/BF03027290. Read in full.
22. T. Mulders and A. Storjohann, "On lattice reduction for polynomial matrices", *J. Symbolic Comput.* 35 (2003), 377–401. DOI 10.1016/S0747-7171(02)00139-6. Read (author's preprint).
23. P. Giorgi, C.-P. Jeannerod and G. Villard, "On the complexity of polynomial matrix computations", *Proc. ISSAC 2003*, ACM, 135–142. DOI 10.1145/860854.860889. Metadata and abstract excerpt only.
24. G. Labahn, V. Neiger and W. Zhou, "Fast, deterministic computation of the Hermite normal form and determinant of a polynomial matrix", *J. Complexity* 42 (2017), 44–71. DOI 10.1016/j.jco.2017.03.003. arXiv:1607.04176. Abstract read.
25. V. Neiger, "Fast computation of shifted Popov forms of polynomial matrices via systems of modular polynomial equations", *Proc. ISSAC 2016*, ACM, 365–372. DOI 10.1145/2930889.2930936. arXiv:1602.00710. Abstract read.
26. The FLINT team, *FLINT: Fast Library for Number Theory*, documentation 3.7.0 (`fmpz_mat`, `nmod_poly_mat`, `fmpz_poly_mat`, `fq_nmod_mat`, `fq_nmod_poly`, `gr_mat`), https://flintlib.org/doc/. Read.
27. D. G. Cantor, "Computing in the Jacobian of a hyperelliptic curve", *Math. Comp.* 48 (1987), 95–101. DOI 10.1090/S0025-5718-1987-0866101-0. Abstract only.
28. B. M. Trager, *Integration of Algebraic Functions*, PhD thesis, MIT, 1984 ([T] in this plan).
29. Q. Cheng, "Deterministic and efficient ideal arithmetic via two-element representations", arXiv:2606.26993 (2026). Abstract read.

## Residue divisors reduced by their ramification (v0.7305, R5-B07)

δ_α = ⟨Da⟩ + J^e with J = ⟨Da, G − α Dn′⟩ counts each place over the roots of Da where G/Dn′ = α with multiplicity its ramification index e_P. The true residue there is e_P α.

**Lemma.** If J^k = δ_α as ideals, then div(δ_α) = k·div(J). For a Q-basis divisor D = Σ_i c_i δ_i = Σ_i (c_i k_i)·div(J_i), let g = gcd_i(c_i k_i) and D′ = Σ_i (c_i k_i/g)·div(J_i). If div(u) = D′, then div(u^g) = D, and b Log(u^g) = (g b) Log u up to a constant.

*Proof.* Equal ideals have equal divisors, and div is a homomorphism. ∎

The converse fails: D′ not principal says nothing, since D = g D′ may be principal. So a miss falls back to the construction on D. Since J^k = δ forces k deg J = deg δ, k is read off the norm degrees (`idealNormDegree`) and tested once. Implemented as a shortcut in `generalBasisLogPart`: the final residual check reruns the direct construction on a nonzero residual.


## Combot 2021: the frame at infinity and the trace factors (unreleased)

Two costs found by reading T. Combot, "Elementary Integration of Superelliptic Integrals", ISSAC '21, against
the radical engine. Both change only how a verdict is reached; the verdicts, orders and certificates are the
same, and every answer is still verified by `logSumResidual` / `assertHolomorphic`.

### The place at infinity as the frame (`Jacobian.m`, `TorsionModP.m`, `TragerLogTerms.m`)

The reduced class arithmetic needs a rational place P that is alone over its point and totally ramified, so
that ord_P(c w_j) = −m deg c + m deg d_j − j deg G is exact and the reduced representative is unique. The
code took P over a rational root of G (`jacFrame` centred at `x = a`, `frameRoots`). But when
gcd(deg G, m) = 1 the single place over x = ∞ already is such a place (as §9.3 of the book says: "When
m∤deg G, the place at infinity of C is already alone"), and Combot reduces on that base point. It is now the
frame `a = Infinity`: t = x, Yt = Y, no shift, the formula above in x itself (`jacFrame[..., Infinity]`,
`infinityFrameQ`, `frameToX`). The working frame's infinity carries no residue (an unshifted remainder is
regular there; a shifted curve has deg G = k m, where this frame is not offered), so P is outside every
residue divisor, as the place over a root of G is. An `R0` reference term (x − c)_0 is t − c in this frame
(`specFrameIdeal`).

Where it is used:

- **Characteristic 0** (`generatorTerms`): the frame is the rational root `ctx["alpha"]` when there is one,
  else ∞. Without either, an order above `DirectPowerMaxOrder` (12) paid for the ideal power of N δ.
- **Modulo p** (`goodPrime`): the image of `alpha` when there is one (a spec's `Pinf` term names the place
  over it), else ∞, else a root of G mod p as before. ∞ exists at every prime of good reduction (the
  leading coefficient of G is among the nonzero invariants), so primes no longer need a root of G mod p:
  `goodPrimes` finds smaller primes, and the decline "no factor of G has a multiplicity prime to m" is
  not raised when ∞ is a frame.

Witness: Combot's I5, (5x³ + 267x² + 2688x − 10240)/(29 (x² + 40x + 512) √S), S an irreducible quintic,
genus 2, order 29. The good primes go from {11, 19} to {3, 5}; the generator stage from 8.8 s (18.7 s on a loaded machine) to 0.16 s.

Frame choice, measured (first run, fresh process each, `tragerOption["RadicalInfinityFrame"]` and an
"∞ everywhere" variant that drops `alpha`):

| integrand | root frame kept (default) | option off (before) | ∞ everywhere |
|---|---|---|---|
| I5 (no root, order 29) | 1.49–1.52 s | 10.97–11.17 s | 1.44–1.50 s |
| 1/(x √(1 − x³)) (root 1, order 3) | 0.042–0.047 | 0.042–0.043 | 0.043–0.050 |
| 3/((x − 1) √(x³ + 8)) (root −2) | 0.053 | 0.052–0.054 | 0.052–0.057 |
| 1/((x¹⁰ − x − 1) √(x³ + 1)) (root −1) | 0.33 | 0.33–0.34 | 0.33–0.36 |
| 5/((x − 3) √(x³ − 2)) (no root) | 0.039 | 0.043–0.046 | 0.040–0.046 |
| 1/((x⁶ + x − 3) ∛(x² + 118)) (no root) | 0.22 | 0.28–0.30 | 0.22–0.23 |
| 1/((x⁷ + x − 3) ∛(x² + 118)) (no root) | 0.50 | 0.45 | 0.49–0.50 |

Where a rational root exists the two frames cost the same to within noise end to end; the reduced generator
alone (Ex. 6 forced past the direct power, 20 runs) is 0.60–0.64 s at ∞ against 0.75–0.76 s at the root
(deg Gt = k m − e ≥ deg G, and x = a + 1/t enlarges the coefficients). The root frame is kept where there
is one: `Pinf` reference terms of the orbit construction and `rationalResiduePrincipalQ` name the place
over `alpha`, and nothing measurable is gained by changing them.

### Factoring less in the trace certificate (`Residues.m`, `Pipeline.m`, `GeneralPipeline.m`)

`traceCertificateAt` (and `generalTraceCertificateAt`) needs the irreducible factors of R over Q(γ), γ one
residue, for the trace functionals λ_k. `factorOverField` (Trager 1976) factors the norm
Res_t(μ(t), A(Z − s t)), of degree deg q · deg A: on R4-C07, 1/((x¹⁰ − x − 1) √(x³ + 1)), R has degree 20
and q = R, a norm of degree 400, and 5.6 s of the 5.7 s were spent there.

Two options were measured on that witness (loaded machine, same run):

| route | time |
|---|---|
| `factorOverField` of R over Q(γ) (before) | 13.9 s |
| A: factor Bp(x) (degree 10) over Q(γ), Combot's step 1 — the places only; the residues still to split | 0.96 s |
| B: predicted pattern, certified | 0.17 s |

B is taken (`traceFactorsOverField`). R(Z) = S(Z^e) (`residueSymmetry`), so over Q(γ) the factor
Z^e − γ^e = Π_{d|e} γ^φ(d) Φ_d(Z/γ) splits off; for a generic integrand nothing else does. Each factor q′ of
R over Q is split by its gcds with these cyclotomic pieces, and its cofactor; every piece of degree ≥ 2 is
**certified** irreducible by factor degrees modulo primes P = (p, t − ρ) of degree 1 of Q(γ), p prime to
disc μ and to every denominator (`certifiedIrreducibleQ`): a monic factor over Q(γ) has P-integral
coefficients (the local ring at P is integrally closed), so its degree is a sum of degrees of the factors
mod P, and a piece is irreducible when no proper degree survives every prime tried. A piece without a
certificate (after 24 primes in a row that remove nothing, or 96 in all) is factored by `factorOverField`.
The factor list is therefore exactly the list of irreducible factors, as before; only the cost changes.
On the witness the pieces are Z − γ, Z + γ and a cofactor of degree 18, certified at p = 157 (pattern
{18}) after primes with patterns {2, 16}, {2, 8, 8}, {1, 1, 4, 12}, ... had narrowed the candidates to {2, 16}.

### The log part from the trace integrals (`TraceIntegrals.m`)

Combot's Theorem 1, constructively. The trace certificate already forms, for each irreducible factor q of R
(root gamma, K = Q(gamma)) and each g = gamma^j, the divisor D_{q,j} = Sum_f lambda_{q,j}(f) Delta(f) over K
of the Q-linear functional lambda(alpha) = Tr_{L/Q}(alpha g)/[L : Q]: degree lambda(Sum of residues) = 0, so
it is **already correctly compensated** -- no reference place, unlike the orbit divisor m Delta(gamma) - kappa
(x - c)_0, whose compensation by a K-rational divisor of our choosing is what makes it fail when the residues
satisfy Q-linear relations across orbits. If the integral is elementary every D_{q,j} is torsion ([C] Prop 3),
and with N D_{q,j} = div(Prod u^e) (`torsionOrderSpec`, `generatorTerms`) the differential
eta_{q,j} = (1/(sigma N)) Sum e du/u has residue lambda_{q,j}(res_P) at every place.

**The step** (`traceIntegralLogPart`, after `tragerOrbitLogTerms` fails, before `tragerBasisLogPart`):

1. For every q, the factors of R over K (`traceFactorsOverField`, certified) and the functionals lambda_{q,j}.
2. Unknowns a_{q,j,s} in Q, the candidate Phi = Sum_{q,j} RootSum[q, c_{q,j}(#) eta_{q,j}(#)] with
   c_{q,j}(Z) = Sum_s a_{q,j,s} Z^s ([C]'s `Ints`: conjugate sums alpha^s T_{i,j}). "Phi has residue alpha at
   every place with residue alpha" is Galois-equivariant, so by the nondegenerate trace form it is the deg R
   rational equations
   Sum a_{q,j,s} Tr_{K/Q}(gamma^s Sum_{f | q'} lambda_{q,j}(f) p_i(f)) = p_{i+1}(q'), i < deg q',
   one block per Q-factor q' of R (p_i: power sums of roots). No splitting field. The basic solution of the
   row-reduced system (`traceSolve`) has at most deg R nonzero unknowns; orders and generators are computed only
   for the divisors it uses (one, on every witness below).
3. The exact residual r - Phi (`traceIntegralTrace`: each c du/u over K, traced to Q coordinatewise) must be
   zero; the antiderivative is then checked again by Integrate.

**Soundness.** An answer only after the exact zero residual. Every other outcome -- no solution, an order that
does not come out, N D not principal, a nonzero residual, any throw inside -- is `$Failed` and the former route
runs unchanged (route `"TraceIntegralFailed"`). The step never issues a verdict. (It could: once the system is
solvable and the u exact, two solutions differ by a dlog combination with zero residues, which is zero, so a
nonzero residual is a holomorphic differential. That certificate is left to the complete route.)

**Completeness.** [C] Thm 1: when R is generic -- each factor's Galois group the full Z_k wr S_d, or any
2-transitive group -- the residue vector lies in the span of the conjugate sums, so the system is solvable, and
for an elementary integral every trace divisor is torsion and the residual is zero. [C] proves it over K
containing the k-th roots of unity; here the functionals over Q(gamma) of every factor q are used. For a smaller
Galois group it is a heuristic that answers (verified) or falls through.

**Scope and order.** Radical engine, positive genus, constant field Q. It runs only when some factor of R has
degree >= `tragerOption["TraceIntegralMinDegree"]` (4): for cubic factors the Q-basis construction was the faster
end to end (below) -- the trace construction itself took about 1 s there, the rest went to presenting a cubic
RootSum in radicals (`PresentRootSums`, 14 of 20 s on the first cubic). An order of constructions, not a limit:
the Q-basis construction is complete. `tragerOption["TraceIntegralLogPart"] -> False` restores the former route.

**Over Q(parameters)** it is not taken, and `Trager:logpart` stays. Witness:
D[RootSum[Z^3 + a Z + 1, # Log[y - 5 - #(x - 3)] &]] on y^2 = x^3 - 2 (Trager:logpart in 3.6 s). The linear
system and the order at a specialisation are cheap (0.1 s); the factor divisors are not: the ideal of one
quadratic factor over Q(a)(gamma) took 16.8 s (`factorIdeal`), the cubic Q(a)-factor over Q(a) itself over 60 s,
and `paramGoodSpecialization` does not take factor divisors. The direction is a modular or specialise-and-lift
generator, not the Hermite forms over Q(a).

**Witnesses.** Integrate D[RootSum[q, # Log[y - b - #(x - a)] &]] on y^2 = G through a rational point (a, b) of
infinite order: every logand vanishes at (a, b), so Delta(gamma) is div(logand) - (a, b) plus multiples of the
place at infinity -- of infinite order, and the orbit construction fails -- while n Delta(gamma) -
Sum_k Delta(gamma_k) is principal. Fresh process each, `Integrate[f, x, Method -> "Trager"]`, every answer
verified by PossibleZeroQ[D[F, x] - f]; "before" is `"TraceIntegralLogPart" -> False`:

| integrand (q; curve, point) | before (Q-basis over the splitting field) | after (trace integrals) |
|---|---|---|
| Z^4 + Z + 1; y^2 = x^3 - 2, (3, 5) | 134.7 s, 210525 leaves | 3.4-4.5 s, 2293 leaves |
| Z^4 - Z^3 + 2 Z + 1; same | 25.5 s, 29307 leaves | 7.5-7.8 s, 1913 leaves |
| Z^5 - Z - 1 (S5); same | over 900 s | 10.7-12.1 s, 5099 leaves |
| Z^4 + 2 Z + 2; y^2 = x^5 - x + 1 (genus 2), (1, 1) | 377.9 s, 387486 leaves | 8.1-11.1 s, 5255 leaves |
| the scaled-orbit integrand of test_trager_minimal_field, `"ScaledOrbits" -> False` | 6.0 s, 10756 leaves | 2.8-4.4 s, 209 leaves |
| Z^3 + Z + 1 (cubic, kept on the Q-basis) | 12.1 s, 5937 leaves | trace route if forced: 21.6 s, 19541 leaves |
| Z^3 + Z^2 + 2 (cubic) | 4.0 s, 6256 leaves | forced: 23.1 s, 14880 leaves |
| Z^3 + Z + 1 on the genus-2 curve (cubic) | 5.3 s, 7026 leaves | forced: 43.5 s, 52017 leaves |

The orbit construction is unchanged where it answers (`(1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4))`: route
`{"Orbit"}`), and non-elementary integrands are decided as before: the R4-C07 family is certified by the trace
certificate before this step is reached, and the witness Z^3 + Z + 1 plus 1/Sqrt[x^3 - 2] (a first-kind part;
the cubic forced through the step) gives `"TraceIntegralFailed"` (nonzero residual) and then the Q-basis
certificate. Tests: `trager_trace_integrals_tests` (groups units, quartic, quintic, genus2, option, cubic,
nonelem, scaled, orbit).

**The general engine too (unreleased, D11).** Combined with the whole-curve route for square roots
(`wholeCurveGate2Q`, v0.7320, R4-E02), these witnesses -- a_0 and a_1 y both with irrational residues -- went
to the general engine first, whose log part went from a failed orbit attempt straight to the Q-basis
construction over the splitting field: 537 s and 28,103 leaves on the quartic, where the component route
took 3.2 s. The suite switched the whole-curve route off and hid it. Now `generalLogPart` takes the trace
integrals after its orbits and before the certificate and the splitting field
(`generalTraceIntegralLogPart`, TraceIntegrals.m): the fields, factors, functionals and the linear system
are shared with the radical engine (`traceFieldData`, `traceIntegralSystem`, `traceIntegralExpressions`);
the divisors are `residueFactorIdeal`s over Q(gamma), their orders `generalTorsionOrder` at two good
primes, their generators `principalGenerator`. Same contract: an answer only with a zero exact residual,
anything else (an infinite order included) no verdict. Inside the whole-curve route a RootSum answer is
also presented once, after the map back (`wholeCurvePresentOnce`): the curve presentation pass took 4.5 of
10 s on the quartic and left the same answer. Default options, fresh process each, every answer
verified (PossibleZeroQ):

| witness | v0.7322 default (whole curve) | components (`"WholeCurveLogPart" -> False`) | now (whole curve) |
|---|---|---|---|
| Z^4 + Z + 1; y^2 = x^3 - 2, (3, 5) | 537 s (852 s at load 4-8), 28103 leaves | 3.4 s, 2293 | 5.6 s, 704 |
| Z^5 - Z - 1; same | -- | 8.3 s, 5099 | 7.0 s, 1140 |
| Z^4 + 2 Z + 2; genus 2, (1, 1) | -- | 6.8 s, 5255 | 7.2 s, 1494 |
| Z^4 - Z^3 + 2 Z + 1; same as the first | -- | 10.4 s, 1807 | 14.7 s, 3547 |
| Z^3 + Z^2 + 2 (cubic: no trace step) | -- | 5.4 s, 3274 | 3.4 s, 2443 |
| R4-E02, 6 y'/(2 - y^3), y^2 = x^3 + x + 1 | 0.73 s, 162 | 18.5 s, 4022 | 0.77 s, 162 |
| Schultz p.7; the order-29 integral | 0.06 s, 14; 0.65 s, 302 | (radical engine) | 0.08 s, 14; 0.67 s, 302 |

The whole curve's answer is one RootSum family (one residue polynomial for f) and is the smaller on three
witnesses of four; the fourth (residues also at (a, b) and at infinity) is twice the component answer.
Test groups: the witnesses now run under the default options, with leaf bounds, plus e02.

## One radical of a linear radicand: the RootSum over the poles in t (unreleased, R4-C03 follow-up)

`1/(x (x^24 + 1)^(1/24))` reaches the u = x^k route (`shiftedPowerReduce`) and becomes
`1/(24 u (u + 1)^(1/24))` on the rational curve y^24 = u + 1. There dx/(x y) = y^22 dy/(y^24 − 1),
whose partial fractions are (1/24) Σ_{γ^24 = 1} γ^(−1)/(y − γ): the answer is
`RootSum[#^24 - 1 &, Log[y - #]/# &]/24`, 33 leaves. The radical engine instead built one Galois orbit
per cyclotomic factor Φ_d, d | 24, and the generator it found for each orbit divisor is the conjugate
form (y^24 − γ^24)/(y − γ) / u = Σ_i γ^(23 − i) y^i / u, of degree 23 in y. `canonicalLogands` (v0.7320)
writes every logand as Σ q_i y^i and splits u off, which kept the degree-23 polynomial in every orbit:
1503 leaves (540 at v0.7319). On the rational curve the integrand is a rational function of y, and the
smallest logands are the linear factors y − γ of its denominator.

`linearRadicandRootSum` (Pipeline.m) builds the small form for such integrands: every radical of f a
power of one radicand a x + b (rational a, b; at the u = x^k route the radicand is linear in u). With
t = (a x + b)^(1/N), f dx = (q + R/Q) dt. When Q is a squarefree binomial t^m − c₀ (the poles are the
m-th roots of c₀, the residues the m-th roots of unity up to a factor: the family c·dx/(x y), c·y dx/x on
y^m = G(x^k), deg G = 1 after u = x^k) with an irreducible factor of degree ≥ 3 over Q, the candidate is
Integrate[q, t] + RootSum[Q, c(#) Log[t − #] &], c = R/Q′ mod Q (or 1/(Q′/R mod Q), whichever is
smaller; roots with c = 0 dropped), verified (`antiderivativeQ`). Every logand is t − γ, degree 1 in the
radical. `tragerIntegrateBody` still runs the usual route and takes the candidate
(`rootSumOverRealForm`) only when that answer has a RootSum of its own or a real form of more than
`tragerOption["RootSumOverRealForm"]` = 256 leaves (a presentation choice between two verified answers;
below it the current form stays). So `x^(1/3)/(1 + x^2)` keeps its 63-leaf real form,
`2/(x^(2/3) (3 + x^2))` its 190 leaves, and poles that are not a binomial
(`1/((1 + x^2) (x + 2)^(1/3))`, the presentation and continuity suites) keep the real form whatever its
size. Option `"LinearRadicandRootSum"` (False: never built).

It is continuous on the real line wherever t is real: for non-real γ, t − γ has an imaginary part of
fixed sign, so its Log never meets the cut; a real γ has a real coefficient (R, Q′ rational), and
Log[t − γ] changes only at t = γ, a pole of f. Tested against NIntegrate on both sides of x = 0.

| integrand (`Method -> "Trager"`) | v0.7320 leaves | now |
|---|---|---|
| `1/(x (x^24 + 1)^(1/24))` | 1503 | 33 |
| `(x^2 + 1)^(1/50)/x` | 1562 | 43 |
| `1/(x (x^7 + 1)^(1/11))` | 252 | 33 |
| `1/(x (x^4 + 1)^(1/4))` | 29 | 29 (unchanged: factors of degree ≤ 2) |
| `(x + 1)^(1/12)/x` | 296 | 35 |

The times are those of the usual route, which still runs (9–20 s for the first three, 1 s for the last
two): the choice needs its answer. Skipping it for this family would need a proof that its real form
exceeds the bound, which is not available before it is built.

## Public aliases return failures instead of throwing (unreleased)

`Trager`TorsionOrder[c5, {1, -1}]` (the book's Section 9.5 example, dx/((x − 5) √(x³ + 4))) let the
`Throw[tragerFail["NonElementary", ...], "TragerFail"]` of the two-prime rule escape: the user saw
`Hold[Throw[...]]`. Every alias made by `tragerExportLibrary` (both `Trager`` and `Bronstein``) now
catches the `"TragerFail"` tag (`tragerPublicValue`, Common.m): the order functions (`tragerPublicOrderQ`:
torsionOrder, torsionOrderSpec, torsionOrderWith, paramTorsionOrderSpec, generalTorsionOrder) answer
`Infinity` for a NonElementary certificate, every other alias returns the `tragerFail[class, reason,
info]` object. `torsionScreen[ctx, spec, Infinity]` is False. The usage of each alias says which. The
private functions keep their Throw; the package's code never calls an alias. Every other Throw tag in the
two packages is caught in the function that throws it (surveyed), so `"TragerFail"` is the only one that
crossed an alias.
