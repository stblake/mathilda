# Plan: Bronstein's algorithm for mixed algebraic–transcendental integrands (simple radicals), plus Trager and Bronstein in the Automatic cascade

> **Execution note.** The first implementation step copies this file verbatim to
> `src/internal/bronstein/BRONSTEIN_PLAN.md`. That copy is the living plan. Tick its phase
> checkboxes, append a "Progress log" entry per session, and record every design revision
> in a dated section, as `docs/notes/TRAGER_PLAN.md` does. A fresh session starts by
> reading that file, then `tasks/lessons.md`, `SPEC.md` and `docs/notes/TRAGER_PLAN.md`.

## Context

Mathilda has three relevant pieces today:
- A complete decision procedure for **algebraic** integrands over one simple radical. This
  is Trager 1984, `src/internal/trager/`, run as `Method -> "Trager"` (v0.6081+).
- A **transcendental** Risch decision procedure, in C (`src/calculus/integrate_risch_*.c`,
  `risch_*.c`).
- The Risch–Norman heuristic **ParallelMixedTower** (`src/internal/mixed/ParallelMixed.m`)
  for mixed towers. It is incomplete: a failed ansatz gives no verdict.

Nothing *decides* a mixed integrand such as `(x+1)/((x Log[x]+x^2) Sqrt[x+Log[x]])` or
`Log[1+E^x]^(1/3)/(1+Log[1+E^x])`. Bronstein's 1990 paper, *Integration of Elementary
Functions* (JSC 9, 117–173), extends Trager's rational approach to `K = k(θ)(y)` with θ a
log or exp monomial. Restricted to n-th-root extensions it needs no Puiseux expansions
except explicit ones at the special places (§"Global approach", Prop 2.15, `S_log2`/`S_exp2`).
Trager's thesis, Appendix A (pp.73–80), gives the same reductions in elementary form for a
simple radical `y^n = P(θ)`.

**Goal.**
- Implement Bronstein's algorithm in Mathilda's own language under `src/internal/bronstein/`.
  Algebraic extensions are limited to one simple radical. It is exposed as
  `Integrate[f, x, Method -> "Bronstein"]` / `Integrate`Bronstein`.
- Put both Bronstein **and Trager** into the Automatic cascade (user decision, 2026-11-11).

**Scope (assumed; the scope question went unanswered, so this follows the recommendation).**
1. **Shape A, "radical on top"** (Phases 1–8): `K = k(θ)(y)`, `k = Q(x)(t_1..t_r)` a
   transcendental Log/Exp tower, θ = `t_{r+1}` the top monomial, `y^n = P ∈ k[θ]` with P
   actually depending on θ. This is Bronstein Part 2 together with Trager Appendix A. It
   needs only the transcendental Risch DE over k, which already exists in C.
2. **Shape B, "radical at the bottom"** (Phases 9–11): `K = Q(x)(y)(θ_1..θ_r)`,
   `y^n = g(x)`. This is transcendental Risch over an algebraic base. It needs a new Risch
   DE over `Q(x,y)` (Bronstein Part 3, pp.160–170) with explicit binomial Puiseux series.
3. **Out of scope** (clean decline):
   - nested radicals (Bronstein's `y⁴ − 2θy² + θ² − θ` example);
   - two non-Kummer-splittable radicals;
   - a radical in the middle of the tower with monomials above it that depend on it;
   - Tan/ArcTan kernels (Phase 12 may add a TrigToExp front end);
   - `η'` a Q-combination of logarithmic derivatives in the exponential special-place
     residue (Bronstein §"Linear combinations of logarithms", pp.155–157), deferred.

## Ground truth from exploration (read before coding)

**Papers.**
- Bronstein 1990: the PDF page is the journal page − 116 (p.117 is PDF p.1).
- Trager 1984: the printed page is the PDF page − 1.

Sections used:

| Topic | Reference |
|---|---|
| Normal/special places | [B] Def 1.3–1.4, Lemma 1.5–1.8 pp.121–124. Log case: every squarefree P is normal, and the only special place is θ=∞. Exp case: θ | P is special, so θ=0 and θ=∞ are special |
| Integral basis | [B] p.128. Radical basis `w_i = y^i/d_i` ([T] p.30); diagonal, hence normal at every place, ∞ included (Prop 1.14 iv) |
| Canonical representation, `f⁻` | [B] p.130 |
| Hermite at normal places | [B] pp.132–134, system (S), Lemma 2.1, Prop 2.2. Simple radical: [T] App A §2.1–2.2 pp.76 |
| Polynomial part / special places | [T] App A §2.3 (log, eqs 3–5; `d'≠0` subcase p.78) and §2.4 (exp, eq 6 p.79); [B] "Reduction at special places" pp.150–152 (`S_exp2`), Prop 2.18 |
| Residues at normal places | [B] Def 2.3, Prop 2.4–2.6: `R(z) = res_θ(prim_z(res_y(G − zHD', F)), D)` |
| Resultant criterion (non-elementary certificate) | [B] Prop 2.9: R must be `α·P(z)` with P of constant coefficients. Examples p.138–139 |
| Residues at special places | Log: Def 2.10 + Prop 2.11 (coefficient of θ⁻¹ in the Puiseux expansion at ∞, solved by `(E_0)`). Exp: Def 2.21, Lemma 2.19–2.20, Prop 2.22 |
| Divisors and log part | Log: Prop 2.12–2.13 pp.141–142. Exp: Prop 2.23–2.24 |
| Algebraic part, global approach | [B] Prop 2.15, `S_log2` p.146; `S_exp2` p.152. For an n-th root `M_ij = 0` (i≠j), so the coordinates decouple into Risch DEs |
| Torsion | [B] p.129–130 (good reduction, Prop 1.16–1.17); [T] Ch 6 pp.64–70 |
| Risch DE over an algebraic field (Shape B) | [B] Part 3 pp.160–170: Prop 3.3–3.5 bounds, `(R_2)`, Prop 3.7, Lemma 3.8, Puiseux-based solve |
| Component split | [T] App A §1 p.74: f is integrable iff each `g_i y^i` is; the rational part of `∫g_i y^i` is `v_i y^i` |

**Worked examples (use them as tests, exact answers).**
- [B] p.134: `∫(x+1)/((x Log[x]+x^2) Sqrt[x+Log[x]]) = −2/Sqrt[x+Log[x]]`. Hermite only.
- [B] p.139: `Log[1+E^x]^(1/3)/(1+Log[1+E^x])` is **not elementary** (resultant criterion,
  tower `x, γ=e^x, θ=log(1+γ)`, `y³=θ`).
- [B] p.147 (**corrected 2026-11-12**; the surface form first written here was a mis-transcription that
  does not match the answer): use the paper's θ-form
  `(((3x+1)Log[x] − x³ + x²)Sqrt[x+Log x] − (2x² − x − 1)Log[x] − 2x³ + x² + x)/(x Log[x]² − (x³ − 2x²)Log[x] − x⁴ + x³)`
  `= 2 Sqrt[x+Log x] + 2 Log[x + Sqrt[x+Log x]]`. Log case: residue at ∞, divisor `p₂ − p_∞`.
- [B] p.158: `(3(x+E^x)^(1/3) + (2x²+3x)E^x + 5x²)/(x (x+E^x)^(1/3)) = 3x(x+E^x)^(2/3) + 3 Log[x]`.
  Exp case: special-place reduction via `S_exp2`.
- [B] p.138: the nested example `Log[x]+Sqrt[Log x + Sqrt[Log x]]` must **decline** (nested
  radical).

**Mathilda pieces to reuse.**

`src/internal/trager/` (`BeginPackage["Trager`"]`, private functions):
- Field layer: `fieldQ/fieldNF/fieldGF`, `kc`, `kDivRem`, `kExtGCD`, `kGCD`, `kRowEchelon`
  (`Field.m`).
- `curveBasis` (`Basis.m`); `af*` arithmetic (`Arithmetic.m`, where `afD` is hard-wired to
  `D[·,x]`).
- `hermiteReduce`/`hermiteSolve` (`Hermite.m`, `D[·,x]` hard-wired).
- `componentCurve`/`reducedCurveQ` (`Reduce.m`); `canonicalForm`/`radicalPowers` (`Validate.m`).
- `residueIdeal`/`residueData` (`Ideal.m`, which takes `Ep` as **data**, so it can be reused
  with `Ep = Risch`Derivation[E]`).
- `hnf`/`normalizeAtInfinity` (`Normalize.m`); `principalGenerator`/`principalQ`.
- `torsionOrderSpec`/`torsionScreen`/`goodPrimes` (`TorsionModP.m`).
- `shiftCurve`/`unshift` (`Shift.m`); `realForm`/`presentable` (`LogToArcTan.m`, `Pipeline.m`).
- Failure protocol `tragerFail`/`catchTrager`/`throwNonElementary`/`throwDecline`
  (`Common.m`).
- Algebraic modules (Field/Normalize/Ideal/PrincipalGen) are field-generic through the field
  record `F` and a polynomial-variable argument. Only `fieldQ`/`fieldNF`/`fieldGF` exist,
  and each dispatches to FLINT kernels (`nativeOpts`). **There is no rational-function
  coefficient field Q(x, t…)**, which Shape A needs: the curve is over `k = Q(x,…)` in the
  variable θ.

Risch builtins callable from `.m`. All are Protected and documented, and all take surface
expressions with Log/Exp kernels:
- `Risch`RischDE[f, g, x]` solves `y' + f y = g` over C(x) or the inferred tower
  (`integrate_risch_transcendental.c:745`). **It stays unevaluated BOTH on "no solution" and
  on "out of scope"**, so it cannot by itself back a non-elementary certificate.
- `Risch`SPDE`, `Risch`PolyRischDENoCancel` (base field only).
- `Risch`Derivation[p, {var -> Dvar,…}]`, `Risch`SplitFactor`, `Risch`SplitSquarefreeFactor`,
  `Risch`CanonicalRepresentation`, `Risch`PolyDivide`, `Risch`FieldGCD`,
  `Risch`ExtendedEuclidean`, `Risch`Diophantine`, `Risch`NormalQ`, `Risch`SpecialQ`
  (`risch_canonical.c:387+`).
- `Risch`HermiteReduce` (`risch_hermite.c`).
- `Risch`LogReducible`, `Risch`ExpReducible`, `Risch`RationalSpan`,
  `Risch`LogarithmicDerivativeOfRadical` (structure theorems, `risch_structure.c:461+`).
- `Integrate`RischTranscendental[f, x]`, `Risch`ElementaryIntegralQ[f, x]` (True/False/unevaluated).

**Integrate glue** (`src/calculus/integrate.c`):
- Trager lazy load and builtin at :1457–1530 (`trager_lazy_load`, `integrate_trager_common`,
  `try_trager`). `try_trager` declines on a List result, i.e. the
  `{"not elementary"|"failed", reason}` lists.
- Method enum :1749–1801 (`METHOD_TRAGER`…); `Integrate::method` message :3208; dispatch
  :3507; registration :3617.
- Cascade at :3330–3420, with stage profiling enum `IntegrateProfStage` :2680 (`IP_*`,
  `ip_stage_name`). The order is: … `IP_RISCHTRANS` → `IP_CRCTABLE` → `IP_POLYLOG` →
  `IP_HOLONOMIC` → `IP_BESSELHYPER` → `IP_LOGBYPARTS` → `IP_PMT` (gated
  `!g_integrate_no_special && !has_pseudoelliptic_radical`) → `IP_GOURSAT` → `IP_PMS` (last;
  the only special-function stage) → `IP_ROACH`.
- Non-elementary announcement: `integrate_announce_nonelementary` (used at :1297 for the PMT
  certificate, `pmt_is_nonelementary_certificate` :1170).
- PMT cascade budgets pattern: `pmt_in_cascade`, and `$ParallelMixedTimeBudget` Block'd by
  the C side (see the ParallelMixed.m header :100–110).

**Tests.**
- `tests/trager_test_utils.h`: `tr_init()` loads init.m and the package and puts
  `Trager`Private`` on `$ContextPath`; `tr_eq`, `TR_ANTIDERIV`. Suites
  `tests/test_trager_*.c` are registered explicitly at `tests/CMakeLists.txt:6480+`.
- FriCAS harness: `tools/trager_fricas_stress.py` (nightly ctest `trager_fricas_stress`);
  FriCAS at `/opt/local/bin/fricas`.

**Memories to honour.**
- `.m` package context path: `$ContextPath={"System`"}` + Begin private, else `a_` captures.
- A new Integrate method lives in `.m`, with C only for lazy-load wiring.
- No WL templates in C.
- Cascade ordering (`feedback_integrate_cascade_ordering`): a new cascade stage costs what it
  declines.
- A budget must not stop the cascade.
- Decline-with-fallback is a silent wrong answer.
- PossibleZeroQ is the verifier: no numeric fallback, and a PZQ false negative gets fixed in
  PZQ.
- Version race: check tags right before a bump.
- No reference-system product name in source or commits.

## Design

### Key simplification (both shapes)

[T] App A §1 splits `f = Σ a_i y^i` into components. Each `a_i y^i` is integrated on its own
reduced curve `Y^m = G` with `Y = y^i/s`; reuse the logic of `Trager`Private`componentCurve`,
lifted to `k[θ]`. On that curve the integrand sits in **one coordinate**, `c·Y` with
`c ∈ k(θ)`, `w_1 = Y`, `d_1 = 1`. Then:
- The algebraic part is `b·Y`, and `D(bY) = (Db + s b) Y` with
  `s = (1/m) DG/G` (D the tower derivation).
- So the whole algebraic-part question, `S_log2`/`S_exp2` restricted to the one live
  coordinate, is the **Risch DE `Db + s b = c̃` over k(θ)**.
- Its solution is unique, because the homogeneous solution `1/Y ∉ k(θ)`.
- This replaces Bronstein's Puiseux-based Prop 2.14/2.17 algebraic-part systems entirely.

Hermite/special-place reductions are still run first, because they produce certificates
early and shrink the residue computation.

### Per-component pipeline, Shape A (Phases 2–7)

Input: `c Y`, `Y^m = G(θ)`, G ∈ k[θ] with every θ-irreducible multiplicity < m, plus the
tower record `T`.

1. **Hermite at normal finite places** ([B] (S), [T] App A §2.1–2.2).
   - Split the denominator with `Risch`SplitFactor` into normal × special.
   - For each normal squarefree factor `V^j`, j ≥ 2, solve
     `A ≡ B·U·(V s − (j−1) DV) (mod V)` over k[θ].
   - Invertibility mod V holds for the reasons in the header of trager `Hermite.m`, with
     `'` replaced by D.
2. **Special places.**
   - *Exp*, θ=0 ([B] `S_exp2` p.152; [T] eq. before (6), p.79): to drop `θ^k`, solve the
     Risch DE in **k**, `b₀' + (s₀ − kη') b₀ = c₀` (`s₀` the θ⁰ part).
   - *Exp*, polynomial part / θ=∞ ([T] eq. (6)): top-down degree reduction, one Risch DE in
     k per degree.
   - *Log*, polynomial part ([T] eqs. (3)–(5)): the leading-coefficient equation
     `c_{j+m} = b_{j+1}·w + b_j'`, with `b_{j+1}` constant, is **limited integration in k**
     against the single log θ.
   - *Log*, `d' ≠ 0` subcase (the radicand content `d ∈ k` is non-constant, [T] p.78): the
     coefficient equation `c_{k+m} = b_k' − (d'/(n d)) b_k` is a Risch DE in k.
   - A no-solution answer is a **certificate** (Prop 2.18 / [T]) **only if the Risch DE
     reported a certified no-solution**. Otherwise decline.
3. **Residues at normal places** (Prop 2.6):
   `R(z) = res_θ(N^m G − z^m E'^m, E)` up to the `prim_z` content, with `E' = DE`. This
   generalises trager `componentResiduePolynomial`.
   - Resultant criterion (Prop 2.9): when the monic primitive part of R in z does not have
     constant coefficients (free of x, t_i, θ), the result is a NonElementary certificate.
4. **Residues at special places.**
   - *Log*, θ=∞ (Def 2.10): take `a` = the coefficient of θ⁻¹ in the Puiseux expansion of
     `cY` at each place over ∞. For `Y^m = G` this is explicit:
     `Y = lc(G)^{1/m} θ^{deg G/m} (G/(lc θ^deg))^{1/m}`, a binomial series in `θ^{-1}`;
     there are `gcd(m, deg G)` places with ramification `r = m/gcd`.
   - Then solve `a = v' + c η'/η` (limited integration in k) and set `τ = −r c`.
     No solution ⇒ certificate (Prop 2.11).
   - *Exp*, θ=0 and θ=∞ (Def 2.21): values `v_p(f)` from the explicit Laurent expansions.
     `τ` comes from `v_p(f) − v_{p̄}(f) = cη' + Σ c_i d_i'/d_i`.
   - Decline when η' is a Q-combination of log derivatives (`Risch`LogReducible` /
     `Risch`RationalSpan` decides that).
5. **Q-basis and divisors** (Prop 2.13/2.24).
   - Take a Q-basis `r_1..r_l` of the τ's. Set `D_i = Σ_p q_ip p` over places of `K/k`.
   - Finite places: trager `residueIdeal` over the coefficient field `k(α)` (the new `Fn`
     field type, below).
   - Places over θ=∞ (and θ=0 in the exp case): move them to finite places with the purely
     algebraic shift `θ = a + 1/z` (trager `Shift.m`; divisors do not see the derivation),
     then use the same ideal code.
6. **Torsion by specialization**, a new step. The divisor lives on a curve over the function
   field `k = Q(x,t…)`, where the mod-p Weil bound does not apply directly ([B] p.130 notes
   the problem).
   - Specialise every transcendental of k (x, t_1..t_r, treated as independent
     indeterminates) to random small rationals. The specialization must be good: G's θ-factor
     degrees and multiplicities, genus, distinctness of the residue places, and nonvanishing
     of denominators and leading coefficients are all preserved.
   - On the specialised curve over `Q(α)`, run Trager's `torsionOrderSpec`/`torsionScreen`.
   - Soundness: in characteristic 0 specialization of a good model is injective on torsion,
     so the generic order is either `N_spec` or ∞.
   - Non-torsion at a good specialization ⇒ **NonElementary certificate**.
   - Otherwise test principality of `N_spec·D_i` **generically** over `k(α)[θ]` (trager
     `principalGenerator` with field `Fn`). Not principal ⇒ certificate; principal ⇒ the
     generator `w_i`.
7. **Log part and algebraic part.**
   - Log part: `L = (1/h) Σ r_i log w_i`. Verify the coordinate-1 identity exactly, as trager
     `logSumResidual` does.
   - Residual `c̃ Y = cY − (coordinate 1 of L')`: solve `Db + s b = c̃` over k(θ) by the
     certified Risch DE (tower k(θ) passed as surface kernels).
   - Coordinate-0 residual: it must be `Σ d_j v_j'/v_j` with `v_j ∈ C̄k` (Prop 2.13).
     Integrate it with `Integrate`RischTranscendental` and accept it only if the result is
     logs of k-elements; otherwise decline.
8. **Reassemble.**
   - Substitute θ → surface kernel and Y → the user's radical (trager `componentExpression`,
     `reduceRadicalPowers`).
   - Final `PossibleZeroQ[D[F,x] − f]`. On failure throw an Internal error and decline.
   - Real form via trager `presentable`/`realForm`.

### Front end (`Tower.m`)

- Collect Log/Exp kernels innermost-first and decide reducibility with
  `Risch`LogReducible`/`Risch`ExpReducible`; rewrite reducible kernels.
- Build the derivation rules `{t_i -> Dt_i}`.
- Detect radicals with trager `radicalPowers`/`detectRadical` (the B11 unification of
  `Power[_, 1/2]` and `x^(1/4)`). For a compositum, apply `KummerSplit` first, as trager
  `Pipeline.m:228` does.
- Classify: no radical → hand to `Integrate`RischTranscendental` (return its result
  verified); no kernel → Trager; radicand depends on the top monomial → **Shape A**; radicand
  in Q(x) with kernels above → **Shape B** (Phase 9+; decline until then); otherwise decline.
- Flatten a radicand linear (or Möbius) in x, as `(a x + b)^(1/n)`: substitute
  `x = (u^n − b)/a`, giving a purely transcendental tower in u. Hand to
  RischTranscendental and back-substitute. This is a cheap, large-coverage pre-pass and a
  sound identity.
- θ is reordered to be the top monomial on which the radicand depends. If the radicand
  depends on several monomials, θ is the highest one, and the lower ones belong to k.

### Coefficient field `Fn` (an edit to `src/internal/trager/Field.m`)

- Add `fieldFn[vars, ext]`: rational functions in `vars` (x, t_i) over Q or `Q(α)`.
  - `kc` = Together (with `Extension` for `Q(α)`), `kZeroQ`, `kDivRem` =
    `PolynomialQuotientRemainder` in the polynomial variable with Together'd coefficients,
    `kExtGCD` = `PolynomialExtendedGCD`, linear algebra via RowReduce.
  - No FLINT path: `nativeQ` is False.
- Everything else in Normalize/Ideal/PrincipalGen stays untouched.
- Spike first (Phase 1): run `hnf`, `normalizeAtInfinity`, `principalGenerator` on a genus-0
  curve over Q(x) in θ, and confirm `Fn` is enough. If a module hard-codes Q, generalise that
  module in place (backward compatible; the Trager suites gate it). **Do not fork the trager
  modules.**

### Package layout: `src/internal/bronstein/`

Every file gets a header block (purpose, [B]/[T] section and page references) and a
`::usage` docstring on every function. Function names carry a `br` prefix, so they never
collide with Trager's.

| File | Contents |
|---|---|
| `Bronstein.m` | `LoadModule["trager/Trager.m"]`; `BeginPackage["Bronstein`", {"Mathilda`"}]`; public `BronsteinIntegrate::usage`; `Begin["`Private`"]`; append `"Trager`Private`"` to `$ContextPath` (verify in Phase 1 that short trager names resolve; otherwise use fully qualified names); `LoadModule` siblings in order |
| `Common.m` | Failure protocol. Reuse Trager's `tragerFail` tags `NonElementary`/`Decline`/`Internal`; `brOption[...]` zero-arg config (budgets). No top-level variables (they land in Global`) |
| `Tower.m` | Surface → tower record `<|"x","kernels","rules","theta","kind"("Log"|"Exp"),"eta","lower"|>`; shape classification; linear-radicand flattening |
| `Poly.m` | Polynomial ops in θ over k: content/primitive part in k, squarefree and normal/special split via `Risch`SplitFactor`/`SplitSquarefreeFactor`, the derivation `brD` = `Risch`Derivation` |
| `Curve.m` | Component split over k[θ] (lifting `componentCurve`, including the content `d ∈ k` and the gcd-of-exponents reduction); `brCurve` record `{m, G, d, s}`; regularity / absolute irreducibility ([T] Ch 3 §3, with the `d'≠0` "no constant s with s·d an n-th power" check, [T] p.78) |
| `RDE.m` | `brRischDE[f, g, T]` → `{"Solution", y}` / `{"NoSolution"}` / `{"Unknown"}`, wrapping the certified C entry point below |
| `LimitedIntegrate.m` | `brLimitedIntegrate[a, w, T]`: find a constant λ and `v ∈ k` with `a = v' + λ w` (specialised to one log). It uses `Integrate`RischTranscendental` plus `Risch`LogReducible` normalisation of log arguments; certified "no" only from certified sub-results |
| `Hermite.m` | Normal-place Hermite in coordinate 1 (generalised `hermiteSolve` with D) |
| `Special.m` | Log polynomial-part reduction, exp θ=0 and polynomial reduction, the `d'≠0` subcase |
| `Puiseux.m` | Explicit binomial expansions of `cY` at the places over θ=∞ (and θ=0 for exp); ramification indices; place enumeration as `ω`-orbits |
| `Residues.m` | `R(z)`, the constant-coefficient certificate, finite residues, special-place τ |
| `Divisors.m` | Q-basis of τ, divisor ideals over `fieldFn[...]` (finite places via `residueIdeal`, special places via shift) |
| `Specialize.m` | Good-specialization selection and checks; torsion via Trager's TorsionModP on the specialised curve; generic principality of `N·D` |
| `LogPart.m` | Assembly of `(1/h) Σ r_i log w_i`, exact coordinate-1 verification |
| `AlgebraicPart.m` | `Db + s b = c̃` over k(θ); coordinate-0 residual |
| `Pipeline.m` | `BronsteinIntegrate[f, x]` → antiderivative / `{"not elementary", reason}` / `{"failed", reason}`; component loop; reassembly; final PZQ check; `presentable` |
| `RDEAlgebraic.m` (Phase 10) | Risch DE over `Q(x)(y)`, [B] Part 3 |
| `BaseAlgebraic.m` (Phase 11) | Shape B driver |

`makefile` install already copies `src/internal/**/*.m`; check that the subdirectory is
picked up.

### C changes (glue only)

1. `Risch`RischDECertified[f, g, x]` in `integrate_risch_transcendental.c` returns `y`,
   `"NoSolution"` (only on a path that proves no solution: SPDE `$Failed` / bound
   exhaustion), or `$Failed` (out of scope or unsupported).
   - Audit `rde_solve_tower`/`rde_base` to separate those paths (Phase 1). This is a small
     tri-state wrapper, not new algorithm code.
   - Docstring, Protected, a test in `tests/test_risch_rde_tower.c`.
2. `integrate.c`:
   - Add `METHOD_BRONSTEIN`, `"Bronstein"` in `method_from_string` and in the
     `Integrate::method` string, plus dispatch.
   - Add `bronstein_lazy_load()` (`mathilda_load_module("bronstein/Bronstein.m")`) and
     builtin `Integrate`Bronstein` (Protected, docstring, `tc_async_defer_push`,
     `mth_msg_suppress_push`, cloned from `integrate_trager_common`).
   - Add `try_bronstein(f, x, cascade)`.
   - Integrate docstring method list.
3. **Cascade** (user decision): two new stages, `IP_TRAGER` ("15b Trager") and
   `IP_BRONSTEIN` ("15c Bronstein"), between `IP_LOGBYPARTS` and `IP_PMT`, skipped under
   `g_integrate_no_special`.
   - Gates, cheap and structural:
     - Trager: exactly one radical class after Kummer, no Log/Exp/trig kernels, not
       flattenable by the linear-radical stages already run.
     - Bronstein: ≥ 1 non-flattenable radical and ≥ 1 Log/Exp kernel of x, no trig/foreign
       kernels.
   - Budgets: `$TragerCascadeBudget` / `$BronsteinCascadeBudget`, public zero-arg-safe
     symbols Block'd by C in the cascade, `Infinity` for an explicit Method. Initial values
     are set by measurement (Phase 8). A budget expiry is a decline that lets the cascade
     continue.
   - **A certified non-elementary verdict** from either stage calls
     `integrate_announce_nonelementary`, as PMT does at :1297, and sets a cascade flag that
     skips the remaining **elementary-only** stages (PMT, Goursat). PMS (special functions)
     and Roach still run, since an elliptic/Erf answer is still wanted.
   - Explicit `Method -> "Trager"/"Bronstein"` keeps today's behaviour: returns
     unevaluated + `Integrate::nonelem` on a certificate.

### Testing policy (user requirement: extensive unit tests for EVERY routine, .m and .c)

- **Every `.m` function** written or modified in this campaign has its own unit tests in
  the suite for its module. That covers every `br*` function in `src/internal/bronstein/`
  and every Trager function generalised or added (e.g. the `fieldFn` arms of `kc`,
  `kDivRem`, `kExtGCD`, `kRowEchelon`). "Own tests" means:
  - ≥ 3 direct calls on hand-checked inputs, covering the typical case, the edge cases
    (degree 0, constant content, m = 2 vs m ≥ 3, log vs exp, empty or zero input) and the
    decline/throw paths, each asserted on its exact failure tag;
  - plus a **property test** where an invariant exists (e.g. `D[alg] + rem == f`, a
    Bezout identity, `R(z)` roots equal the residues at sampled places, a divisor of a
    generator equal to the requested divisor, specialization commuting with arithmetic),
    run over a seeded random family (≥ 20 instances).
- **Every C routine** added or changed has a direct test:
  - `Risch`RischDECertified`: each of the three outcomes, plus agreement with
    `Risch`RischDE` on a corpus.
  - `bronstein_lazy_load`, `integrate_bronstein_common`, `try_bronstein`: decline rules,
    message routing, `Quiet`/`Check`.
  - The cascade gates are exposed for testing as a Protected internal builtin
    `Integrate`CascadeGateQ["Trager"|"Bronstein", f, x]`, so each gate is unit-tested
    directly on ≥ 30 accept/reject integrands, not only through the cascade.
  - The budget Block and the nonelem skip flag.
- **Coverage gate.** `tools/check_bronstein_test_coverage.py`, run by `make
  check-bronstein-coverage` and also as a push-tier ctest:
  - it parses every `name::usage` in `src/internal/bronstein/*.m` (and a listed set of
    trager names touched by this work) and every new C builtin name;
  - it fails when a name is not called in some `tests/test_bronstein_*.c` /
    `tests/test_trager_*.c` / `tests/test_risch_*.c`;
  - assert-empty, with an `EXEMPT` list (one-line reason each) only for trivial accessors.
- A routine is not done until its tests are in, green and covered by the gate. Each phase's
  checkbox below includes its routines' tests.

### Tests (an extensive suite per module, all on the push tier)

- `tests/bronstein_test_utils.h`, cloned from `trager_test_utils.h` (`br_init` loads the
  package, puts `Bronstein`Private`` on `$ContextPath`; hard asserts; `BR_ANTIDERIV` via
  PossibleZeroQ).
- Suites, each registered explicitly in `tests/CMakeLists.txt` next to the trager block:

| Suite | Coverage |
|---|---|
| `test_bronstein_tower.c` | kernel collection, reducibility rewrites (`Log[x^2]`, `E^(2x)` vs `E^x`), shape classification of 30+ integrands, linear-radicand flattening identity |
| `test_bronstein_field_fn.c` | `fieldFn` ops; HNF / normalize-at-∞ / principal generator over Q(x) in θ (property: same module, Bezout transform certified) |
| `test_bronstein_curve.c` | component split over k[θ], content and `d'≠0` detection, basis `s`, irreducibility |
| `test_bronstein_rde.c` | tri-state wrapper: solutions, certified no-solutions, `Unknown` on out-of-scope |
| `test_bronstein_hermite_special.c` | [B] p.134 exactly; `D[alg] + remainder == f`; exp θ=0 and polynomial reductions ([B] p.158 system `(S_exp2)`, solution `(0,0,3x)`); log polynomial part; Prop 2.18 certificate |
| `test_bronstein_residues.c` | `R(z)` of [B] p.139 (`−z³ − (1+e^x)³/e^{3x}` → certificate), p.147 (`P(x) z³ (z−2)`), p.158 (`P(x) z³`); Puiseux at ∞ (log) with τ_∞ = −2 for p.147; exp special τ |
| `test_bronstein_divisors_torsion.c` | divisor `p₂ − p_∞` of p.147 principal with generator `x + y`; specialization goodness checks and rejections; a non-torsion example certified; candidate-order verification |
| `test_bronstein_integrate.c` | End to end through `Integrate[…, Method -> "Bronstein"]`: the four paper examples; families `E^x Sqrt[1+E^x]`, `E^x/Sqrt[1+E^(2x)]`, `Sqrt[1+E^x]`, `1/(x Sqrt[Log x])`, `Log[x]/(x Sqrt[1+Log[x]])`, `(x+E^x)^(1/3)` variants. Certificates: `Sqrt[Log[x]]`, `1/Sqrt[Log[x]]`, `Sqrt[E^x+x]`-type. Declines: nested radical, two radicals, Tan kernel. Silent unevaluated plus `Integrate::nonelem` capture; `Quiet`/`Check` behaviour; definite pass-through |
| `test_integrate_cascade_trager_bronstein.c` | Automatic cascade now closes Trager-only cases (e.g. `1/(x Sqrt[1-x^3])`, `(x^4+1)^(-1/4)`) and Bronstein cases. The nonelem certificate skips PMT/Goursat but not PMS. Budget expiry continues the cascade |

**FriCAS stress** (nightly):
- `tools/bronstein_fricas_stress.py`, modelled on `tools/trager_fricas_stress.py`.
- Corpus `tests/data/bronstein_stress_corpus.m`: ~250 integrands. Hand families over
  `θ ∈ {Log x, Log(1+x), E^x, E^(x²)}` with radicands linear/quadratic in θ, n = 2..4, plus
  a seeded random generator `R(x,θ)·y^k`.
- Classes AGREE-ELEM, AGREE-NONELEM, MATHILDA-ONLY, FRICAS-ONLY, DISAGREE (hard fail),
  WRONG (hard fail), TIMEOUT.
- A `BASELINE` ratchet on FRICAS-ONLY; ctest `bronstein_fricas_stress` (nightly by name).

### Non-trivial integral generator and benchmark (user requirement)

**Goal.** Machine-generate integrals that Bronstein's (or Trager's) algorithm computes and
that are **non-trivial**. An integral is non-trivial if at least one of these holds; record
which:
- **(N1)** No obvious substitution or by-parts closes it.
- **(N2)** The antiderivative needs algebraic numbers absent from the integrand: its
  constant field is a proper extension of the integrand's.
- **(N3)** FriCAS cannot compute it (it fails, returns unevaluated, or times out).

**Construction: by differentiation, so every item ships with a verified reference
antiderivative.** The generator is `tools/integral_generator/generate.m`, run by
`./Mathilda -file` (no wolframscript), seeded and deterministic.

1. Pick a shape: Trager (`y^n = g(x)`); Bronstein Shape A (`y^n = P(θ)`,
   `θ ∈ {Log[a(x)], E^(b(x))}`, optionally over a lower monomial); Shape B later. Pick
   n ∈ {2,3,4,6} and small random polynomials with the radicand m-th-power-free. Keep the
   genus mix deliberate, with genus 0 and genus ≥ 1 both present.
2. Build `F = v + Σ_α Σ_j c_j(α) Log[u_j(α)]`:
   - **Algebraic part:** `v = b(θ)·y^i` with random `b ∈ k(θ)`.
   - **Log part (N2 by design):** take an irreducible `q(z) ∈ Q[z]` of degree 2–4 and,
     for its roots α, logands `u(α) ∈ Q(α)(x,θ)[y]`. Then
     `F_log = RootSum[q, α ↦ α Log[u(α)]]`; its derivative is a trace, rational over Q, so
     the integrand carries no α while the answer needs Q(α). Variants: conjugate pairs
     giving ArcTan; logands `p + q·y` from polynomial **Pell / norm equations**
     `p² − G q² = c·(monomial)` over `k[θ]`, which give genus ≥ 1 torsion divisors (the
     pseudo-elliptic class), searched with the Trager torsion machinery; logands whose
     divisor has torsion order 2–6.
3. `f = D[F, x]`, then **disguise it**: Together, reduce the powers of y modulo `y^n`,
   expand the numerator and denominator, and rationalise the denominator into the
   `(A + B y)/(C + D y)` surface form, so the structure of F is not visible. Reject the item
   if f's LeafCount exceeds a cap, so the integrands stay human-sized.
4. **Filter.**
   - **(N1):** run every cheap cascade stage up to and including `LogByParts` (everything
     before the Trager/Bronstein stages, through an `Integrate`StageOnly[stage, f, x]`
     internal hook or the explicit `Method ->` of each). If any closes it, it is trivial
     for N1.
     - Also try the substitution heuristics directly: `u = θ`, `u = y`, `u = radicand`
       (DerivativeDivides), and one by-parts split with `u = Log`-factor.
   - **(N2):** compare the constant fields: the algebraic numbers in the minimal
     RootSum/Log form of F against those in f (`ToNumberField` / free `Root`/radical
     constants).
   - **(N3):** FriCAS pipe (`fricas -nosman`, the `tools/trager_fricas_stress.py`
     pattern) with a timeout; record "fails / unevaluated / timeout / closes".
   - Keep an item if (N1 ∨ N2 ∨ N3), **and** `Method -> "Bronstein"`/`"Trager"` closes
     it, **and** the result passes `PossibleZeroQ[D[F_result, x] − f]`.
   - Items Mathilda does not yet close are kept in a separate `pending` list. They are
     targets, not failures.
5. **Optional certified class:** also emit items Bronstein/Trager **prove non-elementary**
   (perturb a generated f by a holomorphic differential or a non-constant residue), tagged
   NONELEM. They are cross-checked against FriCAS; a disagreement is a hard failure.

**Outputs.**
- Frozen corpus `tests/data/generated_integrals.m`: records
  `{id, shape, genus, n, f, Fref, tags -> {N1,N2,N3}, fricas -> status}`, regenerated only
  deliberately (`make gen-integrals SEED=…`).
- A generator unit suite `test_integral_generator.m`/`.c`: determinism under seed; every
  record's `D[Fref] == f`; disguise is identity-preserving; each filter verified on
  hand-made trivial and non-trivial items.

**Benchmark.** `benchmarks/256-generated-algebraic-integrals/`:
- `generated_integrals.m`: Mathilda, Automatic and the explicit methods, timed, each
  answer PZQ-checked.
- `generated_integrals.input`: FriCAS, picked up automatically by `run_all.py` (it already
  supports `.input` halves).
- `generated_integrals.py`: the sympy baseline.
- `README.md`: the generation method, the N1/N2/N3 definitions, and per-tag counts.
- Rows are labelled by corpus id and tag. `make bench-gap` reports Mathilda vs FriCAS vs
  sympy: closes, time, and N3 items closed only by Mathilda.
- A nightly ctest `generated_integrals_corpus` asserts zero WRONG over the frozen corpus,
  plus a ratcheting `BASELINE` of closed counts per tag.

## Phases (continuous execution; tests gate each phase; commit and bump per substantive phase)

- [x] **0. Bookkeeping.** Copy this plan to `src/internal/bronstein/BRONSTEIN_PLAN.md`. Add
  a `tasks/todo.md` section. Read `tasks/lessons.md` and the memories named above.
- [x] **1. Spikes and substrate.**
  - (a) `fieldFn` in trager `Field.m` plus the HNF / principality spike over Q(x).
  - (b) `$ContextPath` bridging from `Bronstein`Private`` to `Trager`Private``.
  - (c) Audit `Risch`RischDE` paths and add `Risch`RischDECertified`.
  - (d) Confirm `Risch`SplitFactor`/`Derivation` on tower expressions with θ as a symbol.
  - Suites `field_fn`, `rde`. Commit, v+0.0001.
- [x] **2. Tower and Curve.** `Tower.m`, `Poly.m`, `Curve.m`, linear-radicand flattening.
  Suites `tower`, `curve`.
- [x] **3. Hermite and special places.** `Hermite.m`, `Special.m`, `LimitedIntegrate.m`.
  Suite `hermite_special`. [B] p.134 and p.158 close end to end through a temporary driver.
- [x] **4. Residues.** `Puiseux.m`, `Residues.m` (normal, log-∞, exp-0/∞). Suite `residues`.
  The p.139 certificate.
- [x] **5. Divisors and torsion.** `Divisors.m`, `Specialize.m`. Suite `divisors_torsion`.
- [x] **6. Log and algebraic parts.** `LogPart.m`, `AlgebraicPart.m`. The p.147 example
  closes.
- [x] **7. Pipeline and C method glue.** `Pipeline.m`, `Bronstein.m`; `Method -> "Bronstein"`,
  `Integrate`Bronstein`; suite `integrate`. Docs: `docs/spec/builtins/calculus.md` (Method
  list plus an `Integrate`Bronstein` subsection: algorithm, scope, decline rules, examples),
  the changelog `docs/spec/changelog/2026-11-09.md` (or the current week's), the Integrate
  docstring. Commit, bump, tag.
- [x] **8. Cascade.**
  - Trager and Bronstein stages, gates, budgets, the nonelem skip flag; suite `cascade`.
  - **Measure**: stage profile (`IP_*` timings) over `ctest -R integrate` and the
    integration corpora, before and after. The decline cost per non-matching integrand must
    stay small; set the budgets from the data.
  - `ctest -LE nightly` stays green, apart from expectation updates where a previously
    unevaluated integral now closes (each verified by PZQ).
  - Commit, bump, tag.
- [ ] **9. FriCAS stress** harness and corpus. Triage every WRONG/DISAGREE to root cause; set
  `BASELINE`.
- [ ] **9b. Integral generator and benchmark.**
  - Build `tools/integral_generator/generate.m`, the filters (N1/N2/N3), the FriCAS
    driver, the generator unit suites, the frozen corpus (~300 items: Trager, Shape A log,
    Shape A exp; genus 0 and ≥ 1), `benchmarks/256-generated-algebraic-integrals/`
    (`.m`/`.input`/`.py`/README), the nightly ctest with `BASELINE`, and the `make
    gen-integrals` target.
  - Triage every pending or WRONG item to its root cause.
  - Extend the generator to Shape B after Phase 11.
- [ ] **10. Shape B substrate.** `RDEAlgebraic.m`: Risch DE `z' + f z = Σ c_i g_i` over
  `Q(x)(y)`, `y^n = g(x)`, following [B] Part 3:
  - order bounds at normal places (Prop 3.3), infinite places (Prop 3.5, the log analogue
    for `d/dx`), the integral equation `(R₂)`, Prop 3.7;
  - the linear system from explicit binomial Puiseux expansions at x=∞ and at branch places;
  - Lemma 3.8 constant reduction.
  - Uses Trager's `af*` arithmetic and integral basis. Suite `test_bronstein_rde_algebraic.c`.
- [ ] **11. Shape B driver.** `BaseAlgebraic.m`: transcendental Risch over `k₀ = Q(x,y)`
  (Hermite in θ over k₀, the Rothstein–Trager resultant with k₀-norms, polynomial/special
  parts via `RDEAlgebraic`, base integration via Trager `TragerIntegrateCurve`). Examples:
  `Log[x] Sqrt[x^2+1]`, `E^x/Sqrt[x^2+1]` (certificate), `x E^x/Sqrt[1+x^2]` variants.
  Suites, stress corpus extension, docs, bump.
- [ ] **12. (Optional)** a TrigToExp front end with real form; the
  linear-combination-of-logs exp-residue case ([B] pp.155–157).
- [ ] **13. Close-out.** Review section in `tasks/todo.md`; lessons; valgrind; book index if
  the calculus chapter is touched (`cd book && make pdf`).

## Verification

- `make -j` clean; `make check-c99`, `make check-messages` (the new C glue routes through
  `mth_message`).
- `cd tests/build && cmake .. && make -j && ctest -R "bronstein|trager|risch" -LE nightly`
  all green, then the full `ctest -LE nightly -j4`.
- REPL spot checks:
  - `Integrate[(x+1)/((x Log[x]+x^2) Sqrt[x+Log[x]]), x]` → `−2/Sqrt[x+Log[x]]` (Automatic
    and Method → "Bronstein").
  - The p.147 and p.158 examples → the paper's answers (PZQ-verified).
  - `Integrate[Log[1+E^x]^(1/3)/(1+Log[1+E^x]), x]` → unevaluated plus `Integrate::nonelem`.
  - `Integrate[1/(x Sqrt[1-x^3]), x]` (Automatic) now closes via the Trager stage.
- `ctest -R "bronstein_fricas_stress|trager_fricas_stress|generated_integrals_corpus"`:
  zero WRONG/DISAGREE; report the agreement table and timings.
- `make check-bronstein-coverage`: every routine has tests.
- `python3 benchmarks/run_all.py --only 256`: the report shows per-tag closes for
  Mathilda/FriCAS/sympy.
- Stage-profile table before and after Phase 8: total cascade time on the existing
  integration suites must not regress beyond the agreed budget.
- `valgrind --leak-check=full ./Mathilda -file` on a short script of the examples: no growth
  beyond the startup baseline.

## Progress log

(append one dated entry per session: what was done, test status, the next step, open questions)

### 2026-11-12 — Phase 0 + 1 (session 1)

Done:
- **(a) `fieldFn`** in `trager/Field.m`. Spikes over Q(x) pass: the genus-0
  generator is a k-multiple of u1/u2, genus-1 `P − Q` is non-principal, and
  Q(√2)(x) works. Trager's generic modules needed only:
  - `nativeQ[F]` at every FLINT call site;
  - `afPolynomialQ` via `fieldScalarQ`;
  - `idealInverse`/`idealReduce` arms for `Fn` (`commonDenFactorFn`).
- **(b) Context bridge.** `Bronstein.m` appends `"Trager`Private`"` to
  `$ContextPath` inside `Bronstein`Private``, and short Trager names resolve
  there. Only `br*` names are created in `Bronstein`Private``. Beware: a test
  script that calls a Trager name without that context creates a `Global`` symbol.
- **(c) `Risch`RischDECertified` + `Risch`RischDECertifiedReason`.** This is a
  certification scope (`rde_cert_begin`/`end`/`mark` in
  `integrate_risch_rde.h`) with a mark on every non-authoritative NULL. Findings:
  1. A **real `Risch`RischDE` bug**: the polynomial loops did not canonicalise
     `c`, giving a false "no solution" (fixed with `rde_canon`).
  2. `rde_tower` has **no weak normalisation**, so a certification-only check
     was added.
  3. The tower degree bounds are exact only outside the cancellation cases;
     those are marked.

  `RDE.m` (`brRischDE`) wraps it all as {"Solution",y} / {"NoSolution"} /
  {"Unknown",why}.
- **(d)** `Risch`Derivation`/`SplitFactor`/`SplitSquarefreeFactor`/`CanonicalRepresentation`/`NormalQ`/`SpecialQ`
  work on θ as a plain symbol, including a 2-level tower `{x->1, t->t, th->t/(1+t)}`.
- Suites: `bronstein_field_fn_tests` (100 assertions) and `bronstein_rde_tests` (49).
  `tests/bronstein_test_utils.h` has `BR_EQ/BR_TRUE/BR_THROWS/BR_ANTIDERIV`;
  `BR_KEEP_GOING=1` reports all mismatches in one run.

Notes for the next session:
- Printed strings carry quotes in `BR_EQ` expectations (`"\"Fn\""`); builtin
  docstrings are checked with `symtab_get_docstring`, not `::usage`.
- Certified "NoSolution" is still conservative. Many tower equations come back
  `$Failed` ("RdeBoundDegreePrim: cancellation case", "tower: f not weakly
  normalized"). If Phase 3/6 needs more certificates:
  - weak-normalise `f` in `brRischDE` (in `.m`) before the call;
  - implement the limited-integration bound (`LimitedIntegrate.m`).
- Next: Phase 2 (`Tower.m`, `Poly.m`, `Curve.m`).

### 2026-11-12 — Phase 2 (session 1)

Done:
- **`Tower.m`** (`brTower`): kernels → symbols `brT<i>` innermost-first.
  - Exp relations come from `Risch`ExpReducible`. Integer relations are
    rewritten (an identity); a fractional one re-bases the exp monomial
    (`brRebaseExp`, `E^b = (E^(b/q))^q`).
  - A reducible log declines, because it is not an identity on every branch.
  - The radical is found by `brDetectRadical`. The shape is one of Rational /
    Transcendental / Algebraic / A / B; for A, θ is moved to the top, and a
    monomial above θ that depends on it declines.
  - `brFlattenLinear` handles a Möbius radicand in x.
- **`Poly.m`**: content in k, `brSplit`/`brSplitSquarefree`/`brNormalQ`/`brSpecialQ`
  (θ-free counts as special: `Risch`SpecialQ[1]` is False),
  `brSpecialPlaces`.
- **`Curve.m`**: `brCanonicalForm` over k(θ) (Trager's power-basis inverse),
  `brComponentCurve` (Trager's `componentCurve` with θ as the curve variable,
  plus the two constant-field-extension declines), `brCurve`
  (`s = (1/m) DG/G`, content, Trager basis), `brReducedCurveQ`.
- Suites: `bronstein_tower_tests` (107 assertions), `bronstein_curve_tests` (27).
- Pitfall hit again: `Return` inside `With` inside `Module` only leaves the
  `With`. Use `Which`/`If` values instead.
- Deferred: the Kummer split for a compositum declines for now; plan it in
  Phase 12.

### 2026-11-12 — Phase 3 (session 1) and a design revision

**Design revision: no `Special.m`.** Re-reading [B] pp.140–146 changed two
things.
- The special-place residue of the log case (Def 2.10) needs only the θ⁻¹
  coefficient of the Puiseux expansion of the *normal* f. Nothing has to be
  reduced at ∞ first.
- For an n-th root the whole algebraic part is the coordinate system `S_log2`
  (Prop 2.15), and its solution is a POLYNOMIAL in θ (Prop 2.14).

So the [T] App A special-place reductions are subsumed by `AlgebraicPart.m`:
- **(1)** `Risch`RischDECertified` over the whole tower. It decides the exp case
  (p.158 certified).
- **(2)** When (1) is undecided and θ is a log, `brPolyRDELog`. The C log case is
  always "RdeBoundDegreePrim: cancellation case", because `s = DG/(mG)` has
  `deg b = deg a − 1`. `brPolyRDELog` is the top-down coefficient solve, with:
  - N = ⌊max(deg c + 1, 1 − deg G/m)⌋;
  - one Risch DE in k per coefficient (β = lcG'/(m lcG));
  - when lcG = const·u^m, a homogeneous solution h = 1/u, so each coefficient is
    a parametric integration in k with a free constant, and the lower
    equations become a linear system for the constants.

**`LimitedIntegrate.m`** (`brIntegrateInK`, `brSplitLogs`, `brLogBasisReduce`,
`brParamIntegrate`, `brLimitedIntegrate`):
- each piece is integrated by `Integrate`RischTranscendental`;
- new logs are reduced to a k-independent basis by `Risch`LogReducible`;
- the constants then solve a linear system.

A "no" is certified only from `ElementaryIntegralQ` False, LogReducible False or
an inconsistent system. ArcTan/RootSum answers give Unknown.

`Tower.m` gained `brFromSurface` (C answers back to symbols), `brLowerTower` (the
record of k) and a `"monos"` key.

Results:
- p.134 closes by Hermite alone;
- p.158's algebraic part is `3x`, and a temporary driver closes both end to end
  (PZQ-verified);
- p.147's special-place quantity gives λ = 1, v = x − x².

Suite `bronstein_hermite_special_tests` (76 assertions).

**Harness trap.** A `br_run` string that both creates a tower and mentions
`brT1` is parsed before `Bronstein`Private`brT1` exists, so the parser makes
`Global`brT1`, which shadows it for the rest of the run. Create the towers in
their own `br_run` (the suite asserts `Context[brT1]`).

Next: Phase 4.
- `Residues.m`: R(z) and the Prop 2.9 criterion.
- Puiseux at θ = ∞ for the log case. For a component Y (i ≥ 1), m ∤ deg G gives
  τ = 0; m | deg G with a constant lc(G) gives limited integration. A
  non-constant non-m-th-power lc declines for now.
- Then read [B] pp.148–158 for the exp special places (Def 2.21) before writing
  them.

### 2026-11-12 — Phase 4 (session 1)

- `Puiseux.m`: Laurent coefficients at θ = 0 and ∞ (`brSeriesCoefficients`,
  power-series division, with no `Series` call), binomial series (Miller
  recurrence), and place data at 0 and ∞ (count, ramification, lc/G0).
- **`Special.m` is back, for the EXPONENTIAL case only.** Def 2.21 needs a
  *reduced* f.
  - In one coordinate each step is a Risch DE in k for the extreme Laurent
    coefficient: `c1' + (s(0) − μη')c1 = a` at 0, and
    `c1' + (s(∞) + dη')c1 = a` at ∞.
  - It is valid even at ramified places, with fractional exponents: the
    homogeneous solution is not in k̄, and Lemma 2.16 applies.
  - "NoSolution" certifies (Prop 2.18).
  - p.158 reduces to 0, so its algebraic part `3x` is found here.
- `Residues.m`:
  - **R(z)** uses Trager's branch-free `Bp` and the derivative of the full
    normal denominator. Prop 2.9 gives the certificate, and p.139 is certified.
  - **Log, θ = ∞:** τ = 0 when m ∤ deg G. Otherwise limited integration of the
    θ⁻¹ coefficient, giving τ_ζ = −ζκ^{1/m}λ.
  - **Exp, special places:** values at unramified places, and τ_p = εr(c_p − c_p̄)
    with p̄ the ζ = 1 place above 0. This agrees with the true divisor up to
    div(θ), which is principal. Coordinate 0 absorbs the resulting θ factor of
    the generator.
  - The algebraic constants γ are supported only as κ^{1/m}·u, u ∈ k; otherwise
    the stage declines.
- **p.147 ground truth corrected.** The surface integrand in the plan was
  mis-transcribed; its residue at the y = ±x places was non-constant, which
  looked like a "false certificate". The paper's θ-form is right. The
  y-component has residues ±1, i.e. `log((x+y)/(x−y))`, and the rest of
  `2 log(x+y)` is coordinate 0.
- Pitfall: `FirstPosition[list, pat]` has default level spec `{0, Infinity}` and
  can match the whole list. Use an explicit scan.
- Suite `bronstein_residues_tests` (82 assertions).

Next: Phase 5.
- `Divisors.m`: finite places via `residueIdeal` over `fieldFn`.
- Special places by a shift (log ∞: θ = 1/u; exp 0/∞). Initially support only
  divisors supported at finite normal places, and decline when a special
  residue is nonzero; record it.
- `Specialize.m`: torsion by specialisation.

### 2026-11-12 — Phases 5–7 (session 1), v0.6518

- **`Divisors.m`**:
  - residue field = Trager's `residueField` and `qBasis` (over Q), lifted to
    `fieldFn[{x, lower}, {t, mu, theta}]`;
  - divisor ideals = Trager's `divisorIdeal` with the tower-derivative `Ep`;
  - principality = Trager's `principalGenerator`.
- **Special-place divisors (genus 0).** Shift frame θ = a + 1/u, Ŷ = Y u^k:
  - unramified special places are point ideals (u − u0, Ŷ − w);
  - ramified ones use Trager's `placeIdealAt`;
  - finite residue places are rewritten in the frame (`residueIdeal` with
    `(N̂, Ê)`);
  - the field also contains the roots of `z^m − κ`.

  Genus ≥ 1 with nonzero special residues declines; it would need the special
  places carried through the specialised torsion computation.
- **`Specialize.m`**: torsion order by a good specialisation. The goodness checks
  are deg G, the squarefree profile, Bp degree/squarefree/coprime, denominators,
  and the residue-place degrees. Trager's `torsionOrderSpec` gets a context with
  `N̄ ≡ N·Bp'/(DE) mod Bp`, so its d/dθ frames carry the same places. Then
  generic principality of N·δ.
  - Order 3 over Q(x) is found (`y² = θ³ + x²`).
  - The lifted Nagell–Lutz point is certified.
- **`LogPart.m`**: L = Σ(β/N) log u, projected to weight 1 as L − (1/m)Σ log Norm(u);
  m ≥ 3 with nonzero weight-≥2 coordinates declines.
- **`Pipeline.m`**: `BronsteinIntegrate`, with these hand-offs:
  - no radical → transcendental Risch;
  - no kernel → Trager;
  - Shape B with a Möbius radicand → flattened;
  - otherwise Shape B declines.

  Components are assembled and the final check is `antiderivativeQ`.
- **C**: `METHOD_BRONSTEIN`, `Integrate`Bronstein`, `try_bronstein`.
- **Exp special values with γ = G0^{1/m} ∉ C·k** (`brRadicalValueCheck`). By the
  Galois weight of γ, the η-coefficient is 0, and the condition becomes "∫γw is
  pure logs" (Def 2.21) or "∫γ a1 is purely algebraic" (Def 2.10), decided by
  Trager over Q(x). For a non-empty lower tower it declines.
- **FALSE CERTIFICATE found and fixed.** An unqualified `TragerIntegrateCurve`
  stayed unevaluated because `Trager`` was not on the package path; see
  `tasks/lessons.md` and memory `feedback-certificate-from-positive-evidence`.
  Two other certificate sites (`brExpValueIntegral`, `brResultantCriterion`) now
  validate shapes too.
- Suites: `bronstein_divisors_torsion_tests` (51), `bronstein_integrate_tests` (68,
  including 16 random derivatives with 0 wrong verdicts).

Next: Phase 8 (cascade).
- The patch is prepared in this session: gates `Integrate`CascadeGateQ`, budgets
  `$TragerCascadeBudget`/`$BronsteinCascadeBudget` (default 10 s), and a
  `cascade_nonelem` local flag that skips PMT/Goursat. The suite is
  `tests/test_integrate_cascade_trager_bronstein.c`.
- Then measure the stage profile and run the full ctest.
- Presentation polish: `Log[-E^x]` → x; `Log[x^6]/2` → 3 Log[x].

### 2026-11-12 — Phase 8 (session 1), v0.6519

- The cascade stages "15b Trager" and "15c Bronstein" are in place (see the
  `integrate.c` comment at `try_cascade_decider`):
  - `Integrate`CascadeGateQ` exposes the gates;
  - budgets `$TragerCascadeBudget`/`$BronsteinCascadeBudget` (10 s);
  - a local `cascade_nonelem` flag skips PMT/Goursat;
  - the cascade's held `nonelem` is dropped when PMS answers (existing design).
- `ctest -LE nightly` 647/647.
- **Open:** the before/after stage profile was killed by system memory pressure.
  The `N::meprec` flood came from a parametric DDI integrand in another stage.
  Rerun it on a reduced corpus (no symbolic parameters, one process per
  integrand), then set the budgets from the data.

## Stress campaign and open-gap plan (2026-11-12, after v0.6520)

### What the stress testing found

Tooling: `tools/bronstein_stress/`.
- `gen.m` is a seeded generator of KNOWN-elementary `f = D[F]` across six families
  (`alg`, `logxy`, `asinh`, `genus1`, `algres`, `ratb`). `FAMILY=random` gives
  random `R(x,θ)·Y^k` of unknown verdict.
- `run.m` runs a batch; `stress.py` is the memory-safe driver, one process per
  batch, with timeouts.
- `fricas_check.py` asks FriCAS 1.3.6 about every certificate and decline.

| Run | Cases | Result |
|---|---|---|
| Method→Bronstein, seeds 1–3 | 45 | 41 OK, 3 DECLINE, 1 TIMEOUT |
| Method→Bronstein, seeds 10–39 | 600 | 571 OK, **10 WRONG**, 12 TIMEOUT, 7 DECLINE |
| the 29 non-OK of that run, after v0.6520 fixes | 29 | 15 OK, 2 DECLINE (genus-1 special residue), 12 TIMEOUT |
| random family + FriCAS, seeds 100–107 | 160 | 160 certificates; FriCAS agrees on all 160 (unevaluated or "implementation incomplete") |
| plain Integrate (cascade), seeds 200–207, 60 s | 120 | 109 OK, 0 WRONG, **11 TIMEOUT** (cases Method→Bronstein closes in 0.02–4 s) |

Bugs fixed (v0.6520):
- a wrong answer from an unverified presentation (`Log[2 + 2x]` → `Log[1 + x]`
  inside a radical);
- missing geometry for exponential special places that have value 0;
- ArcTan in a special-place value integral.

Earlier, in v0.6518, a false certificate came from an unresolved package name.

**FriCAS observations.** FriCAS 1.3.6 answers "implementation incomplete (constant
residues)" on many mixed integrands, e.g. `Sqrt[Log[x]]` and `1/Sqrt[Log[x]]`. So it
can neither close nor certify them. These are N3 material for the benchmark.

### Open gaps, by priority

**P0 — soundness hardening** (before anything else):
1. **Verified-form invariant in Trager too.** `TragerIntegrate` also returns
   `presentable[...]`, whose fast path is unverified. Trager's integrands have no
   log inside a radical, so the hazard is latent, but it must be closed. Re-verify
   or fall back, as `brPresentable` does. Add a regression test.
2. **Certificate-site audit.** There are 12 `throwNonElementary` sites. Each must be
   reached only from a validated positive answer (a shape check). Each site gets a
   unit test that feeds a malformed or unevaluated sub-answer and asserts
   Decline/Internal, never NonElementary.
3. **Generator coverage:**
   - constant factors in every kernel argument (`Log[c x + c]`, `E^(c x + d)`);
   - two-level towers (`Log[1 + E^x]`, `E^(Log[x]^2)`-type);
   - a non-constant `lc(G)` and content `d ∈ k` (`x θ + 1`, `x^2 θ^2 + 1`);
   - exponential cube roots with special residues;
   - a **perturbed** family (an elementary f plus a non-elementary piece that keeps
     the residues constant). This exercises the deeper certificates: algebraic
     part, special reduction, torsion. Each such certificate is checked against
     FriCAS where FriCAS decides.
4. **Nightly ctests**:
   - `bronstein_stress`: fixed seeds, assert zero WRONG/FALSE_CERT/CRASH, with a
     ratcheting baseline of closes;
   - `bronstein_fricas_stress`: zero DISAGREE.
5. **Coverage gate** `tools/check_bronstein_test_coverage.py` with
   `make check-bronstein-coverage`. This is required by the testing policy and not
   built yet: every `::usage` name and new builtin must be called from a suite.

**P1 — user-visible quality:**
6. **Performance of m ≥ 3 answers.** This covers all 12 stress timeouts
   (`E^(x²)` cube and fourth roots). The components take about 3 s; the time goes
   to assembling, verifying and presenting huge ζ-laden logs. Plan:
   - (a) shrink generators: remove k-content and normalise coordinates;
   - (b) emit conjugate log families as one `RootSum` (Trager's per-orbit form)
     instead of m explicit ζ-logs;
   - (c) verify per component (the identity in k(θ)(Y) is already exact),
     leaving a lighter final PossibleZeroQ;
   - (d) a presentation budget.

   Acceptance: no stress timeout at 30 s.
7. **Presentation.** All re-verified:
   - `Log[-E^x]` → `x`;
   - `Log[x^6]/2` → `3 Log[x]`;
   - for m = 2, the pair `c Log[u] − (c/2) Log[N(u)]` → `(c/2) Log[u/σu]`;
   - drop constant logs;
   - real ArcTan forms.
8a. **Cascade grind before the decision procedures.** All 11 cascade timeouts are
    integrands Bronstein closes in under 5 s. The stage profile names
    **DerivativeDivides** (stage 12): 89.7 s of a 90 s run, one aborted call,
    before stages 15b/15c are reached. Fix options, cheapest first:
    - (a) gate DerivativeDivides' Eliminate/Solve search off when
      `Integrate\`CascadeGateQ["Bronstein"|"Trager", f, x]` holds. This is the
      pattern already used to keep PMT off pseudo-elliptic shapes;
    - (b) move the gated Trager/Bronstein stages ahead of DerivativeDivides for
      gate-matching integrands only.

    Either must be measured: a reordering can expose latent grind elsewhere, and
    the closed-form shape of integrands that DerivativeDivides closes today must be
    kept. Acceptance: the cascade stress run (seeds 200–207) with no timeout at
    60 s, and `ctest -LE nightly` green.
8. **Cascade budgets.** Rerun the stage profile on a reduced corpus (no symbolic
   parameters, one process per integrand). Set `$TragerCascadeBudget` /
   `$BronsteinCascadeBudget` from the data.

**P2 — coverage inside Shape A** (each a decline today, never a wrong answer):
9. **Special-place residues on genus ≥ 1.** Two stress declines. Carry the special
   places through the specialised torsion computation: Trager's
   `torsionOrderWith[ctx, mk]` accepts an ideal *builder*. Pass one that also
   builds the point and ramified-place ideals on the shifted frame, mod p. Then
   test generic principality on the frame (code exists for genus 0).
10. **Log-like atoms with algebraic coefficients** (ArcTan, RootSum, complex logs)
    in `brLimitedIntegrate`/`brParamIntegrate`, i.e. the log-case Def 2.10 and the
    coefficient integrations. Generalise `brLogBasisReduce` to logs over `k(t)`.
11. **Undecided Risch DE sub-cases in the exponential case** (`RdeSpecialDenomExp`
    / `RdeBoundDegreeExp` parametric-log-derivative marks). Write `brPolyRDEExp`,
    a top-down Laurent-polynomial solve analogous to `brPolyRDELog`. Its leading
    equations never cancel: the homogeneous solution needs θ^(j+g/m) ∈ k̄.
12. **m ≥ 3 log parts with weight-≥2 coordinates.** Not seen in the stress runs so
    far. The general projection `(1/m) Σ ζ^{-k} σ^k L` needs ζ adjoined to the
    residue field.
13. **Reducible logarithms** (`Log[x^2]` beside `Log[x]`). Today they decline.
    Rewrite derivative-equivalently with an explicit constant
    (`Log[x^2] = 2 θ + c`, with c recovered numerically and checked exactly) and let
    the final verification decide.
14. **Compositum of radicals.** Use the Kummer split, as Trager's pipeline does.
15. **Radical γ at special places over a non-empty lower tower.** This needs
    integration of an algebraic function over k, which is Shape B. It follows #16.

**P3 — scope extensions** (the original plan's later phases):
16. **Shape B** (Phases 10–11): the radical over Q(x) below the tower. This also
    unlocks #15.
17. **Integral generator and benchmark 256** (Phase 9b). **Done 2026-11-12, as the
    integration shootout** (`benchmarks/256-integration-shootout/`,
    `tools/integration_shootout/`): 1151 cases in five classes, every applicable
    Mathilda method beside FriCAS, Maxima, sympy and Wolfram, each answer checked by
    its own system. Nightly ctest `integration_shootout_stress` with a ratchet
    baseline. Shape B items join it after Phase 11.
18. **Phase 12**: a TrigToExp front end with real forms; the [B] pp.155–157 case
    where η' is a linear combination of logarithmic derivatives.

**Order of work:** 1–5 → 8a → 8 → 6–7 → 9 → 10 → 11 → 13–14 → 17 → 16 (with 15) → 12 → 18.

### 2026-11-13 — the log part one Galois orbit at a time; AUTO-GAP closed (v0.6534)

- **`brOrbitLogPart`** (LogPart.m) is Trager's per-orbit construction on the
  curve over k(θ). For each irreducible factor q of the residue polynomial it
  works over `Q(γ) = Q[t]/(q)`:
  - **The orbit divisor** is `m Δ(γ) − κ (θ − c)₀`, where κ = deg Δ(γ) and c is
    an ordinary integer. Ordinary means G and E are nonzero at c, and the
    specialization keeps them so (`brGoodSpecializationQ[…, refc]`).
  - **Its order** comes from `brOrbitOrder`: Trager's `torsionOrderSpec` and
    `torsionScreen` on the specialized curve, and 1 in genus 0.
  - **Its generator** is `specIdealX` + `principalGenerator` over k(γ).
  - **The answer** is `RootSum[q, #/(m N) (Log[u(#)] − Log[Norm u(#)]/m) &]`.
- **Why ω is never adjoined.** The σ-conjugates Δ(ω^k γ) lie over the roots of
  `A_γ = gcd(Bp, N^m G − γ^m Ep^m)`, which is defined over k(γ). So Norm(u) is in
  k(γ)(θ).
- **The derivative** is the trace from k(γ) (`brK0Trace`), and the remainder
  `c − [L']₁` is in k(θ).
- **Verification.** `brComponentIdentityQ` adds the traced orbit derivative, and
  the final `antiderivativeQ` always runs on a RootSum answer.
- **When it runs.** `brOrbitFirstQ` tries this first when P has a factor of
  degree ≥ 2 and `Π deg(q)! > Max deg(q)`, a crude bound for the splitting field
  being larger than one orbit's field.
  - `$Failed`, an orbit divisor with no principal multiple, is never a
    certificate. The Q-basis construction decides then, because an individual
    orbit can have infinite order while every Q-basis combination is torsion.
- `brResidueData` is factored out of `brResidueSetup`, and carries no residue
  field.
- **Result.** The four benchmark-257 AUTO-GAP cases took more than 200 s each in
  Bronstein. They now close in 0.3–0.7 s, Bronstein and Automatic alike, with
  PZQ-verified answers.

  | | before | after |
  |---|---|---|
  | Automatic | 996/1000 | 1000/1000 |
  | Bronstein | 409/450 | 419/450 (M 226/250) |
  | AUTO-GAP | 4 | 0 |

  Hard failures stay at 0. cM-1-74 (genus 3, N = 4) also takes the orbit path.
- **Tests.** `test_orbit_log_part`. The nightlies `bronstein_stress`,
  `bronstein_cascade_stress` and `trager_torsion_stress` pass, and the 256 and
  257 quick checks pass (the 257 baseline is ratcheted).

### 2026-11-13 — benchmark 257: compact integrands, large integrals

- **Corpus.** `benchmarks/257-compact-integrals` holds 1000 cases found by search
  (`gen_compact.m`). Each integrand is in compact form, and its verified
  antiderivative has at least twice the integrand's leaf count.
- **Closed, of each method's slice:**

  | method | closed |
  |---|---|
  | Automatic | 996/1000 |
  | Wolfram | 998 |
  | FriCAS | 899 |
  | Maxima | 680 |
  | sympy | 323 |
  | ParallelMixedTower | 850/1000 |
  | Trager | 297/300 |
  | Bronstein | 409/450 (M 216/250, B 193/200) |
  | RischTranscendental | 223/250 |

  Hard failures for every Mathilda method: 0 WRONG, 0 FALSE_CERT, 0 DISAGREE.
- **Fixed: a false TorsionBeyondWeilBound.** `Int 1/(x Log[x] (2+Log[x]^4)^(2/3))`
  (cM-1-74) was the only case no Mathilda method closed.
  - `brSpecializedContext` handed Trager the bare stand-in `Nbar/Bp`. That has a
    pole at θ = ∞.
  - jacFrame's `x = a + 1/t` maps that pole to `t = 0`. There it counted as a
    spurious residue place, and the divisor got nonzero degree.
  - The stand-in is now `(Nbar G mod Bp)/(Bp G)`. It has the same residues at
    the roots of Bp, decays like `θ^(-1-deg G)`, and its other poles are on
    branch points.
  - Regression test: `test_specialized_frame`.
- **Corpus errors caught by the shootout.** 9 generated cases with Erfc or
  HypergeometricPFQ references were labelled elem. The certificates against them
  were correct. The generator now uses a head allowlist, and the affected seeds
  were rerun.
- **ONLY-Mathilda (elementary): 4.**
  - cM-4-306: no other system closes it.
  - cM-1-129, cB-6-507 and cB-6-992: Wolfram returns special functions.
- **AUTO-GAP: 4, an open performance gap.** cM-2-97, cM-2-105, cM-3-20 and
  cM-4-234 time out in Automatic, while PMT closes them in about 0.2 s.
  - The cause is Bronstein's log part in the splitting field of the residues:
    - `brResidueSetup` takes 8.5 s on degree 36;
    - `brTorsionOrder` and `brPrincipalGenerator` take 4–6 s per divisor.
  - The Linearity stage then splits the integrand, and each term pays the 10 s
    Bronstein budget again, so Automatic reaches 30 s before PMT runs.
  - **Proposed fix:** work over `Q(α)`, one residue's field, and get the
    conjugate divisors from the curve automorphism `Y → ωY` rather than adjoin
    every residue. Separately, Linearity should not re-pay a decision procedure's
    budget on terms of an integrand that the procedure already timed out on.

### 2026-11-12 — Shape B in the cascade, benchmark (v0.6529)

- The cascade gate admits Shape B.
- The shootout's class B has the `bgenus` and `bcurve` families.
  - The elementary families close 70/70.
  - Hard failures: 0. The one FALSE_CERT found was fixed at its root, in the C
    field decision's handling of a non-canonical log argument.
- **Remaining Shape B gaps:**
  - **Compositum** (#14). The perturbed families add a second radical, and Trager's
    KummerSplit does not yet reach Bronstein.
  - **A curve-monomial kernel with further monomials.**
  - **Non-elementary class-B integrals with a special-function answer.** Wolfram
    gives Erf or elliptic forms on 11/34 bgenus-perturbed cases.

### 2026-11-12 — Shape B, curve-monomial case and the Risch DE on a curve (v0.6528)

- `RDEAlgebraic.m` implements Part 3 over `Q(x)(Y)` with valid bounds and
  undetermined coefficients, the bounds checked by widening.
- `BaseCurve.m` handles one kernel whose argument contains Y, at any genus.
- **Remaining:**
  - a curve-monomial kernel with further monomials. This needs Part 3 over a
    transcendental k (non-constant x_l), or an RDE over k0(θ_1).
  - the cascade gate;
  - the class-B benchmark extension.

### 2026-11-12 — Shape B, component method (v0.6527)

Shape B is redesigned around the component split. With radical-free kernel
arguments, each component `a_i y^i` stays in `k(θ)Y` under D.
- **Phase 10 shrinks.** Every Risch DE Shape B needs is then a Risch DE over k,
  which the certified C solver handles. The Part 3 curve RDE is needed only in the
  curve-monomial case (a kernel argument containing y).
- **Phase 11 is done for that case** (`BaseAlgebraic.m`, `K0.m`), with the genus-0
  substitution for radical-argument kernels.
- **Remaining:**
  - `RDEAlgebraic.m` (Part 3 over `Q(x)(Y)`) and `BaseCurve.m`, for the
    curve-monomial case at genus ≥ 1;
  - the cascade gate;
  - the class-B benchmark extension.

### 2026-11-12 — integration shootout (v0.6526)

First full run: Mathilda `Automatic` closed 870 of 1151 (Wolfram 908, FriCAS 666,
Maxima 577, sympy 443), with 5 wrong answers and no false certificates. Fixed:
- the 5 wrong answers: the cubic Legendre form in ParallelMixedSpecial had a
  piecewise sign (`CubicData` now orders the roots for a constant sign);
- the one AUTO-GAP (`lccontent-2-3`): Bronstein's optional presentation overran the
  cascade budget and lost the verified answer (`brPresentationTime`);
- a garbage answer (`$Failed + tragerFail[..]`): a `$RecursionLimit` overflow in
  ParallelMixedSpecial left the evaluator degraded for the rest of the cascade
  (contained at each stage now).

Final run: 878 closed, 0 WRONG / FALSE_CERT / DISAGREE / AUTO-GAP. Targets it
leaves (see `REPORT.md`):
- **A, algebraic, 57% vs Wolfram 83%:** torsion-heavy (0/18), genus hyper/super,
  Chebyshev and binomial families. Wolfram's extra closes there are mostly
  hypergeometric, which no Mathilda method produces for algebraic integrands.
- **B, radical at the bottom, 48% vs 72%:** Bronstein declines this shape, so it
  needs Shape B (#16).
- **M random/perturbed:** 0/33 `mrandom` for every system (most are presumably
  non-elementary, unproven).
- **Why ParallelMixedSpecial overflows `$RecursionLimit`** on
  `9/(x (-3 + 2x + Log[1+x^2])^(3/2) + x^3 (..)^(3/2))`: contained, not yet
  explained.

### 2026-11-12 — cascade grind fixed (v0.6521)

Plan item 8a is done. The fixes:
- DerivativeDivides has a 0.2 s budget per candidate in the cascade (user
  direction), with its sub-integral bounded.
- Trager and Bronstein moved ahead of Linearity, DerivativeDivides and
  RischTranscendental: stages "08b"/"08c".
- `g_integrate_depth`, `g_integrate_no_special` and `dd_depth` are registered
  unwind counters. A nested-timeout depth leak was silencing `Integrate::nonelem`
  for the whole session.

Cascade stress (seeds 200–207): 120/120 OK.

Next: the exact per-component verification (the Method→Bronstein m ≥ 3 timeouts
are 98 s spent in the final PossibleZeroQ), then the P0 items.

### 2026-11-12 — exact verification, P0 items 1–2 (v0.6522)

- `brComponentIdentityQ`: exact per-component verification on Y^m = G, replacing
  the global PZQ (97 s → 3.4 s).
- A core `With`/`Module`/`Block` initializer-Throw bug was found through the
  Bronstein certificates and fixed in `src/modular.c`.
- P0 #1 (Trager presentation re-verified) and P0 #2 (certificate-site audit:
  11/12 already read explicit answers, and the constant-system "no" is now
  shape-checked) are done.
- Stress (600): 592 OK, 2 DECLINE (genus-1 special residues, gap #9), 6 SLOWCHECK
  (5–6k-leaf m ≥ 3 answers, gap #6/#7). Cascade 120/120.


### 2026-11-12 — generator content removal (v0.6523, gap #6/#7 part 1)

- `brNormalizeGenerator` (LogPart.m) divides each log generator u by the
  k(θ)-content of its coordinates (lcm of the denominators over the gcd of the
  numerators). The weight-1 term Log[u] − (1/m) Log[Norm u] does not change when u
  is scaled by g ∈ k(θ), because Log[g] − (1/m) Log[g^m] is a constant. So this only
  shrinks the answer, and the exact per-component verification still runs on the
  normalised form.
- Worst m = 4 case: log arguments of 342/375 leaves become 60/75; the answer goes
  from ~6k to 1.8k leaves.
- Stress (600): 598 OK, 2 DECLINE (gap #9), **0 SLOWCHECK**.
- Still open under #6/#7: RootSum per-orbit presentation; `Log[-E^x]` → x.

### 2026-11-12 — P0 #3–#5: generator coverage, nightly ctests, coverage gate (v0.6524)

- **#5 done**: `tools/check_bronstein_test_coverage.py` / `make check-bronstein-coverage`
  / push-tier ctest `bronstein_test_coverage`. It covers 140 routines, with 1 exempt
  (an inert symbol). It found `brRadicalValueCheck` returning from inside `With`
  (a rational γ declined instead of passing); fixed and tested.
- **#4 done**: nightly ctests `bronstein_stress` (600 cases, `--max-open 8`),
  `bronstein_cascade_stress` (Automatic, `--max-open 0`) and `bronstein_fricas_stress`
  (random plus perturbed, zero DISAGREE).
- **#3 done**: four new families (constk, tower2, lccontent, expcube), plus a
  perturbed near-miss half in the random family. On their first run they found:
  - **a false certificate**: the `Risch`RischDECertified` canonical-arithmetic bug,
    with a non-constant θ-leading coefficient (fixed in C);
  - `Integrate`RischTranscendental` declining a single-kernel proper part plus a
    new k-log (fixed: single-kernel field recursion);
  - norm terms left as Log[const·p] and never merged (fixed: `brSplitLogs`,
    `brCollectLogTerms`; expcube went from 61 s and an unverifiable PZQ to 1.3 s).
- Stress (600, 10 families): 592 OK, 0 WRONG/FALSE_CERT, 8 DECLINE:
  - 2 genus-1 special residues (#9);
  - 3 `TorsionBeyondWeilBound` (lccontent, new);
  - 2 special values over a radical extension of k (#15);
  - 1 non-constant content over a radical constant field.
- Still open under #6/#7: presentation of conjugate pairs (an ArcTan pair summing
  to a constant survives the real form). Next: #8 cascade budgets, then the
  lccontent declines.

## 2026-11-14 — Completion campaign: a full decision procedure for one simple radical extension

(User decisions 2026-11-14: radical anywhere in the tower; constants Q, number fields, Q(i)/trig, symbolic parameters; missing transcendental pieces in C; derive new theory where Bronstein stops; "implementation incomplete" reported outside the scope, by Method and by the Automatic cascade. Branch `bronstein-complete`, worktree `../Mathilda-bronstein`.)

### Context

`src/internal/bronstein/` implements Bronstein 1990 (JSC 9) for one radical `y^n = a`, with the radical
on top of a Log/Exp tower (Shape A) or at the bottom over Q(x) (Shape B). It is not yet a decision
procedure. Three exploration audits (2026-11-14) found:

- **About 43 `throwDecline` sites and about 30 `{"Unknown"}` paths.** On those paths the integrand is
  inside the domain, but the code gives up. With `Method -> "Bronstein"` a give-up is silent: the
  result is unevaluated and no message is issued. FriCAS says "implementation incomplete" in the same
  situation.
- **The transcendental substrate underneath is incomplete in towers.** The C Risch DE
  (`src/calculus/integrate_risch_rde.c`) is missing:
  - a weak normalizer above the base field;
  - ParametricLogarithmicDerivative;
  - the cancellation branches (b = Dz/z);
  - the parametric Risch DE and limited integration.

  Its 21 `rde_cert_mark` sites return `$Failed`. `Integrate`RischTranscendental` is a chain of cases,
  not a decision procedure.
- **Three possible soundness holes (from reading the code, none reproduced yet):**
  - `rt_decide_field` opens no certification scope, so an uncertified `rde_tower` NULL reaches
    `rt_dec_nonelem()` (`risch_field_integrate.c:1526`). `ElementaryIntegralQ` then answers False
    without a proof.
  - `Risch`LogReducible`/`ExpReducible` return False on failure (decode error, `SolveAlways` giving
    up; `risch_structure.c:113,279`), and the `.m` code reads that False as a proof.
  - `brIntegrateInKLogLike` (`Residues.m:161`) drops Log atoms without reducing them by
    `LogReducible`. That can turn a reducible log into a false NonElementary.

**Goal (user decisions, 2026-11-14):**
- One simple radical `y^n = a`, `a ∈ k_j`, may sit **anywhere** in an elementary Log/Exp tower.
- Constant field: Q, number fields, Q(i) (trig and inverse trig through TrigToExp), and **symbolic
  parameters** (generic answers).
- For every such integrand the procedure returns either a verified antiderivative or a certified
  non-elementary verdict.
- The missing transcendental pieces are completed **in C** (book Ch. 6–7).
- Wherever Bronstein's work stops short, **derive the missing theory**, write it up with proofs, and
  implement it.
- Outside the scope (nested radicals, a compositum, general algebraic y), both `Method -> "Bronstein"`
  and the Automatic cascade report **"implementation incomplete"**.

### Definition of done

An integrand f is **in scope** when it lies in `K = Q(c…)(params)(x)(t_1..t_j)(y)(t_{j+1}..t_r)`:
- each t_i is a Log or Exp monomial;
- `y^n = a ∈ Q(…)(x)(t_1..t_j)`;
- the constants c… are algebraic.

For every in-scope f, `BronsteinIntegrate` ends in one of these:

| Outcome | Meaning |
|---|---|
| antiderivative | PZQ-verified |
| `NonElementary` | every sub-decision certified |
| `Resource` | budget or time expiry; cascade only |
| `Internal` | an invariant broke, which is a bug |

**`Decline` disappears for in-scope input.** A completeness gate enforces this (Phase 1).

### Failure taxonomy and "implementation incomplete" (Phase 1, built first because it drives the ratchet)

- **New classes** in `trager/Common.m`, next to the existing ones:
  - `throwIncomplete[reason]`: input outside the scope (nested radicals, a compositum, a general
    algebraic y, non-elementary input heads). `failToList` maps it to
    `{"implementation incomplete", reason}`.
  - `throwUnimplemented[site, reason]`: a temporary class for in-scope gaps, one id per site.
- **The `throwDecline` sites are reclassified.** Every one becomes Incomplete, Unimplemented,
  Resource (`Specialize.m:71` becomes an unbounded growing-height loop, plus `throwInternal` if a
  condition fails generically) or Internal (e.g. `LimitedIntegrate.m:118`, `RDEAlgebraic.m:157`).
- **C side** (`src/calculus/integrate.c`):
  - `try_bronstein` / `try_trager`, on an incomplete or unimplemented list, call
    `mth_message("Integrate", "incomplete", "Implementation incomplete (`1`).")`.
  - Automatic cascade: the deciders record the reason. If the cascade ends unevaluated and a decider
    hit Incomplete or Unimplemented, it emits `Integrate::incomplete` once. A Resource outcome stays
    silent.
  - Everything routes through `mth_message`, so `Quiet` and `Check` work (`make check-messages`).
  - Trager gets the same split, so the two methods stay consistent.
- **Completeness gate.** `tools/check_bronstein_completeness.py` (`make check-bronstein-completeness`,
  push-tier ctest) lists the `throwUnimplemented` ids against a `BASELINE`. It is a ratchet: each later
  phase deletes ids, and the campaign ends when `BASELINE` is empty and the class itself is deleted.

### Phase 0: soundness first

For each of the three suspected holes:
1. Write a reproducer test (e.g. a reducible `Log[x(1+x)]` beside `Log[x]` and `Log[1+x]`).
2. Fix the root cause.
3. Then add a unit test that feeds the malformed sub-answer and asserts that no certificate comes out.

The fixes:
- **`rt_decide_field`** runs inside `rde_cert_begin/end`. An uncertified NULL becomes UNKNOWN, not
  nonelem.
- **`LogReducible`/`ExpReducible`** become tri-state: a coefficient list, `False` only with a proof,
  or `$Failed`. `SolveAlways` is replaced by exact linear algebra over the constants: extract the
  coefficients in the tower's monomial basis and run the structure theorem's
  `Σ r_i Dθ_i = Du/u` as a constant-coefficient system. All `.m` callers are updated.
- **`brIntegrateInKLogLike`** reduces every Log atom by `brLogBasisReduce` before it takes the
  k-part.

### Phase 2: complete the transcendental substrate in C (Bronstein, *Symbolic Integration I*, Ch. 5–7, on towers)

All of this goes in `integrate_risch_rde.c`, `risch_field_integrate.c` and `risch_structure.c`, each
step behind a certified tri-state:
1. **WeakNormalizer over k(t)** (§6.1). It needs the resultant's positive-integer roots over a tower
   coefficient field. Plug it into `rde_tower`, replacing the `rc_weakly_normalized` check-only mark.
2. **ParametricLogarithmicDerivative** (§7.3), built on the Phase 0 structure-theorem linear algebra.
   It closes the marks at `rde.c:808` and `:865`.
3. **Cancellation cases** (§6.6):
   - PolyRischDECancelPrim and PolyRischDECancelExp, with the `b = Dz/z` branch;
   - RdeBoundDegreePrim's limited-integration bound (§6.3). It closes `:887` and `:1114`, and stops
     marking a proven lower-field "no".
4. **Parametric Risch DE** (Ch. 7): ParamRdeNormalDenominator, ParamRdeSpecialDenominator,
   ParamRdeBoundDegree, ParSPDE, ParamPolyRischDENoCancel/Cancel, constant linear constraints.
   **LimitedIntegrate** (§7.2) is built on it and reachable from the RDE.
5. **`rt_field_integrate` completeness:**
   - limited integration with m > 1 new logs (replacing `rt_limited_field_integrate`);
   - the mixed-resultant declines (`:1015`).

   After this, `Integrate`RischTranscendental` decides every Log/Exp tower.
6. **Constant fields in C.** Number-field constants, and parameters treated as constant monomials
   (D = 0). **Spike first**: if the FLINT-backed tower arithmetic cannot carry them, parameters and
   algebraic constants become extra polynomial variables with zero derivative. Record the decision in
   the plan.

New Protected, documented builtins:
- `Risch`ParametricLogarithmicDerivative`
- `Risch`ParamRischDE`
- `Risch`LimitedIntegrate`

Each one gets direct tests (each outcome, plus agreement on a corpus with the existing solver), a
spec entry and a changelog note.

### Phase 3: finish Shape A in `.m`

- **Replace `brParamIntegrate` / `brLimitedIntegrate`** with `Risch`LimitedIntegrate`, which treats
  the combination as a whole. That removes the per-σ give-up at `:85` and gap #10, because logs with
  algebraic coefficients go through the constant-field extension.
- **Simplify the algebraic part.** `AlgebraicPart.m` and `Special.m` use the now-complete
  `Risch`RischDECertified`. Keep `brPolyRDELog` only if a cross-check shows it is still needed;
  otherwise delete it.
- **#12, m ≥ 3 with weight-≥2 coordinates.** Use the projection `(1/m) Σ ζ^{-k} σ^k L` with
  `Cyclotomic[m]` adjoined to the residue field (`residueField`, `afScale`, `afNorm`, `brK0Trace`),
  in `LogPart.m:66,133,150`.
- **#9, genus ≥ 1 special places.**
  - Wire Trager's unused `torsionOrderWith[ctx, mk]` (`TorsionModP.m:135`). It takes a mod-p builder
    of `brSpecialPlaceIdeals`/`residueIdeal` on the specialised `Bu` frame.
  - Add the special-point checks to `goodPrime` and `brGoodSpecializationQ`.
  - Then reuse the genus-0 generator code (`LogPart.m:200`).
  - If the linear `principalQ` search is slow, swap in baby-step giant-step.
- **`LogPart.m:171`.** The τ-uniform fibre is the k-rational ideal `(u − pt)`; skip the
  `z^m − κ` factor. Test it before relying on it.
- **`Divisors.m:108`, d = gcd(e, m) places above one special point.** Generalise `placeIdealAt` and
  emit one τ per place.
- **[B] pp.155–157, η' in the Q-span of logarithmic derivatives.** Detect it with the tri-state
  `LogReducible` and implement Bronstein's construction.
- **Front end:**
  - reducible logs (#13), rewritten with explicit constants;
  - `E^(r Log a)` becomes a radical;
  - `ExpReducible` failures are robust;
  - the Kummer-free single-radical check marks a compositum as Incomplete.
- **`Curve.m:60,62` and `brRadicalValueCheck` with a lower tower** go to the Phase 5 machinery
  (they are Shape-B-over-tower components).

### Phase 4: constant fields

1. **Number fields.** Thread the constant field `Q(α)` through `fieldFn`, the tower, the curve, the
   residue field and the torsion code (Trager's `fieldNF` already exists). This removes the
   `Tower.m:53/170` declines.
2. **Q(i) and trig.** A TrigToExp front end:
   - Sin…Csc, Tan and the hyperbolic functions become Exp;
   - ArcTan and friends become Log over Q(i);
   - ArcSin and ArcSinh become Log plus a radical, which counts as *the* radical.

   Then a real form of the answer (Trager's `realForm`/`presentable`, re-verified). The
   `brUnsupportedHeads` list shrinks to genuinely non-elementary heads, which are Incomplete.
3. **Symbolic parameters.** Parameters are transcendental constants: `fieldFn` variables with
   D = 0. Every verdict is exact over the constant field Q(a...).
   - An antiderivative is valid outside a proper Zariski-closed set of parameter values.
   - A "not elementary" verdict holds outside a countable exceptional set, which is not Zariski-closed
     in general. This wording was corrected 2026-11-15: a divisor of infinite order can be torsion at
     infinitely many specialisations.
   - The docs and docstrings say so. Specialisation for torsion also specialises the parameters. The
     theory note (E4) proves this is sound. The detailed plan is "Phase 4.4: plan" below.

### Phase 4.5: efficient ideal and field arithmetic (added 2026-11-15, after batch E)

**Why.** Batch E profiled the remaining timeouts. They all land in the same
layer: arithmetic on fractional ideals of the curve's integral basis, and on
the residue fields under them. None lands in the algorithms above that layer.

| Gap | Where the time goes |
|---|---|
| G-perf-2 | `idealTimes` of the E3 special divisor: 56 s for one product |
| G-perf-3 (`Tan[x]^(1/4)`) | `brSpecialDivisorIdeal`: 154 s in total, 10–25 s per divisor |
| G-perf-4 | `kNorm` in `logDerivativeNF`, a resultant with radical coefficients: 9 s per call |

The fast path (`nativeIdeal`, `FLINT`PolynomialHermiteForm`) covers only Q,
GF(p) and NF. `nativeQ[F]` is False for a rational function field `fieldFn`.
So every ideal over `Fn`, the residue fields over k(θ) of the E3 special
places, runs the generic `.m` route: `hnfModDet` over symbolic coefficients.

Phase 4.4 (symbolic parameters as transcendental constants) makes **every**
field an `Fn`. So this phase comes **before 4.4**: without it, 4.4 turns
today's slow cases into the common case.

**Scope.** The operations of `src/internal/trager/Ideal.m` and the field
layer under them, over every field type `fieldQ`, `fieldGF`, `fieldNF` (with
"I", "consts", "rel") and `fieldFn` (with an algebraic extension):
- ideal operations: `idealTimes`, `idealPower`, `idealInverse`,
  `idealReduce`, `hnfModDet`, `twoGenerators`, `idealEqualQ`,
  `residueIdeal`, `divisorIdeal`;
- their consumers: `principalGenerator`, `normalizeAtInfinity`;
- field operations: `kNorm`, `kExtGCD`, `kDivRem`, `rc`, the trace.

**Where the code lives (user, 2026-11-15).** The arithmetic is a reusable
**C library**, not `.m`. Trager and Bronstein are its first clients, not its
owners. The C Risch integrator, Factor/Together over extensions, Solve and
the number-field code can call the same API.
- **A C module tree, `src/poly/ffield/`** (name to be fixed at the spike),
  with a public header and no evaluator calls inside the kernels
  ([native kernels: canonical build, no evaluate()]). Three layers:
  - **fields** (`kf_*`): Q, GF(p), NF = Q(θ), a relative tower K0[Z]/(q)
    over a number field K0 (constants, Q(i)), and a rational function field
    K(t_1..t_r) with an optional algebraic extension (the `fieldFn` of
    Trager). Built on FLINT (`fmpq_poly`, `nmod_poly`, `nf_elem`, `fq_nmod`,
    `fmpz_mpoly_q`), with element add, mul, inv, norm, trace and the
    canonical form;
  - **polynomial matrices over K[x]** (`kpm_*`): Hermite normal form modulo
    a determinant multiple, adjugate, kernel vector, the Popov/normalised
    form at infinity;
  - **fractional ideals of an integral basis** (`afid_*`): the basis with its
    multiplication tables, ideals in Hermite and two-element form, with
    product, power, inverse, reduction, equality, the ideal of a place or
    residue divisor, the principal-generator search and normalisation at
    infinity.
- **The Expr bridge.** Protected builtins in a documented context (working
  name `` FunctionField` ``), each with a docstring, attributes, a page in
  `docs/spec/builtins/` and a changelog entry.
  - The `.m` code (`Ideal.m`, `Field.m`, `Normalize.m`, `PrincipalGen.m`)
    calls them in place of its own arithmetic.
  - The `.m` implementations stay as the reference route during the
    migration: a cross-check on the corpora, then retired.
- **Without FLINT** (`USE_FLINT=0`, the Windows and no-MPFR CI legs), the entry
  points exist and decline, as `flint_trager` does, and the `.m` route remains
  the fallback. The no-FLINT build runs before every push.
- **C tests.**
  - A C unit suite per layer, `tests/test_ffield_*.c`: arithmetic laws, the
    uniqueness of the Hermite normal form, and ideal identities such as
    I·I⁻¹ = O and (IJ)K = I(JK). Each runs over every field type.
  - valgrind and ASan clean.

**Design of the kernels (to be confirmed by a spike, recorded below before
the code).**
1. **Measure first.** A benchmark harness, `tests/bronstein_bench/ideal_ops.m`
   (plus a C micro-benchmark):
   - each operation on the frozen inputs of G-perf-2/3/4, the E3 tests and
     the Trager corpus, timed per field type;
   - a baseline table checked in;
   - a ratchet ctest in the nightly tier (machine-independent ratios, as
     `bench_assoc`).
2. **Two-element representation.**
   - Multiply ideals as `(a, α)·(b, β) = (ab, aβ, bα, αβ)`, then reduce, and
     power them by repeated two-element squaring.
   - This replaces the n²-row Hermite form of the full product. Make it the
     primary form, with Hermite form only for equality and principal-generator
     tests.
3. **Rational-function coefficients.** Decided by the spike:
   - a direct kernel on `fmpz_mpoly_q` coefficients;
   - or evaluation and interpolation: specialise the parameters, run the
     native NF/GF Hermite form, reconstruct by sparse (Ben-Or–Tiwari /
     Zippel) rational interpolation with early termination, and certify in
     characteristic 0.

   A reconstructed Hermite basis is never trusted: it is checked by
   membership of the generators and equality of determinants, since the form
   is unique.
4. **Residue fields relative to K0** (G-perf-4): the tower K0[Z]/(q), with
   norms and traces down to K0. Absolute fields only where one primitive
   element is genuinely needed (the torsion reduction mod p).
5. **Modular norms and resultants.** Over NF and Fn by CRT over primes or
   evaluation points, with a degree bound, instead of the symbolic
   subresultant over radical coefficients.

**Theory (note section E7, before the code it justifies).**
- Correctness of interpolation plus certification: the specialised Hermite
  forms agree with the generic one outside a proper Zariski-closed set, and
  the certificate checks the generic form exactly.
- The two-element product and its reduction in a Dedekind domain.
- The relative norm and trace over K0.
- Each gets an adversarial review and a numeric check, as before.

**Tests.**
- Unit tests for every new routine, `.m` and C. The coverage gate is extended
  to the new C entry points.
- A property test: random ideals over each field type, with the product,
  power and inverse compared against the current generic route on small
  cases.
- A cross-check that the native route and the generic route agree on the
  whole Trager and Bronstein corpora.

**Exit criteria.**
- G-perf-2 and G-perf-3 under 20 s each, and G-perf-4 closed.
- No regression in the corpora, shootouts or ctests.
- The ideal benchmark ratchet checked in.
- Every new path certified, with no new uncertain site in the completeness
  ratchet.

#### Phase 4.5 spike: results and decision (2026-11-15)

- **What was built.**
  - `src/poly/ffield/ff_fnx.c`: K = Q(p)[t]/(μ) as a FLINT generic ring (a
    custom `gr_ctx`, about 300 lines). FLINT's gr_poly/gr_mat algorithms run
    over it unchanged.
  - `ff_expr.c`: conversions between expressions and K and K[x].
  - The FLINT` polynomial-matrix kernels (`flint_polymat.c`) take
    `"Parameters" -> {p...}`, so Trager's `fieldFn` can use the native route
    (`tragerOption["NativeFn"]`).
- **Benchmark.**
  - `tests/bronstein_bench/capture.m` froze 119 real calls from
    G-perf-2/3/4, E3 and Trager cases.
  - `ideal_ops.m` times the package route against the native route, with
    results compared by value. Every result agrees.
- **Speed-ups over Q(θ)(p):**
  - Hermite forms of moderate size: 30–48×;
  - `idealPower`, `idealInverse`: 15–28× (4–8× on the `+I` captures);
  - `idealReduce`: 15–80×;
  - `hnfModDet` / `idealTimes` on the G-perf-3-type captures: 4–5×.
- **The one regression.** The 57 s product of G-perf-2 is 0.7× (82 s). The
  time there is coefficient growth in rational-function arithmetic inside the
  modular Hermite elimination, not interpretation overhead.
- **Oracle stress test** (`tools/ffield_stress/`, developer tool):
  - 1200 random cases: divrem, xgcd, Hermite form, det/adjugate over Q,
    GF(101), GF(10007), Q(√2), Q(θ³−θ−1), Q(a), Q(a,b), Q(i)(a), Q(2^(1/3))(a)
    and Q(√3)(a,b);
  - each verified by its defining properties by **PARI/GP** (specialisation of
    the parameters at two rational points) and by the **reference CAS**
    (exact symbolic reduction modulo μ);
  - result: 1197 verified by both, 0 failures, 1 legitimate decline (a
    rank-deficient module) and 2 xgcds over the 20 s budget.
- **Decision.**
  - Keep the custom gr ring: it is the reusable C field layer, and it already
    wins everywhere except the large case.
  - For large Hermite eliminations over Fn, add an
    evaluation/interpolation kernel: specialise the parameters, use the native
    NF/GF form, reconstruct with early termination, and certify exactly.
  - `NativeFn` stays off by default until that case no longer regresses; it is
    then switched on, with the corpora A/B as the gate.

#### Phase 4.5 step 2: certified multi-modular kernels (v0.6570)

- **Diagnosis.** The regressing G-perf-2 product is a Hermite form modulo D over
  Q(ω): its entries are free of the parameter. FLINT's number-field route also
  took 27 s. The cause is the rational heights of the elimination (extended-gcd
  cofactors), not the field layer.
- **Built.**
  - `src/poly/ffield/ff_modular.c`, a generic certified multi-modular driver:
    images over F_p[t]/(f), CRT, rational reconstruction, unlucky-prime
    profiles, an exact certificate supplied by each problem, and a decline
    after 2000 primes.
  - Clients `ff_hnf.c` (Theorem E7.1) and `ff_xgcd.c` (Theorem E7.3), used by
    the FLINT` builtins over Q, Q(θ) and parameter-free Q(θ)(p) inputs.
- **Results.**
  - The 27 s form takes 7 ms, and the ideal A/B is clean by value.
  - G-perf-2: 2.9 s (it took 225 s).
  - G-perf-3: 15 s (it took 154 s), after `brComponentIdentityQ` stopped
    passing Gaussian coefficients to Together, which was 29.6 s → 0.07 s on its
    check.
  - `NativeFn` is on.
- **Still open in 4.5:**
  - G-perf-4: `kNorm` by CRT (the next client of the driver);
  - evaluation and interpolation in the parameters when entries involve them;
  - the two-element ideal form;
  - the `FunctionField`` builtins;
  - the nightly ratchet;
  - an adversarial review of E7;
  - a lower-layer defect: Together over Gaussian coefficients (to fix where it
    lives).

#### Phase 4.5 exit (v0.6573)

- **G-perf-4 closed:** 7 s, where it timed out. The Kauers trace runs through the
  absolute field (`kauersTraceRel`) instead of Q[Z]/(q) with literal algebraic
  constants. A false "not elementary" this exposed is guarded: the residual
  certifies only when its constants are canonical (`residualCanonicalQ`).
- **The exit criteria are met:** G-perf-2 2.9 s, G-perf-3 15 s, G-perf-4 closed.
  The field kernels are at PARI's level (v0.6572, `tools/ffield_bench/`).
- **Moved to later work:**
  - evaluation and interpolation in the parameters (Phase 4.4 needs it);
  - the two-element ideal form;
  - the `FunctionField`` builtins;
  - the nightly ideal-benchmark ratchet;
  - factorisation over K, which is still 1.5–20× behind PARI.
- **Next:** Phase 4.4, symbolic parameters.

### Phase 4.4: plan (2026-11-15, approved)

**Progress.**
- **v0.6574:** steps 1 and 2 are done (Trager core over Q(a)).
  - Verified examples:
    - `1/((x - a) Sqrt[x^2 + 1])`, `x/Sqrt[x^4 + a]`, `Sqrt[x + a]/x` and
      `1/((x + b) Sqrt[x^2 + a])`;
    - `(x + a)/((x^2 - a) Sqrt[x^2 + a])`, a RootSum over Q(a);
    - `Sqrt[x] + Sqrt[x + a]` and `Sqrt[x^2 + a]`, formerly pinned as declines.
  - Certificate: `1/Sqrt[x^3 + a]` is not elementary over Q(a).
  - Still open in step 2: native `ff_fnx` with μ over Q(p).
- **v0.6575:** step 3 is done: torsion in positive genus by specialising the
  parameters (E4.4d).
  - `1/(x Sqrt[x^3 + a])` is elementary (order 3).
  - `1/(x Sqrt[x^3 + a x + 1])` is not elementary: N0 delta is not principal over
    Q(a).
  - `1/((x - 2) Sqrt[x^3 + a])` is not elementary: the orders disagree at a0.
  - `torsionOrderWith` (Bronstein's special places) waits for step 5.
- **v0.6578:** step 5 is done: Bronstein over Q(a).
  - Coefficient fields carry the parameters (`brFn`, `brWithParams`, `brFieldOver`
    over a Q(a) residue field, roots in radicals by `brParamRoot`).
  - The certified C Risch DE takes them as constants
    (`Risch\`RischDECertified[f, g, x, kernels, params]`), and the constant systems
    are solved over Q(a) (`brConstantEquations`).
  - κ in Q(a) builds its special places; residues of degree ≥ 2 are taken per orbit.
  - Special-place torsion specialises the parameters first
    (`brSpecialTorsionOrderParams`), then x (E3).
  - About 30 parametric integrands, elementary and not, agree with their
    specialisations at a = 2, 3, −5/7. This includes the E3 examples with a parameter in the radicand.
  - The numeric κ/sign region checks decline with a parameter (no certificate).
  - Step 6 (v0.6587, benchmark 258): `Integrate\`$CascadeParameters` defaults to
    `{"Trager"}`. Trager on parametric inputs: 239 better, 3 worse (two larger
    answers, one 10 s slower), no new WRONG or false certificate. Bronstein on
    parametric inputs stays opt-in: about 110 answers 5–500× larger than later stages give.
  - v0.6588: Bronstein integrates a transcendental part on its real ArcTan form
    first (`brIntegrateArcTanForm`; ParallelMixedTower through its package entry).
    `x^2 ArcTan[Sqrt[x]]^3`: 19 s Incomplete -> 0.3 s certificate (user report;
    FriCAS 0.05 s).
  - Step 4 (Trager front end) was lifted in v0.6574; the `Sqrt[a]`-constant
    refusal is pinned as `Integrate::incomplete` (2026-11-16).
  - Open: parameters with Q(i)/radical constants; a radical of a parameter; log
    terms over non-binomial extensions of degree ≥ 3 outside the per-orbit path.

**Decisions** (user):
- **Semantics.** Verdicts are exact over C = Q(a...), as in FriCAS.
  - Antiderivatives hold outside a Zariski-closed set.
  - Non-elementarity holds outside a countable set.
  - Both are documented.
- **Cascade.** Trager and Bronstein keep their position in Automatic, behind an A/B gate on the
  shootouts and corpora.

**Theory first: note section E4.** Each part is adversarially reviewed before the code it
justifies.
- E4.1 the setting;
- E4.2 specialising antiderivatives;
- E4.3 certificates, and why the exceptional set is countable, not closed;
- E4.4 torsion by specialisation: a good a0 is injective on torsion, so the candidate is
  N0 = ord D(a0), and N0·D principal over C is then decided;
- E4.5 the zero tests.

**Steps:**
1. **Soundness guards:**
   - `gfMod` must not see a parameter;
   - `residualCanonicalQ` rejects radicals of a non-rational base;
   - `brBCLimited` uses a "free of x, Y, θ" test, not `NumericQ`;
   - `brGammaForm` must not send a parameter-dependent κ down the radical branch;
   - `brAlgReduceY` chooses its variable explicitly.
2. **The Trager constant field:**
   - `tragerParams`, and a `baseField[]` accessor replacing the hard-coded `fieldQ[]`;
   - residue fields `fieldFn[params, {t, q}]`;
   - the Q-span `qBasis`;
   - RootSum presentation;
   - `ff_fnx` with μ over Q(p).
3. **Torsion:** a shared specialisation helper that also specialises the parameters. N0 by the mod-p
   route, then principality over C.
4. **The Trager front end:** lift the parameter refusals (`Sqrt[a]` stays Incomplete) and update the
   pinned tests.
5. **Bronstein:**
   - `brParams`, and parameters in every `fieldFn` vars list;
   - `RDEAlgebraic` off `fieldQ`;
   - `brLinearConstantSystemQ` and the C `rde_rational_in` accept parameters;
   - the κ and sign checks specialise the parameters;
   - E3 specialisation includes them.
6. **The cascade A/B, docs and corpus:** `G-param-1`, new parametric examples, parametric stress
   families, and FriCAS with parameter values.

### Phase 2b: C transcendental Risch completeness (follow-up, recorded 2026-11-16)

The Bronstein method now routes non-elementary ArcTan polynomials around the C
integrator (v0.6588, `brIntegrateArcTanForm`, through ParallelMixedTower). The C layer
is still deficient for every other caller (reproducer and table:
`tasks/risch_arctan_nonelem/`):
- `Integrate`RischTranscendental` / `Risch`ElementaryIntegralQ` leave `ArcTan[u]^k`
  (k >= 2, non-elementary) undecided; ParallelMixedTower certifies each in < 0.1 s.
  The suspected cause is limited integration with a NEW logarithm in the primitive
  polynomial case (§5.8 / §7.2), the cancellation case Phase 2 part 1 left open.
- On the `TrigToExp` form (two logs over Q(i)) the same integrands are undecided and
  slow (11.3 s for `u^5 ArcTan[u]^3`).
- Scope: the adversarial review `docs/notes/RISCH_TRANSCENDENTAL_REVIEW.md` (2026-11-16,
  about 400 probes checked by differentiation, FriCAS and ParallelMixedTower). It found
  no false certificate, crash or leak. This phase fixes each finding at its root in C,
  in this order, and retires the routing in `Pipeline.m` wherever C then decides on its
  own:
  1. **[x] v0.6589.** `rt_solve_always_params` at all six sites, plus verified answers and
     True verdicts. **F1, WRONG (confirmed by hand).** The single-extension ansatz lets `SolveAlways`
     solve for the user's parameters (`a -> 0`), and `Integrate` returns the result
     unchecked, because the stage is trusted as correct by construction.
     `Integrate[(1 + a + a E^u + u)/((1 + E^u) (1 + u)), u]` and
     `Integrate[(a E^u + a E^(2 u) + u)/((1 + E^u) u), u]` both give
     `u - Log[1 + E^u]`, and `RischTranscendental[a/(1 + E^u), u]` gives `0`.
     Sites: `risch_singleext.c:405-453`, `:787`, `:1039`; `integrate.c:974-990`.
  2. **[x] v0.6589: no false True remains; F3/F4 are undecided until step 3.** **F2-F4, a false True from `Risch`ElementaryIntegralQ`.** It uses F1's answers,
     the same parameter capture sits in the log fold (`risch_field_integrate.c:1433`),
     and the field decision accepts unverified results
     (`integrate_risch_transcendental.c:659-660`, `:690-699`). Examples:
     `Log[u] Log[1+u]`, `Log[u]/(u+a)`.
  3. **[x] v0.6590 / v0.6591 / v0.6592.** The flat log tower over C(x) is certified (`rt_newlog_certificate`), and the rest is marked. v0.6591 solved identities over Q(params). v0.6592 names the ansatz unknowns (`rt_solve_ansatz`): a parameter that appears only inside a kernel (`Log[a + u]`) was being solved for, which gave 5 false certificates at v0.6591 in a seeded hunt. It also stops, in decide mode, a higher monomial from passing for a lower-field element. `Log[a + u]/u`, `Log[u] Log[1 + u]`, `Log[a + u] Log[b + u]` and `E^u Log[u] Log[1 + u]` are certified; `Log[1 + Log[u]]` and `ArcTan[E^u]^2` already were. Still open: about 15% of elementary exponential-and-ArcTan towers with parameters are undecided (the True side, i.e. integrator coverage), plus Q(i) timeouts. **F5.** Limited integration with a new logarithm declines silently
     (`risch_field_integrate.c:1531-1565`; the fold also rejects tower arguments at
     `:1400`). This covers `ArcTan[u]^k`, `Log[u]^2/(1+u)`, `Log[1+u]/u`,
     `ArcTan[u]/u` and `Log[Cos[u]]^2`.
  4. **[x] F7 v0.6593, F6 partly.** F7 is closed: the tower log part falls back to a
     RootSum when LogToReal declines (`1/(u (1 + Log[u] + Log[u]^3))`, 27-68 s → 0.01 s),
     LogToReal declines on complex pairs (it returned a wrong 0), RootSum answers are
     verified by PossibleZeroQ, the decision skips the Cherry stage (85 s → 0.0 s on the
     non-elementary neighbours), and `Cherry`Li` declines on `Root` shifts (Integrate
     67 s → 0.3 s). F6: named unknowns (v0.6592) brought `TrigToExp[u^5 ArcTan[u]^3]` to
     about 6 s and certified. v0.6599: the flat ansatz is skipped when the field
     decision proves non-elementarity (0.1 s).
  5. **[x] F8 (v0.6601), [x] F9 (v0.6599), F12.** F8 done: the Risch DE over a hypertangent
     lower field (`E^Tan[u] Sec[u]^2` = `E^Tan[u]`), the delta = 2 boxes of Bronstein
     6.2-6.6 (RdeSpecialDenomTan with the k(i) resonance, RdeBoundDegreeNonLinear,
     NoCancel1/2/3, CancelTan by the k(i) route), a real-tangent decision route
     (`∫E^Tan[u]` False), the tower's `Tan[u_]` Dcoef corruption, and the parametric
     log-derivative over Q(i) and with lower-tangent special factors (a released
     false `"NoSolution"`). Left: towers of several tangents (tangent structure
     theorem, campaign step 6), CancelTan with a homogeneous solution over k(i)
     (CoupledDECancelTan, step 5). The Tanh top (t^2 - 1 splits) closed in step 4
     (v0.6639-41). F9 done: `RationalSpan` over
     algebraic constants, and the base RDE's polynomial solve over them (a released
     false certificate). F8's silent decline is marked (F13, v0.6599). [x] F12
     (v0.6599): a class primitive that is an integer combination of the other
     primitives gets no level; its members are monomials of the survivors.
  5b. **[x] Branch form (found with F1; v0.6601: the li producers write ExpIntegralEi[k Log[w]] and E^rho ExpIntegralEi[Log[w] - rho], valid everywhere).** The Ei -> LogIntegral presentation writes
     `Integrate[x/Log[x]^2, x]` as `-x^2/Log[x] + 2 LogIntegral[x^2]`, which is valid only
     where `Log[x^2] == 2 Log[x]`. `2 ExpIntegralEi[2 Log[x]]` holds everywhere. The
     cascade accepts it under the PowerExpand pass of `rt_answer_verified`.
  6. **[x] v0.6590 for limited integration** (3 new marks in BASELINE_C); the F7 (intrat RootSum) and F8 (tangent lower field) sites still need marks. **F13.** The completeness gate counts only certificate-mark sites, so the silent
     declines are invisible to it. Widen it first, so that the ratchet sees steps 3-5. Gates: no WRONG / FALSE_CERT, the completeness baseline
  (13 uncertain Risch DE paths) ratcheted down, unit tests per routine.
  7. **C completeness campaign (2026-11-17 on).** Close the uncertain Risch DE paths
     (`BASELINE_C` in `tools/check_bronstein_completeness.py`) and the Phase 2 `.m` sites.
     Every step is gated by the hunts in `tools/bronstein_hunts/` (`run.sh`: no false
     certificate, no contradiction) and has its theory in
     `docs/notes/bronstein_extensions.tex`. Day-to-day detail is in `tasks/todo.md`.
     Ratchet at v0.6641: 47 unimplemented sites, 25 uncertain paths.
     - **[x] Step 0 (v0.6603), soundness.** No certificate over a Liouvillian primitive
       tower (a released false certificate: `E^u (Erf + Erfc)`); auxiliary integrals in
       their own decision scope; 7 defensive marks moved to `CAS_FAILURE_MARKS`.
     - **[x] Step 1 (v0.6605).** Tower-variable logarithms folded by the structure
       theorem; integration in K is three-way (independent new logs prove none).
     - **[~] Step 2a (v0.6607).** An ArcTan of x over a complex tower is folded. Step 2b
       (the exact-constant fold of a reducible log) was built and reverted: no hunt
       reached it. The rest of step 2 is open (below).
     - **[x] Step 3a (v0.6620), §T11.** The parametric Risch DE by linear constraints
       (`rde_tower_param`, `Risch`ParametricRischDE`): the ParamRDE and LimitedIntegrate
       core of the C stack.
     - **[x] Steps 3b + 3c (v0.6621), §T12.** A Liouvillian primitive top (Erf, Erfi,
       Erfc, Ei) as a primitive monomial, its LimitedIntegrate through `rde_tower_param`,
       and the monomial check that replaced the step-0 demotion.
     - **[x] Step 4, the split special part (v0.6627 to v0.6641).** Tanh, and Tan over
       k(i), where the special polynomial splits.
       - v0.6627: groundwork (tower aliases, the hypertanh loop, cascade cost) and the
         Tanh, Tan-over-Q(i) and several-tangent hunts.
       - v0.6631, §T15: the cost of checking an answer (an exact exponential normal form
         in the zero test). Tanh timeouts 34 -> 5, Tan over Q(i) 15 -> 3.
       - v0.6633, §T16: a dependent exponential becomes a tower member; `E^Tanh[u]`
         decided.
       - v0.6638: Gaussian offsets over k(i), with a symbol for `E^I`
         (Lindemann-Weierstrass).
       - v0.6639, §T17: the Risch DE over a split tangent level by the Moebius change
         `theta = (alpha + t)/(alpha - t)`, an exponential (rdetanhunt 121 -> 240/240).
       - v0.6640, §T17: the integrator's "no" over a split level by the same change,
         and real Tan over a tower through k(i); one tangent level only.
       - v0.6641, §T18: LimitedIntegrate below a logarithm. A new logarithm proved
         independent of the tower at a `t^i`, `i >= 1`, coefficient is a "no"
         (`Log[u] Tanh[u]`); a fold of an undecided one taints the run
         (`RT_DEC_TAINTED`), so no later certificate counts.
       - Result: the Tanh, Tan-over-Q(i) and f8 hunts have no undecided case left
         (timeouts aside); limhunt (new) has 7 undecided of 240, the Gaussian hunt 18.
         No hunt has a false certificate. Left, performance: the single-kernel stages
         (`rt_exp_poly_case` 24 s, `rt_frac_case` 10-12 s) are slow to decline
         multi-kernel Tanh integrands, and the Gaussian hunt's timeouts (13 -> 20 at
         v0.6638) are not profiled.
     - **[x] Step 7 (v0.6606).** The exact base Risch DE over numeric algebraic
       constants (two released false `"NoSolution"`).
     - **[x] Step 8 (v0.6609).** Dependent logarithms eliminated: a member
       `Log[v] = Sum r_j t_j + c` with `c` exact.
     - **Open follow-ups from the shipped steps.**
       - Step 3: li at `theta^0`; an exponential with a level between it and `theta`
         (`Log[x] Erf[1 + x]`); a dependent primitive (`Erfc` beside `Erf`).
       - Step 4: an undecided leftover logarithm (`rt_reduce_new_logs` status -1) still
         folds; it is needed for True answers, and it taints the decision.
       - Two tangent levels give no certificate (`hypertangent top: another tangent
         level below`); that is step 6.
       - A pre-existing segfault: a coefficient explosion into GMP on
         `D[E^(Tan[1 + u]^2)/Tan[1 + u]^2 + E^u u Cot[1 + u]/(1 + Tan[1 + u]^2)]`
         (`tasks/todo.md`).
     - **Next, in order:**
       - **Step 2, the rest:** the generalised new-log certificate, re-based on the
         step-3a core.
       - **Step 5:** CancelTan with a homogeneous solution (CoupledDECancelTan over
         k(i)); its lambda becomes a step-3a unknown.
       - **Step 6:** several tangents. The tangent structure theorem, to tell
         dependent tangents (`Tan[2 u]` is rational in `Tan[u]`) from independent
         ones, and so certify over them.
       - **Step 9:** the `.m` sites, through the C LimitedIntegrate.

### Campaign D: every open item of the FriCAS comparison (2026-11-21, planned)

Measured at v0.6646 on the 2026-11-21 results of 256, 257 and 259. "Undecided" is
undecided by every Mathilda method (Bronstein, RischTranscendental, PMT, Automatic).

| | Item | Evidence | Size | Done when |
|---|---|---|---|---|
| D0 | Ground truth for class B | the 47 undecided B cases have `expect = unknown`; FriCAS's "no" is unverified there | small | benchmark 260 exists |
| D1 | Split by radical support | 28 of the 47 decided by a prototype | small | class B >= 85% |
| D2 | Several non-elementary groups | 0 in the corpus, common at random | theory + small | E9 note; 260's random family has no Incomplete of this tag |
| D3 | Phase 5: transcendental Risch over an algebraic base | the other 19 of the 47 (`Tower.m:205,208`) | large | class B >= FriCAS (93%) |
| D4 | Liouvillian primitive monomials (C2.3) | 5 `prim-rand` cases no Mathilda method closes or certifies: `Erf[x^2] Log[x]`, `x Log[x] li(x)`, `Erfi[x] Log[x]/x`, `x Erf[x] Log[x]`, `Log[x] li(x)` (FriCAS closes 2) | medium | all 5 decided |
| D5 | The remaining 259 elementary cases (C2.4, C2.5) | 8: `tan-elem-26`, `gauss-elem-19/23/27`, `f12-elem-7`, `gauss-rand-31`, `lim-rand-34`, plus the hunts' `gausshunt` 8 | medium | none undecided where FriCAS decides; gausshunt 0 |
| D6 | Speed (C4) | 43 cases over 1 s (256: `lccontent` 10, `expcube` 7, Trager 8; 257: `cM` 7, `cA` 3; 259: 7) | medium, plus one design decision | the C4 criterion: no shared case over 5 s, p90 within 2x of FriCAS |
| D7 | Special-function answers (C5) | 18 cases FriCAS closes and Mathilda only certifies | medium | those 18 closed and verified |
| D8 | FriCAS upstream report | `benchmarks/FRICAS_UPSTREAM_REPORT.md` | trivial | done: fricas/fricas#249 (2026-11-21), with Mathilda's verified answers |

**Status (v0.6647).** D0 and D1 landed.
- D1 grew three steps beyond the prototype: a second partition by kernels, pairwise merges
  of non-elementary groups (each merge bounded), and no merge into f itself.
- On the 47 undecided class-B cases of 256: 45 decided (all certificates), 2 still
  Phase 5 (`bgenusp-2-9`, `bgenusp-3-6`).
- Found on the way: a held `Integrate::nonelem` raised under an inner `Quiet` printed
  after it (fixed, `mth_msg_quieted`).

**Status (v0.6648).** D2: the free-square-root split (E8 over the field of everything
else) took 260 from 81% to 90%, and all 60 `pert-nonelem` cases are certified. The open
part of D2 is the separation lemma (two non-elementary groups with no free square root).

**Status (2026-11-21, after v0.6650).** D5 (v0.6649): 6 of the 7 corpus-259 cases;
f12-elem-7 open (needs an HNF basis of the exponent lattice). D7 (v0.6650): 10 of the 18.
D3: the theory notes E2 and E1 are written (`docs/notes/bronstein_extensions.tex`).
They passed two rounds of adversarial review, recorded in
`docs/notes/bronstein_phase5_review.md`.
- First round: 1 FATAL and 7 GAPs. Elimination offsets brought constants outside Q into
  oracles that test membership in Q.
- Second round: 3 GAPs, no FATAL.

All of them are fixed or turned into explicit declines. The first code milestone, M1, is
scoped exactly in the note (section "Implementation plan"):
- at most two monomials over Q(x)(y), constants Q, zero-offset eliminations only;
- M1a (exponential top), M1b (primitive top), M1c (the remaining 256/260 cases).

**Status (2026-11-21, M1 implemented, no version bump).** `BaseTower.m` (shape `"BTower"`):
admission over the curve with the zero-offset rule, one level of Hermite/Rothstein-Trager
on a level record, `RDE_1` ([SI] Ch. 6 over `k0`), `LI_1` (integrate over `k1`, then the
span), LD_0/PLD_0 by Trager plus the span.
- M1a: Example 2 (`bgenusp-2-9`) certified. M1b: Example 1 over one denominator certified
  without the D1 split. M1c: `bgenusp-3-6` decided (D2 split, then the tower); 260
  `mid-elem` 41 -> 59, `mid-rand` 36 -> 59 (one timeout; 60 in a second run).
- Two false certificates fixed: `brBCLogPart`'s residues for a non-monic denominator (also
  the one-monomial case), `brKummerSplit` over a radical kernel.
- Not built (declines): three or more monomials, ROOT_0 (OL5), I2, nonzero offsets (OL2),
  fractional exponentials and other radical spellings (OL6), RDE_1 cancellation with a
  homogeneous solution, RDE_1 for an `f` that is not a derivative (only `i Dw` is called).

**Status (2026-11-22, after v0.6688).** D4 and D5 closed in v0.6652 (the Liouvillian
primitive directly above its exponential; f12-elem-7 through an HNF basis of the exponent
lattice). D6's evaluator change shipped in v0.6653–57, as scoping binder summaries.

**Status (2026-11-22, M2, v0.6689).** The general tower over the curve. In `BaseTower.m`
every routine now takes the level as an argument, and the oracles of level i
(`brDTLiouville`, `brDTLimitedAt`/`brDTLI`/`brDTIsDeriv`, `brDTPLD`, `brDTRDEAt`) dispatch
to the level-0 ones. Added:
- the weak normaliser ([SI] 6.1), needed from s = 3 on;
- the cancellation case with an n = 1 homogeneous witness ([SI] 6.6);
- the least radical exponent over dependent generators (HNF).

Measured:
- 330-case false-certificate stress over three monomials: 317 verified, 0 "not elementary".
- 6 correct answers rejected by `PossibleZeroQ` (`G-pzq-1`).

Still declined:
- ROOT_0 (n0 > 1), OL3 (irrational coefficients above level 0);
- nonzero offsets (OL2), spellings (OL6), the radical mid-tower (OL4).

Next: Phase L of the 2026-11-22 session plan (I2, ROOT_0, offsets), and D7/D6 (Phase S).

**Status (2026-11-22, L1, v0.6690).** Gap I2 is closed at level 0 by Lemma E1irr, reviewed
once with no FATAL. An irrational Trager coefficient in PLD_0 is now decided: an irrational
residue is a "none", and otherwise the data are rational with one logand `W0` in `k0`. Still
declined: a RootSum log part, and irrational coefficients above level 0 (OL3). Next: L2
(ROOT_0), L3 (offsets), and the cascade items found by the rerun. In those, the Linearity stage
returns Erf/Erfi answers for elementary integrands (260 one-elem-30, two-elem-45; 259
tanh-elem-38, tani-elem-25, gauss-elem-10), and `Erf[I z]` / `Erf[-z]` are not canonicalised as
the reference does.

**Status (2026-11-22, v0.6691-v0.6692).**
- v0.6691: cascade fixes from the rerun. D7 is down to one case (`tani-rand-21`), and the
  Linearity special answers and stage-02 Together grinds are fixed.
- v0.6692 (L2): Corollary E1hom gives the n = 1 witness by the homogeneous RDE_0, so
  `BaseTower:root0` declines only at level >= 2. Three bare Returns that left only a loop or a
  With were fixed in AlgebraicPart.m and TorsionModP.m.

Remaining:
- L3 (nonzero offsets, OL2);
- ROOT_j at j >= 1;
- OL3, OL4, OL6;
- D6 on the v0.6691 benchmark.

**D0. Benchmark 260, radical at the bottom.** A generator like 259's
(`tools/integration_shootout/gen_campaign.m`):
- *elementary by construction:* `f = D[F]` with `F` random in `Q(x)(y)(t1..tk)`, `y` a
  simple radical, the `t_i` logs and exponentials of elements of `Q(x)` and of `Q(x)(y)`;
  any "no" on these is a false certificate;
- *non-elementary by construction:* `f = g + D[F]` with `g` a known non-elementary
  single-radical integrand (`E^x/Sqrt[1 + x^3]`, ...) and `F` over a second radical (the
  shape of the perturbed families);
- *random:* the same towers, random coefficients;
- families for one radical, two independent radicals, and a radical in a kernel with
  further monomials above it. About 600 cases; FriCAS through the existing adapters.

D0 is the gate for D1–D3: a false "no" on the first family fails the item.

**D1. Split by radical support** (`Pipeline.m`, before the Kummer split).
- Expand `f` into terms and group them by their set of radicals (the prototype groups by
  the bases of `Power[_, _Rational]`; the stage must group by the radicals of the tower
  builder, so `Sqrt[x]` and `x^(3/2)` fall together).
- Integrate each group by `brIntegrateBody`.
- Every group elementary: the sum of the verified antiderivatives, checked against f.
- All but one elementary and that one certified: f is not elementary (elementary plus
  non-elementary is non-elementary). A certificate that holds on a region only (inside
  `brInRegion`) stays region-local.
- Two or more non-elementary groups: undecided, a new tag for D2.
- Prototype on the 47: 28 decided, none with two non-elementary groups.

**D2. Several non-elementary groups over independent radicals.** Theory note E9 extends E8
to towers: when the radicals `y_1..y_m` are independent and every monomial's argument lies
in `Q(x)(y_i)` for one i, the Galois group of `Q(x)(y_1..y_m)/Q(x)` acts on the tower
(the conjugate of `Log[u(y_i)]` is `Log[sigma u]`, adjoined if new), and the eigencomponent
argument of E8 gives "f elementary iff each component is". Then the stage: close the tower
under conjugation, split into eigencomponents, decide each. Adversarial review of E9
before the code.

**D3. Phase 5** (the section below, unchanged in content). Order:
1. E2 (the recursion over an algebraic base) and E1 (the Risch DE on a curve over a
   tower), with adversarial review and numeric checks;
2. `brDField` and the tower over `Q(x)(y)`: lift the two `Tower.m` restrictions;
3. Hermite and Rothstein–Trager in `t_s` over `k0 = Q(x)(y)(t_1..t_{s-1})`;
4. the polynomial part: the exponential case through the curve RDE over the tower (E1),
   the logarithmic case through the parametric RDE / limited integration over the curve;
5. the 19 cases, then 260's mid-tower families.

**D4. Liouvillian primitive monomials (C2.3).** The `prim` families have `Erf`, `Erfi`,
`ExpIntegralEi` and `LogIntegral` in the integrand. All are primitives over an exponential
or logarithmic tower (`D[Ei[u]] = E^u u'/u`, `D[li[x]] = 1/Log[x]`, `D[Erf[x]] = 2/Sqrt[Pi]
E^(-x^2)`), so the integrand lies in a tower with these as non-elementary primitive
monomials, and the question "elementary over that field" is the ordinary Risch question
([B] Ch. 5.8, primitive case).
- `risch_tower.c`: accept these heads as primitive monomials; their derivative is in the
  field below. Today the bottom coefficient fails when li sits at `theta^0` or the
  exponential is not directly below (the C2.3 gap).
- The primitive case's limited integration then needs `Ei`, `li`, `Erf` as known
  derivatives in the field.
- Answers: an antiderivative in the extended field is a closed form; the stage reports it
  as SPECIAL-decided.
- The comparison already counts a verified answer over the extended field (SPECIAL) as
  closed; the 5 cases are the ones with neither an answer nor a certificate. (The first
  draft of this table said 45: it counted SPECIAL as undecided.)

**D5. The remaining 259 cases (C2.4, C2.5).** Profile each one
(`MATHILDA_INTEGRATE_PROFILE`, `MATHILDA_RT_PROFILE`), then fix:
- `gauss-elem-19/23/27`, `gauss-rand-31` and the hunts' gausshunt 8: exponentials
  differing by a constant over Q(i); "reduced equation not polynomial" (C2.4);
- `tan-elem-26`, `f12-elem-7`: timeouts where FriCAS answers;
- `lim-rand-34`: `Log[x]^2/(1 + E^x/(1 + E^(2 x)))`.

**D6. Speed (C4).**
- Profile one of each slow family and fix the dominant stage, as C4 says.
- The evaluator change. `substitute_scoping` (Module/With renaming in the Bronstein `.m`)
  dominates the `.m` tail. Options:
  - (a) a per-node "free symbols" summary in `Expr` (a hash bit-set filled at
    construction), so scoping skips subtrees that cannot contain the local names. The
    general fix, it helps everything that uses Module, and it changes the core struct;
  - (b) a side cache keyed by node pointer, no struct change, weaker;
  - (c) move the hottest `.m` stages to C (the existing direction for the substrate).
  This is the user's decision.

**D7. Special-function answers (C5).** For the 18 cases FriCAS closes (polylog, Ei, erf,
li), after D4: when the decision says "not elementary", try the Liouvillian extension of
the field by one `Ei`, `Erf`, `li` or `PolyLog[2, .]` with D4's machinery (the existing
Cherry Ei engine for the `Ei`/`Erf` shapes), and return a verified closed form.

**D8. FriCAS report.** Submitted 2026-11-21 as https://github.com/fricas/fricas/issues/249 (`benchmarks/FRICAS_UPSTREAM_REPORT.md`): the minimal case and three more, each with Mathilda's antiderivative verified in FriCAS.

**Order.** D0 and D1 together, then D5 (small, independent), then D4, then the D2 and D3
theory notes, then D3's code, with D6's profiling done alongside each. D7 after D4. Each item
ends with the hunts, the unit suites (dsolve excluded) and a rerun of the comparison; each
substantive step bumps the version and is tagged.

### Plan from the FriCAS comparison (2026-11-20)

**Status (2026-11-21, v0.6646; benchmarks/BRONSTEIN_VS_FRICAS.md rerun).** Done:
- C0.1 (v0.6642);
- C1.1–C1.3 (v0.6643);
- C2.1, C2.2 and the Q(i) Cancel fix (v0.6644);
- C3.2 (v0.6645);
- the Linearity order in C4 (v0.6646).

Decided, before -> after: 256 93% -> 96% (FriCAS 75%), class B 54% -> 72% (FriCAS 93%);
257 99% -> 100%; 259 96% -> 98% (FriCAS 95%). No Mathilda false "no" or wrong answer.

Open:
- C2.3 (the Liouvillian primitive's bottom coefficient: li at theta^0, an exponential not
  directly below);
- C2.4 (`gauss-rand` reduced equation not polynomial);
- C3.1 (Phase 5);
- C4's evaluator change (substitute_scoping dominates the Bronstein `.m` tail; needs a
  per-node symbol summary in Expr);
- C5: special-function answers, and submitting the FriCAS report (done: fricas/fricas#249)
  (14 FriCAS false "no", minimal case verified).

`benchmarks/BRONSTEIN_VS_FRICAS.md` (`make bench-integrate-vs-fricas`) compares, at
v0.6641, Mathilda's Bronstein-family methods, ParallelMixedTower and the Automatic cascade
with FriCAS 1.3.6 on benchmarks 256, 257 and 259 (2906 integrands). It counts proofs of
non-elementarity as well as answers. The plan below is ordered by soundness first, then
cheap work with a large yield, then the structural gaps. Each item names its evidence, and
the measure that says it is done. Every item is gated by the hunts
(`tools/bronstein_hunts/run.sh`) and closes with a rerun of the comparison.

**C0. Soundness (first).**
- **C0.1 Wrong answer from the PolyLog stage.** `Integrate[I x^2 Log[-I + Tan[2 x]], x]` is
  wrong past the pole at `Pi/4`, and `Integrate[Log[-I + Tan[2 x]], x]` is off by `2 Pi I`
  there (pre-existing; 259 `tani-rand-9`). The stage rewrites `Log[-I + Tan[2 x]]` as
  logarithms of exponentials, an identity on one branch interval. Find the rewrite, keep only
  identities valid everywhere (or add the piecewise-constant correction), and verify the
  stage's answers by differentiation the way the Risch stages are.
  *Done when* the shootout's WRONG list is empty on all three corpora.

**C1. The cascade loses what its methods find (cheap, about 75 decisions).**
- **C1.1 An `Inactive[Integrate]` rewrite hides Trager's certificate.** On 256 class A,
  Automatic returns an inactive integral on 35 integrands that `Method -> "Trager"` proves
  non-elementary (`x^3/Sqrt[2 + x^6]`, `1/Sqrt[-1 + x^6]`; families `trager-genus-hyper`,
  `-random`, `-binomial-xk`, `-third-kind`). A stage that only rewrites (a substitution)
  must let a later certificate stand, or itself run the decision on the rewritten integral
  and report its "no". *Done when* Automatic decides at least what Trager does on class A
  (364 -> 400).
- **C1.2 DerivativeDivides ahead of Risch.** On 259, Automatic times out on 34 cases
  RischTranscendental decides; profiled, DerivativeDivides (stage 12) used 57.7 of 60 s on
  an integrand Risch closes in 25 ms. Bound it (a budget proportional to the integrand,
  or a size gate), or run the transcendental decision first when the integrand is in its
  scope (see `feedback_integrate_cascade_ordering` and the cascade-cost lessons). *Done
  when* Automatic decides at least what RischTranscendental does on 259 (587 -> 616).
- **C1.3 `Method -> "RischTranscendental"` returns unevaluated where the decision returns
  True.** In 4 of 259's cases (`tanh-rand-27`, `tani-elem-30`, `gauss-elem-25`,
  `gauss-elem-33`), `Risch`ElementaryIntegralQ` builds and verifies an antiderivative and
  the integrator does not return it. The decision's Q should be the integrator's answer.

**C2. The transcendental decision (RischTranscendental: 26 undecided, and 3 timeouts).**
These are the uncertain paths behind 259's undecided cases. Each maps onto a campaign step.
- **C2.1 Dependent monomials (13 cases; campaign step 8, extended).** The structure theorem
  finds a dependency the tower cannot yet rewrite: composite exponentials with constant
  offsets (`f12`, `gauss`) and logs with a non-integer relation. Generalise
  `rt_dependent_exp_rule` / `rt_dependent_log_rule` from integer and Gaussian-integer
  coefficients to rational ones (a radical member `t^(p/q)` is algebraic, so this needs the
  algebraic base of C3; until then, mark it exactly).
- **C2.2 The field integrator gives no verdict (10).** A decline without a mark is a silent
  decline: find each exit (the hunts' `solo.py` names them) and mark it or decide it.
- **C2.3 LimitedIntegrate (11: lower integral undecided 6; primitive bottom coefficient 5).**
  These are campaign step 2 (the generalised new-log certificate, on the step-3a core) and
  the step-3 follow-ups (li at `theta^0`, an exponential not directly below `theta`).
- **C2.4 `base: reduced equation not polynomial` (5).** A CAS_FAILURE mark in principle
  (`a, b, c` are polynomials by construction): find the inputs and the Together/Cancel that
  leaves a denominator.
- **C2.5 The 3 elementary cases FriCAS decides and no Mathilda method does**
  (RischTranscendental / Automatic outcome): `tan-elem-26` (timeout / automatic timeout); `gauss-elem-33` (uneval / automatic timeout); `f12-elem-7` (uneval / automatic timeout). Profile, then fix.
- *Done when* 259's RischTranscendental undecided count is under 10, with no false "no".

**C3. The radical at the bottom (class B: Mathilda 54%, FriCAS 93%; the largest gap).**
Bronstein's scope check gives two causes, which cover 78 of the 81 undecided B/M cases:
- **C3.1 Transcendental Risch over an algebraic base (47 cases, 36 decided by FriCAS).** This
  is Phase 5 below (`brDField`, Risch over `k_j(y)(t...)`, the Risch DE on a curve over a
  tower). This comparison moves it up: it is now the largest single completeness gap
  against FriCAS. Start with the shapes the corpus shows most, `E^x/Sqrt[1 + x^3] + ...`
  and `Log[x]/Sqrt[2 + x^3] + ...`: one exponential or logarithm over `Q(x)(y)`.
- **C3.2 Several independent radicals, a non-cyclic Kummer extension (31 cases, all
  decided by FriCAS).** `Sqrt[1 + x^2]` beside `Sqrt[1 + x^3]`, and `Sqrt[1 + x^3]` beside
  `Sqrt[3 + x^4]`. Two routes:
  - (a) a primitive element `y = Sum c_i y_i` and its minimal polynomial, then Trager's
    general algorithm on `K(x)[y]/(F)`;
  - (b) integrate component by component, when the integrand is a sum of terms each in one
    radical's field (the corpus's perturbations are exactly that: `f1(y1) + f2(y2)`). A sum
    is elementary iff each component is, when the radicals are independent (a Kummer
    argument, to be written up as a theory note).

  (b) first: it is cheap and covers the whole corpus family.
- *Done when* class B decided is at least 80%. PMT's 6 B-class certificates are a floor
  that C3 must cover.

**C4. Speed: the slow tail (50 cases over 1 s; FriCAS has none).**
- Bronstein on radical-on-top families: `cM` (27 cases over 1 s), `logxy` 16, `constk` 12,
  `tower2` 12, `lccontent` 10, `expcube` 10. Profile one of each
  (`MATHILDA_INTEGRATE_PROFILE`, `MATHILDA_RT_PROFILE`, then `sample` on the `.m` stages),
  and fix the dominant stage. Earlier finding: profile the `.m` phase before the C kernel.
- RischTranscendental on Tan and Tanh towers (8 cases): the single-kernel stages
  (`rt_exp_poly_case`, `rt_frac_case`; the step-4 remainder).
- Trager: 3 timeouts in 257 class A.
- *Done when* no case both systems close takes Mathilda over 5 s, and the 90th percentile
  is within 2x of FriCAS's.

**C5. Lower priority.**
- **Special-function answers for non-elementary integrands.** FriCAS closes 21 cases of 259
  that no Mathilda method closes: polylog, Ei and erf answers where Mathilda certifies
  non-elementarity. That is presentation, not decision; Automatic's special stages are the
  place.
- **PMT's role.** It decides 19 cases the dedicated methods do not (2 of them FriCAS misses
  too), and is otherwise a slower subset. Keep it as the fallback after the dedicated
  methods, and re-measure once C2 and C3 land; its unique cases are a checklist for them.
- **Report FriCAS's false "no"** on Gaussian offsets upstream (11 cases in `gauss-elem`).

### Phase 5: the radical anywhere (largest; theory first; C3.1 above moves it up)

- **A differential-field record** (`brDField`, a new `DField.m`) abstracts the base field. Its
  operations are arithmetic, D, zero test, RDE, ParamRDE, LimitedIntegrate, parametric log-derivative
  and LogReducible. There are two implementations:
  - a transcendental tower, delegating to the Phase 2 C builtins;
  - a simple radical extension `k_j(y)` of such a tower (Phase 5 code).

  The record lets the transcendental Risch algorithm in `.m` recurse over an algebraic base.
- **Transcendental Risch over an algebraic base `k0 = k_j(y)(t_{j+1}..t_{s-1})`.** This generalises
  `BaseAlgebraic.m` and `K0.m` from `Q(x)(y)` to the record:
  - Hermite in t_s over k0;
  - Rothstein–Trager with k0-norms;
  - the polynomial and special parts through `brDField` RDE / ParamRDE;
  - the base case is the Shape A integration in `k_j(y)`.
- **The Risch DE on a simple-radical curve over a transcendental k**, i.e. `z' + f z = g` with
  f, g ∈ k(θ)(y) and k a tower. Its coefficients couple the `y^i` coordinates. It extends Bronstein's
  ISSAC'91 "The Risch differential equation on an algebraic curve" (PDF in the repo root) and
  [B] Part 3:
  - order bounds at the places over k[θ], at θ = ∞ and at the special places;
  - then reduction of the coefficient system to parametric RDEs in k (recursive).

  This generalises `RDEAlgebraic.m` (today only over `fieldQ[]`, θ = x). It also fixes
  `RDEAlgebraic.m:76` with per-place values from the Newton polygon.
- **What this closes:** `Tower.m:133,136,225`, `BaseCurve.m:220`, `BaseAlgebraic.m:174`,
  `Curve.m:60,62`, `Residues.m:108–112` (gap #15).

### Theory deliverable (written before the code it justifies)

`docs/notes/bronstein_extensions.tex`. For each result: a statement, a full proof, where Bronstein
stops, and a worked example.

| | Result |
|---|---|
| E1 | The RDE on a simple-radical curve over a transcendental tower: bounds and the recursive reduction |
| E2 | Transcendental Risch over an algebraic base: correctness of the recursion through `brDField`, and the Liouville argument for a mid-tower radical |
| E3 | Torsion by specialization when special places are included: the goodness conditions and injectivity in characteristic 0 |
| E4 | Symbolic parameters: genericity of the verdicts, and which zero tests are generic |
| E5 | Ideals for several ramified places above a special point |
| E6 | Any further gap found during implementation |

Each proof gets an independent adversarial review (a subagent given only the note and the papers)
and a numeric sanity check before its phase starts.

### Testing and gates (existing policy kept)

- **Unit tests for every routine**, `.m` and C: at least 3 direct cases per routine plus a seeded
  property test. `tools/check_bronstein_test_coverage.py` is extended to the new C builtins and
  `.m` files.
- **Every reclassified site** gets a test asserting its exact tag. `Integrate::incomplete` gets
  tests under `Quiet`/`Check`, and cascade tests that it fires only outside the scope.
- **Completeness stress.** The generator `tools/bronstein_stress/gen.m` gains families:
  - mid-tower radicals;
  - number-field, Q(i)/trig and parametric constants;
  - genus ≥ 1 special places;
  - m ≥ 3 weights;
  - random in-scope `R(…)·y^k`.

  Assertion: zero Decline/Unimplemented, zero WRONG/FALSE_CERT. Every certificate is cross-checked
  against FriCAS where FriCAS decides (`bronstein_fricas_stress`).
- **Benchmarks.** `benchmarks/256-integration-shootout` and `257-compact-integrals` must stay at
  0 WRONG / FALSE_CERT / AUTO-GAP, and the Bronstein close counts are ratcheted.
- **Repo gates:** `make check-c99`, `check-messages`, the no-FLINT build before push, valgrind on the
  examples.

### Execution and bookkeeping

- **Order:** Phase 0 → 1 → 2 → 3 → 4 (4.1–4.3) → 4.5 (efficient ideal and field arithmetic, added 2026-11-15) → 4.4 → 5 → close-out. The E-notes come before Phases 3 (E3, E5),
  4 (E4) and 5 (E1, E2).
- **At the start of execution:** append this plan as a dated section of
  `src/internal/bronstein/BRONSTEIN_PLAN.md`, add a `tasks/todo.md` section, and keep a progress log
  per session.
- **Each substantive step:**
  - spec in `docs/spec/builtins/calculus.md`;
  - the weekly changelog `docs/spec/changelog/2026-11-09.md` (the current week);
  - docstrings and attributes for new builtins;
  - version +0.0001 and a tag, checking the tags right before each bump.
- **Close-out:** a review section in `tasks/todo.md`, `tasks/lessons.md`, and the book's index if the
  calculus chapter changes.

### Verification

- `make -j && make check-c99 check-messages check-bronstein-coverage check-bronstein-completeness`
- `cd tests/build && cmake .. && make -j && ctest -R "bronstein|trager|risch" -LE nightly`, then
  `ctest -LE nightly -j4`
- Nightlies: `bronstein_stress`, `bronstein_cascade_stress`, `bronstein_fricas_stress`,
  `integration_shootout_stress`
- REPL spot checks:
  - the four paper examples;
  - `Sqrt[Log[x] + Sqrt[Log[x]]]` gives `Integrate::incomplete` under Automatic and under
    `Method -> "Bronstein"`;
  - a mid-tower radical, e.g. `Log[1 + Sqrt[Log[x]]]/x`, is decided;
  - `Sqrt[2] Sqrt[Log[x]]` and `Sin[x] Sqrt[1 + Cos[x]]` are decided;
  - a parametric example `Sqrt[a + Log[x]]/x` gives a generic answer.
- `valgrind --leak-check=full ./Mathilda -file <examples>`: no growth beyond the startup baseline.

#### Progress log

**2026-11-14, session 1. Phases 0–1 shipped (v0.6545); Phase 2 part 1 (v0.6546).**
- **Phase 0, soundness.**
  - `rt_field_integrate` runs both Risch DE routes in certification scopes.
  - The `Cos[E^x]` surface-argument bug: `rde_base` was handed `I E^x` and its
    NULL was a certificate by accident.
  - The structure-theorem builtins are tri-state.
  - Suspected hole (c) was refuted: [B] Def 2.21 admits logs of any `k`-element.
- **Phase 1.**
  - Five failure classes and `Integrate::incomplete`, from the method and from
    the cascade (`BronsteinScope`).
  - `brKummerCyclicQ` tells a cyclic compositum (in scope) from a genuine one.
  - `tragerRetryableQ`.
  - Two consumers took the new list for an answer: KummerIntegrate and PMT's
    Trager wrapper (PMT lost its `Sqrt[Log[x]]` certificate). Both fixed; lesson
    recorded.
  - Growing specialization.
  - `make check-bronstein-completeness`: 40 sites + 16 C paths.
- **Phase 2, part 1.**
  - Tower WeakNormalizer.
  - Exact ParametricLogarithmicDerivative.
  - Every cancellation case except limited integration with a new logarithm.
  - Dependent-tower detection: `E^(x + x^2)` beside `E^x`, `E^(x^2)` was
    accepted as a new monomial.
  - Derivations: `docs/notes/bronstein_extensions.tex`, Part A.
  - A property run caught the `deg b = deg a` off-by-one before it shipped.
  - C uncertain paths: 16 → 12.
- **Next.**
  - Rewrite dependent towers.
  - ParamRischDE + LimitedIntegrate (Ch. 7).
  - `rt_field_integrate` completeness.
  - Then Phase 3.
- **Phase 3, part 1 (v0.6547).**
  - Front-end rewrites, each a pointwise identity, proved in
    `docs/notes/bronstein_extensions.tex` (now LaTeX, the home of all new theory):
    - E6b: a cyclic compositum as one radical (`brCompositumPlan`);
    - E6c: `E^(r Log a)` and log-linear exponents (`brSplitLogExponent`,
      `brPruneMonomials`);
    - E6a: reducible logarithms through the locally constant `kappa`
      (`brReducibleLogSplit`, `brIntegrateKappaSplit`; certificates by
      Hermite–Lindemann plus specialisation).
  - Fixed a wrong answer in the C dependent-logarithm retry
    (`Int Log[x^2]/x = Log[x]^2`).
  - Sites: 40 → 39 (`Tower:exp-of-log-radical` gone; `cyclic-compositum` and
    `reducible-log` narrowed to the sign / multi-kappa cases).
- **Phase 3, part 2 (v0.6548).** Gap #9 (`LogPart:special-genus`): residues at
  special places on curves of positive genus. The torsion order comes from
  specialisation plus Trager's two primes, with the special places on the
  shifted frame and a `goodQ` hook in `goodPrime`. Theory E3. Sites: 39 → 38.
- **Gap log (2026-11-14).** `tests/bronstein_paper/examples.m`, the JSC paper
  corpus, is checked by ctest and rendered as Part C of the theory note. Every
  fix adds its examples.
- **Phase 3, part 3 (v0.6549).** E6d: one radical up to a locally constant sign
  (sign-region split with indicators `(1 +- eps)/2`).
- **Phase 3, part 4 (v0.6550).** #12 via theorem E6e: weight-k coordinates of
  the log part vanish, so a nonzero one is an Internal invariant. The site
  stays only for an exponential's special places.

### Phase 4 design (spike, 2026-11-14)

**Spike.** The front-end declines for `Complex` were lifted, on a battery of
Q(i) integrands (`Sqrt[x + I]/x`, `E^(I x) Sqrt[1 + E^(I x)]`,
`Sqrt[Log[x] + I]`, ...).
- The `Q`-only layers rejected `I` at about eight more points:
  `brRationalInQ` (13 calls), the radicand test, the residue setup ("malformed
  coefficient"), and Trager's `Validate`.
- 2 of 12 came back verified. Patching call sites is not a sound route:
  certificates rest on factorisations being over the right field.

**Design: one constant field, threaded as a field record.** Trager's `Field.m`
already has the abstraction this needs: `fieldFn[vars, {t, mu, theta}]` is
`Q(theta)(vars)`, and its FLINT kernels take `Extension -> {t, mu}`.
1. **The constant field.** A record `CF`: `Q`, or `Q(alpha)` with `alpha` a
   primitive element, `mu` its minimal polynomial and `theta` a numeric root
   (`ToNumberField` / `RootReduce` for the radical constants of the input;
   `I -> alpha` with `mu = alpha^2 + 1`). The base field of every stage becomes
   `fieldFn[vars, CF]` instead of `fieldFn[vars]`.
2. **The front end.**
   - `brCheckHeads` and `brDetectRadical` accept constants in `CF`, and
     `brRationalInQ` becomes `brRationalInCF`.
   - Kummer cyclicity ignores constants already. A constant that makes a
     compositum cyclic only over `CF` (`Sqrt[2 x]`, `Sqrt[x]`) is decided by
     E6b/E6d over `CF`.
3. **Field-aware primitives.** Every `FactorList` / `PolynomialGCD` /
   `Resultant` / `Together` of polynomials that carry `alpha` goes through the
   `k*` operations of the record. That is 37 `FactorList` calls in Bronstein and
   Trager.
4. **Residue fields.** These are composita: `residueField` over `CF` returns a
   primitive element of `CF(beta)`, with `alpha` expressed in it.
5. **Torsion.** A good prime must also have a simple root of `mu` mod p, which
   a positive density of primes have (Chebotarev). Specialisation is unchanged.
6. **Trigonometric front end.** Once `Q(i)` works: `TrigToExp` turns trig into
   exponentials, and the inverse trig functions become `Log` plus *the*
   radical. The answer is presented in real form by Trager's
   `realForm`/`presentable`, re-verified.
7. **Symbolic parameters.** Parameters become transcendental constants: vars
   with `D = 0`, and generic verdicts (E4).

**Choice for Q(i) (probe, 2026-11-14).** Keep `I` literal. `FactorList`
factors over Q(i) automatically when the coefficients carry `I`, and
`Together`, `Resultant` and `PolynomialGCD` handle Gaussian rationals, so the
zero tests reduce `I^2 = -1` for free. Residue fields over Q(i) are absolute
number fields with `I` written in their primitive element. General number
fields go through the `fieldFn[vars, {alpha, mu, theta}]` record: radical
products such as `Sqrt[2] Sqrt[3]` do not stay canonical.

**Order.** (1)+(2)+(3) on the `Q(i)` battery first, with every certificate
cross-checked against FriCAS; then (4); then (6); then number fields beyond
`Q(i)`; then (7). Each step gets examples in the gap log.
- **Phase 4.1 (v0.6551).** The constant field Q(i) with a literal `I` (theory
  E4.1): factorisations over Q(i), residue fields that contain i, refusal of
  reduction mod p. The Q(i) battery went from 2/12 to 11/12. Next: I mod p, then
  the trig front end.
- **Phase 4.1b + 4.2 (v0.6554).** `I` modulo p ≡ 1 (mod 4) with one consistent
  homomorphism; Gaussian residue polynomials and `kappa`; the trig front end via
  `TrigToExp` (`Sqrt[Tan[x]]`, `Tan[x]^(1/3)`, `Sqrt[Sin[x]]` certified, ...).
  Next: number fields (4.3), then symbolic parameters (4.4).


---

## 2026-12-31 — Bronstein's full algorithm (general algebraic functions, any level of the tower)

(Approved by the user 2026-12-31. This section is the living plan of the campaign; the progress log is at its end.)


### Context

`Integrate[f, x, Method -> "Bronstein"]` (`src/internal/bronstein/`) decides mixed integrands only when the algebraic part is **one simple radical** `y^n = a`. Anything else stops with `Integrate::incomplete`. Probed on v0.7639:

| Integrand | Today (pinned method) |
|---|---|
| `Sqrt[Log[x] + Sqrt[Log[x]]]/(x (1 + Log[x]))`, `D[Sqrt[1 + Sqrt[1 + E^x]], x]` | incomplete: nested radicals |
| `D[Sqrt[x + Sqrt[1 + x]] Log[x], x]` | incomplete: nested radicals |
| `Log[1 + Sqrt[Log[x]]]/x`, `E^Sqrt[x + Sqrt[x]]` | incomplete: radical inside a kernel |

The Trager engine already handles general curves `F(x, y) = 0`. This campaign does the same for Bronstein: Theorems 1 and 2 of the 1990 paper, i.e. integration **and** the Risch equation over any finite algebraic extension of `k(θ)`, recursively.

**Your decisions (2026-12-31)**
- **Scope:** full recursion; algebraic functions at any level of the tower.
- **Constants:** Q, number fields (including I) and symbolic parameters.
- **Cascade:** Automatic always uses it. I read this as on by default, with no opt-in switch, from the first phase that answers anything. It stays inside the existing `$BronsteinCascadeBudget` (10 s), as every decision stage does.

**Done means:** every integrand in scope ends in a verified antiderivative or a certified "not elementary". `Integrate::incomplete` remains only for a documented, ratcheted list of sites.

**References.** [B90] Bronstein 1990 (journal pages; PDF page = journal − 116), [B89] the 1989 outline, [B91] "The Risch Differential Equation on an Algebraic Curve" (already in the repo root), [T] Trager 1984.

### Design

#### 1. One coefficient field for everything below θ

By the primitive element theorem, every lower level is `k = Q(params, x, t_1..t_r)[α]/(μ)`. The single generator α absorbs lower algebraic functions **and** algebraic constants. This is exactly `fieldFn[vars, {α, μ, θ}]` (`trager/Field.m`), and its FLINT kernels (`src/poly/ffield/`) already accept a μ with coefficients in the vars. HNF, weak Popov, ideals and `principalGenerator` therefore run unchanged.

A new record `DField` adds the differential structure: monomials with `Dt_i`, `Dα = -μ^D(α)/μ'(α)`, the constant field, real surface values, and the tower decomposition used for recursion.

#### 2. Four oracles per level, mutually recursive

| Oracle | Question | Used by |
|---|---|---|
| `INT` | `∫a` elementary over k? | the final element of k |
| `LI` | `a = v' + Σ c_i w_i` with constants c_i ([B90] E0) | residues and the algebraic part at θ = ∞, log case |
| `PRDE` | `z' + f z = Σ c_i g_i` ([B90] R) | special places, exp case; Theorem 2 |
| `PLD` | `f = m η' + v'/v` up to a rational factor | order bounds, [B90] Def. 3.1–3.2; monomial test |

- Each is implemented **once** for "k(θ) plus a curve" and calls the same oracles over `k(α_p)`, the residue field of a place. The recursion terminates because the number of monomials strictly drops.
- **The base case is the same code.** x is a primitive monomial with `Dx = 1` over the constants, where the oracles are trivial. This supplies the missing parametric Risch equation over a general curve. `INT` at the base is `TragerIntegrateCurve`.
- When k is purely transcendental, the oracles delegate to the existing C builtins (`Risch`RischDECertified`, `Risch`ParametricRischDE`, `Integrate`RischTranscendental`).

#### 3. The integration step over `k(θ, y)`, F(θ, y) = 0

1. **Curve** from the integrand's algebraic atoms (reuse `Surface.m`, θ in the role of x). Test regularity with `dimL1`. If k is not algebraically closed in K, move the extension into α.
2. **Integral basis**, normal at θ = ∞, and the connection matrix `E w_i' = Σ M_ij w_j` for the tower derivation.
3. **Hermite reduction** at normal places: Trager's coupled system (S), [B90] Prop. 2.2. θ is kept out in the exponential case.
4. **Residue criterion**, [B90] Prop. 2.9. A non-constant root of R(z) is a certificate, reached before any Puiseux work.
5. **Special places**, by Puiseux series over k:
   - *Log (θ = ∞):* Def. 2.10 through `LI`, one per place.
   - *Exp (θ = 0, ∞):* replace θ by `θ^(1/ℓ)` to remove ramification, then one `PRDE` per negative coefficient (Prop. 2.17); residues by Def. 2.21. When η is a combination of logarithms, use pp. 155–157.
6. **Logarithmic part:** Q-basis of the residues, divisor ideals, torsion by specialisation (§4), `principalGenerator`.
7. **Algebraic part**, log case: Prop. 2.14's degree bounds and the linear system over k. What remains lies in k and goes to `INT`.
8. **Verification:** exact identity `D(F) = f` in K, then `PossibleZeroQ` on the surface form. Failure is an Internal error, never an answer.

#### 4. Torsion

Specialise params, x and the t_i to rationals. If α is present, the image curve lies over a number field, which `generalTorsionOrder` already supports. Injectivity on torsion is Theorem T4 of `TRAGER_PARAMETERS.md` §22.2; it needs extending to an algebraic k. Residues are carried across by replacing G with `G·(∂D/∂θ)/D' mod D`, as `Specialize.m` does now. The generic principality test is still the decision.

#### 5. Existing routes keep priority

The simple-radical shapes run first and are untouched. The general engine starts only where they answer Incomplete or Unimplemented, so current answers and timings cannot change. A test hook `Bronstein`$GeneralCurves` (mirroring `Trager`$GeneralCurves`) forces the general engine, for differential testing.

### Phases (each releasable: tests, docs, version bump, tag)

**Phase 0 — groundwork and go/no-go spikes**
- [ ] Append this plan as a dated section of `BRONSTEIN_PLAN.md`; add a `tasks/todo.md` section.
- [ ] Restore theory sections E1/E2 and the open-lemma list to `bronstein_extensions.tex`. Commit `d2b4da80a` dropped about 650 lines; recover them from `064ff769a` and keep that commit's new lemma.
- [ ] Spike A: basis, HNF and generator on 6 curves over `Q(x)`, `Q(x,t)` and `Q(x)(√x)`; record times.
- [ ] Spike B: Puiseux at θ = ∞ over the same fields.
- [ ] If either is over 30 s on degree-4 curves, move that kernel to C before Phase 1.

**Phase 1 — differential field and curve layer**
- [ ] `DField.m`: record, derivation, zero test, trace, primitive-element merge.
- [ ] Factorisation over `k = Q(vars)(α)` by Trager's norm method. Needed because `FactorList[t^2 - x, Extension -> Sqrt[x]]` does not split today.
- [ ] Extend Round 2 (`ParamBasis.m`) to fields with an extension; it declines them now.
- [ ] Give the general record a derivation: one helper replaces the ~10 hard-coded `D[·, z]` sites (`CurveGeneral.m`, `Arithmetic.m`, `Hermite.m`, `GeneralPipeline.m`), defaulting to d/dz so Trager is unchanged.

**Phase 2 — normal places** (first user-visible release)
- [ ] `GeneralHermite.m`, `GeneralResidues.m`; front end accepts nested radicals, non-cyclic composita and `Root` objects over a transcendental k.
- [ ] Outcomes: Hermite-only answers and resultant certificates. [B90] p. 138 must certify through `z^4 + 4x z^3 + 8x^2 z^2 + 8x^3 z + 5x^4`.
- [ ] Wire into the cascade: extend `cascade_gate_bronstein` (`src/calculus/integrate.c`).

**Phase 3 — Puiseux places over k**
- [ ] `Places.m`: Newton–Puiseux with rational (Galois-class) places: ramification, residue field, truncated series of any element, at θ = ∞ and θ = 0. Checked against `PuiseuxSeries` over Q and against `Puiseux.m` for radicals.

**Phase 4 — Theorem 1 over transcendental k**
- [ ] Oracles over `k(α_p)` with one algebraic step; `GeneralSpecial.m`, `GeneralLogPart.m`, `GeneralTorsion.m`, `GeneralAlgebraicPart.m`.
- [ ] Every integrand with a general curve on top of a transcendental tower is decided.

**Phase 5 — Theorem 2: the Risch equation on a general curve**
- [ ] `GeneralRDE.m`: order bounds (Props. 3.3–3.5), the integral equation (Prop. 3.7), constant-coefficient constraints (Lemma 3.8), the coefficient recursion of pp. 165–170; parametric throughout.
- [ ] Use [B91]'s rational denominator bound where the per-place bound would need large residue fields.

**Phase 6 — full recursion**
- [ ] `GeneralTower.m`: algebraic functions in the middle of the tower and inside kernels. Monomial admission by the structure theorem over algebraic k, generalising `brDFSpan`.
- [ ] Generalise `BaseTower.m`'s base from `Y^m = G` to any curve through `DField`.
- [ ] `Log[1 + Sqrt[Log[x]]]/x` and `E^Sqrt[x + Sqrt[x]]` are decided; close register entries G-mid-1 and G-ht-3.

**Phase 7 — constants**
- [ ] Number fields and I on every general route; trig through `TrigToExp`.
- [ ] Symbolic parameters, generic verdicts; `Integrate`$CascadeParameters` gains `"Bronstein"` by default. It was left out because about 110 answers came back much larger, so those must be fixed in presentation first.
- [ ] Transcendental constants (`Log[2]`, `Pi`): answers allowed, certificates demoted, since their independence is not provable.

**Phase 8 — hardening and close-out**
- [ ] Adversarial review rounds, FriCAS comparison, performance pass, presentation (`realForm`), book section and index, shootout benchmarks re-run.

### Critical files

| Area | Files |
|---|---|
| New | `src/internal/bronstein/`: `DField.m`, `GeneralCurve.m`, `GeneralHermite.m`, `GeneralResidues.m`, `Places.m`, `GeneralSpecial.m`, `GeneralLogPart.m`, `GeneralTorsion.m`, `GeneralAlgebraicPart.m`, `GeneralRDE.m`, `GeneralTower.m`, `GeneralIntegrate.m` |
| Extended | `bronstein/{Bronstein,Pipeline,Tower,BaseTower}.m`; `trager/{Field,ParamBasis,CurveGeneral,Arithmetic,Hermite,GeneralPipeline,Surface}.m` |
| C | `src/calculus/integrate.c` (gate, docstrings only); `src/poly/ffield/` only if a spike or profile calls for it |
| Reused as is | `trager/{Ideal,Normalize,PrincipalGen,TorsionGeneral}.m`, the failure protocol in `trager/Common.m`, `bronstein/Specialize.m`'s residue transfer |

### Soundness rules

- "Not elementary" is raised only where a cited theorem applies and every sub-decision was certified. An undecided oracle gives Unimplemented, never "no".
- These need new proofs in `docs/notes/bronstein_extensions.tex` **before** their code, each with an independent adversarial review: specialisation of torsion over algebraic k (§4), the oracles over residue fields and descent by trace, monomial admission over algebraic k, and genericity in parameters.
- Trager's own certificates ("pole at infinity", "nonzero holomorphic differential") are false in a tower and must not be reachable from the new code.

### Risks

- **Expression growth over `Q(params, x, t…)(α)`** is the main one. Trager over Q(params) already runs 10–20× slower on some families. Mitigations: certificates first, Puiseux only when needed, native kernels, spikes before commitment. Hard cases may still exceed the cascade's 10 s and be answered only by the explicit method.
- **Shared engine.** Phase 1 touches Trager's general-curve code; its suites gate every commit there.
- **Working tree.** `src/compile/autocompile.c` is modified by other work; I will stage only my own files.

### Verification

- **Unit tests for every routine**, `.m` and C, in new `tests/test_bronstein_general_*.c` suites; `make check-bronstein-coverage` enforces it.
- **Paper examples:** [B90] pp. 134, 138, 139, 147, 158 and the [B91] example `(2 + 2 Sqrt[x^3 + 1]) E^(…)/x`, exact.
- **Differential test:** force the general engine on simple-radical integrands from benchmarks 256, 262 and 263. Its verdicts must agree with the existing engine. This is the strongest check available, since both decide the same problem by different code.
- **Random stress** (`tools/bronstein_stress/gen.m`): derivatives of random elements of nested, compositum and mid-tower fields must come back verified; every "not elementary" is cross-checked with FriCAS where it decides. Target: 0 wrong, 0 false certificates.
- **Cascade A/B** against the previous tag at each release: no lost answers, no larger ones, timings recorded.
- **Per phase:** `make check-c99 check-messages check-bronstein-coverage check-bronstein-completeness`; `ctest -L integrate-family -LE nightly` on at most 8 cores; leak check; a no-FLINT build before each push.
- **Bookkeeping per release:** `docs/spec/builtins/calculus.md`, the week's changelog (`2026-12-28.md` this week), docstrings, `tests/bronstein_paper/{examples,open_gaps}.m`, version +0.0001 with a tag check first.

### Progress log (full algorithm)

- **2026-12-31, Phase 0.** Theory sections E1/E2 and the open-lemma list restored (dropped by
  `d2b4da80a`); Lemma E2off restated with its proof; the note builds without undefined references.
- **2026-12-31, Phases 1-6, first version.** `DField.m`, the general curve, Hermite, residue, place,
  log-part and algebraic-part files, `GeneralRDE.m` (one parametric Risch equation for every level) and
  the parametric logarithmic derivative. The engine runs after the single-radical routes of
  `Method -> "Bronstein"` and as the cascade stage `BronsteinGeneral`. G-mid-1, G-ht-1, G-ht-2 and G-ht-3
  are closed (examples GE-1 .. GE-8).
- **Open.** Torsion over an algebraic k (`GeneralLogPart:torsion-algebraic`); transcendental constants;
  `"Bronstein"` in `Integrate`$CascadeParameters`; answer size (`Sqrt[1 + Sqrt[Sin[x]]]/Cos[x]`: 9287
  leaves) and speed (`D[Sqrt[1 + Sqrt[Cos[x]]], x]`: 21 s); Part G's adversarial review.
- **2026-12-31, v0.7656.** Parameters on by default (`Integrate`$CascadeParameters` holds
  `"BronsteinGeneral"`). The second proof review found certificates that depended on the sign of a
  parameter; `tragerParamGuard` withdraws them (Lemmas G-branch, G-kummer of the note).
- **2026-12-31, v0.7662.** Dependent logarithms (`brDependentLogRetry`) and constants that are rational
  in disguise (`brHiddenRationalRoute`): answers only, never certificates. Algebraic integrands go to
  Trager's algorithm; `brFreeRadicalSplitOne` ends.
- **Lower-layer deficiency, routed around.** `Together` may leave a sum uncombined when a radical stands
  in a denominator: with `g = (1 + (1 + z/(2 Sqrt[1 + z])) Y)/(x + Y)`, `Together[(g + (g /. Y -> -Y))/2]`
  is still half a sum of two fractions, one over `x - Y` and one over `x + Y`. `brTogetherRadicals`
  writes the radicals as symbols first. The fault is in `Together`, not repaired.
- **Open after v0.7662.** Torsion over an algebraic k (as above); `E^x^2` plus a hidden zero constant
  (undecided, since the zero is only numerical); large answers on a compositum of
  degree 6 when `ownLogand` does not apply (corpus `E-co-5` plus `1/x`); `G5-1` (35 s) and `G5-3` (time-out).
- **2026-12-31, benchmarks on v0.7662** (Mathilda only, 30 s, against the published run of 2026-11-26 on
  v0.6750). 256: Automatic 302 -> 305 antiderivatives, Bronstein 211 -> 214, nothing lost. 264: 500 of 500
  in both. 260: 111 antiderivatives and 154 certificates (Bronstein) as before; its 4 undecided cases now
  run into the time limit. 257: `cM-3-86` lost by Automatic (not by this campaign: v0.7640 does not have it).
- **2026-12-31, v0.7673.** An integrand that is zero on part of its domain is undecided (user decision):
  `integrate_vanishes_on_region` withdraws the certificate of every method at the C boundary; the package
  entries keep the region-local one. Open: integrands elementary but nonzero on a region; Automatic answers
  `(Log[E^x] - x) E^x^2` by 0, right for real x only (`PossibleZeroQ[Log[E^x] - x]` is True).
- **2026-12-31, v0.7673.** `brRadicalBaseRoute`: a radical of one linear polynomial below the monomials is
  the variable of the general engine (user report, over 100 s -> 7 s). Two or more bases (`Sqrt[x]` beside
  `Sqrt[1 + x]`) or a quadratic one still make the bottom field algebraic.


## 2027-01-02 -- Campaign II: close the ratchet, native tangents

(Approved plan, copied verbatim; progress log at the end of this section.)


### Context

`Method -> "Bronstein"` is meant to be a complete decision procedure: every in-scope integrand ends as a verified antiderivative or a certified "not elementary". Today:

- The ratchet `make check-bronstein-completeness` holds **68 throwUnimplemented sites (94 places) and 26 uncertain C Risch DE paths**. "Done" = both BASELINEs empty.
- Tangents are native only for `Tan`/`Tanh`. Sin/Cos go through TrigToExp, and several tangents, the parametric RDE with a tangent at the top, and the general engine (DField) still fall back to exponentials.

This campaign closes the seven gap groups from the review:

1. Ch. 7 in C
2. dependent towers
3. general-engine torsion and residue fields
4. special places
5. constant fields
6. hardening and performance
7. independent certificate checks

It also closes the tangent gaps.

**User decisions (2027-01-02):**
- **Tangents:** the tangent gaps are in scope.
- **Transcendental constants (Log[2], Pi, E):** certified **under Schanuel's conjecture**. They are treated as independent transcendentals once provable relations are normalised away. `Integrate::nonelem` is issued, and the docs and witness state the hypothesis.
- **Certificate checks:** an internal replayable **proof witness** per certificate, re-verified by a small independent checker. No external CAS in pipelines.
- **Performance:** nothing already inside the 10 s cascade budget may leave it. No case over 30 s under `Method -> "Bronstein"`. No regression on benchmarks 256/257/260/264, checked by A/B against the previous tag.

**Reading the exploration.** About 8 of the 26 C marks reduce to one missing piece. C has no Bronstein §7.1 ParamRischDE: `rde_tower_param` (`integrate_risch_rde.c:3566`) runs the ordinary solver with symbolic c_i. It also has no §7.2 m-term LimitedIntegrate with new logarithms reduced by the structure theorem. `rc_limited_integrate_prim` (rde:1929) and `rt_limited_field_integrate_std` (`risch_field_integrate.c:2201`) handle one η only, and the new-log proof `rt_newlog_certificate` (fi:1694) covers only Log[u], u ∈ C(x). The `.m` oracles (`Oracles:rde`, `AlgebraicPart:undecided`, `Special:rde`, `Residues:special-value`, `Pipeline:transcendental`) inherit those undecided answers. So Phase 1 is the keystone.

### Cross-cutting rules (every phase)

- **Theory first.** Each new certificate path gets a lemma with proof in `docs/notes/bronstein_extensions.tex` (new sections T21+, G9+), then an independent adversarial-review subagent, **before** the code issues certificates. Every earlier review round found a false certificate; see the lessons of 2026-11-14 and 11-17 in `tasks/lessons.md`.
- **Certificates carry witnesses (item 7, built in Phase 0).** The checker must accept a certificate before it is issued. A checker rejection is Internal, never a verdict.
- **An undecided oracle is Unimplemented, never "no".** A ratchet line is deleted in the same commit as the code that closes it.
- **Bookkeeping, per release (each phase is one or more releases):**
  - tests, `docs/spec/builtins/calculus.md`, and the week's changelog `docs/spec/changelog/2026-12-28.md`, or from Jan 4 `2027-01-04.md` plus a row in `Mathilda_spec.md`;
  - entries in `tests/bronstein_paper/{examples,open_gaps}.m`;
  - version +0.0001, checking tags right before the bump (ls-remote), then tag and push;
  - a no-FLINT compile before the push;
  - stage only our own hunks.
- **Kernels stay efficient.**
  - New C goes in new files rather than growing `integrate_risch_rde.c` (3659 lines). Plan: `risch_param.c` (§7.1), `risch_limited.c` (§7.2), `risch_tan_structure.c`.
  - Evaluator-free kernels poll deadlines and run under `abort_protect_push`, per the memory note on evaluator-free kernels.
  - Each phase ends with a profile of its corpus against the budget.

### Phase 0: groundwork, witness checker, stress harness

- Append this plan as a dated section to `src/internal/bronstein/BRONSTEIN_PLAN.md`; add a section to `tasks/todo.md`; save the Schanuel decision as a memory.
- **Witness format.** Certificates go out as `{"not elementary", reason, witness}`, where the witness is an Association with `"kind"`, data and `"hypotheses"` (e.g. `"Schanuel"`, `"generic parameters"`). The sites are `throwNonElementary` in `trager/Common.m` and the C `rde_cert` scopes, which get a witness buffer. Kinds:
  - `resultant` (R(z) plus a non-constant root factor);
  - `rde-nosolution` (the equation, the degree bound and the inconsistent linear system);
  - `torsion` (primes, orders, reductions);
  - `special-place` (the Puiseux data and the failing RDE or LI);
  - `limited-integrate`, `structure-span`, `tan-coupled`.
- **Checker** `Bronstein`CheckCertificate[f, x, witness]`, in the new file `src/internal/bronstein/Witness.m`.
  - It shares no code with the decider beyond core arithmetic.
  - It recomputes each claim from f: the tower from f, the resultant, the linear-system rank by `RowReduce`, and the degree bounds from the stated inequalities.
  - It is wired into both `Integrate` boundaries (`try_bronstein` in `src/calculus/integrate.c`). A failure becomes Internal plus `Integrate::incomplete`.
  - Existing certificate sites are migrated kind by kind.
- **Stress harness.** Reuse what exists; don't build new drivers:
  - `tools/bronstein_stress/{gen.m,run.m,stress.py}`, which exits 1 on FALSE_CERT/WRONG/CRASH;
  - `tools/bronstein_hunts/run.sh` (16 C-decision hunts, with `solo.py`/`blocking.py` ranking marks);
  - `tests/bronstein_general_corpus/` (399 cases plus `fuzz.py`).

  Add new `FAMILY=` values to `gen.m`, one per campaign area, and new hunts in `bronstein_hunts/`. Specifically:
  - **False-certificate hunts:** derivatives of random elementary elements. These must never be certified. One family per constant-field kind: Q, Q(i), number field, params, params+constants, transcendental constants, tangents.
  - **Non-elementary-by-construction families** with a known verdict.
  - **Differential tests:** the general engine against the single-radical routes; native tangent against Moebius against TrigToExp.
  - An RSS cap per probe; at most 8 cores.
  - Seeded and recorded; a nightly ctest `bronstein_stress_nightly` (label `nightly`, `integrate-family`).
- **Baseline.** Record benchmarks 256/257/260/264 and the hunts' timings on the current tag. Every later phase is A/B'd against this.

### Phase 1: Ch. 7 in C (item 1, plus the parametric tangent top)

Implement the book's algorithms as written, in `src/calculus/risch_param.c` and `risch_limited.c`:

- **§7.1 ParamRischDE:** ParamRdeNormalDenominator, ParamRdeSpecialDenominator (exp/prim/tan), ParamRdeBoundDegree (base/prim/exp/nonlinear), ParSPDE, ParamPolyRischDENoCancel1/2/3, ParamPolyRischDECancel (prim, exp, **tan**). Constant constraints are solved by exact linear algebra over C. This is what "c_i are constants" demands; we keep `rt_solve_ansatz` semantics. It replaces `rde_tower_param` as the parametric entry point (`rde_solve_param_ext`, fi:2842, keeps its signature).
- **Tangent top:** a parametric real/imaginary split with the unknowns marked as unknowns (fixes `rc_conj`). `rde_cancel_tan` calls `rc_cancel_tan` (`risch_coupled.c:305`), generalised from C(x) to a tower. That is full CoupledDECancelTan (§8.4), and it closes both CancelTan marks.
- **§7.2 LimitedIntegrate** with m terms (LimitedIntegrateReduce; the primitive, exponential and tangent cases), used by `rde_bound_degree_prim`, `rde_polyrischde_cancel`, `rt_limited_prim` and `rt_limited_field_integrate_std`.
- **New logarithms.** `rt_newlog_certificate` is generalised via the structure theorem (`risch_rational_span`, `risch_structure.c:833`): a new log is elementary-admissible iff its derivative is in the Q-span (Thm 9.3.x). Covered cases: a log of a tower variable, exponential towers, non-constant coefficients (which reduce to an LI with a parameter), and li and non-adjacent exponentials at the bottom coefficient.
- **Closes in BASELINE_C:** PolyRischDECancel, RdeBoundDegreePrim (2), tower D H = c, the three LimitedIntegrate entries, LimitedIntegrate(prim) bottom, parametric: hypertangent top, the two CancelTan entries, "ArcTan over a complex tower" (through the Q(i) span), RdeSpecialDenomTan PLD, RdeBoundDegreeTan.
- **Closes in BASELINE_M:** Oracles:rde, AlgebraicPart:undecided, RDE:base-undecided, Special:rde, Residues:special-value, Residues:infinity-limited, LimitedIntegrate:logrel, Pipeline:transcendental.
- **Tests:** a new suite `tests/test_risch_param.c` that runs every book example in Ch. 7 and every subroutine. The C coverage gate is `check-bronstein-coverage`.

### Phase 2: dependent towers and the tangent structure theorem (item 2)

In C, in `risch_tower.c` (`rt_tower_build_elim`, :1886):
- non-integer exponent coefficients, by re-basing the exponential lattice, with E^(1/n) as a radical level handed to the general engine;
- rational (non-integer) offsets;
- region-local log constants, carried as a locally constant symbol (E6a-style κ);
- elimination of dependent Liouvillian primitives (the analogue of step 8).

Tangent structure theorem, in the new file `risch_tan_structure.c`:
- tangents Tan[u_j] are dependent iff the 2iu_j and the logs/exponentials are Q-dependent (through θ_j = E^(2iu_j)); `Tan[n u]` is rewritten as a rational function of `Tan[u]` (and Tanh likewise);
- this removes the restriction "tower: more than one tangent" and "another tangent level below".

In `.m`: `Tower:logrel`, `Tower:exprel`, `Tower:reducible-log` (always κ-mode), and the BaseTower `Tower:dependent-*` / `span-undecided` sites (OL2, OL6), using Phase 1's stronger span. `DField:span` likewise.

C marks closed: tower/decide dependent monomials, Liouvillian level (2), more than one tangent, split tangent, another tangent level below.

### Phase 3: constant fields (item 5, Schanuel)

- **Constant normaliser** (new, `src/internal/bronstein/Constants.m`): rewrite transcendental constants into a basis.
  - Logs of rationals become Z-combinations of Log[p] for primes p; E^(q Log r) and I Pi relations are applied (E^(I Pi) = -1).
  - Pi with I is handled through Log[-1].
  - Root objects become the algebraic generator α.
  - The remaining constants τ_1..τ_n are **independent transcendental parameters** under Schanuel; the witness's `"hypotheses"` gets "Schanuel".
- Lemma E2off (tex l.3203) is extended from one constant to n under Schanuel (a new lemma, reviewed).
- **Parameters together with Q(i)/radical constants:** the base field Q(θ)(p) as `fieldFn` with an extension in the general engine (TRAGER_PARAMETERS §26.4 item 1) and in the C RDE (the exact tower mode `g_rde_talg` over Q(θ)(params)).
- **Closes:** DField:constants / exp-offset / log-offset, Tower:complex, Tower:algebraic-constant, Tower:not-algebraic, Tower:radicand-not-rational, BaseTower:constants, Trager/Bronstein:parameters-with-constants, Pipeline:parameter-field-value, Residues:gaussian-kappa, the C "decide: transcendental constant", base/tower algebraic-constant marks, G-adv-c1.
- The docstring and `calculus.md` state that verdicts over transcendental constants assume Schanuel.

### Phase 4: general engine (item 3) and tangents in DField

- **Torsion over an algebraic k = Q(s)(α).** First Lemma G-spec-alg: specialisation at s0 with μ(s0) squarefree and the embedding fixed, then an adversarial review. Then the code: an analogue of `generalParamPointCtx` that maps α to a root over the number field Q(α0), rebuilds the record over `fieldNF` (`paramSpecializedField`, `TorsionModP.m:593`) and runs `generalTorsionOrder`. The exact test is `principalGenerator` of N0·D over k. This replaces the multiples-2..6 fallback (`GeneralLogPart.m:176–183`). Closes `GeneralLogPart:torsion-algebraic` (corpus L-nf9, L-ali).
- **Residue field above degree 24:** a RootSum / per-orbit log part over the irreducible factors of R(Z), so the splitting field is never formed (`GeneralLogPart:residue-field`).
- `GeneralRDE:pld` (a) is covered by Phase 1/2's span; (b) retries at other rational points.
- `DField:sample` and `DField:branch`: resample the point and raise the precision. `DField:degenerate-kernel`: simplify earlier.
- **Tangent monomials in DField:** kind Tan/Tanh with Dt = a(1+σt²), special places t = ±i (±1), following Hypertangent.m's Shape A/B analysis, generalised to any curve. The general engine then stops sending tangents through TrigToExp.

### Phase 5: special places (item 4)

- `Divisors:multi-ramified` (E5: d = gcd(e, m) places above a special point) and `LogPart:weights` (E6e, weights ≥ 2 at an exponential's special places, Def 2.21): theory sections, then code.
- **Handover instead of duplication.** The general engine (`brGeneralRoute`, Pipeline.m:520–536) already runs after every Incomplete/Unimplemented/Internal from the single-radical body. When it also fails, the user still sees the original site's reason. So a single-radical site whose class the general engine decides is turned into an explicit `throwHandoff[site]`. The ratchet stops counting it only once:
  - (a) the general engine's verdict on that class is covered by a proved lemma;
  - (b) the differential test (single-radical vs `Bronstein`$GeneralCurves = True`) agrees on the site's stress family.

  Candidates: `Curve:radical-content`, `Curve:radical-of-k`, `Residues:radical-value`, `Residues:nonrational`, `LogPart:special-radical`, `Tower:radical-in-kernel`, `Tower:radical-mid-tower`, `Tower:cyclic-compositum`, `Tower:compositum-undecided`, `BaseTower:radicand-in-tower`, `BaseTower:curve-not-reduced`, `BaseTower:radical-spelling`, `BaseCurve/BaseAlgebraic:curve-not-reduced`, `TorsionModP:frame-root`. The early Automatic stage (`brGeneralQ[]` False) keeps its speed: a handoff there defers to `$BronsteinGeneralStage`, as today.
- **Implemented in the single-radical route, because it is faster there and the general engine hits the same theory:**
  - the BaseTower I2/OL3/OL5 sites: `irrational-log`, `rootsum-logand`, `pld-irrational-above` (Liouville with RootSum/ArcTan log parts via the Q(α) constant field of Phase 3), `root0`, `pld-undecided` and `li-undecided` (Phase 1/2 span);
  - `RDEAlgebraic:undecided` (E1choice/E1inf through Phase 1's PRDE).
- `Residues:infinity-limited`, `Residues:special-value`, `Special:rde` and `AlgebraicPart:undecided` close with Phase 1. `TorsionModP:radical-budget` closes with Phase 4 torsion (the general fallback then decides).

### Phase 6: native Sin/Cos (tangent front end)

- **Half-angle route** in `Hypertangent.m` before TrigToExp: Sin[u] = 2t/(1+t²), Cos[u] = (1−t²)/(1+t²) with t = Tan[u/2], when the arguments share a Q-lattice. Sec/Csc/Cot likewise; the hyperbolic functions by Tanh[u/2].
- **Presentation:** write the answer back in Sin/Cos where that is smaller, and make it continuous across t = ∞ (poles of Tan[u/2]), reusing the Trager SI II ch15 continuity machinery.
- ArcTan/ArcSin kept as primitive monomials (D ArcTan[u] = u'/(1+u²)) instead of Log over Q(i), in the C tower and DField.
- Acceptance: `Sin[x]/(1+Cos[x])` → `-Log[1+Cos[x]]` (or the Tan[x/2] form), real; `1/(2+Sin[x])` real; `Sqrt[1+Sin[x]] Tan[x]` with no exponentials.

### Phase 7: hardening and performance (item 6), close-out

- Adversarial reviews, each by an independent subagent generating elementary-by-construction and certified families:
  - the general engine (Part G);
  - Phases 1–6's certificate paths;
  - the witness checker.
- **Performance:**
  - G5-1 (35 s) and G5-3 (time-out);
  - `D[Sqrt[1+Sqrt[Cos[x]]],x]` (21 s);
  - the 9287-leaf answer;
  - `Sqrt[Tan[x]]+Sqrt[Tanh[x]]` (8.6 s);
  - G-nf-10 (15/40 time-outs).
  - Profile, then move hot kernels to C: Puiseux, residue-field arithmetic, norms (`kNorm`).
- Re-run shootout benchmarks 256/257/260/262/263/264 against the Phase 0 baseline. Update the book section and its index. Add lessons.
- **Done:** BASELINE_M and BASELINE_C are empty except a documented list of genuine CAS failures (`CAS_FAILURE_MARKS`); the throwUnimplemented class is deleted; hunts show 0 wrong and 0 false certificates.

### Execution order

- **Dependencies:** Phase 0 → Phase 1 (the keystone; most later closings depend on its PRDE/LI/span) → Phases 2 and 3 (independent files: C tower / `Constants.m`; these can run as parallel worktree agents, integrated serially with the version bumps) → Phases 4 and 5 → Phase 6 → Phase 7.
- Each phase ends with its ratchet lines deleted, its hunts green, and the A/B inside the performance bar, then a release.
- The existing nightly ctests `bronstein_stress`, `bronstein_cascade_stress`, `bronstein_open_gaps_stress` and `integration_compact_stress` gate every phase alongside the new families.

### Critical files

- **C:** `src/calculus/{integrate_risch_rde,risch_field_integrate,risch_tower,risch_structure,risch_coupled,risch_hypertangent,integrate_risch_transcendental,integrate}.c`; new `risch_param.c`, `risch_limited.c`, `risch_tan_structure.c`.
- **.m:** `src/internal/bronstein/{Tower,BaseTower,DField,GeneralLogPart,GeneralRDE,GeneralIntegrate,Oracles,Hypertangent,Pipeline,Residues,Divisors,LogPart,Special}.m`; new `Witness.m`, `Constants.m`; `src/internal/trager/{Common,TorsionGeneral,TorsionModP,GeneralPipeline,Field}.m`.
- **Tools and tests:** `tools/check_bronstein_completeness.py` (the ratchet), `tools/bronstein_stress/`, `tools/bronstein_hunts/`, `tests/bronstein_paper/`, new `tests/test_risch_param.c`, `test_bronstein_witness.c`, `test_bronstein_constants.c`, `test_risch_tan_structure.c`.
- **Theory:** `docs/notes/bronstein_extensions.tex`.

### Verification (per phase)

- `make -j8`, then `make check-c99 check-messages check-bronstein-completeness` (the baseline only shrinks) and `check-bronstein-coverage`.
- `ctest -L integrate-family -LE nightly -j8`, plus the new suites.
- Seeded hunts of 2000+ cases per constant-field kind: 0 wrong, 0 false certificates; every certificate accepted by `CheckCertificate`.
- The differential tests agree.
- A/B against the previous tag: no lost answers, no larger answers, timings inside the performance bar.
- `leaks --atExit` on the new suites; a no-FLINT build before each push.
- The paper examples (`tests/bronstein_paper/run.m`, ctest `bronstein_paper_examples`) still pass.

### Progress log (campaign II)

- **2027-01-02, Phase 0 started.** Plan approved; memory and todo section written.
- **2027-01-02, v0.7758 (Phase 0, part 1).** Witness gate in `failToList` (`trager/Witness.m`), kinds
  `resultant-radical` and `relay`; `Trager`$LastCertificate`, `Bronstein`CheckCertificate`; ratchet
  `make check-certificate-witnesses` (61 sites, 11 witnessed, baseline 50); suite `bronstein_witness_tests`;
  Part W of the note. Stress families `FAMILY=c2`. **c2 baseline** (seeds 1-3, 54 cases, 30 s):
  43 OK, 6/6 non-elementary certified (unwitnessed: RDE and special-place certificates), 0 FALSE_CERT,
  0 WRONG; open: 4 DECLINE `c2e-transc` ("radicand is not rational in the tower (symbolic parameter)":
  Pi, E, Log[2] in a radicand -> Phase 3), 1 TIMEOUT `c2e-nested` (`(E^x^2 - x - 1)^(1/3) Sqrt[x]`
  derivative -> Phase 4/7). integrate-family: all pass except the pre-existing
  `integration_shootout_harness_tests` (local Maxima broken: SBCL core built for another host).
  Next: Phase 0 part 2 (RDE witnesses come with Phase 1), then Phase 1.
- **2027-01-02, v0.7761 (Phase 1, part 1).** [SI] §7.2 in the C Risch DE. The cancellation case with
  `-b` a log-derivative and `D H = c` are decided by `rde_cancel_linear` (Lemma T21.1). RdeBoundDegreePrim's
  limited integration and the field integrator's theta^{>=1} coefficients over a logarithm are solved as
  parametric Risch DEs (T21.2). New builtin `Risch`LimitedIntegrate`. The adversarial review found no false
  certificate in the new decision (about 2,400 cases solvable by construction). It did find name collisions
  of the internal `rm*` symbols with user symbols, which gave false certificates and wrong answers; they are
  now `Risch`Private``. Hunts: 26 -> 25 undecided, 0 false certificates. Their blockers are now constant
  fields (algebraic constants 10, transcendental constants 5: Phase 3) and several tangents (Phase 2). The
  marks `log-derivative branch integral undecided` / `antidifferentiation D H = c` remain only as the exits
  where both the linear decision and the fallback are undecided. Coverage limit (review): the field
  integrator's new parametric branch is never reached by the hunts (the elementary route decides first).
- **2027-01-02, v0.7769 (Phase 3, step 1).** Transcendental constants beside logarithmic kernels, under Schanuel's
  conjecture (Lemma T25.1): Log of rationals normalised to primes, rational contents split off log arguments, Pi/Log[p]/E^a
  as parameters, and no constant may enter the tower while the decision runs (g_rt_no_new_constants; derivations of
  Erf-type levels are written in the parameters). The review found 70 Erf-class false certificates in the first version;
  they are fixed. Hunts: 16 undecided (from 22). Next: step 2, algebraic constants beside parameters (the base solver's
  exact mode over Q(i)(theta)(params)).
- **2027-01-02, v0.7766, v0.7768 (Phase 1, part 4).** v0.7766: a use-after-free in rt_li_pinned_c (the RischDeriv
  borrows the rules it was built from). v0.7767: several new logarithms at once: the leftovers are reduced over a basis
  grown modulo the tower (Lemma T24.1). The review's two older false-certificate classes are fixed: a RootSum's bound log,
  and ArcTanh taken for the ArcTan obstruction. Status 0 now requires a pure log/exp tower. The hunts show Phase 1 is no
  longer the blocker: all 22 undecided cases carry Phase 2/3 marks (constants, tangent levels).
- **2027-01-02, v0.7765 (Phase 1, part 3).** The θ^0 coefficient over li(u) with Log u directly
  below: the residue at Log u = 0 pins the one candidate c (Lemma T23.1, `rt_li_pinned_c`). If c is not
  constant that is a certificate, otherwise one integration of r - c η decides, in its own decision
  scope. PolyRischDECancelTan over data carrying I: the CRT route through q(i) and q(-i) (Lemma T22.2).
  The adversarial review, about 8,400 cases, found no false certificate; its two scope findings are fixed.
- **2027-01-02, v0.7764 (Phase 1, part 2).** The parametric Risch DE over a hypertangent top: NoCancel2/3
  drop offending top terms that carry unknowns; PolyRischDECancelTan solves its k(i) equation in parametric
  mode and splits the complex fresh unknowns and their constraints into real and imaginary parts
  (`rde_par_realify`). Lemma T22.1: any particular k(i) solution decides. So the uniqueness mark is gone; the
  homogeneous case cannot occur for a monomial anyway. **Regression found and fixed:** v0.7761 sent a tangent
  top's `D H = c` to the log/exp-only linear pass, which certified `RischDECertified[0, D[x Tan[x]^2], x,
  {Tan[x]}]` "NoSolution". That case now goes to NoCancel2 (Lemma T22.0), and the pass stops if given a tangent
  top. `Integrate` did not reach that state. BASELINE_C 26 -> 23. Stress `tools/bronstein_stress/partan.m`:
  360 parametric equations over tangent towers, all decided, 0 wrong, 0 false certificates.
  **Lesson:** a lemma's hypotheses (here "primitive or hyperexponential top") must be checked at every
  call site when a route is widened; the adversarial review missed this one because none of its
  families put a Tan top under `b = 0`.
