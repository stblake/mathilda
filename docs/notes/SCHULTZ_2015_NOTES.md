# Schultz 2015 vs our Trager engine: what it changes and what to take

Source: D. Schultz, *Trager's algorithm for integration of algebraic functions
revisited* (32 pp.; file "IntegrationOnCurves"). Read in full. The manuscript is
**undated and unpublished**: no journal, no arXiv number, no date on the title
page; the PDF was created 2016-12-07, and "2015" is only the conventional
citation (Combot 2021 cites it as "[n.d.]"). Every page reference below is to
that PDF.
Cited below as [S]; Trager's 1984 thesis as [T]. Our side: `src/internal/trager/*.m`
and `docs/notes/TRAGER_PLAN.md` § "General curves F(x, y) = 0".

**Short version.** [S] is mostly a reorganisation of [T] around a *normal
integral basis in x* and a two-ideal divisor representation (finite + infinite).
That lets it skip the change of variable x = a + 1/z and the "no residue at a
branch place" assumption. It adds **no new torsion algorithm**: it uses
reduction mod p, the Weil bound, and the p-power compatibility of two primes,
all from [T]. The parts that are new to us and cheap are a sharper good-reduction
test (squarefree shape of Norm(div(dx)^∞)), a two-prime nonelementarity argument
we can implement directly, and the decomposition into function-algebra
components. Nothing in [S] contradicts our δ_α or our shift. Its δ(z) is the same
divisor, built from different pieces.

---

## 1. Claimed improvements over Trager ([S] §3.2, §4 intro)

[S] objects first to [T]'s algebraic part (§3.1): [T] assumes the integrand has
**no poles at infinite places**, enforced by X = 1/(x − x₀) with x₀ not under a
pole and not a branch point. [S] removes this in §4.3.

It then lists **three** weaknesses of [T]'s log part (§3.2, p.5):
1. [T] does not work with an integral basis when it builds the log terms.
2. [T] assumes **branch places carry no residue**. This is enforced by a change of
   model, after which "a recomputation of an integral basis" is needed. [S] calls
   that "a blemish".
3. [T] uses **two-element ideal representations**, which [S] calls "uncomfortable".
   [S] replaces them with HNF ideal bases.

It also flags (3.5) that the residues must be split over a **Q-basis** of their
span. Its example is ∫2(3x³−10x²+4x+2)/((2x−1)(x³−2x²+1)√(x³+1)) = √2 log(…).
Here neither A₁/B₁ nor A₂/B₂ is torsion, but A₁²A₂/(B₁²B₂) is. FriCAS misses this
integral. **We already do this** (`qBasis` in `Residues.m`, assembly in
`TragerLogTerms.m`).

---

## 2. The improvements one by one

### 2.1 Divisors as a pair of ideals; no shift ([S] §4.1, Lemmas 4.1–4.2, Thm 4.3)

- **Replaces:** [T]'s X = 1/(x − x₀) change of variable (our `generalShiftPoint`,
  `shiftedCurve`, `Shift.m`).
- **Data structure.** A divisor D is a pair of fractional ideals
  D^∞ ⊂ K (an O^∞-ideal, where O^∞ is the integral closure of k[x]) and
  D_∞ (an O_∞-ideal, where O_∞ is the integral closure of k[[1/x]], the local
  ring at ∞ restricted to rational functions). Each is an n×n matrix over k(x)
  in a fixed **normal integral basis** η₁..η_n with exponents δ_i. Concretely,
  (a_ij) gives the D^∞ basis in terms of η, and (b_ij) gives the D_∞ basis in
  terms of x^{−δ_j}η_j. Both are kept in HNF: k[x] HNF for the first, and
  k[[1/x]] HNF with monomial diagonal for the second. Arithmetic is per ideal:
  product, quotient, sum and intersection correspond to +, −, min and max of
  orders. The norm is det(a)·k[x] and det(b)·k[[1/x]].
- **Normal basis of a divisor (Lemma 4.1, = Hess 2001 Thm 5.1/Cor 5.5).** There
  is a k[x]-basis φ_i of D^∞ such that ψ_i = x^{−d_i}φ_i is a k[[1/x]]-basis of
  D_∞. Then ℜ(D) := D^∞ ∩ D_∞ = L(D⁻¹) has k-basis {x^j φ_i : 0 ≤ j ≤ −d_i}, and
  Σd_i − deg D = n + c(g−1). The d_i come from the "reduction algorithm" ([S]
  §7.3; Hess Cor 4.4): k[x]-unimodular row operations plus k[[1/x]]-unimodular
  column operations, which bring the change-of-basis matrix to diagonal powers
  of x.
- **Dual divisor (Lemma 4.2).** The trace-dual basis φ̄ with Tr(φ_i φ̄_j) = δ_ij,
  and ψ̄_i = x^{d_i−2}φ̄_i. This gives D̄ = (D·div(dx))⁻¹ and hence div(dx).
- **Shift removed?** Yes. **Normal basis at infinity removed?** **No.** It is
  *essential* in [S]: every degree test (Lemma 4.4, 5.1), the Hermite bound at
  ∞ (4.9), the residues at ∞ (4.11) and principality all read the δ_i. [S]
  obtains it as Lemma 7.5. It computes the integral closure of k[x] (Round 2,
  Lemma 7.6) and the integral closure of k[[1/x]] (the same algorithm at 1/x,
  where the discriminant is a power of 1/x). The change-of-basis matrix M between
  them is then run through the reduction algorithm.
- **Invariants for free (4.5).** c = #{i : δ_i = 0} is the degree of the exact
  constant field over k, and Σδ_i = n + c(g − 1). **We already use this** with
  c = 1: `CurveGeneral.m` sets genus = Σδ − n + 1 and dimL1 = #{δ_i = 0}. Small
  fix: when dimL1 > 1 the genus is (Σδ − n)/c + 1, not Σδ − n + 1. We decline in
  that case anyway (`GeneralPipeline.m:177`).

### 2.2 Algebraic (Hermite) part with poles at infinity ([S] §4.3, Lemma 4.4–4.5, eqs 4.6–4.9)

- Lemma 4.4. Write ω = Σ a_i/b η_i dx with gcd(b, a₁..a_n) = 1. Then
  (1) ord_P ω ≥ −1 at every finite place iff b is squarefree;
  (2) ord_P ω ≥ −1 at every infinite place iff deg a_i + δ_i < deg b for all i.
  This is the "proper fraction" criterion.
- Finite places are handled by [T]'s Hermite step unchanged: a_i ≡ −l·U·V'·f_i +
  T Σ_j f_j M_ji (mod V), with ET = UV, E | UV, and Eη_i' = Σ M_ij η_j
  (Lemma 4.5 = [T] Lemma 4.1). This is exactly our `hermiteSolveGeneral` (Md/E).
- **New step at ∞ (4.7–4.9).** If (2) fails, solve ∫Σ(a_i/b)η_i = Σ f_i η_i +
  ∫Σ(g_i/b)η_i for **polynomials** f_i, g_i, as one linear system over k:
  a_i = b f_i' + T Σ_j f_j M_ji + g_i (b = ET). The bounds are
  deg f_i ≤ N − δ_i with N = max_i(deg a_i + δ_i + 1 − deg b), and
  deg g_i < deg b − δ_i. If there is no solution the integral is nonelementary.
  This is sound: once finite poles are simple, the algebraic part u must lie
  in O^∞.
- **Infinity:** handled in x directly by this linear system. There is no second
  Hermite at z = 0. [S] notes that the finite reduction can push poles to ∞,
  which is why the ∞ step comes second. (§5, Lemma 5.2's proof, does swap to
  ξ = 1/x and runs Hermite at ξ = 0 when it needs to.)

### 2.3 Locating simple poles by ramification ([S] Lemma 4.6)

- D_l is the divisor of all places with ramification index exactly l, each with
  multiplicity 1. It is defined over k.
- Algorithm: compute div(dx) as the inverse of the dual of the trivial divisor.
  Take E(x) = squarefree part of Norm(div(dx)^∞). Then
  A₁^∞ = E·O^∞, B₁ = A₁/div(dx)^∞; A₁_∞ = (1/x)O_∞, B₁_∞ = div(dx)_∞⁻¹/A₁_∞;
  A_{n+1} = A_n/B_n, B_{n+1} = B_n + A_{n+1}; D_n = B_n/B_{n+1}.
  (The proof shows A_{n+1} = Π_{r(P)>n} P^{r(P)−n} and B_{n+1} = Π_{r(P)>n} P.)
- (D₁)^∞ = b·O^∞ / (b·O^∞ + (D₂²)^∞(D₃³)^∞⋯) restricts to the places over roots
  of b.
- Example 6.1 (x³y + x + y³ = 0, normal basis 1, y, y² with δ = 0, 2, 3, g = 3)
  gives worked HNF matrices for D₁, D₂, D₃. It is a usable test fixture. (Its
  bullet list says 4x³ + 27 where 4x⁷ + 27 is meant; see §2.10.)

### 2.4 Residues and residue divisors ([S] §4.4, eqs 4.10–4.11)

Start from ω = Σ(a_i/b)η_i dx with b squarefree and deg a_i + δ_i < deg b.
- Finite place P over a root x₀ of b, ramification r, local parameter x = x₀ + t^r:
  res_P = r·(Σa_iη_i / b')|_P. At infinite places (x = t^{−r}):
  res_P = −r·(x Σ a_iη_i / b)|_P.
- **Residue divisor, one per ramification index r**, with each place at
  multiplicity 1:
  δ_r(z)^∞ = (b'z − rΣa_iη_i)O^∞ + bO^∞ + (D_r)^∞,
  δ_r(z)_∞ = (b z/x^{deg b} + r Σ a_i x^{1+δ_i}/x^{deg b} · η_i/x^{δ_i})O_∞ + (D_r)_∞.
  Then δ(z) = Π_r δ_r(z), and z is the **actual residue**.
- **Residue polynomials:**
  (4.10) Res_x(Norm(b'z − rΣa_iη_i), Norm(bO^∞ + (D_r)^∞)) = 0;
  (4.11) Res_{1/x}(Norm(…∞ form…), Norm((D_r)_∞)) = 0. In (4.11), if the power
  of 1/x is positive you take the constant term of the first norm; otherwise
  the equation is trivial. Example 6.2 gives z² − 324 at ∞.
- The log part then proceeds as in §3.2: take a Q-basis b_j of the residues, set
  Δ_j = Π_i δ(z_i)^{m_ij}, and find c_j with Δ_j^{c_j} = div(F_j). The answer is
  ∫ = Σ (b_j/c_j) log F_j + ∫θ, and it is elementary iff θ = 0.

**Comparison with our δ_α (no contradiction).** Our δ_α = ⟨D⟩ + J_α^n with
J_α = ⟨D, G − αD'⟩. It groups places by the *value* α = (G/D')(p) and gives each
place multiplicity r_p. [S] groups by the *residue* z = r·α and gives multiplicity
1, using D_r to separate ramification indices. So Σ_α α·δ_α = Σ_z z·δ(z) =
Σ_p res_p·p, and because r_p ∈ Z_{>0} the Q-basis coordinates agree:
a_j(z) = r·a_j(α). Ours needs neither div(dx), nor D_r, nor one resultant per r.
Our R(Z) = Res_z(Norm(Z D' − G), D) is (4.10) with r = 1 and without the D_r
factor, and its roots are the α's. **Keep ours.** [S] confirms the underlying
identity res_p = r_p·(G/D')(p), and confirms that bO + (b'z − rG)O alone is not
enough at branch places. Our J_α^n + ⟨D⟩ does that truncation without D_r.
One cost to watch: J_α^n with n = deg_y F. Raising to r_max = max ramification
(available from D_l, or from the Newton polygon of F at the roots of D) gives the
same divisor and smaller ideal powers.

### 2.5 Principality ([S] Lemma 4.1 applied to D of degree 0; Example 6.2)

A degree-0 divisor D is principal iff some exponent d_i ≤ 0 in its normal basis.
The generator is then the φ_i with d_i = 0. This is the same test as [T] Ch 6 §1
and as our `principalGenerator` (`PrincipalGen.m`: a row of the ideal, made
normal at ∞, with k_i ≥ 0). Only the sign convention differs. **Nothing new.**
Example 6.2 (y² = x(x+5)(x−4)(x−3), residues ±18 at the two places at ∞) shows
the table of normal bases for (δ(18)/δ(−18))^k, k = 1..3. The third power has
exponent 0, which gives the generator x³ + 2x² − 15x − 18 + (x+3)y. It is a good
fixture: ∫(18x+5)y/(x(x+5)(x−4)(x−3)) = 6 log(…) + 35∫(first kind).

### 2.6 Torsion ([S] §4.2, Example 6.3, intro example)

- Reduce K and D mod a prime of good reduction, to GF(q). The order of D̄ is at
  most #Jac(GF(q)) ≤ (√q + 1)^{2g} (Weil).
- **p-power compatibility:** if D has finite order N, then N = ord(D̄_p)·p^a for
  some a ≥ 0. With two primes, 24·11^a = 39·13^b has no solution, so D is not
  torsion and the integral is NONELEMENTARY (Example 6.3: ∫(2x²−x)/√(x⁶+6(x−1)³)).
  If the equation has a unique solution, that is the **candidate order**, and it
  must still be tested over Q. The intro example (order 29 mod 3 and mod 5) is
  ∫(29x²+18x−3)/√(x⁶+4x⁵+6x⁴−12x³+33x²−16x), whose log argument has degree 29.
- **Good reduction ([S] §4.2 p.11, from Poteaux–Rybowicz, JSC 47(1), 2012):** (i) p > n; (ii) Δ(x) =
  monic generator of Norm(div(dx)^∞) "should be reducible mod p" (read: it
  reduces mod p, the leading coefficient and denominators are prime to p);
  (iii) **the squarefree factorisation shape of Δ is preserved mod p**, which
  keeps the genus constant. Counter-example: y² = x³ + px mod p.
- **Order computation over GF(q): not specified.** [S] just says "we find that
  it has order 24". There is no algorithm for #Jac, no baby-step giant-step and
  no bound better than Weil. So **[S] offers no better torsion bound or decision
  procedure than [T]**. Our planned Hess-2002 / Jac(C_p)(GF(q)) route is still
  the one to build. Our own suggestion: get #Jac(GF(q)) from the zeta function
  (point counts over GF(q^i), i ≤ g), then test only divisors of it, instead of
  multiplying up to the Weil bound.

### 2.7 "Failing in style": second-kind basis ([S] §5, Lemmas 5.1–5.5)

- Ω₁ (first kind), Ω₂ (residue-free), Ω₃ (≤ simple poles), Ω_ex, and the variants
  regular at finite places (^∞). Using a normal basis ε_i of the divisor I of
  places at ∞, with ρ_i ≥ 1, and dual bases η̄, ε̄:
  - Lemma 5.1 is the dual-basis analogue of 4.4: regular at ∞ iff
    deg a_i + 2 − δ_i ≤ deg b.
  - Lemma 5.2: dim Ω₁ = g and dim Ω₃^∞ = g + m − 1, where m is the number of
    places at ∞. The residues at ∞ are removed by a k-linear solve against a
    basis π of Ω₃^∞/Ω₁.
  - Lemma 5.3: ω = df + ω₂^∞ + ω₃.
  - Lemma 5.5: a k-rational basis γ₁..γ_g of Ω₂^∞/(Ω_ex^∞ + Ω₃^∞) can be chosen
    from S = {x^{l+ρ_i−1} ε̄_i dx}, made independent modulo the span of
    T = {[l x^{l−1}]_i ε̄_i dx + Σ_j [x^l M_ij]_j ε̄_j dx}. Here M is the matrix of
    dη_i in the ε̄ basis, [·]_i truncates below x^{ρ_i−1}, and r = max δ_i.
- Result: any integral becomes algebraic + Σc_iγ_i (second kind) + logs +
  first-kind remainder, all over k (Examples 6.1, 6.2). This is the generalised
  Legendre F/E reduction. Third-kind normalisation is not done.
- Relevance: **presentation of nonelementary remainders** (an unevaluated
  ∫ in a canonical basis instead of a bare decline). It is not needed for
  deciding elementarity.

### 2.8 Function algebras / zero divisors ([S] §7.1–7.2, Lemmas 7.2–7.4)

- Integrands such as √(x²), or composita like (y₁²−x)²−x with y₂⁴−x, live in an
  étale algebra (a "function algebra": reduced, finite-dimensional over k(x)).
  These are not fields.
- Compositum: in the matrix form, take the products e_i f_j; in the polynomial
  form, T(y) = Res_{y₁}(T₁(y₁), T₂(y − l y₁)) squarefree, primitive element
  l y₁ + y₂ (Cohen Prop 2.1.7).
- **Components = dimension of the constants = #{δ_i = 0}** in the normal
  integral basis (Lemma 7.4). Indicator functions (idempotents) come from the
  values of the constant basis elements at the places over x = 0. Integrate on
  each component, then recombine with the idempotents. Example (7.1)–(7.2):
  ∫y dx on (y²−x)(y³−x) = 0.
- Excluded: an integrand that does not reduce to every component (∫dx/(x+√(x²))).

### 2.9 Integral basis ([S] §7.3, Lemmas 7.5–7.6, Ex. 7.7)

[T]'s Round 2, the textbook version. We use van Hoeij (`src/alg_curves/`), so
the only part worth taking is Lemma 7.5: a normal basis built from two integral
closures plus the reduction algorithm. We would need that only if we dropped the
shift.

### 2.10 Errata and caveats

- **Of [T], per [S]:** the two hidden assumptions (no poles at ∞, no residue at
  branch places) and the basis recomputation they force (§3.1–3.2). [T] does not
  split residues over Q-linear relations; [S] blames FriCAS's failures on (3.5)
  and on its overcomplicated answers (∫(x+√(x²+x))/(x²+x) at a branch place).
  [S] states no mathematical error in [T].
- **Of [S] itself** (checked; page numbers of the PDF):
  - **p.2, the order-29 answer:** the coefficient of x^21 in the degree-29
    logand is **45004902**, not 4500490 (a dropped digit). With it,
    p² − q²(x⁶ + 4x⁵ + 6x⁴ − 12x³ + 33x² − 16x) = 2^54 exactly (the Pell
    equation the paper mentions), checked in Mathilda; with the printed value
    the difference is a polynomial of degree 50.
  - **p.4:** "the divisor A^29/B^28 is principal" should be (A/B)^29 = A^29/B^29;
    a principal divisor has degree 0.
  - **p.11, §4.2:** "Δ should be *reducible* mod p" means "should *reduce*"
    (p-integral, leading coefficient prime to p).
  - **p.11, §4.3:** "removal of poles of order greater than 2" should be
    "greater than 1" (the text on p.12 says 1).
  - **p.13, (4.7) system:** a_i = ET f_i' + T Σ_j f_j **M_{j,i}** + g_i, not
    M_{i,j}: with E dη_i = Σ_j M_{i,j} η_j, the coefficient of η_i in
    d(Σ f_j η_j) is f_i' + Σ_j f_j M_{j,i}/E (as in the finite-place equation
    on p.13 just above it).
  - **p.15:** "the integration may proceed as in Section 2" should be
    Section 3 (§3.2 is the log part).
  - **p.22, Ex. 6.1:** "one place with r = 1 and another with r = 2 over each of
    the roots of 4x³ + 27" should be 4x⁷ + 27. disc_y(x³y + x + y³) =
    −x²(4x⁷ + 27), the paper's own D₁, D₂ matrices carry x⁷ + 27/4, and
    Riemann–Hurwitz needs seven such points: 2g − 2 = −6 + 7 + 2 + 1 = 4.
  - **p.31, Ex. 7.7:** "the third iteration does improve on this" should read
    "does **not** improve", hence the basis is integral.
  - **References:** Hess [5] is F. Hess, *Computing Riemann–Roch spaces in
    algebraic function fields and related topics*, J. Symbolic Comput.
    **33**(4) (2002), 425–445 (printed: "(2001) 11, 1–000").
  - Looser points: (4.11)'s "take the constant term" is loose (re-derive before
    use); Lemma 4.6 mixes ^∞/_∞ in B₁.
  - **p.7 fixture:** the integrand of "∫(x + √(x²+x))/(x²+x) = 2 log(x + √(x²+x))"
    lacks a term: d/dx 2 log(x + √(x²+x)) = (x + 1 + √(x²+x))/(x² + x). The
    printed one omits 1/(x² + x).
  The implementation (in a commercial CAS) is partial; the paper is an
  unrefereed manuscript.
- **Implicit cost:** the whole log part assumes k is extended by every residue,
  so it computes in k(z₁..z_k). [S] calls this "the computationally intractable
  step" for the Q-basis matrix m. That matches our residue-field tower cost.

---

## 3. Adoption for Mathilda

Ranked by (benefit to us) / (implementation cost), given the general record,
`hermiteSolveGeneral`, our δ_α, `principalGenerator`, and the radical-case
`TorsionModP.m`.

1. **Wire mod-p torsion to general curves with [S]'s good-reduction test.**
   **Status: done** (v0.7037, `TorsionGeneral.m`): good primes per [S] §4.2 /
   [T] pp.66–69 (same genus and absolute irreducibility of the GF(p) record),
   the two-prime rule, class numbers from the zeta function (place counts,
   later Kedlaya L-polynomials), one exact principality test over Q. The plan
   below is kept as written.
   *Benefit: very high.* This replaces the `generalTorsionCap[] = 4` decline,
   which is the stage's main source of non-answers, with a decision.
   *Cost: moderate*, because most of it exists (`goodPrime`, `orderModP`,
   `torsionOrder`, `weilBound`, `pPart`). Changes:
   - `TorsionModP.m`: add a general-curve `goodPrime` branch with the
     conditions p > n, lc_y F and the basis denominators (`den`, `E`) nonzero
     mod p, and the squarefree-factorisation shape of disc_y F (a multiple of
     Norm(div(dx)^∞)) or of `E` preserved mod p. The genus recomputed on the
     reduced record must equal B["genus"].
   - `CurveGeneral.m`: `generalCurve` over GF(p). The plan already extends the
     van Hoeij engine to GF(p).
   - `Jacobian.m`: `jacOrder` / `jacMinimalOrder` on a general record. The order
     test is `principalGenerator` over GF(q), run on multiples bounded by Weil.
   - `GeneralPipeline.m` `generalLogPart`: replace the `While[Nj < cap]` loop
     with candidate order from 2+ primes ([S] Ex. 6.3 p-power rule) → test that N
     over Q → NonElementary certificate when the p-power equations are
     inconsistent.
   - Later, the Hess 2002 / zeta-function #Jac step makes ord(D̄) cheap for
     larger q.
2. **Fixtures from [S].** **Status: done** (`tests/test_trager_schultz2015.c`,
   with Combot 2021's I1–I5). *Benefit: high (correctness). Cost: trivial.* Add to
   `tests/`:
   - Ex. 6.2: ∫√(x(x+5)(x−4)(x−3)), and the order-3 log at ∞.
   - Ex. 6.3: nonelementary via mod 11 / mod 13.
   - The intro order-29 integral, which exercises torsion > cap.
   - (3.5): the √2·log Q-relation.
   - ∫(x + 1 + √(x²+x))/(x²+x) = 2 log(x+√(x²+x)) (the integrand corrected; [S]
     prints it without the 1/(x²+x) term), a residue at a branch place, which
     exercises δ_α directly. Its simple-answer form is a presentation target.
   - Ex. 6.1 basis/δ/genus for `generalCurve` (x³y + x + y³, genus 3).
   - (7.2): ∫y dx on (y²−x)(y³−x).
3. **Ramification-bounded δ_α power.** **Status: done**: `residueDivisorIdeal`
   takes e = the largest ramification index over the roots of D_α
   (`residueSupport`), 1 when they are unramified. *Benefit: medium (perf). Cost: low.* In
   `GeneralPipeline.m` `residueDivisorIdeal` (and `idealPower` in `Ideal.m`),
   use J_α^{e} with e = max ramification over the roots of D, from the Newton
   polygon / Puiseux cycle data, instead of e = n. Same divisor, smaller HNF
   entries.
4. **Genus for c > 1 and component splitting ([S] (4.5), Lemma 7.4).**
   **Status: partly done** (v0.7041, [T] Ch 3, the constant field K₀,
   `integrateGeneralCurveK0`): the genus is (Σδ − n)/c + 1 and a curve
   irreducible over Q but not absolutely irreducible is integrated over K₀.
   Function algebras (zero divisors, [S] §7.2) and the idempotent recombination
   are not done.
   *Benefit: medium.* Towers whose primitive-element curve is not absolutely
   irreducible currently decline at `GeneralPipeline.m:177`.
   *Cost: medium.* Fix the genus to (Σδ − n)/c + 1 in `CurveGeneral.m`. Then use
   the δ_i = 0 basis elements as constants, factor F over k(constants)
   (Lemma 7.4(P): gcd_y(T, τ₁..τ_r)), integrate per component, and recombine with
   the idempotents in `GeneralPipeline.m` `integrateGeneralCurve`. Our
   alternative is absolute factorisation of F directly, which is simpler but
   loses the k-rational recombination.
5. **Hermite at ∞ as one linear system (4.7–4.9).** *Benefit: low for us*: after
   the shift, x = ∞ is z = 0, a finite place, and our coupled congruence
   already covers it. *Cost: low–medium.* Worth it only as a **cheap
   pre-check** in the *unshifted* model: Lemma 4.4(2) / (4.9) says early whether
   the integrand is "proper". Do not adopt it as a replacement.
6. **Second-kind basis for nonelementary output (§5).** *Benefit: medium for
   output quality* (an elliptic-style canonical remainder instead of a decline).
   *Cost: high*: dual bases, the divisor of places at ∞ with its normal basis,
   Lemma 5.5's span computation. Defer. If adopted, it goes in a new
   `SecondKind.m` called from `generalAntiderivative` on a NonElementary
   remainder.
7. **Drop the shift: two-ideal divisors and residues at ∞ (§4.1, 4.11, Lemma 4.6,
   7.5).** *Benefit: low–medium.* Answers stay in x with no back-substitution, and
   there is no a ∉ {roots of lc, disc, den} search. *Cost: high.* It needs the
   integral closure at 1/x, the reduction algorithm, dual-basis div(dx), D_l, a
   second residue resultant per r, and a rewrite of `Ideal.m`, `Normalize.m`,
   `Shift.m`, `PrincipalGen.m` and `GeneralPipeline.m` to carry
   (D^∞, D_∞) pairs. **Not recommended.** Our shift already gives what [S]'s
   machinery gives (infinity ordinary, power basis local at ∞, one HNF ideal per
   divisor), and our δ_α already removes [T]'s branch-place assumption without a
   change of model.

**Flags.**
- **δ_α: consistent.** [S]'s δ_r(z) is the same divisor, bookkept by actual
  residue with multiplicity 1 per place and stratified by D_r. Ours bookkeeps by
  α = (G/D')(p) with multiplicity r_p. Σ α·δ_α = Σ z·δ(z). Our R(Z) is [S]'s
  (4.10) without the per-r split.
- **Shift: consistent.** [S]'s only objection is that [T]'s shift forces a basis
  *recomputation* after the fact. We compute the van Hoeij basis once, on the
  shifted model, so the objection does not apply. Our choice of a (avoiding
  lc_y F, disc_y F and den) meets [S] §3.1's stated requirements for x₀. If the
  δ_α J^n construction ever failed a fixture, [S]'s D_r-stratified δ_r(z) is a
  rigorous fallback. It is better than [T]'s random X + mY.
- **Genus formula:** `CurveGeneral.m` assumes c = 1 (correct whenever dimL1 = 1,
  which is the only case we accept).
