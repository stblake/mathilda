# Hess 2002 — Riemann–Roch spaces and divisor reduction: notes for Trager P7b

F. Hess, *Computing Riemann–Roch spaces in algebraic function fields and related
topics*, J. Symbolic Comput. 33 (2002) 425–445. Section/result numbers below are the
paper's. Notation: F/k a function field, x separating, n = [F : k(x)],
S = places over x = ∞.

* `O_fin` = Cl(k[x], F), the finite maximal order (Hess writes o^S); our van Hoeij
  integral basis w_1..w_n.
* `O_inf` = Cl(o_∞, F), the infinite maximal order (Hess writes o_S), where
  o_∞ = {f ∈ k(x) : deg f ≤ 0} is the valuation ring at ∞ (larger than k[1/x], §3.1).

**Scope warning.** The paper gives (a) L(D) via reduced bases, (b) divisor reduction
and unique class representatives, and (c) the principal-divisor / class-equality test.
It does **not** give an algorithm for #Cl^0(F/GF(q)) (L-polynomial, zeta) or for the
order of a class. §9's last paragraph defers class-group structure, discrete logs and
S-units to Hess's 1999 thesis and a "forthcoming paper". §2 below is standard Weil-zeta
theory, labelled as **not from Hess**, joined to Hess's primitives.

---

## 1. Divisors as ideal pairs, and L(D) by reduction over k[x]

**Representation (Prop 5.3).** Places of F/k correspond, preserving valuations, to the
primes of `O_fin` (finite places) together with the primes of `O_inf` (places over ∞).
This gives an isomorphism D ↦ (D_fin, D_inf) from divisors to the product of the two
fractional-ideal groups, and

    L(D) = (D_fin)^{-1} ∩ (D_inf)^{-1}            (Prop 5.3(iii))

Hess stores the **inverses** (the "ideal representation", §6). The other form is a
"free representation" (a formal sum of places). Switching from free to ideal means
multiplying out prime powers; switching back means factoring the ideals.

**Shifts (Remark 5.4).** D + r(x)_0 ↔ (x^r D_fin, D_inf); D + r(x)_∞ ↔ (D_fin, x^{-r} D_inf).
Twisting by (x)_∞ therefore only rescales the infinite ideal.

**Normal form (Cor 4.3, 4.4).** For M ∈ k(x)^{n×n} there are unimodular T1 ∈ o_∞^{n×n}
and T2 ∈ k[x]^{n×n}, and unique integers d_1 ≥ … ≥ d_n, with
T1 M T2 = diag(x^{-d_j}). T2 comes from the column reduction alone, and T1 is never
needed. The column degree of column j of M·T2 is −d_j.

**Reduced = "Popov" (Lemma 4.1).** A basis v_1..v_m, ordered by rising column degree,
is reduced iff any of the following holds:
- (i) the leading-coefficient vectors hc(v_i) are k-linearly independent. With deg x = 1
  this is the plain "leading coefficient matrix has full rank" (column-reduced, weak
  Popov) test.
- (ii) deg(Σ λ_i v_i) = max deg(λ_i v_i) for all λ_i ∈ k[x].
- (iii) the v_i realise the successive minima.
- (iv) for deg x = 1, Σ deg v_i = deg det.

**Reduction step.** Add a k[x]-combination of the other columns to v_i so that its column
degree drops. Each step lowers Σ deg v_i, which is bounded below by deg det, so the
process terminates. Remark 4.6: this is generalised polynomial division, the function
field analogue of LLL. For worked numbers, see Example 4.5 (column degrees sum to 5,
det degree 4; one step reduces it). Write M = M0/d with M0 polynomial and reduce M0;
no series are needed (text after Ex 4.5).

**Theorem 5.1 / Def 5.2.** For each D there are unique d_1 ≥ … ≥ d_n (the k[x]-invariants
|D|_i) and k(x)-independent v_1..v_n with

    L(D + r(x)_∞) has k-basis { x^j v_i : 1 ≤ i ≤ n, 0 ≤ j ≤ d_i + r }   for all r ∈ Z.

So dim L(D) = Σ_{d_i ≥ 0} (d_i + 1), and L(D) ≠ 0 iff d_1 ≥ 0.

**Algorithm 6.1 (Riemann–Roch I).**
1. Find a k[x]-basis v'_1..v'_n of D_fin^{-1} and an o_∞-basis b'_1..b'_n of D_inf^{-1}.
2. Find M ∈ k(x)^{n×n} with (b')·M = (v').
3. Column-reduce M (Cor 4.3) to get T2 and the d_j. Then (v_1..v_n) = (v')·T2.
4. Output the "short" form (v_i, d_i) or the "long" form (all x^j v_i).

Example 6.3 works y² = x³ + 1 over Q with D = 3∞ − P1. It is a good unit test.

**Inputs this needs, and what we already have.**
- k[x]-basis of D_fin^{-1}: the inverse of our finite HNF ideal (`idealInverse`, Ideal.m).
- o_∞-basis of D_inf^{-1}. When D has no support at infinity, D_inf = O_inf. A basis
  **normal at infinity** (`normalizeAtInfinity`, Normalize.m, Trager Ch 2 §3) gives
  O_inf = ⊕ o_∞ x^{-r_j} w_j, where r_j is the largest integer with x^{-r_j} w_j
  integral at ∞. So M is diagonal-times-coordinates, and the reduction is exactly
  Trager's normalisation applied to the rows of the ideal. In fact `normalizeAtInfinity`
  on an HNF ideal basis **is** step 3.
- When D has support over ∞ (needed if the reduction divisor A sits at infinity), we
  also need ideal arithmetic in `O_inf`. Our shifted models already avoid this: in
  GeneralPipeline, x = a + 1/z moves ∞ to an ordinary fibre, so every support point we
  create is finite in some model.

**Free checks.**
- Cor 5.5: Σ_i |D|_i = deg D + [k0:k](1 − g) − n. For D = 0 this gives the genus
  directly from the normal-at-infinity exponents: Σ|0|_i = 1 − g − n when k0 = k.
  Assert it on every reduction, mod p as well, as a cheap consistency check on the
  integral bases.
- Cor 5.6: g ≤ (C_f n(n−1) − 2(n − [k0:k])) / (2[k0:k]), with
  C_f = max ⌈deg a_i / i⌉. A plane curve with C_f = 1 gives (n−1)(n−2)/2.

Theorem 7.1 (§7) is the series-expansion view: d_i = −⌈log_q ‖v_i‖_D⌉, i.e. d_i is the
floor of min over places P_j | ∞ of (v_{P_j}(v_i) + c_j)/e_j (c_j the coefficient of
P_j in D). We do not need it; it is only an independent check of the d_i.

---

## 2. Order of Cl^0(C/GF(q)) and of a class — standard, NOT in Hess 2002

Hess supplies the group operations (§9: [D1] + [D2] = [D1 + D2]; zero test below).
Everything else here is textbook (Weil zeta; e.g. Stichtenoth Ch 5).

**h = #Cl^0 via the L-polynomial.** Assume k = GF(q) is the exact constant field and
g is the genus.
1. For r = 1..g compute N_r = #C̃(GF(q^r)), the number of degree-1 places of
   F·GF(q^r). Equivalently, find B_d = #places of degree d for d ≤ g; then
   N_r = Σ_{d | r} d·B_d.
2. Set S_r = N_r − q^r − 1. Write L(T) = Σ_{i=0}^{2g} a_i T^i with a_0 = 1. Newton's
   identities give i·a_i = Σ_{j=1}^{i} S_j a_{i−j} for i = 1..g. The functional equation
   a_{2g−i} = q^{g−i} a_i gives the rest.
3. h = L(1) = Σ a_i. Check: (√q − 1)^{2g} ≤ h ≤ (√q + 1)^{2g}. Genus 1 gives h = N_1.

**Counting N_r with our pieces.** For a ∈ GF(q^r) with disc_y F(a, y) ≠ 0 (an unramified
fibre where `O_fin` is locally k[x][y]), the places of degree 1 over x = a are the roots
of F(a, y) in GF(q^r). Only the finitely many bad fibres (roots of the discriminant,
and x = ∞) need the true decomposition. For those, use the prime-ideal decomposition of
the fibre in `O_fin` or `O_inf`: residue degree f over a point of degree e gives a place
of degree e·f. Kummer–Dedekind applies when the prime does not divide the index;
otherwise split the algebra O/πO given by the integral-basis multiplication table.
Cost is about Σ_{r ≤ g} q^r root-counts, ≈ q^g. That is fine for small p and g ≤ 3.
Pick p as small as is still good, since only p > deg_y F is required.

**Order of a given class [D], given h.** ord[D] divides h. Factor h = ∏ ℓ^e
(h ≤ (√q + 1)^{2g} is small). Set N = h; for each prime ℓ, while N/ℓ · D ~ 0, replace N
by N/ℓ. That costs O(ω(h) log h) zero tests, each a double-and-add N·D with reduction
(§3). Only **zero tests** are needed, not canonical forms or hashing. The fallback
without h is BSGS up to the Weil bound (√ of it), which needs canonical keys (§3,
Prop 8.2). That is what Jacobian.m's `jacOrderGens` does for Y^m = G.

**Back to Q (Trager Ch 6, our TorsionModP.m).** Reduction mod a good p is injective on
prime-to-p torsion. With two good primes p, q:
- if the prime-to-pq parts of o_p and o_q differ, D has infinite order (not elementary);
- otherwise N = n0 · p^{v_p(o_q)} · q^{v_q(o_p)}, and one exact principality test over Q
  (`principalGenerator`) decides.

Cheap screen: the prime-to-pq part of ord(D) divides gcd(h_p, h_q). If that gcd is 1,
the torsion candidates are only p- and q-powers.

---

## 3. Reduced divisors, uniqueness, and the fast N·D ~ 0 test

**Def 8.1.** Let deg A ≥ 1. D̃ is *maximally reduced along A* if D̃ ≥ 0 and
dim(D̃ − rA) = 0 for all r ≥ 1. A maximal reduction is D = D̃ + rA − (a). Properties:
- dim D̃ ≤ deg A;
- deg D̃ < g + deg A;
- all maximal reductions of D are D̃ + (b) for b ∈ L(D̃), i.e. a P^{dim D̃ − 1}(k) of them
  (text after Def 8.1).

**Prop 8.2 (uniqueness).** If **deg A = 1**, every class [D] has exactly one D̃
maximally reduced along A, and a unique r, with [D] = [D̃ + rA]. Proof: take the largest
r with dim(D − rA) = 1; the class then holds a single effective divisor. For deg 0:
[D] = [D̃ − deg(D̃) A], with 0 ≤ deg D̃ ≤ g, and **[D] = 0 iff D̃ = 0**.

Consequence (ours, from Def 8.1): D̃ does not contain A when A is a place. If D̃ ≥ A
then 1 ∈ L(D̃ − A), contradicting dim(D̃ − A) = 0. So with A = the unique place over ∞,
D̃ is determined by its finite ideal, and **class equality is HNF equality of finite
ideals**. Jacobian.m already uses this on Y^m = G frames; it is what makes `jacKey` a
valid BSGS key.

**Larger deg A (after Alg 8.5).** Over GF(q) a class has at most
(q^{deg A} − 1)/(q − 1) maximal reductions: bounded ambiguity. That is fine for zero
tests, but no use as hash keys.

**Elementary reduction (§8).** Subtract the largest multiple of A that keeps the
dimension positive, then take an element a of the Riemann–Roch space:
D̃ = (a) + D − rA. Two strategies:
- *degree reduction*: the maximal r with g ≤ deg(D − rA) < g + deg A. Not unique.
- *maximal reduction*: the maximal r with 0 < dim(D − rA) ≤ deg A, found by binary
  search over r. Unique when deg A = 1.

With **A = (x)_∞ no search is needed**: r = |D|_1, the largest k[x]-invariant (text after
Remark 8.6). By Remark 8.7, if (x)_∞ = eP then reducing by (x)_∞ is reducing by the
place P, with rational r and the same speed. That is the totally-ramified-frame trick of
Jacobian.m (deg G prime to m).

**Algorithm 8.5 (divisor reduction; double-and-add).** Input: A with deg A > 0, D in free
representation, and a strategy. Output: D̃ ≥ 0 with deg D̃ < g + deg A (ideal
representation), r, and elements a_i, b_{i,j}, with
D = D̃ + rA − Σ_i 2^i ((a_i) + Σ_j (b_{i,j})).
1. Write D = Σ_{i=0}^{m} 2^i D_i, where each D_i has coefficients ±1.
2. *Support reduction*: build each D_i one place at a time, applying an elementary
   reduction after each addition: D_i = D'_i + l_i A − Σ_j (b_{i,j}).
3. *Exponent reduction*, Horner style: D̃_{m+1} = 0, and
   2 D̃_{m−j} + D'_{m−j−1} = D̃_{m−j−1} + r_{m−j−1} A − (a_{m−j−1}) (eqs 8.3, 8.4).
4. r = Σ 2^i (r_i + l_i).

**Remark 8.6.** The cost is O(log h(D) · |supp D| · (n C_f deg(A) d)^α), where d is the
largest place degree. **Exponents cost only logarithmically.** For our purpose, N·D for
a fixed D of small support: double-and-add on the reduced class, with an elementary
reduction after each doubling or addition, costs O(log N) Riemann–Roch computations of
bounded height. Compare forming the ideal power I^N (Remark 6.2: Alg 6.1 is polynomial
in the height h(D) ~ N, exponential in log N). Our `idealPower` + `principalGenerator`
loop in GeneralPipeline is that slow route.

**Zero / equality test (§9).** [D1] = [D2] iff deg D1 = deg D2 and dim(D1 − D2) > 0. For a
degree-0 D: **D ~ 0 iff d_1 = |D|_1 ≥ 0** in Alg 6.1, and then v_1 (with x^0) is the
generator. On reduced representatives: N·D ~ 0 iff the reduced D̃ of N·D is 0, i.e.
L(D̃_N − deg(D̃_N)·A) ≠ 0 with deg D̃_N ≤ g.

Algorithm 8.8 (Riemann–Roch II): reduce along (x)_∞, then run Alg 6.1 on D̃ and
multiply back by a. Its basis elements are kept as power products (the "H" list of
Jacobian.m is exactly this compact representation of the generator).

---

## 4. Complexity remarks and pitfalls

- Everything is polynomial in C_f, n and h(D) (§2, Remark 6.2). No series, no
  Brill–Noether adjoints, **no constant field extensions** (§2). It works in any
  characteristic, provided the integral closures are computable.
- §3.2: integral bases are polynomial time over GF(q) (Chistov) and, via Round-2, over
  general k. They **only need extra structure when 0 < char k ≤ n** (perfect k,
  p-th roots). Our requirement p > deg_y F sidesteps this. Also require F mod p to stay
  separable in y: disc_y F ≢ 0 mod p.
- §8 assumes **k = k0, the exact constant field**. Cor 5.5 carries the factor [k0 : k].
  Mod p, the curve must stay absolutely irreducible with the same genus. Otherwise the
  constant field grows and L-polynomial counts change meaning. Genus.m's comparison of
  genera is the guard; Cor 5.5 on D = 0 gives the mod-p genus for free.
- **Degree-one place.** Prop 8.2's uniqueness (canonical keys for BSGS) needs deg A = 1.
  Over GF(p), N_1 ≥ p + 1 − 2g√p > 0 once p ≥ 4g² (Hasse–Weil, not from Hess). Failing
  that, either reduce along A = (x)_∞ (bounded ambiguity, still valid for zero tests and
  for the h-based order method) or move to GF(p^r). §8 also says the exponent of a
  global function field class can be of order q^g, which is why the log-height reduction
  matters.
- The class-group *order* and *structure* are not in this paper (§9 defers them to Hess
  1999).
- The o_∞ side: o_∞ is not k[1/x] (§3.1). An "infinite ideal" is a module over the
  valuation ring. In practice, compute over k[z] with z = 1/x and keep the z-primary
  part, or use a shifted model so that the places involved are finite.
- Matrices in k(x): clear denominators before reducing (after Ex 4.5), and reduce
  columns, i.e. ideal basis vectors.

---

## Recommended plan for Mathilda P7b

1. **A general-record Riemann–Roch kernel** `rrSpace[F, B, I]` (Alg 6.1, D with finite
   support): take `idealInverse` (Ideal.m), express it on the normal-at-infinity basis
   from `normalizeAtInfinity`, and column-reduce over F[x] (Lemma 4.1(i) test,
   Cor 4.3). It returns {d_i, v_i}. Reuse the existing `reducedRows` Popov code in
   Jacobian.m, which is the same reduction specialised to Y^m = G. Test it on Ex 6.3 and
   on Cor 5.5 (Σ|0|_i = 1 − g − n).
2. **Zero test** `rrZeroQ`: a degree-0 D is principal iff d_1 ≥ 0, with generator v_1.
   Cross-check it against `principalGenerator` (PrincipalGen.m) over Q and GF(p).
3. **Reduced classes on the general record** (generalising Jacobian.m): use A = one
   degree-1 place P (a finite place over GF(p) in the shifted x = a + 1/z model, a root
   of F(a, y) mod p), maximal reduction by binary search on r (Def 8.1, Prop 8.2). Store
   <|"J" -> I(−D̃), "d" -> deg D̃|>. Add = ideal product + reduce; double-and-add for N·D
   (Alg 8.5 steps 2–3). No ideal power I^N.
4. **Class number mod p** `classNumberModP[B_p]`: N_r for r ≤ g by root counting on
   unramified fibres, plus decomposition on the bad fibres and at ∞, then Newton
   identities to L(T) and h = L(1). Assert Hasse–Weil bounds and Cor 5.5 / Genus.m
   agreement.
5. **Order of [D] mod p**: if h_p is known, the h-stripping loop needs zero tests only
   (no unique keys, so A = (x)_∞ suffices when no degree-1 place exists). Otherwise use
   BSGS with `jacKey`-style HNF keys under the Weil bound (requires P of degree 1;
   choose p ≥ 4g² or a p with N_1 > 0).
6. **Wire into TorsionModP.m** for general curves: two good primes give o_p and o_q.
   Infinite order is a NonElementary certificate; otherwise one exact test of N·D over Q
   via `principalGenerator` (or the Q version of step 2). Remove `generalTorsionCap[]`
   (= 4) from GeneralPipeline.m.
7. Good-prime checks for general curves: p > deg_y F; disc_y F has the same degree and
   squarefree pattern mod p; the genus is preserved (Genus.m / Cor 5.5); residues map to
   distinct nonzero elements of GF(p) (as now).
8. Cost guard: q^g root counts for h. For g ≥ 4 or larger p, prefer BSGS (≈ q^{g/2}),
   or Trager's original linear search bounded by `weilBound`, and report through
   `throwDecline`, never a silent cap.
9. Keep the generator compact (an "H" product list, Alg 8.8) when lifting N·D to Q.
   Only the final exact test over Q needs an explicit generator.
