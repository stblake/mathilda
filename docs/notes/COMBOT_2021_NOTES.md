# Combot 2021 vs our Trager engine: what it proves, what it claims

Source: T. Combot, *Elementary Integration of Superelliptic Integrals*, ISSAC '21,
pp. 99–106, doi:10.1145/3452143.3465540. Read in full. Cited as [C]; Trager's
thesis as [T]; Schultz's manuscript as [S] (see `SCHULTZ_2015_NOTES.md`). Our side:
`src/internal/trager/*.m` (radical engine `Pipeline.m`, torsion `TorsionModP.m`,
class arithmetic `Jacobian.m`; general curves `GeneralPipeline.m`,
`TorsionGeneral.m`). Fixtures: `tests/test_trager_schultz2015.c`, group `combot`.

**Scope.** ∫P/(Q S^(1/k)) dx with P, Q, S ∈ K[x], K = Q(ξ), ξ a primitive k-th
root of unity, S squarefree and gcd(deg S, k) = 1. The last condition makes every
ramified point, infinity included, totally ramified with one place over it, and it
rules out residues at infinity. A cyclic-cover subcase of what we handle.

---

## 1. What the paper proves and what it only claims

- **Hermite reduction (Prop. 1).** Proved. An elementary integrand always
  reduces; a failure proves nonelementarity. Standard ([T], Bronstein).
- **TraceIntegrals (Prop. 2, 3).** Proved. The trace integrals S_α over K(α)
  have residues in Z[ξ], and if I is of torsion each of them is. This is a
  *necessary* condition, so a trace integral that is not torsion proves
  nonelementarity without the splitting field.
- **Completeness of the decomposition (Thm 1, second bullet).** Proved only under
  a **genericity hypothesis**: the residue polynomial R(λ) factors as
  Π R_i(λ^{k_i}) and each factor's Galois group is the full wreath product
  Z_{k_i} ≀ S_{deg R_i} (the proof needs a 2-transitive group). Without it,
  I need not be a K-linear combination of the S_α plus a first-kind integral,
  and ElementaryIntegrate returns "Not handled". The paper says the
  non-generic case "seems to work, but it is unproven" (§5). Taking K(α) to be
  the full splitting field restores completeness at [T]'s cost.
- **JacobianReduce (Thm 2).** Proved. Negabinary double-and-add with
  reduced divisors of height ≤ g (Prop. 6). Number of steps O(log ht D).
- **TorsionOrder (Thm 3).** **Probabilistic.** Two very good primes p₁, p₂ give a
  unique candidate N from n p₁^u = m p₂^v ([T]'s two-prime rule), and a third
  prime p₃ > 1/ε checks N D ≡ 0 there. The "expected" bound
  (1 + e φ(k) ln(kΔ))^{2g} on the candidate is heuristic (Chebotarev density for
  finding a degree-1 prime ideal). The final answer is still certain:
  ElementaryIntegrate step 2(b) reduces N D in characteristic 0 and step 6
  differentiates. A "Not elementary" from step 2(a) is sound whenever the two
  primes are of good reduction, since a true torsion order always solves the
  equation and always passes the third prime.
- **Complexity** O((kd)^{ω+2g+1} h^{g+1}): arithmetic operations only. No binary
  complexity is claimed, because there is no bound on the height of torsion
  points (§5).

## 2. How Mathilda compares

- **Residues.** [C] traces over the field of one residue, K(α), and so avoids
  the splitting field in the generic case. Our `"MinimalFieldLogPart"` (radical
  engine) and `"GeneralOrbitsFirst"` (general curves) do the analogous thing,
  one Galois orbit at a time over K(γ), deg γ = deg q. Unlike [C], we fall back
  to the Q-basis construction over the splitting field ([T], [S] §3.2) when an
  orbit divisor is not torsion, so completeness never rests on a genericity
  hypothesis. Our trace certificate (`generalTraceCertificateAt`) is the
  counterpart of [C]'s Prop. 3 test: a trace divisor of infinite order proves
  nonelementarity.
- **Torsion order.** Both use [T]'s two-prime rule. We get the order mod p from
  the class number h = L(1) (place counts or Kedlaya / Gaudry–Gürel L-polynomials),
  stripping the primes of h, instead of testing n D for n up to the Weil bound.
  The candidate is confirmed by an exact principality test over the residue
  field, not by a third prime with probability 1 − ε. Our `"TorsionScreenPrimes"`
  plays the role of [C]'s third prime: a cheap rejection before the exact test.
  Our verdicts are deterministic.
- **Class arithmetic.** `Jacobian.m` keeps classes in reduced form [A − sP],
  s ≤ g, in a frame where infinity is one totally ramified place, which is [C]'s
  Prop. 6 / JacobianReduce in ideal language. [C]'s remark about coefficient
  growth in characteristic 0 (D₄ of I4: 603071 digits at n = 7) is why we
  reduce mod p first and only build the generator of N δ over Q.
- **Scope.** We do not need gcd(deg S, k) = 1, squarefree S, or k-th roots of
  unity in the constant field, and we treat general curves F(x, y) = 0.
- **Combot's examples** (tests/test_trager_schultz2015.c, `combot`):
  I1 (k = 3) and its trace integral I2 are nonelementary (orders 2 and 19 mod 13
  and 19, incompatible). I3 is torsion (D₃ = P − (−P) with P of order 15 on
  y² = x³ + 5x² − 40x + 80 over Q(√5)) but not elementary: the torsion integral
  leaves a nonzero first-kind part. I4 is not torsion. I5 is torsion of order 29
  and elementary. Mathilda agrees on all five; timings are in the commit report.

## 3. Errata

- **L_S (p.100, Problem 2).** As printed,
  L_S(f) = Σ_{i=0}^{k−1} ξ^i (Σ_{j=0}^{k−1} ln f(x, ξ^j S^{1/k})).
  The inner sum does not depend on i, so L_S(f) = (Σ_i ξ^i)·(…) = 0 for every
  k ≥ 2. The intended definition puts the branch index on both factors,
  Σ_i ξ^{∓i} ln f(x, ξ^i S^{1/k}) (one branch per term, weighted by the
  character; the sign follows the convention D(σ(z)) = ξ D(z) of Def. 3), which is what the residue
  bookkeeping of Prop. 4 and Thm 2 uses.
- **Hasse–Weil reversed (proof of Thm 3, p.105).** The proof says the reduction
  of N D mod J₃ "is a random element in a group of at least (1 + √p₃)^{2g}
  elements". Weil gives (1 + √p)^{2g} as an *upper* bound (as Prop. 7 itself
  states); the lower bound is (√p − 1)^{2g}. The probability estimate should
  use the lower bound: P(false positive) ≤ (√p₃ − 1)^{−2g}, which is still
  O(p₃^{−g}) for p₃ large, so the conclusion survives with a different constant.
- **Minor.** The divisor of I5 is labelled D₄ in the text (reused from I4) and
  D₅ two lines later.
