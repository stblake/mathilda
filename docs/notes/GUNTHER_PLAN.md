# GeneralisedGunther: Günther's method as an algorithm, in Mathilda

Notes for the chapter on Günther's method in *Symbolic Integration II: The
Integration of Algebraic Functions*, beside the chapter on Goursat's method.
They describe the port of the SymPy reference implementation `gunther.py` to
Mathilda (`src/internal/gunther/`), how the paper's sections map onto the
package, where the port departs from the reference and why, and how it was
measured.

**Source.** S. Blake, *Günther's Method as an Algorithm: Integrating
Superelliptic Differentials by Pullback from the Projective Line* (2026), with
its SymPy reference `gunther.py`, the corpus generator `stress_corpus.py` and
333 reference results `stress_results.jsonl` (the author's research directory;
the paper is not in the repository). The corpus is exported into the repository
as `tests/data/gunther_stress.jsonl` by `tools/gunther/export_corpus.py`.

## 1. The method in one page

The integrand is `omega = f r^(-m/n) dx` on the superelliptic curve `y^n = r`,
`f` in `K(x)`, `r` an `n`-th-power-free polynomial, `gcd(m, n) = 1`, `K` of
characteristic 0 (`Q`, `Q(params)`, a number field). Günther (1882) guessed a
substitution `u = s(x)/sqrt(r)` that makes the integrand rational in `u`; the
paper turns the guess into an algorithm for `u = A/(B y^j)`:

1. **Hermite step** (Section 3). One linear system gives `G` with
   `omega - d(G y^-m)` having only simple poles, none at the branch places.
   Inconsistent: not a Günther pullback of this type.
2. **Residues** (Section 4). At each remaining pole,
   `lambda = (n p1)^n/(q1'^n r^m) = e^n kappa`, `e` the multiplicity of the
   point in a fibre of `u`. Poles on one *ray* (`lambda` values whose ratios
   are `n`-th powers of positive rationals) form a fibre candidate of degree
   `d0`, and `deg u = N d0` for one unknown integer `N`.
3. **Reconstruction** (Section 5). The residues give `g = A/B` on the fibre
   with no radical (`W0 = (n p1/(eps q1'))^mu r^nu`, `mu m + nu n = 1`). A
   Newton lift to `W^n = beta r mod E`, `E = prod q^(N eps)`, and one extended
   Euclidean scheme of `(E, W/r_Z)` recover `A/B` (Padé); `Z` ranges over the
   sets of roots of `r` where `g` vanishes. No non-linear system.
4. **The integer N** (Section 6). For `n >= 3` Riemann–Hurwitz bounds
   `N d0 <= (2 gamma - 2 + n s)/(n - 2)`. For `n = 2`, `N` is the order of the
   class `[D - sigma D]` in the Jacobian, read off as the least `N_p` realised
   over `GF(p)` at two good primes (equal: try that `N`; different: the class is
   not torsion).
5. **Algorithm G** (Section 6, Theorem 6.5) partitions the poles into fibres,
   realises each, and checks that the remainder `p1/q1 - Sum c_F` vanishes.
   The integral is `G y^-m + Sum b/(n beta) Sum_{alpha^n = beta} alpha^m
   Log[g/y - alpha]`.
6. **Genus one** (Section 7). For `n = 2` and a squarefree cubic the obstructions
   become the three kinds of elliptic integral: Carlson's `R_F` (first kind),
   `R_D` (second kind), `R_J` (third kind, non-torsion fibres).
7. **Rational radicands** (Section 8). `(P/Q)^(1/n) = (P Q^(n-1))^(1/n)/Q`.

## 2. Map from the paper to the package

| Paper | `gunther.py` | Mathilda (`src/internal/gunther/`) |
|---|---|---|
| §2 setting, Lemma 2.2 (types) | `normalise`, `twist`, `units_mod_sign` | `Hermite.m`: `normalise`, `twist`; `Driver.m`: `unitsModSign`, `guntherComponent` |
| §2 genus (2.1) | `genus2m2` | `Hermite.m`: `genus2m2` |
| §3 Hermite step | `hermite` | `Hermite.m`: `hermite`, `linearSolve` |
| §3 Möbius step | in `gunther_type1` | `Driver.m`: `type1` step 3; `Answer.m`: `answerY` undoes it |
| §4 residues, rays | in `gunther_type1` | `Driver.m`: `type1` steps 4–5 |
| §4 `q_lambda` | `fibre_radical` | `Pade.m`: `fibreRadical` |
| §5 Theorem 5.1 | `realise_fibre` | `Pade.m`: `realiseFibre` |
| §6 Prop. 6.1 `c_F` | `fibre_shape` | `Pade.m`: `fibreCF` |
| §6 Theorems 6.1–6.3 | `candidate_N`, `order_mod_p`, `make_reducer` | `Order.m`: `candidateN`, `orderModP`, `reducerSubs` |
| §6 Algorithm G | `gunther`, `gunther_type1` | `Driver.m`: `type1`, `guntherComponent` |
| §6 Theorem 6.5 (the integral) | `fibre_shape` + test script | `Answer.m`: `fibreTerm`, `answerY` |
| §7 genus one | `gunther_elliptic` | `Driver.m` (`elliptic -> True`), `Answer.m`: `ellipticAnswer`; `GuntherElliptic` |
| §8 rational radicands | `polynomial_radicand`, `radical_factor` | `Hermite.m`: `polynomialRadicand` |
| field arithmetic (SymPy `Poly` over `QQ`, `QQ(a,..)`, `QQ<theta>`, `GF(p)`) | — | `Field.m` |
| front end (one radicand, eigencomponents) | — (the reference takes `f, r, n, m`) | `GeneralisedGunther.m`: `splitIntegrand`, `integrate` |
| exact verification | numerical (25 digits) | `GeneralisedGunther.m`: `verifyAnswer` (`PossibleZeroQ`) |
| presentation | — | `GuntherPresent` → `Trager`Private`presentable` → `RootSumPresent`` |

`Integrate[f, x, Method -> "GeneralisedGunther"]` calls the method symbol
`Integrate`GeneralisedGunther` (`src/calculus/integrate.c`: `gu_run`,
`gu_lazy_load`, `try_generalised_gunther`), which lazy-loads the package, runs
`GeneralisedGunther`GuntherIntegrate[f, x]` under
`Integrate`$GeneralisedGuntherBudget` CPU seconds (default 30) and then
`GuntherPresent` under a budget of its own (6 s), keeping the unpresented
answer on expiry, exactly as `gg_run` does for GeneralisedGoursat.

## 3. How it gets its speed

* **Field arithmetic through FLINT** (`Field.m`). A field is an Association
  (`fQ[]`, `fP[params]`, `fNF[t, mu]`, `fFF[p]`) and a polynomial is an
  ordinary expression in `x`. Division with remainder, the monic gcd and the
  extended gcd go to `FLINT`PolynomialQuotientRemainder`,
  `FLINT`PolynomialFieldGCD` and `FLINT`PolynomialExtendedGCD`, with
  `Extension -> {t, mu}` over a residue field `Q[t]/(mu)` and `Modulus -> p`
  over `GF(p)`; resultants go to `FLINT`Resultant`; reductions mod `p` to
  `FLINT`FiniteFieldReduce`. Over `Q(params)` the core's multivariate
  routines are used with the parameters as further variables (Gauss's lemma
  makes the monic gcd in `x` the right one).
* **Everything modulo the fibre.** `lambda` is computed modulo each irreducible
  factor `q_i` of `q1` (`U = q1'^n r^m`, `V = (n p1)^n` reduced mod `q_i`, a
  resultant only when they are not proportional); `q_lambda` is
  `gcd(q1, lambda U - V)` with `U, V` already reduced mod `q1`; the Newton lift
  and the residue constant `b` are computed mod `q_i^(N eps)` and `q_i`.
* **Degree-only acceptance** (Remark (iv)). A Padé row is accepted from degrees
  and gcds alone: the cancellation between `A^n` and `beta r B^n` is
  `Sum e_i deg gcd(A, r_i)`; `A^n - beta r B^n` is formed only when the two
  degrees tie.
* **No generic `Simplify`.** Canonical forms are `kc` (FLINT remainders) and
  `Together`; the trace over a residue field (§6, Remark (ii)) is
  `Tr(num/den) = Tr(num cof)/Norm(den)`, with `Norm(den) = Res_t(mu, den)` and
  `cof` its exact quotient by `den` over `K`, and `Tr` from the power sums of
  the roots of `mu` (Newton's identities) — no `RootSum` is collapsed.
* **Exact verification once.** `PossibleZeroQ[D[F, x] - f]` on the RootSum
  form, before presentation (milliseconds to a few seconds).

## 4. Output: the shared presentation

The answer of Theorem 6.5 is written in the shape the radical engine (Trager)
and GeneralisedGoursat give: RootSums `RootSum[q, c(#) Log[u - #] &]`. A fibre
over `Q(lambda0)` (`lambda0 = z`, a root of `rho(z)`) carries a double sum over
`z` and over the `n` roots `alpha` of `alpha^n = z^mu`. With
`mu m + nu n = 1`, the map

    (z, alpha) -> theta = alpha^m z^nu,   z = theta^n,  alpha = theta^mu

is a bijection onto the roots of `rho(theta^n)` (inverse: `theta^n = z^(mu m +
nu n) = z`, `theta^mu = alpha^(1 - nu n) z^(mu nu) = alpha`), so the double sum
is ONE RootSum,

    RootSum[rho(#^n) &, b(z) z^(-mu-nu)/n # Log[g(x, z)/y - z^q #^mu'] &],   z = #^n,

`mu = mu' + q n`, `0 <= mu' < n`. A fibre over `K0` is `rho = z - lambda0`. The
paper's example (1.1) comes out as
`RootSum[4 + #^2 &, # Log[-2/3 (x - 1)^2/Sqrt[x^3 - 1] - #]/6 &]`, which the
presentation turns into `-2/3 ArcTan[3 Sqrt[x^3 - 1]/(x - 1)^2]`.

`GuntherPresent[f, F, x]` calls `Trager`Private`presentable` (real form,
collected logarithm arguments, `presentLogs` → `RootSumPresent`PresentRootSums`:
small RootSums as explicit real `ArcTan`/`ArcTanh`/`Log`, `BetterQ`, the ArcTan
continuity repair), each rewrite verified again by `PossibleZeroQ`. No separate
presenter was written; the user's rule (a verified real, continuous form beats
a RootSum whatever its size) is the shared pipeline's.

## 5. Deviations from the reference

1. **The type twist carries `f`.** `gunther.py`'s `twist` returns `f`
   unchanged with `r^j` and `m j'`, but `y^-m = y_j^(-m j') r^(m (j j' - 1)/n)`;
   the port multiplies `f` by that power of `r` (Lemma 2.2). Types `j != 1` only
   occur for `n = 5, 7, ...` and no corpus answer used one.
2. **The radical is an expression, not a symbol.** Every rewrite (rational
   radicand `Y -> Q Y`, twist `Y -> Y^j`, normalisation `Y -> Y/h`) is applied
   to an expression built from the user's own `Power[R, 1/n]`, so
   `f R^(-m/n) = f' Y'^(-m')` holds on every branch and the answer needs no
   root-of-unity correction (the reference compares `|ratio^n - 1|`).
3. **One flat RootSum per fibre** (Section 4 above) instead of the reference's
   `RootSum(minpoly, Lambda(z, c_F))` of a rational function (used only in its
   remainder test) and its numerical double sum.
4. **The trace by a norm** (Section 3 above) instead of SymPy's `RootSum`
   collapse in the remainder test.
5. **Exact verification** (`PossibleZeroQ[D[F, x] - f]`) instead of numerical
   differentiation at two points; a failure is a decline.
6. **Front end.** The reference takes `(f, r, n, m)`. The port reads any element
   of `K(x, R^(1/n))`: one radicand (polynomial or rational function), split into
   eigencomponents `c_j Y^j`; component `j` is `f = c_j R`, `m = n - j`, passed
   to the quotient curve `y^(n/g) = R` when `g = gcd(n - j, n) > 1`; the
   rational component goes to `Integrate`.
7. **Base fields.** `Q`, `Q(params)`, and `Q(theta)` for a single radical of a
   rational or `I` (the reference: any `extension=True` field). Residues
   algebraic over `Q(params)` or `Q(theta)` decline, as in the reference.
8. **Factoring over a residue field** (the sets `Z`, and the split of
   `q_lambda`) is Trager's algorithm (norm, factor over `Q`, gcds over
   `Q[t]/(mu)`), `Field.m`: `nfFactorSqf`.
9. **The order mod p** (`Order.m`: `candidateN`). Three changes.
   (a) *The order mod p: L and 2L, and Corollary 6.6* (corrected 2026-12-11).
   The original Proposition 6.3 (`N_p = N0` at every good prime) is false. For
   `(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1])` (`g = 2 x`, `beta = -2`) the reference's
   own `order_mod_p` gives `N_p = 2` at `p = 3, 5, 11, 13` and `N_p = 1` at
   `p = 7, 17`. The first version of this note blamed a drop in the order of the
   reduced class; that mechanism is wrong (`N_p | N_k` does hold, corrected
   Proposition 6.5(c), but the class keeps its order `T`, Proposition 6.5(b)).
   The cause is a *quadratic obstruction* (corrected Lemma 6.3): the two
   functions `g`, `beta r/g` realising `T` may be conjugate over the fibre's
   field, and then the least `N` realisable there is `2T`, realised by
   `g_2 = (g + beta r/g)/2`. Here `T = 1` and `g_1 = Sqrt[2] (x^2 + Sqrt[2] x + 1)`,
   so `N_Q = 2` and `N_p = 1` exactly when 2 is a square mod `p`. So
   `N_p in {T, 2T}` up to a power of `p` (Proposition 6.5(a), (b)) and
   `N_k in {L, 2L}`, `L = lcm(N_p)` (Corollary 6.6). The port (v0.7075) tried the
   multiples of `L` up to `max(L, 12)` and certified the verdict when two orders
   agreed: whenever `L >= 7` it skipped `2L` and declared a certified "no".
   Paper Example 6.7, `(6 x + 7)/(x Sqrt[(1 + x)^2 - delta x^14])` (`T = 7`,
   `N_Q = 14`, `g_14 = 1 + x`): `delta = 31` came back "no ... (certified)",
   `delta = 19` answered only uncertified. Now: three good primes, each searched
   up to `2 (1 + Sqrt[p])^(2 g)` (capped at 48); the valuation test of
   Corollary 6.6 (odd `l`: `v_l(N_p)` equal over the primes `p != l`, and
   `v_l(N_l)` not above it; `v_2(N_p)` within one of each other), whose failure
   certifies a non-torsion class (`{}` candidates, certified); otherwise the
   candidates `L, 2L, ...` up to `max(2L, 12)`, certified when the test ran on
   at least two primes. Both examples are answered and certified; so is the
   `x^4 + 1` example (Example 6.4) with three primes, where the old rule lost it.
   (b) *Bounded, joint search.* The good primes are searched together,
   `N` by `N`, up to `N = 48`; the reference searches each up to the Weil
   bound (`~p^genus`), which is where its non-torsion negatives spent their
   40 s. Past 48 no candidate is tried and the verdict is not certified.
   (c) *`deg q_lambda` without `q_lambda`.* For `n >= 3` the bound of Theorem
   6.1 needs only `s = deg q_lambda`, read off the factorisation of the residue
   resultant (each root of a factor `a` of multiplicity `e` in
   `Res_x(q_i, z U - V)` is the `lambda` of `e` roots of `q_i`), instead of a gcd
   over a residue field of degree up to 20 (4 s).
   The reference also had a bug-free but slow `GF(p)` root search; here the
   roots of the minimal polynomial mod `p` come from `FactorList[.., Modulus -> p]`
   (a first version reduced rationals with `Mod`, which never finds a root:
   every algebraic fibre was then uncertified).
10. **Padé rows screened by degree.** Before any gcd, a row is skipped when
   `n deg r1 > d + R` and `n deg r1 > R + n deg t1`, and the scheme stops when
   `n (deg t1 - |Z|) > d`; both are implied by the acceptance test (the common
   factor of `A = r1 r_Z` and `B = t1` divides `r_Z` once `gcd(t1, E) = 1`).
11. **A modular screen** (`Order.m`: `screenRealisedQ`), the "modular
   implementation of the fibre test" the paper's Finding (iv) asks for. A
   realisation of `N D` over `K` reduces to one over `GF(p)` at all but
   finitely many primes of degree one, so before realising `N` over a residue
   field of degree `>= 3` (where one Newton lift and one Euclidean scheme over
   `Q[t]/(mu)` cost seconds: a degree-16 field took 16 s for `N = 1`) the port
   tries `N` at two good primes above 101 and skips it when neither realises
   it. The screen only skips work — an answer is still reconstructed and
   verified over `K` — so at worst it loses an answer (a decline); a run that
   used it reports `"Certified" -> False`. `screenQ[] := False` turns it off.
   This is what turns the reference's 19 time-outs among the 30 negative
   problems into declines in seconds.
12. **Genus one.** The core has `CarlsonRF` but no `R_D` or `R_J` (nor their
   derivatives). `GuntherElliptic` returns the `R_F` term (written against the
   user's branch of `Sqrt[r]` through the locally constant ratio of the two
   branches) and keeps the second-kind and third-kind parts as one
   `Inactive[Integrate]` term. `Integrate`'s method stage returns elementary
   answers only. The verifier differentiates the `R_F` term by
   `d/dx R_F(x - e1, x - e2, x - e3) = -1/(2 Prod Sqrt[x - e_i])` (DLMF 19.16.1
   under the common shift), since the core has no derivative rule for
   `CarlsonRF`.

## 6. Correctness contract

* Every answer is verified exactly before it leaves `GuntherIntegrate`, and
  every presentation rewrite is verified again.
* A failure to find a pullback is `$Failed`. Theorem 6.5 decides
  *Günther-integrability* (Definition 2.1), a proper subclass of the elementary
  integrals: the method never reports an integral as non-elementary.
  `GuntherReduce` exposes the class verdict (`"Status" -> "no"`, the reason,
  and whether the `N`-search was certified) as data only.
* `n = 2` over `Q(params)` is generic (Section 6, "Parameters"): an answer is
  verified for the generic parameters.

## 7. Measurements (2026-12-11, `-j4`, this machine)

**The paper's corpus** (`tools/gunther/gunther_stress.py`, 333 problems, 40 s per
reduction, the presentation timed separately): 302 verified answers, 0 wrong, 31 declines
(the 30 negatives and the curated non-reduced sum). Status agreement with the reference
331/333; the two differences (ids 114, 211) are answers the reference timed out on. The
reduction (with its exact verification) takes a median 0.06 s against the reference's
0.43 s, 33 s in all against 276 s; the negatives decline in a median 0.22 s (max
18.5 s; 19 were 40 s time-outs in the reference). Answer form: 241 fully real, 61 with a
`RootSum` (18 with `n = 7`, 32 with `n = 5`; 35 of them ran out of the 6 s presentation
budget). Presentation median 0.27 s.

**Benchmark 265** (`tools/gunther/bench265.py`, 1183 cases, 30 s): 688 verified, 0 wrong.
All are among GeneralisedGoursat's 952 answers; 610 among Trager's 762, and 78 Trager
does not answer (77 of them 30 s time-outs). Medians: 0.04 s against GeneralisedGoursat's
0.02 s; on the cases Trager also answers 0.09 s with presentation (mean 0.21 s) against
Trager's 0.11 s (mean 1.11 s). Declines: 495, median 0.03 s, 90th percentile 0.20 s,
max 11.3 s. By family, GeneralisedGunther answers none of `cbrt-second-level` (75,
all answered by GeneralisedGoursat), although the paper's own second-level example
is answered (unit test `test_goursat_comparison`); why those 75 decline is not yet
investigated.

**Cascade position (a recommendation, not implemented).** Between the radical engine and
GeneralisedGoursat it adds nothing GeneralisedGoursat does not already answer on this
corpus, at about twice GeneralisedGoursat's median cost. Its value is before Trager: 78
cases in a tenth of a second where Trager spends its whole 30 s, and declines in a median
0.03 s (one package load: 0.01 s). Proposed: a stage immediately before Trager (08b),
behind a structural gate (one radicand `R^(k/n)` of degree >= 3, or any rational
radicand), with its own CPU budget of about 2 s (the 90th-percentile decline is 0.2 s;
the worst observed, 11–18 s, are non-torsion fibres over residue fields of degree up to
20, which the budget would cut).
