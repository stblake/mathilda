# Algebraic curves (`src/alg_curves/`): implementation plan

This plan covers a native C package for plane algebraic curves and their Riemann
surfaces. It covers the 20 commands of Maple's `algcurves` package, except the
three plotters, and adds Riemann–Roch spaces, hyperelliptic normal forms and
Siegel theta functions.

The API follows the reference system's symbolic-object paradigm (`Graph`,
`InterpolatingFunction`): a canonical `AlgebraicCurve[...]` object answers
property queries (`c["Genus"]`), and every query also exists as a top-level
head that accepts either the object or a raw `f, {x, y}` pair.

- **Literature:** [`docs/references/alg_curves/`](docs/references/alg_curves/README.md)
  holds every downloadable paper, with an index that maps each one to the
  module it informs. Paywalled items are listed as MANUAL.
- **Builtin reference:** [`docs/spec/builtins/algebraic-curves.md`](docs/spec/builtins/algebraic-curves.md).
- **Tracker:** the "Algebraic curves" section of [`tasks/todo.md`](tasks/todo.md).

---

## 1. Where it stands (2026-12-03, v0.6980)

Waves W0–W5 have landed. Every row below is a top-level head and also a
`c["Prop"]` property.

| Head | Maple | Wave | Method | Certificate |
|---|---|---|---|---|
| `AlgebraicCurve`, `AlgebraicCurveQ`, `HomogenizeCurve` | `homogeneous` | W0 | canonical form, cache | — |
| `NewtonPolygon`, `PuiseuxSeries` | `puiseux`, `algfun_series_sol` | W1 | Duval rational Newton–Puiseux over exact number fields | back-substitution tests |
| `AlgebraicCurveSingularities` | `singularities` | W1 | Duval; δ = (S − R)/2 | Σδ against arithmetic genus |
| `AlgebraicCurveGenus` (`` `RiemannHurwitz`` and `` `Plucker`` method heads) | `genus` | W1 | two independent methods | must agree |
| `IntegralBasis` | `integral_basis` | W2 | van Hoeij 1994 | Dedekind relation |
| `HolomorphicDifferentials` | `differentials` | W2 | Brill–Noether adjoints | dimension = g |
| `AlgebraicCurveIntersections` | `intersectcurves` | W2 | branch orders | Bézout |
| `CurveDivisor`, `RiemannRochBasis` | — | W2 | Brill–Noether residue theorem | Riemann–Roch |
| `AlgebraicCurveParametrization`, `AlgebraicCurveImplicitization` | `parametrization`, `implicitize` | W3 | L(P) at a rational place; resultants | substitution |
| `WeierstrassForm`, `JInvariant` | `Weierstrassform`, `j_invariant` | W3 | L(2P), L(3P), relation in L(6P) | maps verified both ways |
| `HyperellipticCurveQ`, `HyperellipticForm` | `is_hyperelliptic` | W3 | Noether quadric count; degree-2 ratio | model verified |
| `MonodromyGroup`, `HomologyBasis`, `PeriodMatrix`, `AbelMap` | `monodromy`, `homology`, `periodmatrix`, `AbelMap` | W4 | Voronoi path graph, rotation-system intersections, ball Gauss–Legendre | Ω symmetric with Im Ω > 0; genus-1 j(Ω) matches `JInvariant` |
| `SiegelTheta`, `SiegelReduce` | `Siegel` | W4 | FLINT `acb_theta`, `acb_siegel_reduce` | matches `EllipticTheta` |

Timings in ms, machine precision, warm cache cleared (v0.6980):

| curve | genus | Genus | Singularities | IntegralBasis | Differentials | PeriodMatrix |
|---|---|---|---|---|---|---|
| y² = x⁵ − 1 | 2 | 4.0 | 0.2 | 0.2 | 0.3 | 7.5 |
| Klein quartic | 3 | 1.6 | 0.2 | 0.3 | 0.2 | 9.1 |
| Fermat quintic | 6 | 3.6 | 0.4 | 1.3 | 0.5 | 31.4 |
| y³ + 2x³y − x⁷ | 2 | 25.7 | 0.1 | 0.5 | 0.5 | 7.8 |
| Fermat sextic | 10 | 8.4 | 0.9 | 2.4 | 1.0 | 60.4 |
| generic sextic | 10 | 27.7 | 0.5 | 0.8 | 0.6 | 141.3 |

Test suites (`tests/test_alg_curves_{object,local,ff,forms,riemann}.c`) pass,
with zero leaks under `leaks --atExit` and the allocation-ledger checks.

## 2. Waves

The package is FLINT-gated. Without FLINT every head is registered but stays
unevaluated and emits `AlgebraicCurve::noflint`.

Each wave lands as substantive commits. Each commit is a version bump with a
tag, and carries its own test suite, docs and changelog.

### W0: Infrastructure
- Build wiring:
  - `Makefile`: the `SRC` wildcard and `-I`.
  - `tests/CMakeLists.txt`: `COMMON_SRC` and the include path.
  - `core.c`: the init call.
  - `sym_names`.
- `ac_bpoly`: the bivariate core, dense in y with `fmpz_poly` coefficients in
  x. Operations: ∂x, ∂y, evaluation, Taylor shift, homogenisation, and the
  y-discriminant.
- `ac_perm`: permutation kernels.
- `ac_cache`: an LRU of invariants keyed on the canonical curve, plus
  `ac_cache_clear`.
- `ac_object`:
  - `AlgebraicCurve[f, {x,y}]` and `AlgebraicCurve[F, {x,y,z}]` with
    validation: a polynomial over Q, primitive, positive leading term,
    deg_y ≥ 1, and irreducible over Q (`::irred` otherwise).
  - The `"AbsolutelyIrreducible"` property.
  - `AlgebraicCurveQ`.
  - `c["Prop"]` dispatch from the compound-head chain in `eval.c`, with
    `"Properties"` and `::nomthd`.
- `HomogenizeCurve` (Maple `homogeneous`).

### W1: Local analysis
- `NewtonPolygon[c, {x, x0}]`: edges, slopes, and the edge polynomials.
- `PuiseuxSeries[c, {x, x0, n}]`: Duval's rational Newton–Puiseux at finite
  x0 (including algebraic x0) and at ∞.
  - Branches are grouped by conjugacy class over the base field.
  - Output is `SeriesData` with denominator e (the ramification index).
  - `"Branches" -> All` expands conjugates. That covers Maple
    `algfun_series_sol`.
- `AlgebraicCurveSingularities[c]`: affine and infinite singular points, each
  with multiplicity, δ, and branch count.
  - Points come from the factorisation of the resultant of `f_x`, `f_y` and
    `f`.
  - δ is computed from the Puiseux characteristic data:
    δ = ½ (Σ_branches (int(β_i, β_j) for i ≠ j) + Σ_i (μ_i)), using the
    Milnor-number formula of each branch.
- `AlgebraicCurveGenus[c]` by two independent routes that must agree:
  - Riemann–Hurwitz from the ramification indices of all branches over all
    branch points and ∞;
  - (d−1)(d−2)/2 − Σ δ_P.
  - A disagreement is an internal error and leaves the call unevaluated.

### W2: Function field
- `IntegralBasis[c]`: van Hoeij 1994. Local integral bases at each square
  factor of the discriminant (from truncated Puiseux expansions), combined by
  CRT/Hermite form. Infinity is handled for the normal-at-∞ variant.
  - Cross-check: the index of the basis equals the square part of disc_y(f) /
    (the discriminant of the maximal order).
- `HolomorphicDifferentials[c]`: P(x,y)/f_y dx, where P runs over a basis of
  the adjoint polynomials of degree ≤ d−3. The adjoint conditions come from
  the integral basis. Exactly g of them.
- `CurveDivisor[c, <|place -> m|>]`: places are given by finite points,
  Puiseux branches or ∞. Supports arithmetic, `"Degree"` and
  `"EffectiveQ"`.
- `RiemannRochBasis[c, D]`: the Brill–Noether residue theorem (adjoint forms;
  the plan was Hess 2002, which W7 in section 7 may still revisit).
  - The dimension is checked against Riemann–Roch when deg D > 2g − 2.
- `AlgebraicCurveIntersections[c1, c2]` (Maple `intersectcurves`): points with
  intersection multiplicities. The total must equal the Bézout number in P².

### W3: Normal forms
- `AlgebraicCurveParametrization[c, t]` for g = 0: van Hoeij 1997, by the
  anticanonical divisor. Uses a point on a conic over Q (Simon / Cremona–Rusin
  descent) so the result needs at most a quadratic extension.
- `AlgebraicCurveImplicitization[{p(t), q(t)}, t, {x, y}]` (Maple
  `implicitize`): resultant, with a Gröbner fallback for rational functions.
- `WeierstrassForm[c, {u, v}]` for g = 1: from L(2P) and L(3P) at a rational
  point (searched, or given via `"Point" -> ...`). Returns the Weierstrass
  form and the forward and inverse maps.
- `JInvariant[c]`.
- `HyperellipticCurveQ[c]`: true when g ≥ 2 and the canonical map has degree
  2, i.e. the quotients of holomorphic differentials generate a subfield of
  index 2.
- `HyperellipticForm[c, {u, v}]`.

### W4: Riemann surfaces (numerics are `acb` throughout, at `WorkingPrecision`)
- `MonodromyGroup[c]`:
  - Branch points are the roots of disc_y(f)·lc_y(f), isolated by
    `arb_fmpz_poly_complex_roots`.
  - The base point and the paths follow Deconinck & van Hoeij: circles around
    each branch point, joined by line segments.
  - Analytic continuation uses certified step control (Kranich's ε-δ bound;
    Newton with a sheet-separation check).
  - Returns `<|"BasePoint", "Sheets", "Monodromy" -> {bp -> Cycles}|>` (the branch points are the keys of `"Monodromy"`).
  - The product of all local monodromies must be the identity, and the group
    must be transitive.
- `HomologyBasis[c]`: the Tretkoff–Tretkoff spanning tree gives 2g cycles.
  The intersection matrix is reduced to the canonical symplectic J by integer
  Frobenius reduction.
- `PeriodMatrix[c]`:
  - Gauss–Legendre in `acb` along each path segment, with y continued.
  - Gives (A | B) and Ω = A⁻¹B.
  - Certified by checking that Ω is symmetric and Im Ω is positive definite
    (Cholesky in `arb_mat`).
- `SiegelReduce[Ω]` (Maple `Siegel`): via `acb_siegel_reduce`. Returns the
  reduced Ω and the symplectic matrix.
- `SiegelTheta[Ω, z]` and `SiegelTheta[{ν1, ν2}, Ω, z]`: via `acb_theta`.
- `AbelMap[c, P0, P]`: integrates the normalised differentials and reduces
  modulo the lattice Z^g + Ω Z^g.

### W5: Performance
- Modular (Poteaux–Rybowicz) singular parts for Puiseux, then lift exactly.
- Integral basis prime by prime, with early exit when the discriminant is
  square-free.
- Caching of shared sub-results (discriminant factorisation, branch-point
  boxes).
- Add `benchmarks/<n>-alg-curves/` using published reference values
  (Deconinck–Patterson examples, abelfunctions, Singular `integralbasis`
  outputs recorded as data).

## 3. Definition of done (every head)

- It is registered with a `SYM_*` symbol, `Protected`, a docstring, and a
  property alias on the object.
- Every diagnostic goes through `mth_message`. `make check-messages` passes.
- `make check-c99` passes, and the build with `make USE_FLINT=0` compiles with
  the heads left unevaluated.
- It has an `assert_eval_leak_free` test and an `assert_symbols_stable` test
  with the cache cleared, and `leaks --atExit` on the suite reports zero.
- It has known-value tests plus at least one **independent oracle**:
  - two genus routes;
  - implicitize ∘ parametrize = c;
  - the Weierstrass maps substituted back give zero;
  - Ω symmetric with Im Ω > 0;
  - the Riemann bilinear relations;
  - the intersection matrix equals J;
  - Σ δ against the integral-basis index;
  - Bézout totals.
- Numeric-surface audits: these heads are structural or matrix-valued, so each
  goes on the `EXEMPT` lists with a one-line reason.
- It is documented in `docs/spec/builtins/algebraic-curves.md`, with a
  changelog entry.

## 4. Test corpus

Suites (C, `tests/test_alg_curves_*.c`):
- `object` (W0);
- `local` (W1);
- `ff` (W2);
- `forms` (W3);
- `riemann` (W4).

The suites also exercise the internal kernels directly: the Newton polygon,
permutations, Tretkoff, the symplectic reduction and Puiseux.

Curves:
- The examples of Deconinck–Patterson 2011 and Deconinck–van Hoeij 2001.
- Fermat curves x^n + y^n = 1.
- The Klein quartic (closed-form Ω).
- y² = x⁵ − 1 and y² = x⁶ − 1.
- Elliptic curves with tabulated j.
- Cusps y² = x³, y³ = x⁷ and (y² − x³)² − x⁷.
- The tacnode y⁴ − 2y²x² + x⁴ − x⁵... (a highly singular point).
- Curves singular at ∞.
- Reducible and non-absolutely-irreducible inputs, which must produce
  messages.
- Curves with algebraic coefficients.

## 5. Open issues

- Genus-0 parametrization without a rational place of small height (for
  example the four-leaved rose). This needs the anticanonical divisor (van
  Hoeij 1997) or places at individual branches of singular points.
- `PuiseuxSeries` at an irrational algebraic x0 (choosing the embedding). A
  `"Branches" -> All` option to expand conjugate classes.
- Divisors supported at algebraic (non-rational) points, and at single
  branches of multi-branch singular points.
- Continuation uses a separation heuristic. Certified continuation (Kranich's
  ε-δ bound) would make monodromy rigorous.
- Monodromy at infinity is not part of the `MonodromyGroup` output. Its
  consistency is already implied by the homology rank check.
- Minimal Weierstrass models (u → u/λ², v → v/λ³).
- `Extension -> ...`: curves over number fields.
- Maple's plotters (`plot_real_curve`, `plot_knot`) are out of scope.
- Valgrind does not run on Darwin 24. Leak checks use `leaks --atExit` and the
  ledger locally; CI can run the ASan dispatch (`sanitize: true`, filter
  `alg_curves`).
- Branch points closer than about 10⁻¹⁰ relative to their size (a near-node,
  (x − 1)(x − 1 − 10⁻¹²)(x + 1)) defeat the double-precision continuation
  (`::path`); it needs a multiprecision continuation fallback.
- `WeierstrassForm` (the birational map) still needs a rational place; only
  `JInvariant` is point-free (y-degree 2 and plane cubics).
- A pre-existing kernel leak on the `Root` numerics path (8 blocks, 320 bytes)
  appears only after one particular sequence of three `AlgebraicCurveIntersections`
  calls; `tasks/todo.md` has the reproducer and what is known.

## 6. Stress test against AXIOM, FriCAS and PARI (benchmark 268, 2026-12-03)

`benchmarks/268-alg-curves-shootout/` holds 180 curves and pairs in families:
smooth, hyperelliptic, superelliptic, singular, Newton polygon, classic,
genus 1 and intersections. Each answer is checked against:

- FriCAS's `AlgebraicFunctionField` (genus, integral basis);
- AXIOM's `PAFF` blow-up desingularisation (genus, singular points, l(kP),
  intersection divisors);
- PARI as a referee:
  - module equality of integral bases;
  - `ellfromeqn` j;
  - `ellj(τ)`;
  - the period lattice;
  - `ellpointtoz` Abel maps;
  - `genus2igusa` against theta-constant invariants of Ω;
  - resultant multiplicities;
  - local monodromy by root tracking.

There are also 198 fuzz inputs. `REPORT.md` there has the final table.

What it found and fixed (all with regression tests):

| finding | fix |
|---|---|
| genus of y² = x²³ + 1: 33 s (~n⁸); y² = x¹⁰¹ + 1, y⁵⁰ = x⁴⁹ + 1, superelliptic curves: > 60 s | `irr_absolute_multivariate` (absolute irreducibility, run by every genus route) factored over a degree-n field; now every variable and the least field are tried, and a smooth or unibranch rational point certifies (a rational point on a non-absolutely-irreducible curve lies on all conjugate components): 59 ms |
| `MonodromyGroup` failed ("could not be traced") on 39 of 128 curves | the loop around b started at the nearest Voronoi vertex, which need not lie on b's cell; now the nearest vertex on a face winding once around b. MonodromyGroup no longer computes periods |
| periods, Riemann matrices and Abel maps at `WorkingPrecision -> 30` did not converge on ordinary genus-1 curves; the Trott quartic's monodromy failed in quadrature | edges cut into pieces no longer than their distance to the nearest branch point (geometric Gauss–Legendre convergence), relative stopping test |
| `WorkingPrecision -> 30` gave Precision 25 | the width carries the kernel's 16 guard bits (`numeric_digits_to_bits`) |
| a branch point at 10⁸ next to a cluster at 0: `::path` | the Delaunay emptiness test missed a site 10⁻⁸ inside a circle of radius 5·10⁷; incircle determinant translated to the tested point, vertex merging relative to the circumradius |
| intersections of two nonics: 19 s | one point above a root of Res_y of multiplicity m has I_P = m (no branch expansion) when (0:1:0) is not common: 0.9 s |
| l(60P) on an elliptic curve: 7.5 s | one incremental exact echelon basis instead of a full rref per candidate: 0.1 s |
| `AbelMap` refused valid points: (5, 5) on 11a1 (the nearest vertex lay behind a branch point), and every point over a branch point (2-torsion points, the Klein quartic's (0, 0)) | the leg tries vertices nearest first until the sheets continue; over a branch point the part near it is integrated in the local parameter x = b + (x_m − b)s^e; a singular endpoint gives `::sing`. All 21 corpus Abel maps agree with PARI's `ellpointtoz` |
| `AlgebraicCurveParametrization[y^2 - x^3, {x, y}, x]` gave {x → 1, y → 1} | private parameter, renamed at the end |
| implicitization of a non-rational X(t) returned `AlgebraicCurve[Resultant[...]]` | rationality check; the result is validated |
| `SiegelReduce[{{0.3 + 10^-40 I}}]` returned 77824. (not reduced, Im lost) | image checked to be in Siegel space and reduced, else `::prec` |
| `JInvariant` needed a rational point for cubics and biquadratics (PARI's `ellfromeqn` does not) | discriminant model for y-degree 2; Aronhold invariants from the Hessian pencil for plane cubics |
| silent or misleading messages (`WeierstrassForm[f, {x, y}]` "called with 1 argument", `Extension ->` reported as an argument count, "one of {}", malformed `SiegelTheta`) | `::argt` counts the call as written; `::extn`, `::optx`, `::curve`, `::dims`, `::prec` |
| rounding noise printed (3·10⁻²¹⁰ I in a sheet, 10⁻¹⁹ entries in period matrices) | components below 2^−(¾ of the working bits) of the scale are 0 |

## 7. Future work: gap analysis against Magma (2026-12-03)

Measured against the Magma V2.29 handbook, not by running Magma. The handbook
spreads curves over about 20 chapters in three parts:

- **Algebraic geometry:** Schemes, Algebraic Curves, Resolution Graphs and
  Splice Diagrams, Riemann Surfaces, and others.
- **Arithmetic geometry:** Rational Curves and Conics, four elliptic-curve
  chapters, Models of Genus One Curves, Plane Quartics, Hyperelliptic Curves,
  L-functions.
- **Modular arithmetic geometry:** modular and Shimura curves, modular abelian
  varieties.

This package corresponds to parts of two of those chapters (Algebraic Curves,
Riemann Surfaces) and to small pieces of the conic and elliptic chapters.

### 7.1 Where we are level

| area | Mathilda | Magma |
|---|---|---|
| singularities, genus | `AlgebraicCurveSingularities` (multiplicity, δ, branches); genus by two routes | `SingularPoints`, `IsNode`, `IsCusp`, `DeltaAdjustment`, `Genus`, `ArithmeticGenus`, `Blowup` |
| local analysis | `NewtonPolygon`, `PuiseuxSeries` | `Expand(f, p)`, `Completion`, `UniformizingParameter`; no user-level Newton polygon |
| intersections | `AlgebraicCurveIntersections` with multiplicities | `IntersectionNumber(s)` |
| function field | `IntegralBasis`, `HolomorphicDifferentials` | `FunctionField`, `BasisOfDifferentialsFirstKind`; differentials with `Valuation`, `Residue`, `Cartier` |
| Riemann–Roch | `CurveDivisor`, `RiemannRochBasis` | `RiemannRochSpace`, `ShortBasis`, `CanonicalDivisor`, `IndexOfSpeciality`, `DivisorMap` |
| normal forms | parametrization, implicitization, `WeierstrassForm`, `JInvariant`, hyperelliptic test and form | `Parametrization`, `EllipticCurve(C)`, `IsHyperelliptic`, conic and plane-quartic chapters |
| Riemann surfaces | `MonodromyGroup`, `HomologyBasis`, `PeriodMatrix`, `AbelMap` at any `WorkingPrecision` | `RiemannSurface` (with fast superelliptic constructors), `Big/SmallPeriodMatrix`, `MonodromyRepresentation`, `FundamentalGroup`, `AbelJacobi` |
| theta | `SiegelTheta` with characteristics, `SiegelReduce` | in its analytic-Jacobian code |

Benchmark 268 checked our side of this table against AXIOM, FriCAS and PARI.
Two things here are ours alone: a user-level `NewtonPolygon`, and ball-certified
periods and theta at arbitrary precision.

### 7.2 Gaps, in priority order

Each wave below is one or more substantive commits with the usual bump, docs,
changelog, test suite and leak checks (§3). The oracles named are the ones
that must certify each wave.

**W6. Curves over finite fields.** This is the largest single gap: Magma works
over finite fields, number fields and function fields (`BaseChange`), and we
work over Q only.

The integral basis, Riemann–Roch and divisor code is algebraic, and FLINT has
`fq_nmod`/`nmod_poly`, so this mostly re-instantiates `ac_bpoly` over Fq.
Characteristic p ≤ degree needs care: inseparable y-extensions, and Puiseux
replaced by Hamburger–Noether or by the integral basis alone.

- [ ] `AlgebraicCurve[f, {x, y}, Modulus -> p]` and GF(q) coefficients
- [ ] genus, singularities, `IntegralBasis`, `RiemannRochBasis` over Fq
- [ ] places of each degree, counted and listed (Magma's `Places(C, m)`,
      `NumberOfPlacesOfDegreeOverExactConstantField`)
- [ ] `ZetaFunction` / `LPolynomial`: point counts over F_{q^i}, i ≤ g, for
      small q. A later step is Tuitman's p-adic algorithm (Magma's
      `GonalityPreservingLift`, `ZetaFunction(f, p)`).
- [ ] `ClassNumber` = L(1), `HasseWittInvariant`, p-rank via the Cartier
      operator on `HolomorphicDifferentials`
- [ ] Oracles:
  - L(1) against a direct count of degree-0 classes on small cases;
  - the functional equation and Weil bounds of L;
  - genus over Fp equal to genus over Q for primes of good reduction;
  - PARI `hyperellcharpoly` for hyperelliptic curves (a new benchmark-268 check).

**W7. Linear equivalence and Weierstrass places.** Builds directly on the
Riemann–Roch code (`ac_divisor.c`).

- [ ] divisors at single branches of multi-branch singular points, and at
      algebraic, non-rational places (also §5). This removes the
      `WeierstrassForm` limitation on `g1-q-5`.
- [ ] `IsPrincipal`, `AreLinearlyEquivalent` (from l(D) and l(D − E)),
      `CanonicalDivisor`, `IndexOfSpeciality`
- [ ] `GapNumbers(C, P)`, `WeierstrassPlaces`, `WronskianOrders`. Weierstrass
      places are the zeros of the Wronskian of the differentials basis;
      Σ weights = g³ − g is the oracle.
- [ ] `ReducedDivisor` (Hess reduction), the precondition for any Jacobian
      arithmetic
- [ ] `AbelMap` on divisors (Magma `AbelJacobi(D, P)`). The leg integrals
      exist already. Oracle: a principal divisor maps into the lattice.

**W8. Canonical geometry and plane models.**

- [ ] `CanonicalMap` / `CanonicalImage` as user-level heads (the code exists
      inside `HyperellipticCurveQ`)
- [ ] gonality: `GonalMap` for genus ≤ 6 (Magma `Genus2GonalMap` …
      `Genus6GonalMap`) and Clifford index one (trigonal / plane quintic)
- [ ] small plane models for genus 5 and 6, and the canonical quartic for
      non-hyperelliptic genus 3, linked to `HyperellipticForm`
- [ ] Dixmier–Ohno invariants of plane quartics (Magma's Plane Quartics
      chapter), the genus-3 analogue of `JInvariant`. Oracle: theta-constant
      invariants of the Riemann matrix, as genus 2 does with Igusa in
      benchmark 268.

**W9. Maps and automorphisms.**

- [ ] curve maps: `Degree`, `RamificationDivisor`, pullback and pushforward
      of functions and divisors. Riemann–Hurwitz is the oracle.
- [ ] `AutomorphismGroup`, `IsIsomorphic`, `Isomorphisms`: via the canonical
      model for g ≥ 2 (projective equivalences of the canonical image), via
      the hyperelliptic model for hyperelliptic curves, via `JInvariant` plus
      twists for g = 1
- [ ] `CurveQuotient` by a finite automorphism group (invariant subfield)
- [ ] the period-matrix route to automorphisms: symplectic matrices M with
      M·Ω = Ω, by lattice search, as Magma's Riemann Surfaces chapter does.
      This certifies the algebraic route numerically.

**W10. General curves and local invariants.**

- [ ] curves in any ambient space given by an ideal (space curves). They
      reduce to a plane model by a generic projection with the
      singularity bookkeeping kept.
- [ ] `Flexes` (Hessian ∩ curve), `TangentCone`, `IsInflectionPoint`,
      `LogCanonicalThreshold`
- [ ] `AdjointIdeal` / `CanonicalLinearSystem` as user-level heads (already
      used internally)
- [ ] `Extension -> K` (number fields), already listed in §5

**W11. Riemann-surface performance, Magma's other strength.**

- [ ] a superelliptic fast path y^m = p(x) (Molin–Neurohr, already in
      `docs/references/alg_curves/`): double-exponential integration on
      explicit cycles. Magma's `RiemannSurface(p, m)` reaches thousands of
      digits this way.
- [ ] multiprecision continuation fallback for near-coincident branch points
      (§5), and certified continuation (Kranich)

### 7.3 Out of scope unless asked

These are the arithmetic-geometry chapters. Each is a large subsystem in its
own right:

- rational point search and descent;
- Chabauty and Mordell–Weil groups;
- heights and L-functions;
- regular models;
- minimisation and reduction of plane curves (`MinimizeTernaryForm`);
- modular and Shimura curves;
- algebraic-geometry codes.

The exception is if point search becomes necessary for W8 plane models over Q.

Source: handbook pages `magma/handbook/algebraic_curves` and
`magma/handbook/riemann_surfaces`, and the part indexes 15–17, at
magma.maths.usyd.edu.au (V2.29, 3 August 2026).
