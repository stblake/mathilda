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

## 1. Where it stands (2026-12-03, v0.6974)

There is no general plane-curve machinery.

| Piece | Exists? | Where |
|---|---|---|
| Newton polygon / Puiseux of F(x,y) | no | `Series` handles one-variable fractional exponents only |
| Integral basis of a function field | superelliptic Y^m = G only, in `.m` | `src/internal/trager/Basis.m` |
| Genus, divisors, Riemann–Roch | superelliptic only, in `.m` | `src/internal/trager/{Genus,Ideal,Jacobian}.m` |
| Monodromy, homology, periods, Abel map, Siegel theta | no | — |

The substrate is strong and will be reused:
- FLINT 3.6 provides fmpz/fmpq polys and mpolys, `nf`, `qqbar`, `acb` /
  `acb_poly` / `acb_mat`, `acb_theta` and `acb_siegel_reduce`.
- `src/poly/flint_bridge*.h`: Expr ↔ mpoly, resultants, factoring over Q and
  over number fields.
- `src/poly/flint_polymat.c`: Hermite and weak Popov forms over K[x].
- `src/poly/irrpolyq.c`: absolute irreducibility.
- `flint_qqbar.h`: exact algebraic points.
- The `denint_*_mpfr` quadratures.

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
- `RiemannRochBasis[c, D]`: Hess 2002, with ideals in the finite and infinite
  maximal orders and weak Popov reduction via `flint_polymat`.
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
  - Returns `<|"BasePoint", "Sheets", "BranchPoints", "Monodromy" -> {bp -> Cycles}|>`.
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

- `Extension -> ...` (curves over number fields) is introduced in W1 with
  `nf` coefficients; W0 accepts Q only.
- Maple's three plotters (`plot_real_curve`, `plot_knot`, the monodromy graph
  plot) are out of scope for this plan.
- Valgrind does not run on Darwin 24. Leak checks use `leaks --atExit`
  locally and the CI ASan/LSan dispatch (`sanitize: true`, filter
  `alg_curves`).
