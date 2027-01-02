# AlgebraicCurveSingularities

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AlgebraicCurveSingularities[c]`**

gives the singular points of the projective closure of the plane curve c. The curve c is an AlgebraicCurve\[f, {x, y}\] (affine) or AlgebraicCurve\[F, {x, y, z}\] (projective) object; equivalently the curve may be given as the two arguments f, {x, y} (or F, {x, y, z}), where f is a polynomial with rational coefficients, irreducible over the rationals and of positive degree in y. The result is a list with one Association per singular point (Galois-conjugate points are listed individually), with keys: "Point" -\> {x0, y0, z0}, the projective coordinates with exact algebraic entries (Root objects or radicals), normalised to z0 = 1 for affine points and to {t, 1, 0} or {1, 0, 0} for points on the line at infinity; "Multiplicity" -\> m, the order of the defining polynomial at the point; "Delta" -\> d, the delta invariant (the number of double points the singularity absorbs, so that the genus is (deg - 1)(deg - 2)/2 minus the sum of the deltas); "Branches" -\> r, the number of analytic branches through the point over the complex numbers. Affine candidates are the roots of the y-discriminant times the leading coefficient, analysed once per irreducible factor over Q; points at infinity are analysed in the charts y = 1 and x = 1. The local data come from Duval's rational Newton-Puiseux algorithm over exact number fields: delta = (S - R)/2, where S is the sum of the contact orders v(y\_i - y\_j) over ordered pairs of Puiseux roots through the point and R the sum of (e - 1) over its places. The same as c\["Singularities"\]. Messages: ::fail when the exact analysis cannot complete.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

A node: multiplicity 2, two branches, delta 1

```mathematica
In[1]:= AlgebraicCurveSingularities[y^2 - x^2 (x + 1), {x, y}]
Out[1]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 2, "Delta" -> 1, "Branches" -> 2|>}
```

A cusp: also delta 1, but a single branch

```mathematica
In[2]:= AlgebraicCurveSingularities[y^2 - x^3, {x, y}]
Out[2]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 2, "Delta" -> 1, "Branches" -> 1|>}
```

The three-leaved rose: an ordinary triple point, delta = m(m - 1)/2 = 3

```mathematica
In[3]:= AlgebraicCurveSingularities[(x^2 + y^2)^2 + 3 x^2 y - y^3, {x, y}]
Out[3]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 3, "Delta" -> 3, "Branches" -> 3|>}
```

Two cuspidal branches with high contact at the origin, and a unibranch point at infinity

```mathematica
In[4]:= AlgebraicCurveSingularities[(y^2 - x^3)^2 - x^7, {x, y}]
Out[4]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 4, "Delta" -> 9, "Branches" -> 2|>, <|"Point" -> {0, 1, 0}, "Multiplicity" -> 3, "Delta" -> 6, "Branches" -> 1|>}
```

Both points at infinity, (0 : 1 : 0) and (1 : 0 : 0), are nodes

```mathematica
In[5]:= AlgebraicCurveSingularities[x^2 y^2 - x^2 - y^2, {x, y}]
Out[5]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 2, "Delta" -> 1, "Branches" -> 2|>, <|"Point" -> {0, 1, 0}, "Multiplicity" -> 2, "Delta" -> 1, "Branches" -> 2|>, <|"Point" -> {1, 0, 0}, "Multiplicity" -> 2, "Delta" -> 1, "Branches" -> 2|>}
```

A Galois class of conjugate nodes is listed point by point

```mathematica
In[6]:= AlgebraicCurveSingularities[y^2 - (x^2 + 1)^2 (x - 3), {x, y}]
Out[6]= {<|"Point" -> {I, 0, 1}, "Multiplicity" -> 2, "Delta" -> 1, "Branches" -> 2|>, <|"Point" -> {-I, 0, 1}, "Multiplicity" -> 2, "Delta" -> 1, "Branches" -> 2|>, <|"Point" -> {0, 1, 0}, "Multiplicity" -> 3, "Delta" -> 4, "Branches" -> 1|>}
```

A projective cubic, smooth in the chart z = 1, with a cusp at infinity

```mathematica
In[7]:= AlgebraicCurveSingularities[y z^2 - x^3, {x, y, z}]
Out[7]= {<|"Point" -> {0, 1, 0}, "Multiplicity" -> 2, "Delta" -> 1, "Branches" -> 1|>}
```

The genus-degree formula with the delta invariants

```mathematica
In[8]:= s = AlgebraicCurveSingularities[y^3 + 2 x^3 y - x^7, {x, y}]; {(7 - 1) (7 - 2)/2 - Total[s[[All, "Delta"]]], AlgebraicCurveGenus[y^3 + 2 x^3 y - x^7, {x, y}]}
Out[8]= {2, 2}
```

The Klein quartic is smooth

```mathematica
In[9]:= AlgebraicCurveSingularities[x^3 y + y^3 + x, {x, y}]
Out[9]= {}
```

## Implementation notes

**Algorithm.** `prop_singularities` runs one walk over the curve (`curve_walk` with singular points requested) and caches the result in `AC_SLOT_SINGULARITIES`.

1. Affine candidates. Every affine singular point lies over a root of D(x) = disc_y(f)·lc_y(f) (`ac_bpoly_disc_y`). D is factored over Q, and each irreducible factor p is one Galois class of x-values, analysed once by `fibre_walk` at a root α of p in K0 = Q(α). A factor that divides disc_y(f) exactly once and does not divide lc_y(f) is skipped without any field arithmetic. There 1 = v(disc) = 2δ + Σ(e − 1) forces δ = 0.
2. Over α, f(α, y) is factored over K0 (`ac_nf_factor`, Trager's norm method). Each factor r of multiplicity ≥ 2 is a class of deg r candidate points (α, y0), analysed at one representative after extending K0 by a root of r (`ac_nf_extend`, which keeps the tower a single simple field through a primitive element). A candidate is singular when f_x also vanishes there.
3. Local data. `ac_loc_from_bpoly_shift` forms G(u, v) = f(α + u, y0 + v), and `ac_loc_analyze` runs Duval's rational Newton–Puiseux recursion (`ac_local.c`). Each Newton-polygon edge of slope m/q has its characteristic polynomial factored over the current field. Each factor ψ spawns a child through Duval's substitution u = ξ^v′ U^q, v = U^m (ξ^u′ + V). A node with a single root through the origin is a leaf. A leaf reached through steps (q_k, ψ_k) is a class of ∏ deg ψ_k places of ramification ∏ q_k. Along the way the engine accumulates S, the sum of the contact orders v(y_i − y_j) over ordered pairs of roots, which is computable edge by edge from the slopes. Then δ = (S − R)/2 with R = Σ(e − 1) over the places (`ac_locres_delta`). The multiplicity is the order of G at the origin (`ac_loc_order`), and the branch count is the number of places.
4. Points at infinity. `ac_charts_at_infinity` builds the charts Y1(z, t) = F(t, 1, z) and X1(z, y) = F(1, y, z). Each is walked over z = 0 in the same way, the X1 chart only at y = 0, so that the point (1 : 0 : 0) is not counted twice.
5. Output. `class_points` and `sing_point_expr` turn each class into exact projective coordinates through FLINT's `qqbar`, one entry per conjugate.

**Data structures.** Number fields are `AcNF` objects: a FLINT generic-ring context over `nf` together with the minimal polynomial of its generator. A class of singular points is an `AcSingClass`: the chart, p in Z[x], and the y-factor r as an `fmpq_mpoly` R(t, y) in the root t of p, with its multiplicity, δ and branch count. The local engine's results are `AcLocResult` (branch classes (e, count), the rational pair sum S, and the root count, which is checked against the factor's multiplicity).

**Complexity / limits.** The cost is dominated by factoring the discriminant over Q and by the Newton–Puiseux recursion over the residue fields of the non-simple factors. A field extension is created only when a characteristic polynomial has an irreducible factor of degree > 1. Simple branch points are free. Every invariant is exact. There is no floating point and no blow-up, and the root count at each point is checked against the multiplicity of its factor. `::fail` means the exact analysis could not complete (a recursion depth of 4096 Newton steps, or a field operation that failed). It does not mean the curve is smooth.

- `Protected`. Corresponds to Maple's `algcurves[singularities]`. The same as
  `c["Singularities"]`.
- Returns one Association per point, with each Galois conjugate listed
  separately:

  | Key | Value |
  |---|---|
  | `"Point"` | exact projective coordinates `{x0, y0, 1}`, `{t, 1, 0}` or `{1, 0, 0}` |
  | `"Multiplicity"` | the order of f at the point |
  | `"Delta"` | the δ invariant |
  | `"Branches"` | the number of analytic branches |
- Method: Duval's rational Newton–Puiseux over exact number fields.
  - Each irreducible factor of disc_y(f)·lc_y(f) is analysed once, at one
    root.
  - δ = (S − R)/2, where S is the sum of the Puiseux contact orders over
    ordered pairs of roots and R = Σ(e − 1) over the places at the point.
  - Points at infinity are found in the charts y = 1 and x = 1.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154.
- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123.
- M. van Hoeij, An algorithm for computing an integral basis in an algebraic function field, J. Symbolic Comput. 18(4) (1994) 353-363.
- Source: [`src/alg_curves/ac_singular.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_singular.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_local.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_local.c)

## Notes & additional examples

### Notes

- The points are those of the projective closure. Affine points are given as
  `{x0, y0, 1}`, points at infinity as `{t, 1, 0}` or `{1, 0, 0}`, with exact
  coordinates (rationals, radicals or `Root` objects). Each Galois conjugate is
  a separate entry, carrying the same multiplicity, δ and branch count.
- `"Multiplicity"` is the order of f at the point (the degree of the tangent
  cone). `"Branches"` is the number of places of the normalisation above it,
  over C. `"Delta"` is δ_P = dim O~_P / O_P, the number of double points the
  singularity absorbs. Its sum enters the genus–degree formula
  g = (d − 1)(d − 2)/2 − Σ δ_P. An ordinary m-fold point has δ = m(m − 1)/2;
  a node or a cusp has δ = 1.
- δ is computed from Puiseux data, not by blowing up. With S the sum of the
  contact orders v(y_i − y_j) over ordered pairs of the Puiseux roots through
  the point, and R = Σ(e − 1) over its places, δ = (S − R)/2.
- Absolute irreducibility is not required. `x^2 + y^2` has a node at the
  origin, where its two conjugate lines meet.
- `::fail` reports that the exact analysis could not complete. It is not a
  claim that the curve is smooth.
- The same as `c["Singularities"]`. The value is cached on the curve.
  Corresponds to Maple's `algcurves[singularities]`.
- Attributes: `Protected`.
- See also: `AlgebraicCurveGenus`, `PuiseuxSeries`, `NewtonPolygon`,
  `HolomorphicDifferentials`.
