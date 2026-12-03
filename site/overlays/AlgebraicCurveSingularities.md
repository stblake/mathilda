### Worked examples

```mathematica
In[1]:= AlgebraicCurveSingularities[y^2 - x^2 (x + 1), {x, y}]  (* a node: multiplicity 2, two branches, delta 1 *)
```

```mathematica
In[1]:= AlgebraicCurveSingularities[y^2 - x^3, {x, y}]  (* a cusp: also delta 1, but a single branch *)
```

```mathematica
In[1]:= AlgebraicCurveSingularities[(x^2 + y^2)^2 + 3 x^2 y - y^3, {x, y}]  (* the three-leaved rose: an ordinary triple point, delta = m(m - 1)/2 = 3 *)
```

```mathematica
In[1]:= AlgebraicCurveSingularities[(y^2 - x^3)^2 - x^7, {x, y}]  (* two cuspidal branches with high contact at the origin, and a unibranch point at infinity *)
```

```mathematica
In[1]:= AlgebraicCurveSingularities[x^2 y^2 - x^2 - y^2, {x, y}]  (* both points at infinity, (0 : 1 : 0) and (1 : 0 : 0), are nodes *)
```

```mathematica
In[1]:= AlgebraicCurveSingularities[y^2 - (x^2 + 1)^2 (x - 3), {x, y}]  (* a Galois class of conjugate nodes is listed point by point *)
```

```mathematica
In[1]:= AlgebraicCurveSingularities[y z^2 - x^3, {x, y, z}]  (* a projective cubic, smooth in the chart z = 1, with a cusp at infinity *)
```

```mathematica
In[1]:= s = AlgebraicCurveSingularities[y^3 + 2 x^3 y - x^7, {x, y}]; {(7 - 1) (7 - 2)/2 - Total[s[[All, "Delta"]]], AlgebraicCurveGenus[y^3 + 2 x^3 y - x^7, {x, y}]}  (* the genus-degree formula with the delta invariants *)
```

```mathematica
In[1]:= AlgebraicCurveSingularities[x^3 y + y^3 + x, {x, y}]  (* the Klein quartic is smooth *)
```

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
