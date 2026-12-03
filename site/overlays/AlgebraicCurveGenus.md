### Worked examples

```mathematica
In[1]:= AlgebraicCurveGenus[y^2 - x^5 - 1, {x, y}]  (* a hyperelliptic curve of genus 2 *)
```

```mathematica
In[1]:= Table[AlgebraicCurveGenus[y^2 - x^n - 1, {x, y}], {n, 1, 10}]  (* y^2 = x^n + 1 has genus Floor[(n - 1)/2] *)
```

```mathematica
In[1]:= Table[AlgebraicCurveGenus[x^n + y^n - 1, {x, y}], {n, 2, 8}]  (* smooth Fermat curves: (n - 1)(n - 2)/2 *)
```

```mathematica
In[1]:= AlgebraicCurveGenus[(x^2 + y^2)^3 - 4 x^2 y^2, {x, y}]  (* the four-leaved rose: a sextic whose singularities absorb all ten double points *)
```

```mathematica
In[1]:= AlgebraicCurveGenus[x^4 + y^4 - z^4, {x, y, z}]  (* a projective curve *)
```

```mathematica
In[1]:= AlgebraicCurveGenus`RiemannHurwitz[y^3 + 2 x^3 y - x^7, {x, y}]  (* ramification of (x, y) -> x only *)
```

```mathematica
In[1]:= AlgebraicCurveGenus`Plucker[y^3 + 2 x^3 y - x^7, {x, y}]  (* delta invariants only: 15 - 13 *)
```

```mathematica
In[1]:= AlgebraicCurveGenus[y^5 - x^4 - 1, {x, y}, Method -> "RiemannHurwitz"]  (* a superelliptic curve, (5 - 1)(4 - 1)/2 = 6 *)
```

```mathematica
In[1]:= AlgebraicCurve[y^3 + 2 x^3 y - x^7, {x, y}]["GenusCertificate"]  (* both methods side by side *)
```

```mathematica
In[1]:= Check[AlgebraicCurveGenus[x^2 + y^2, {x, y}], "not absolutely irreducible"]  (* two conjugate lines have no single genus: ::absirr *)
```

### Notes

- The geometric genus: the genus of the normalisation, which is the compact
  Riemann surface of the function field Q(x)[y]/(f). It is not the arithmetic
  genus (d − 1)(d − 2)/2 of the plane model.
- `Method`:
  - `Automatic` (the default) runs both methods below and returns the genus
    only if they agree. A disagreement gives `::intern` and no answer.
  - `"RiemannHurwitz"` (also the head ``AlgebraicCurveGenus`RiemannHurwitz``):
    2g − 2 = −2n + Σ_P (e_P − 1) for the projection (x, y) ↦ x of degree
    n = deg_y f. The sum runs over every place over every point of the
    projective x-line: the roots of disc_y(f)·lc_y(f), the fibre at y = ∞ in
    each of them, and x = ∞. It never looks at the singular points.
  - `"Plucker"` (also the head ``AlgebraicCurveGenus`Plucker``):
    g = (d − 1)(d − 2)/2 − Σ_P δ_P over the singular points of the projective
    closure, d the total degree. It never looks at the ramification over x = ∞.
- The two methods share the Newton–Puiseux engine but use disjoint data, so
  their agreement is a real check. A factor of the discriminant that divides it
  exactly once, and does not divide lc_y(f), is a simple branch point. It is
  counted without any number-field arithmetic.
- The curve must be irreducible over the algebraic closure. Otherwise the call
  gives `::absirr` and stays unevaluated. An unknown `Method` gives `::method`.
  A `Method` option passed to a method head is ignored.
- The same as `c["Genus"]`. The value is cached on the curve.
  `c["GenusCertificate"]` returns `<|"RiemannHurwitz" -> g1, "Plucker" -> g2|>`.
  Corresponds to Maple's `algcurves[genus]`.
- Attributes: `Protected`, for the head and both method heads.
- See also: `AlgebraicCurveSingularities`, `HolomorphicDifferentials`,
  `PuiseuxSeries`, `RiemannRochBasis`.
