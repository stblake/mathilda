### Worked examples

```mathematica
In[1]:= c = AlgebraicCurve[x^3/2 + y^2/3 - x y/6 - 1/2, {x, y}]  (* denominators and integer content are cleared, and the leading y-coefficient is made positive *)
```

```mathematica
In[1]:= c["Properties"]  (* every property the object answers; most of them are also top-level heads *)
```

```mathematica
In[1]:= {c["Degree"], c["ProjectiveQ"], c["Variables"], c["AbsolutelyIrreducibleQ"]}  (* basic properties of the canonical object *)
```

```mathematica
In[1]:= {AlgebraicCurveGenus[c], AlgebraicCurveGenus[x^3/2 + y^2/3 - x y/6 - 1/2, {x, y}], c["Genus"]}  (* every head accepts the object or the raw pair f, {x, y}, and each head is also a property *)
```

```mathematica
In[1]:= p = AlgebraicCurve[x^4 + y^4 - z^4, {x, y, z}]; {p["ProjectiveQ"], p["Degree"], p["AffineCurve"]}  (* a projective curve, given by a form in three variables, and its chart z = 1 *)
```

```mathematica
In[1]:= c["Homogenize", z] === HomogenizeCurve[c, z]  (* the projective closure, by property or by head *)
```

```mathematica
In[1]:= {AlgebraicCurve[x^2 + y^2, {x, y}]["AbsolutelyIrreducibleQ"], AlgebraicCurve[x^2 + y^2 + 1, {x, y}]["AbsolutelyIrreducibleQ"]}  (* irreducible over Q is enough to build the object: x^2 + y^2 splits over Q(I), x^2 + y^2 + 1 does not *)
```

```mathematica
In[1]:= AlgebraicCurve[(y^2 - x^3)^2 - x^7, {x, y}]["GenusCertificate"]  (* both genus methods, computed independently *)
```

```mathematica
In[1]:= AlgebraicCurve[y^3 + 2 x^3 y - x^7, {x, y}]["AdjointPolynomials", 4]  (* adjoints of degree at most d - 3 = 4: the numerators of the holomorphic differentials *)
```

```mathematica
In[1]:= Check[AlgebraicCurve[x^4 + 4 y^4, {x, y}], "reducible over Q"]  (* Sophie Germain's identity splits x^4 + 4 y^4 over Q, so ::irred is issued *)
```

### Notes

- Canonical form. The defining polynomial is made primitive over Z, with the
  coefficient of the highest power of y (and, within it, of the highest power
  of x) positive. The canonical object evaluates to itself through a cache
  probe, so it can flow through expressions at no cost. Two specifications of
  the same curve that differ by a rational factor give identical objects.
- Validation messages: `::vars` (not two or three distinct symbols), `::poly`
  (not a polynomial over Q in exactly those symbols), `::hom` (a projective F
  that is not homogeneous), `::ydeg` (no y: the package projects onto the
  x-line), `::irred` (reducible over Q; the message prints the factorisation),
  and `::extn` (an `Extension ->` option: curves over number fields are not
  supported yet). An invalid specification stays unevaluated.
- Irreducibility over Q is required, irreducibility over the algebraic closure
  is not. `"AbsolutelyIrreducibleQ"` decides the latter exactly. The genus,
  the holomorphic differentials and the Riemann–Roch spaces need it and give
  `::absirr` otherwise. Singular points, Newton polygons, Puiseux series, the
  integral basis and intersections do not need it.
- A projective curve `AlgebraicCurve[F, {x, y, z}]` is stored through its chart
  z = 1. Every invariant is an invariant of the projective closure, so the
  affine and projective objects of the same curve give the same genus,
  singular points (including those at infinity) and differentials.
- Property access: `c["name", args...]`. An unknown name gives
  `AlgebraicCurve::nomthd`, a wrong number of arguments `AlgebraicCurve::pargs`.
  A property with its own head (`"Genus"` → `AlgebraicCurveGenus`) accepts the
  same arguments and options, including `Method`.
- Properties with no head of their own: `"Polynomial"`, `"Variables"`,
  `"Degree"` (the total degree, which is the degree of the projective closure),
  `"ProjectiveQ"`, `"AffinePolynomial"`, `"AffineCurve"`,
  `"AbsolutelyIrreducibleQ"`, `"GenusCertificate"` (both genus methods, as an
  Association) and `"AdjointPolynomials"` (with a degree m: a basis of the
  adjoint polynomials of degree ≤ m, which satisfy the conductor conditions at
  every singular point).
- Computed invariants are cached per curve, in a 32-entry LRU cache keyed on the
  canonical form. Querying the singularities and then the genus does not repeat
  the local analysis.
- Attributes: `Protected`. Requires FLINT; without it every head of the
  package stays unevaluated with `::noflint`.
- See also: `AlgebraicCurveQ`, `HomogenizeCurve`, `AlgebraicCurveGenus`,
  `AlgebraicCurveSingularities`, `CurveDivisor`.
