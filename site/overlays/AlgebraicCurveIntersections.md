### Worked examples

```mathematica
In[1]:= AlgebraicCurveIntersections[y^2 - x^3, {x, y}, x]  (* the cusp meets x = 0 twice at the origin and once at its flex at infinity *)
```

```mathematica
In[1]:= AlgebraicCurveIntersections[y^2 - x^2 (x + 1), {x, y}, y - x]  (* a line along one branch of a node: 1 + 2 = 3 at the origin, nothing else *)
```

```mathematica
In[1]:= AlgebraicCurveIntersections[x^2 + y^2 - 1, {x, y}, x^2 + y^2 - 4]  (* concentric circles meet only at the circular points (+-I : 1 : 0), each with multiplicity 2 *)
```

```mathematica
In[1]:= AlgebraicCurveIntersections[y^2 - x^3 - x, {x, y}, y^2 - x^3 - x + 1]  (* two cubics that differ by a constant: all 9 intersections at (0 : 1 : 0) *)
```

```mathematica
In[1]:= c = AlgebraicCurve[y^2 - x^3 - x, {x, y}]; c["Intersections", y - 2 x]  (* the property form, with exact quadratic irrationalities *)
```

```mathematica
In[1]:= AlgebraicCurveIntersections[c, (y - x)^2]  (* the second argument may be any polynomial; a squared line doubles every multiplicity *)
```

```mathematica
In[1]:= AlgebraicCurveIntersections[(y^2 - x^3)^2 - x^7, {x, y}, y^2 - x^3]  (* along each of the two branches y^2 - x^3 = +-x^(7/2) has order 7 *)
```

```mathematica
In[1]:= AlgebraicCurveIntersections[AlgebraicCurve[x^2 + y^2 - 1, {x, y}], AlgebraicCurve[x^2 - y, {x, y}]]  (* two curve objects: four transversal points *)
```

```mathematica
In[1]:= Total[AlgebraicCurveIntersections[x^3 y + y^3 + x, {x, y}, x^4 + y^4 - 1][[All, "Multiplicity"]]]  (* Bezout: 4 x 4 = 16 *)
```

```mathematica
In[1]:= Check[AlgebraicCurveIntersections[c, x^3 - y^2 + x], "common component"]  (* a common component gives ::comp *)
```

### Notes

- Points are projective, with exact coordinates: `{x0, y0, 1}` for affine
  points, `{t, 1, 0}` or `{1, 0, 0}` on the line at infinity. Galois-conjugate
  points are listed separately, each with its own multiplicity.
- The multiplicity is computed branch by branch:
  I_P(f, g) = Σ_{places b of f over P} v_b(g), the order of g along each
  Duval branch x = x0 + γ T^e, y = y0 + v(T). This is the definition in
  Fulton, *Algebraic Curves*, §3.3. It handles singular points and tangencies
  of any order, without blowing up.
- Candidate points: affine ones over the roots of Res_y(f, g), one Galois
  class per irreducible factor, with y0 a root of gcd(f(x0, y), g(x0, y)) over
  Q(x0). Points at infinity are found in the charts y = 1 and x = 1. When the
  fibre holds a single common point and (0 : 1 : 0) lies off one of the
  curves, the multiplicity is the multiplicity of the resultant root, with no
  series expansion.
- Certificate: Σ I_P = deg c1 · deg c2 (Bézout), or the call gives `::intern`.
- The first argument is an `AlgebraicCurve` or `f, {x, y}`. The second is
  another curve in the same variables (`::vars` otherwise) or any nonconstant
  polynomial with rational coefficients in them, reducible or not (`::poly`
  otherwise). A common component gives `::comp`.
- The same as `c1["Intersections", c2]`. Corresponds to Maple's
  `algcurves[intersectcurves]`.
- Attributes: `Protected`.
- See also: `AlgebraicCurveSingularities`, `PuiseuxSeries`, `Resultant`,
  `CurveDivisor`.
