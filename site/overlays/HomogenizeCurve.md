### Worked examples

```mathematica
In[1]:= HomogenizeCurve[(x^2 + y^2)^2 - (x^2 - y^2), {x, y}, w]  (* the lemniscate of Bernoulli as a projective quartic in x, y, w *)
```

```mathematica
In[1]:= HomogenizeCurve[y^2/2 - x^3 + 1/3, {x, y}, z]  (* the input is first canonicalised, so the form has integer coefficients *)
```

```mathematica
In[1]:= c = AlgebraicCurve[y^2 - x^3 - x, {x, y}]; h = HomogenizeCurve[c, z]  (* the Weierstrass cubic and its projective closure *)
```

```mathematica
In[1]:= {h["AffineCurve"] === c, c["Homogenize", z] === h, h["ProjectiveQ"], h["Degree"]}  (* the chart z = 1 inverts it, and the property form agrees *)
```

```mathematica
In[1]:= AlgebraicCurveSingularities[HomogenizeCurve[y - x^5, {x, y}, z]]  (* a smooth affine curve can be singular at infinity: y z^4 = x^5 has a point of multiplicity 4 at (0 : 1 : 0) *)
```

```mathematica
In[1]:= {AlgebraicCurveGenus[h], AlgebraicCurveGenus[c]}  (* invariants are those of the projective closure either way *)
```

```mathematica
In[1]:= HomogenizeCurve[h, w]  (* on a projective curve, its chart z = 1 is homogenised again in the new variable *)
```

### Notes

- F(x, y, z) = z^d f(x/z, y/z), where d is the total degree of f. The result is
  a canonical `AlgebraicCurve[F, {x, y, z}]`, so the curve's invariants
  (genus, singular points at infinity, differentials) can be read from either
  object.
- `HomogenizeCurve[f, {x, y}, z]` validates f exactly as `AlgebraicCurve[f, {x, y}]`
  does, with the same messages (`::poly`, `::ydeg`, `::irred`). These are
  reported under the head `HomogenizeCurve`.
- z must be a symbol (`::sym`) different from x and y (`::var`).
- Given a projective curve, `HomogenizeCurve` does not complain. It takes the
  affine chart z = 1 and homogenises it in the new variable, so in effect it
  renames the third variable.
- `c["Homogenize", z]` is the same computation. The inverse is
  `c["AffineCurve"]`, with `c["AffinePolynomial"]` for the polynomial alone.
- Corresponds to Maple's `algcurves[homogeneous]`.
- Attributes: `Protected`.
- See also: `AlgebraicCurve`, `AlgebraicCurveSingularities`,
  `AlgebraicCurveIntersections`.
