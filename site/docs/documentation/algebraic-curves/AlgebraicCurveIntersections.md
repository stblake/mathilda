# AlgebraicCurveIntersections

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`AlgebraicCurveIntersections[c1, c2]`**

gives the intersection points of the plane curves c1 and c2 in the projective plane, each as an Association \<|"Point" -\> {x0, y0, z0}, "Multiplicity" -\> m|\> with exact algebraic projective coordinates (z0 = 1 for affine points; {t, 1, 0} or {1, 0, 0} on the line at infinity) and the intersection multiplicity m. c1 is an AlgebraicCurve object or the two arguments f, {x, y}; c2 is an AlgebraicCurve object in the same variables, or any nonconstant polynomial g with rational coefficients in them (reducible g is allowed). Curves with a common component meet in infinitely many points: ::comp. Algorithm: affine common points lie over the roots of Res\_y(f, g), one Galois class at a time (y0 a root of gcd(f(x0, y), g(x0, y)) over Q(x0)); points at infinity are found in the charts y = 1 and x = 1. The multiplicity is I\_P = sum over the branches of f through P of the order of g along the branch, from Duval's rational Puiseux parametrizations over exact number fields. Certified by Bezout's theorem: the multiplicities sum to deg c1 \* deg c2 (::intern otherwise). Corresponds to Maple's algcurves\[intersectcurves\]. The same as c1\["Intersections", c2\].

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (10)

The cusp meets x = 0 twice at the origin and once at its flex at infinity

```mathematica
In[1]:= AlgebraicCurveIntersections[y^2 - x^3, {x, y}, x]
Out[1]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 2|>, <|"Point" -> {0, 1, 0}, "Multiplicity" -> 1|>}
```

A line along one branch of a node: 1 + 2 = 3 at the origin, nothing else

```mathematica
In[2]:= AlgebraicCurveIntersections[y^2 - x^2 (x + 1), {x, y}, y - x]
Out[2]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 3|>}
```

Concentric circles meet only at the circular points (+-I : 1 : 0), each with multiplicity 2

```mathematica
In[3]:= AlgebraicCurveIntersections[x^2 + y^2 - 1, {x, y}, x^2 + y^2 - 4]
Out[3]= {<|"Point" -> {I, 1, 0}, "Multiplicity" -> 2|>, <|"Point" -> {-I, 1, 0}, "Multiplicity" -> 2|>}
```

Two cubics that differ by a constant: all 9 intersections at (0 : 1 : 0)

```mathematica
In[4]:= AlgebraicCurveIntersections[y^2 - x^3 - x, {x, y}, y^2 - x^3 - x + 1]
Out[4]= {<|"Point" -> {0, 1, 0}, "Multiplicity" -> 9|>}
```

The property form, with exact quadratic irrationalities

```mathematica
In[5]:= c = AlgebraicCurve[y^2 - x^3 - x, {x, y}]; c["Intersections", y - 2 x]
Out[5]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 1|>, <|"Point" -> {2 + Sqrt[3], 4 + 2 Sqrt[3], 1}, "Multiplicity" -> 1|>, <|"Point" -> {2 - Sqrt[3], 4 - 2 Sqrt[3], 1}, "Multiplicity" -> 1|>}
```

The second argument may be any polynomial; a squared line doubles every multiplicity

```mathematica
In[6]:= AlgebraicCurveIntersections[c, (y - x)^2]
Out[6]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 2|>, <|"Point" -> {1/2 (1 + I Sqrt[3]), 1/2 (1 + I Sqrt[3]), 1}, "Multiplicity" -> 2|>, <|"Point" -> {1/2 (1 - I Sqrt[3]), 1/2 (1 - I Sqrt[3]), 1}, "Multiplicity" -> 2|>}
```

Along each of the two branches y^2 - x^3 = +-x^(7/2) has order 7

```mathematica
In[7]:= AlgebraicCurveIntersections[(y^2 - x^3)^2 - x^7, {x, y}, y^2 - x^3]
Out[7]= {<|"Point" -> {0, 0, 1}, "Multiplicity" -> 14|>, <|"Point" -> {0, 1, 0}, "Multiplicity" -> 7|>}
```

Two curve objects: four transversal points

```mathematica
In[8]:= AlgebraicCurveIntersections[AlgebraicCurve[x^2 + y^2 - 1, {x, y}], AlgebraicCurve[x^2 - y, {x, y}]]
Out[8]= {<|"Point" -> {Root[-1 + #1^2 + #1^4 &, 2], 1/2 (-1 + Sqrt[5]), 1}, "Multiplicity" -> 1|>, <|"Point" -> {Root[-1 + #1^2 + #1^4 &, 1], 1/2 (-1 + Sqrt[5]), 1}, "Multiplicity" -> 1|>, <|"Point" -> {Root[-1 + #1^2 + #1^4 &, 4], 1/2 (-1 - Sqrt[5]), 1}, "Multiplicity" -> 1|>, <|"Point" -> {Root[-1 + #1^2 + #1^4 &, 3], 1/2 (-1 - Sqrt[5]), 1}, "Multiplicity" -> 1|>}
```

Bezout: 4 x 4 = 16

```mathematica
In[9]:= Total[AlgebraicCurveIntersections[x^3 y + y^3 + x, {x, y}, x^4 + y^4 - 1][[All, "Multiplicity"]]]
Out[9]= 16
```

A common component gives ::comp

```mathematica
In[10]:= Check[AlgebraicCurveIntersections[c, x^3 - y^2 + x], "common component"]
Out[10]= "common component"
```

## Implementation notes

**Algorithm.** `prop_intersections` reads the second argument as another curve in the same variables (`::vars` otherwise) or as any nonconstant rational polynomial g (`ac_bpoly_from_expr`, `::poly` otherwise), and calls `intersections`:

1. A common component is detected by `fmpz_mpoly_gcd` of positive degree (`::comp`).
2. Affine points. R(x) = Res_y(f, g) (`ac_bpoly_resultant_y`) is factored over Q. For each irreducible factor p, `ix_fibre_ex` works in K0 = Q(α), α a root of p. It takes h = gcd(f(α, y), g(α, y)) over K0 (all of f(α, y) when x − α divides g) and factors h over K0. Each factor r is a class of common points (α, y0). Its multiplicity is I_P = Σ over the places of f at P of v_T(g(x(T), y(T))), the order of g along each Duval branch from `ac_branches_at_point` (`ix_branch`). A class of `count` conjugate places contributes count · v_T.
3. Shortcut. If (0 : 1 : 0) does not lie on both curves (one of them has y-degree equal to its total degree), the order of α in Res_y(f, g) is the sum of I_P over the affine common points with x = α (Fulton, §3.3). When h has a single linear factor, there is one such point and I_P is that order, with no series expansion. This took two general nonics from 19 s to 0.9 s.
4. Points at infinity. `ac_charts_at_infinity` builds the charts F(t, 1, z) and F(1, y, z) of both curves, and the same fibre analysis runs over z = 0. The x = 1 chart is restricted to y = 0, so that (1 : 0 : 0) is not counted twice.
5. Coordinates come from `ac_class_coordinates` as exact projective triples (via `qqbar`), one Association per conjugate point.
6. Certificate: the multiplicities, summed with conjugates, must equal deg f · deg g (Bézout), or the call gives `::intern`.

**Data structures.** Both curves are `ac_bpoly_t` (dense in y over `fmpz_poly`). Fibre computations run in `gr_poly` over the number fields `AcNF`, extended by `ac_nf_extend` for a nonlinear factor r. Results accumulate in an `IxOut` (the list of Associations and the running Bézout total). The same fibre walker, called with a callback (`ac_common_branches`), hands every branch of f at every common point to the Riemann–Roch code.

**Complexity / limits.** The cost is one bivariate resultant and its factorisation over Q, then, at points not covered by the shortcut, Puiseux expansions of f to precision d1·d2 + 2 over the residue fields of the common points. Exact throughout, and certified by Bézout. Branches are taken on the first curve. The second argument need not be irreducible, so a reducible g gives the sum of the intersections with its components. Curves must have rational coefficients and the same variable names.

- `Protected`. Corresponds to Maple's `algcurves[intersectcurves]`.
- c2 may be a curve in the same variables or any nonconstant rational
  polynomial.
- I_P = Σ over the branches of c1 at P of the order of c2 along the branch.
- Certified by Bézout: Σ I_P = deg c1 · deg c2. A common component gives
  `::comp`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- W. Fulton, Algebraic Curves: An Introduction to Algebraic Geometry, W. A. Benjamin 1969 (reprinted 2008), ch. 3.
- D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154.
- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123.
- Source: [`src/alg_curves/ac_intersect.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_intersect.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_ff.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_ff.c)

## Notes & additional examples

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
