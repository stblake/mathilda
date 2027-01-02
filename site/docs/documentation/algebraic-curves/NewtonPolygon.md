# NewtonPolygon

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NewtonPolygon[c, {x, x0}]`**

gives the Newton polygon of the curve c at the vertical line x = x0, the lower convex hull of the support of f(x0 + u, y) in the plane of exponents (j, i) of y^j u^i. The curve c is an AlgebraicCurve\[f, {x, y}\] (affine) or AlgebraicCurve\[F, {x, y, z}\] (projective) object; equivalently the curve may be given as the two arguments f, {x, y} (or F, {x, y, z}), where f is a polynomial with rational coefficients, irreducible over the rationals and of positive degree in y. x must be the curve's first variable; x0 is an exact rational, an exact algebraic number (Sqrt\[2\], I, Root\[...\]: the polygon is the same at every Galois conjugate, so only its minimal polynomial is used) or Infinity (x^dx f(1/x, y) at 0). The result is an Association: "Vertices" -\> the hull vertices {j, i} from left to right; "Exponents" -\> for each edge the common leading exponent s = -(slope) of the Puiseux roots y ~ c (x - x0)^s it carries (s \> 0: roots tending to 0, s = 0: roots tending to a nonzero value, s \< 0: roots tending to Infinity); "Multiplicities" -\> the number of roots on each edge (its horizontal length). The same as c\["NewtonPolygon", {x, x0}\]. Messages: ::pt for a point that is not {x, x0} with an exact x0.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= NewtonPolygon[y^3 + 2 x^3 y - x^7, {x, y}, {x, 0}]
Out[1]= <|"Vertices" -> {{0, 7}, {1, 3}, {3, 0}}, "Exponents" -> {4, 3/2}, "Multiplicities" -> {1, 2}|>
```

### Applications (9)

One edge: four roots, all y ~ x^(3/2)

```mathematica
In[2]:= NewtonPolygon[(y^2 - x^3)^2 - x^7, {x, y}, {x, 0}]
Out[2]= <|"Vertices" -> {{0, 6}, {4, 0}}, "Exponents" -> {3/2}, "Multiplicities" -> {4}|>
```

One root tends to a finite nonzero value (s = 0), two escape to infinity like x^(-1/2)

```mathematica
In[3]:= NewtonPolygon[x y^3 - y + 1, {x, y}, {x, 0}]
Out[3]= <|"Vertices" -> {{0, 0}, {1, 0}, {3, 1}}, "Exponents" -> {0, -1/2}, "Multiplicities" -> {1, 2}|>
```

The series confirm the leading exponents read off the polygon

```mathematica
In[4]:= PuiseuxSeries[x y^3 - y + 1, {x, y}, {x, 0, 2}]
Out[4]= {1 + x + O[x]^2, 1/Sqrt[x] - 1/2 - 3/8 Sqrt[x] - 1/2 x - 105/128 x^(3/2) + O[x]^2}
```

A vertical asymptote: both roots grow like 1/x

```mathematica
In[5]:= NewtonPolygon[x^2 y^2 - x - 1, {x, y}, {x, 0}]
Out[5]= <|"Vertices" -> {{0, 0}, {2, 2}}, "Exponents" -> {-1}, "Multiplicities" -> {2}|>
```

At infinity, in u = 1/x: y ~ u^(-7/3) = x^(7/3)

```mathematica
In[6]:= NewtonPolygon[y^3 + 2 x^3 y - x^7, {x, y}, {x, Infinity}]
Out[6]= <|"Vertices" -> {{0, 0}, {3, 7}}, "Exponents" -> {-7/3}, "Multiplicities" -> {3}|>
```

A simple branch point: two roots ~ (x + 1)^(1/2)

```mathematica
In[7]:= NewtonPolygon[y^2 - x^3 - 1, {x, y}, {x, -1}]
Out[7]= <|"Vertices" -> {{0, 1}, {2, 0}}, "Exponents" -> {1/2}, "Multiplicities" -> {2}|>
```

An algebraic x0: only its minimal polynomial is used

```mathematica
In[8]:= NewtonPolygon[y^2 - (x^2 - 2)^3, {x, y}, {x, Sqrt[2]}]
Out[8]= <|"Vertices" -> {{0, 3}, {2, 0}}, "Exponents" -> {3/2}, "Multiplicities" -> {2}|>
```

A complex root of x^3 + 1 has the same polygon as x0 = -1

```mathematica
In[9]:= NewtonPolygon[y^2 - x^3 - 1, {x, y}, {x, Root[#^3 + 1 &, 2]}]
Out[9]= <|"Vertices" -> {{0, 1}, {2, 0}}, "Exponents" -> {1/2}, "Multiplicities" -> {2}|>
```

A projective curve is read in its chart z = 1

```mathematica
In[10]:= AlgebraicCurve[x^4 + y^4 - z^4, {x, y, z}]["NewtonPolygon", {x, 1}]
Out[10]= <|"Vertices" -> {{0, 1}, {4, 0}}, "Exponents" -> {1/4}, "Multiplicities" -> {4}|>
```

## Implementation notes

**Algorithm.** `prop_newton_polygon` checks that the point is `{x, x0}` with x the curve's first variable (`::pt`). It then fixes a polynomial p whose root is x0:

- a rational x0 = a/b gives the linear p = b x − a;
- `Infinity` gives p = x, applied to x^dx f(1/x, y) (`bpoly_reverse_x`);
- any other exact value is passed to `MinimalPolynomial`, and its minimal polynomial is used. The polygon is the same at every Galois conjugate, so the embedding does not matter. A value without an exact minimal polynomial, such as a machine real, is `::pt`.

In the field K = Q(α) of a root α of p, `ac_loc_from_bpoly_shift` forms G(u, v) = f(α + u, v) with v = y, unshifted, and `ac_loc_newton_polygon` computes the u-adic valuation of every coefficient c_j(u) of v^j (`ac_poly_val`). `ac_lower_hull` takes the lower convex hull of the points (j, val c_j) by a monotone-chain scan, popping a vertex whenever the cross product is ≤ 0, so collinear interior points are dropped. For consecutive vertices (j_a, i_a), (j_b, i_b) the exponent is s = (i_a − i_b)/(j_b − j_a) and the multiplicity j_b − j_a.

**Data structures.** G is an `AcLoc`: an array of `gr_poly` coefficients in u over the number field `AcNF`. The hull is two `slong` arrays of vertex coordinates. The result is assembled as an Association of `"Vertices"`, `"Exponents"` and `"Multiplicities"`.

**Complexity / limits.** One Taylor shift of f to x0 over Q(x0) and a linear hull scan over deg_y f + 1 points, so the cost is the shift over a field of degree [Q(x0) : Q]. This is the full polygon of f(x0 + u, y) in y itself. It is the first step of the Newton–Puiseux recursion only at the fibre point y0 = 0. Roots tending to a finite y0 ≠ 0 appear together on a horizontal (s = 0) edge, and their own polygon is the one of f(x0 + u, y0 + v), which the singularity and Puiseux engines build internally. Not exposed: the characteristic (edge) polynomials. They are used inside the recursion but not returned.

- `Protected`.
- x0 may be:
  - an exact rational;
  - an algebraic number, of which only the minimal polynomial is used, since
    the polygon is the same at every Galois conjugate;
  - `Infinity`.
- Each edge carries n roots y ~ (x − x0)^s:
  - s > 0: the roots tend to 0;
  - s = 0: the roots tend to a finite nonzero value;
  - s < 0: the roots tend to infinity.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Infinity](../../mathematical-constants/Infinity/)

- D. Duval, Rational Puiseux expansions, Compositio Math. 70(2) (1989) 119-154.
- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package 'algcurves', in Computational Approach to Riemann Surfaces, LNM 2013, Springer 2011, 67-123.
- Source: [`src/alg_curves/ac_singular.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_singular.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_local.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_local.c)

## Notes & additional examples

### Notes

- The polygon is the lower convex hull of the points (j, i) with a nonzero term
  y^j (x − x0)^i in f(x0 + u, y), where j is the y-exponent. `"Vertices"` lists
  the hull from left to right. Collinear points inside an edge are dropped.
- For an edge from (j_a, i_a) to (j_b, i_b), `"Exponents"` gives
  s = (i_a − i_b)/(j_b − j_a). The edge carries j_b − j_a roots
  y ~ c (x − x0)^s (`"Multiplicities"`). The sign of s says where the roots go:
  to 0 for s > 0, to a finite nonzero value for s = 0, to infinity for s < 0.
  The full hull is returned, so the roots that tend to a finite nonzero value
  y0 ≠ 0 share a single s = 0 edge. Their own polygon is the one at (x0, y0),
  which `PuiseuxSeries` computes internally.
- x0 may be an exact rational, an exact algebraic number (`Sqrt[2]`, `I`,
  `Root[...]`) or `Infinity`. At an algebraic x0 the polygon is computed over
  Q(x0) from the minimal polynomial alone, since it is the same at every
  conjugate. At infinity the polynomial is x^dx f(1/x, y) at u = 0.
- Messages: `::pt` for a point that is not `{x, x0}` with x the curve's first
  variable, or for an inexact x0 such as `0.5`.
- The same as `c["NewtonPolygon", {x, x0}]`. It is the first step of Duval's
  rational Newton–Puiseux algorithm, which `PuiseuxSeries`,
  `AlgebraicCurveSingularities` and `AlgebraicCurveGenus` iterate.
- Attributes: `Protected`.
- See also: `PuiseuxSeries`, `AlgebraicCurveSingularities`.
