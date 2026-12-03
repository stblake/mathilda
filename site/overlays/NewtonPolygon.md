### Worked examples

```mathematica
In[1]:= NewtonPolygon[(y^2 - x^3)^2 - x^7, {x, y}, {x, 0}]  (* one edge: four roots, all y ~ x^(3/2) *)
```

```mathematica
In[1]:= NewtonPolygon[x y^3 - y + 1, {x, y}, {x, 0}]  (* one root tends to a finite nonzero value (s = 0), two escape to infinity like x^(-1/2) *)
```

```mathematica
In[1]:= PuiseuxSeries[x y^3 - y + 1, {x, y}, {x, 0, 2}]  (* the series confirm the leading exponents read off the polygon *)
```

```mathematica
In[1]:= NewtonPolygon[x^2 y^2 - x - 1, {x, y}, {x, 0}]  (* a vertical asymptote: both roots grow like 1/x *)
```

```mathematica
In[1]:= NewtonPolygon[y^3 + 2 x^3 y - x^7, {x, y}, {x, Infinity}]  (* at infinity, in u = 1/x: y ~ u^(-7/3) = x^(7/3) *)
```

```mathematica
In[1]:= NewtonPolygon[y^2 - x^3 - 1, {x, y}, {x, -1}]  (* a simple branch point: two roots ~ (x + 1)^(1/2) *)
```

```mathematica
In[1]:= NewtonPolygon[y^2 - (x^2 - 2)^3, {x, y}, {x, Sqrt[2]}]  (* an algebraic x0: only its minimal polynomial is used *)
```

```mathematica
In[1]:= NewtonPolygon[y^2 - x^3 - 1, {x, y}, {x, Root[#^3 + 1 &, 2]}]  (* a complex root of x^3 + 1 has the same polygon as x0 = -1 *)
```

```mathematica
In[1]:= AlgebraicCurve[x^4 + y^4 - z^4, {x, y, z}]["NewtonPolygon", {x, 1}]  (* a projective curve is read in its chart z = 1 *)
```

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
