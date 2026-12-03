### Worked examples

```mathematica
In[1]:= AlgebraicCurveParametrization[y^2 - x^3 - x^2, {x, y}, t]  (* the nodal cubic, from its place at infinity; here t = y/x, the slope of the line through the node *)
```

```mathematica
In[1]:= AlgebraicCurveParametrization[y^2 - x^3 - x^2, {x, y}, t, "Point" -> {3, 6}]  (* the option "Point" chooses the place, which goes to t = Infinity *)
```

```mathematica
In[1]:= AlgebraicCurveParametrization[(x^2 + y^2 + 4 y)^2 - 16 (x^2 + y^2), {x, y}, t]  (* the cardioid: three cusps (the origin and the two circular points) take the genus of a quartic from 3 to 0 *)
```

```mathematica
In[1]:= AlgebraicCurveParametrization[y^4 - x^3, {x, y}, t, "Point" -> {0, 0}]  (* a cusp has one branch, so it is a valid place; it goes to t = Infinity *)
```

```mathematica
In[1]:= p = AlgebraicCurveParametrization[x^3 + y^3 - 3 x y, {x, y}, t]  (* the folium of Descartes *)
```

```mathematica
In[1]:= Together[(x^3 + y^3 - 3 x y) /. p]  (* substitution certifies the result, as the function itself does before returning *)
```

```mathematica
In[1]:= AlgebraicCurveImplicitization[{x, y} /. p, t, {x, y}]  (* implicitization inverts it *)
```

```mathematica
In[1]:= AlgebraicCurve[x^2 + y^2 - 1, {x, y}]["Parametrization", s]  (* the property form on a curve object *)
```

```mathematica
In[1]:= AlgebraicCurveParametrization[x^2 + y^2 - 3, {x, y}, t]  (* no rational point exists (3 is not a sum of two rational squares), so ::norat and no parametrization over Q *)
```

```mathematica
In[1]:= AlgebraicCurveParametrization[y^2 - x^3 - x, {x, y}, t]  (* a curve of genus 1 has no rational parametrization: ::genus *)
```

### Notes

- The result `{x -> X(t), y -> Y(t)}` is birational onto the curve. Its inverse is
  the degree-1 function h with L(P) = ⟨1, h⟩, where P is the place used. That place
  is sent to t = ∞.
- The parametrization is over Q. Points come from the `"Point" -> {x0, y0}` option
  (or projective `{x0, y0, z0}`), or from a search: points at infinity first, then
  affine points of small height.
- A point given with `"Point"` must be rational and have a single branch, so a
  node is refused (`::pt`) but a cusp is accepted. For example,
  `"Point" -> {0, 0}` on y² = x³ + x² is refused.
- Messages: `::genus` (genus ≠ 0), `::norat` (no usable rational place found),
  `::pt` (bad `"Point"`), `::par` (the parameter is not a symbol), `::fail`.
- Not yet supported: curves whose only rational places are multi-branch
  singularities, or have large height. The four-leaved rose
  (x² + y²)³ = 4x²y² gives `::norat`. This case needs the anticanonical-divisor
  route of van Hoeij (1997).
- Attributes: `Protected`. Same as `c["Parametrization", t]`. Corresponds to
  Maple's `algcurves[parametrization]`.
- See also: `AlgebraicCurveImplicitization`, `AlgebraicCurveGenus`,
  `RiemannRochBasis`, `WeierstrassForm`.
