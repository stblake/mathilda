### Worked examples

```mathematica
In[1]:= AlgebraicCurveImplicitization[{(1 - t^2)/(1 + t^2), 2 t/(1 + t^2)}, t, {x, y}]  (* the rational parametrization of the unit circle *)
```

```mathematica
In[1]:= n = AlgebraicCurveImplicitization[{t^2 - 1, t^3 - t}, t, {x, y}]  (* both t = 1 and t = -1 map to the origin, so the image has a node there *)
```

```mathematica
In[1]:= AlgebraicCurveSingularities[n]  (* the node: two branches, δ = 1, which accounts for all of the cubic's arithmetic genus *)
```

```mathematica
In[1]:= AlgebraicCurveParametrization[n, t]  (* the round trip returns the same parametrization *)
```

```mathematica
In[1]:= AlgebraicCurveImplicitization[{ChebyshevT[3, t], ChebyshevT[2, t]}, t, {x, y}]  (* a Chebyshev curve: T2(x) = T6(t) = T3(y) *)
```

```mathematica
In[1]:= AlgebraicCurveImplicitization[{t^2, t^4}, t, {x, y}]  (* an improper parametrization traces y = x^2 twice; the curve is returned once *)
```

```mathematica
In[1]:= AlgebraicCurveImplicitization[{t^2 + 1, t^3 - t}, t, {u, v}]  (* any pair of symbols names the coordinates; t = ±1 meet at the node (2, 0) *)
```

```mathematica
In[1]:= AlgebraicCurveGenus[AlgebraicCurveImplicitization[{t/(t^3 + 1), t^2/(t^3 + 1)}, t, {x, y}]]  (* the folium x^3 + y^3 = x y; every rationally parametrized curve has genus 0 *)
```

```mathematica
In[1]:= AlgebraicCurveImplicitization[{Sin[t], Cos[t]}, t, {x, y}]  (* transcendental components are refused with ::fail *)
```

### Notes

- The curve is the irreducible factor of
  Res_t(den X · x − num X, den Y · y − num Y) that involves x or y. It is
  returned as a validated, canonical `AlgebraicCurve`.
- A parametrization of degree k onto its image (k > 1) gives the same curve as a
  proper one. `AlgebraicCurveParametrization` of the result is always proper,
  because it has degree 1.
- X and Y must be rational functions of t with rational coefficients. Otherwise
  the result is `::fail`. A constant pair also gives `::fail`. A call of the
  wrong shape gives `::args`.
- Attributes: `Protected`. Corresponds to Maple's `algcurves[implicitize]`. The
  inverse operation is `AlgebraicCurveParametrization`.
- See also: `AlgebraicCurveParametrization`, `AlgebraicCurve`, `Resultant`,
  `GroebnerBasis`.
