### Worked examples

```mathematica
In[1]:= WeierstrassForm[x^3 + y^3 - 1, {x, y}, {u, v}]  (* the Fermat cubic, from a rational flex at infinity: j = 0 *)
```

```mathematica
In[1]:= WeierstrassForm[x^3 + y^3 - 1, {x, y}, {u, v}, "Point" -> {1, 0}]  (* another rational place gives the same model with different maps *)
```

```mathematica
In[1]:= c = AlgebraicCurve[y^2 - x^4 - 1, {x, y}]; w = WeierstrassForm[c, {u, v}]  (* a quartic with a tacnode at infinity (δ = 2), so genus 3 - 2 = 1 *)
```

```mathematica
In[1]:= PolynomialRemainder[Numerator[Together[(v^2 - u^3 + 4 u) /. w[[2]]]], y^2 - x^4 - 1, y]  (* the forward map lands on the model, modulo the curve *)
```

```mathematica
In[1]:= PolynomialRemainder[Numerator[Together[(y^2 - x^4 - 1) /. w[[3]]]], v^2 - u^3 + 4 u, v]  (* the inverse map lands on the curve, modulo the model *)
```

```mathematica
In[1]:= f = x^3 + y^3 + 2 x y - 1; {JInvariant[Subtract @@ First[WeierstrassForm[f, {x, y}, {u, v}]], {u, v}], JInvariant[f, {x, y}]}  (* a birational invariant: the model and the cubic (Aronhold invariants) give the same j *)
```

```mathematica
In[1]:= WeierstrassForm[y^2 + y - x^3 + x, {x, y}, {u, v}]  (* the long form of 37a1 only needs its square completed *)
```

```mathematica
In[1]:= AlgebraicCurve[y^2 x - x^3 - 1, {x, y}]["WeierstrassForm", {u, v}]  (* the property form on a curve object *)
```

```mathematica
In[1]:= WeierstrassForm[3 x^3 + 4 y^3 + 5, {x, y}, {u, v}]  (* Selmer's cubic has no rational point: ::norat; JInvariant still gives 0 *)
```

```mathematica
In[1]:= WeierstrassForm[y^2 - x^5 - 1, {x, y}, {u, v}]  (* genus 2: ::genus *)
```

### Notes

- The result is `{v^2 == u^3 + A u + B, {u -> U(x, y), v -> V(x, y)}, {x -> X(u, v), y -> Y(u, v)}}`
  with A and B rational. It gives the short model together with the forward
  birational map and its inverse.
- The rational place P used is sent to the point at infinity of the model: u has
  a double pole at P and v a triple pole. `"Point" -> {x0, y0}` (or projective
  `{x0, y0, z0}`) chooses it, and P must have a single branch. A translation on
  the curve, defined over Q, relates the models from two rational places. Their
  maps differ, A and B can change only by (A, B) → (λ⁴A, λ⁶B) with λ ∈ Q, and the
  j-invariant does not change.
- Both maps are verified by substitution before they are returned. The model is
  short but not minimal: it has no reduction u → u/λ², v → v/λ³.
- Messages: `::genus` (genus ≠ 1), `::norat` (no rational place found),
  `::pt` (an invalid `"Point"`), `::vars` (the target is not a pair of symbols),
  `::fail`.
- `JInvariant` needs no rational point for curves of degree 2 in a variable or
  for plane cubics. Use it when `WeierstrassForm` cannot find a place.
- Attributes: `Protected`. Same as `c["WeierstrassForm", {u, v}]`. Corresponds to
  Maple's `algcurves[Weierstrassform]`.
- See also: `JInvariant`, `RiemannRochBasis`, `CurveDivisor`, `PeriodMatrix`,
  `WeierstrassP`.
