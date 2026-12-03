### Worked examples

```mathematica
In[1]:= HyperellipticForm[(y^2 - x^2 - 1)^2 - x^5, {x, y}, {u, v}]  (* a genus-2 quartic that is not quadratic in y: u = (y^2 - 1)/x^2 gives x = (u - 1)^2 and y^2 = 1 + u (u - 1)^4 *)
```

```mathematica
In[1]:= h = HyperellipticForm[x^4 + y^3 + x y, {x, y}, {u, v}]  (* genus 2 from a curve that is cubic in y; u = y/x is a ratio of differentials *)
```

```mathematica
In[1]:= PolynomialRemainder[Numerator[Together[(h[[1, 1]] - h[[1, 2]]) /. h[[2]]]], x^4 + y^3 + x y, y]  (* the model holds on the curve; the function checks this before returning *)
```

```mathematica
In[1]:= First[HyperellipticForm[(x^2 + y^2 - 1)^2 - x^7, {x, y}, {u, v}]]  (* genus 3: P has degree 2g + 2 = 8 *)
```

```mathematica
In[1]:= AlgebraicCurveGenus[v^2 - u^8 + u^4 - u, {u, v}]  (* the model has the same genus *)
```

```mathematica
In[1]:= HyperellipticForm[4 y^2 - 4 y - x^5 - 1, {x, y}, {u, v}]  (* completing the square: v = 2 y - 1 *)
```

```mathematica
In[1]:= HyperellipticForm[y^2 - x^7 - 1, {x, y}, {u, v}]  (* a curve already in form gives the identity map *)
```

```mathematica
In[1]:= AlgebraicCurve[y^3 - x^4 + x^2, {x, y}]["HyperellipticForm", {u, v}]  (* the property form: a superelliptic cubic cover of genus 2 *)
```

```mathematica
In[1]:= HyperellipticForm[x^3 y + y^3 + x, {x, y}, {u, v}]  (* the Klein quartic is not hyperelliptic: ::nhyp *)
```

### Notes

- The result is `{v^2 == P(u), {u -> U(x, y), v -> V(x, y)}}`, a birational map
  from the curve onto v² = P(u). P is squarefree with rational coefficients and
  has degree 2g + 1 or 2g + 2. Only the forward map is returned.
- u is a ratio of two holomorphic differentials, which is a function of degree 2
  on a hyperelliptic curve. x or y then has degree 2 over Q(u), and v comes from
  its discriminant after the square factors are removed, the rational constant
  included.
- The model is not normalised any further. Möbius changes of u, which could move
  a root of P to ∞ (degree 2g + 2 → 2g + 1), are not applied.
- Messages: `::nhyp` (not hyperelliptic, which includes genus 0 and 1), `::vars`
  (the target is not a pair of symbols), `::fail`.
- Attributes: `Protected`. Same as `c["HyperellipticForm", {u, v}]`.
- See also: `HyperellipticCurveQ`, `HolomorphicDifferentials`, `WeierstrassForm`,
  `AlgebraicCurveGenus`.
