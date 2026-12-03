### Worked examples

```mathematica
In[1]:= HyperellipticCurveQ[y^2 - x^7 - 1, {x, y}]  (* a curve already in hyperelliptic form, genus 3 *)
```

```mathematica
In[1]:= HyperellipticCurveQ[x^4 + y^4 - 1, {x, y}]  (* a smooth plane quartic is its own canonical model, so it is never hyperelliptic *)
```

```mathematica
In[1]:= HyperellipticCurveQ[(x^2 + y^2 - 1)^2 - x^7, {x, y}]  (* a hidden hyperelliptic curve of genus 3, not quadratic in either variable *)
```

```mathematica
In[1]:= Table[{AlgebraicCurveGenus[f, {x, y}], HyperellipticCurveQ[f, {x, y}]}, {f, {y^2 - x^3 - x, x^4 + y^3 + x y, y^3 - x^5 + x, y^2 - x^8 - 1}}]  (* genus 1 is excluded by definition, genus 2 is always True, a trigonal genus-4 curve is False *)
```

```mathematica
In[1]:= AlgebraicCurve[x^3 y + y^3 + x, {x, y}]["HyperellipticQ"]  (* the Klein quartic; note the property name *)
```

```mathematica
In[1]:= ev = Select[Tuples[{0, 1/2}, {2, 3}], EvenQ[4 #[[1]] . #[[2]]] &]; Length[ev]  (* the 36 even theta characteristics of genus 3 *)
```

```mathematica
In[1]:= Table[Count[ev, ch_ /; Abs[SiegelTheta[ch, AlgebraicCurve[f, {x, y}]["RiemannMatrix"], {0., 0., 0.}]] < 10^-8], {f, {y^2 - x^8 + 1, x^3 y + y^3 + x}}]  (* an analytic cross-check: a hyperelliptic genus-3 curve has exactly one vanishing even theta constant, a non-hyperelliptic one has none *)
```

### Notes

- Hyperelliptic means genus g ≥ 2 together with a map of degree 2 to the
  projective line. The answer is `False` for g = 0 and g = 1, and `True` for every
  genus-2 curve.
- For g ≥ 3 the test is exact, by Noether's theorem: the products ω_iω_j of the
  holomorphic differentials span 2g − 1 dimensions if the curve is hyperelliptic
  and 3g − 3 otherwise. The adjoint numerators are compared modulo f. No
  numerics or rational points are involved.
- A smooth plane quartic (genus 3) is canonically embedded and is never
  hyperelliptic. Hyperelliptic genus-3 plane models are therefore singular.
- The analytic cross-check in the examples is the theta-characteristic criterion.
  For genus 3 the curve is hyperelliptic exactly when one of the 36 even theta
  constants θ[a, b](Ω, 0) vanishes.
- Attributes: `Protected`. Same as `c["HyperellipticQ"]` (the property name has no
  `Curve`). Corresponds to Maple's `algcurves[is_hyperelliptic]`.
- See also: `HyperellipticForm`, `HolomorphicDifferentials`,
  `AlgebraicCurveGenus`, `SiegelTheta`.
