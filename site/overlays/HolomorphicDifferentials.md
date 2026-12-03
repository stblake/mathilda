### Worked examples

```mathematica
In[1]:= HolomorphicDifferentials[y^2 - x^7 - 1, {x, y}]  (* hyperelliptic genus 3: x^k dx/(2 y) for k < g *)
```

```mathematica
In[1]:= HolomorphicDifferentials[y^2 - x^6 - 1, {x, y}]  (* an even-degree model of genus 2 gives the same pattern *)
```

```mathematica
In[1]:= HolomorphicDifferentials[x^4 + y^4 - z^4, {x, y, z}]  (* a smooth plane quartic: every polynomial of degree at most 1 is adjoint, so the numerators are 1, x, y (the last cancels to 1/(4 y^2)) *)
```

```mathematica
In[1]:= HolomorphicDifferentials[y^3 + 2 x^3 y - x^7, {x, y}]  (* a singular septic of genus 2: the numerators satisfy the conductor conditions *)
```

```mathematica
In[1]:= AlgebraicCurve[x^2 y^3 + x^3 y^2 + x^5 + y^5 + x y, {x, y}]["AdjointPolynomials", 2]  (* a quintic with a node: the numerators are the conics through the node *)
```

```mathematica
In[1]:= Table[Length[HolomorphicDifferentials[x^n + y^n - 1, {x, y}]], {n, 3, 7}]  (* Fermat curves: g = (n - 1)(n - 2)/2 differentials *)
```

```mathematica
In[1]:= HolomorphicDifferentials[(x^2 + y^2)^3 - 4 x^2 y^2, {x, y}]  (* genus 0: no holomorphic differentials *)
```

```mathematica
In[1]:= Check[HolomorphicDifferentials[x^2 + y^2, {x, y}], "not absolutely irreducible"]  (* the genus check behind it gives ::absirr *)
```

### Notes

- Each entry P_k(x, y)/f_y(x, y) is a rational function. The differential is
  ω_k = P_k dx/f_y, so multiply by dx. Together the ω_k form a basis of the
  g-dimensional space of differentials of the first kind on the normalisation.
- Brill–Noether: P runs over the adjoint polynomials of degree ≤ d − 3, d the
  total degree. At every branch of every singular point of the projective
  closure, affine or at infinity, written as u = u0 + γ T^e in a chart where
  the curve is G(u, v) = 0, the adjoint condition is
  v_T(P) ≥ v_T(G_v) − (e − 1). Smooth points impose nothing once
  deg P ≤ d − 3.
- The conditions are exact rational linear equations, written at one branch
  per Galois class. The basis is the reduced nullspace, with integral,
  primitive coefficients, in the graded monomial order. It is a basis, not a
  normalised one. `PeriodMatrix` integrates exactly this basis over a
  homology basis, and `c["RiemannMatrix"]` gives the normalised Ω = A⁻¹B.
- Certificate: the number of adjoints equals the genus from
  `AlgebraicCurveGenus`, or the call gives `::intern`.
- A curve that is not absolutely irreducible gives `::absirr`. The message is
  reported under `AlgebraicCurveGenus`, since it comes from the genus check.
- `c["AdjointPolynomials", m]` gives the adjoints of any degree m. For
  m ≥ d − 3 these are the adjoint forms that the Riemann–Roch computation
  uses.
- The same as `c["HolomorphicDifferentials"]`, cached on the curve.
  Corresponds to Maple's `algcurves[differentials]`.
- Attributes: `Protected`.
- See also: `AlgebraicCurveGenus`, `IntegralBasis`, `RiemannRochBasis`,
  `PeriodMatrix`.
