### Worked examples

```mathematica
In[1]:= {JInvariant[y^2 - x^3 + x, {x, y}], JInvariant[y^2 - x^3 - 1, {x, y}]}  (* the two special values: j = 1728 (automorphism group Z/4) and j = 0 (Z/6) *)
```

```mathematica
In[1]:= JInvariant[y^2 - x^4 + x^2 - 2, {x, y}]  (* a curve y^2 = quartic: the classical invariants I, J, with no rational point needed *)
```

```mathematica
In[1]:= JInvariant[AlgebraicCurve[x^3 + y^3 + z^3 - 5 x y z, {x, y, z}]]  (* a projective cubic of the Hesse pencil, through the Aronhold invariants *)
```

```mathematica
In[1]:= With[{m = 5/3}, 27 m^3 (m^3 + 8)^3/(m^3 - 1)^3]  (* the Hesse-pencil formula for x^3 + y^3 + z^3 = 3 m x y z agrees *)
```

```mathematica
In[1]:= JInvariant[x^2 y^3 - x - 1, {x, y}]  (* a quintic of degree 2 in x: the discriminant 1 + 4 y^3 is a cubic with j = 0 *)
```

```mathematica
In[1]:= f = x^3 + y^3 + 2 x y - 1; JInvariant[Subtract @@ First[WeierstrassForm[f, {x, y}, {u, v}]], {u, v}] == JInvariant[f, {x, y}]  (* the Aronhold route agrees with the Weierstrass model *)
```

```mathematica
In[1]:= c = AlgebraicCurve[y^2 + y - x^3 + x, {x, y}]; tau = c["RiemannMatrix", WorkingPrecision -> 30][[1, 1]]; q = Exp[Pi I tau]; {N[c["JInvariant"], 30], 32 (EllipticTheta[2, 0, q]^8 + EllipticTheta[3, 0, q]^8 + EllipticTheta[4, 0, q]^8)^3/(EllipticTheta[2, 0, q] EllipticTheta[3, 0, q] EllipticTheta[4, 0, q])^8}  (* an analytic check: j(τ) from theta constants at the curve's own period ratio reproduces the exact value to 30 digits *)
```

```mathematica
In[1]:= JInvariant[y^2 - x^5 - 1, {x, y}]  (* genus 2: ::genus *)
```

### Notes

- `JInvariant[c]` is the exact rational j-invariant of a genus-1 curve, which is
  the j of its Jacobian. Two curves have the same j exactly when they are
  isomorphic over the algebraic closure. Twists, and whether the curve has a
  rational point, are not visible in j.
- No rational point is needed for y² = (cubic or quartic) (classical I, J), for
  any curve of degree 2 in y or in x (discriminant model), or for any plane cubic
  (Aronhold invariants s, t). Every other curve goes through `WeierstrassForm`,
  and accepts that function's `"Point" -> {x0, y0}` option. Without a rational
  place it gives `::norat`.
- The formulas are j = 6912 I³/(4I³ − J²) for a binary quartic, and
  j = 1728·4A³/(4A³ + 27B²) for v² = u³ + Au + B.
- Analytic counterpart: with τ the 1 × 1 matrix `c["RiemannMatrix"]`,
  j = 32(θ₂⁸ + θ₃⁸ + θ₄⁸)³/(θ₂θ₃θ₄)⁸ at the nome q = e^{iπτ}. This identity is how
  the period computation is checked.
- Attributes: `Protected`. Same as `c["JInvariant"]`. Corresponds to Maple's
  `algcurves[j_invariant]`.
- See also: `WeierstrassForm`, `PeriodMatrix`, `AlgebraicCurveGenus`,
  `EllipticTheta`, `WeierstrassInvariants`.
