### Worked examples

```mathematica
In[1]:= e = AlgebraicCurve[y^2 - x^3 - 1, {x, y}];  (* an elliptic curve, with origin O = (0 : 1 : 0) *)
```

```mathematica
In[1]:= RiemannRochBasis[e, <|{0, 1, 0} -> 3, {2, 3} -> -1|>]  (* functions with a pole of order at most 3 at O that vanish at (2, 3): l = deg D - g + 1 = 2 *)
```

```mathematica
In[1]:= RiemannRochBasis[e, <|{0, 1} -> 1, {0, -1} -> 1, {0, 1, 0} -> -2|>]  (* a principal divisor: D = div(x), so L(D) is spanned by 1/x *)
```

```mathematica
In[1]:= RiemannRochBasis[e, <|{-1, 0} -> 2, {0, 1, 0} -> -2|>]  (* 2 (-1, 0) - 2 O is principal because (-1, 0) is a 2-torsion point *)
```

```mathematica
In[1]:= RiemannRochBasis[e, <|{2, 3} -> 1, {2, -3} -> -1|>]  (* degree 0 but not principal: (2, 3) has order 6, not 2 *)
```

```mathematica
In[1]:= e["RiemannRochBasis", CurveDivisor[e, <|{0, 1, 0} -> 2|>]]  (* the property form, with a CurveDivisor *)
```

```mathematica
In[1]:= Length[RiemannRochBasis[e, <|{0, 1, 0} -> 40|>]]  (* large multiplicities stay cheap: l(40 O) = 40 *)
```

```mathematica
In[1]:= Table[Length[RiemannRochBasis[x^3 y + y^3 + x, {x, y}, <|{0, 0} -> k|>]], {k, 0, 8}]  (* the Klein quartic at its flex (0, 0): gaps 1, 2, 4, so it is a Weierstrass point *)
```

```mathematica
In[1]:= RiemannRochBasis[x^4 + y^4 - 1, {x, y}, <|{1, 0} -> 4|>]  (* at the hyperflex (1, 0), 4 P is a canonical divisor: l = g = 3 *)
```

```mathematica
In[1]:= RiemannRochBasis[y^2 - x^3, {x, y}, <|{0, 0} -> 2|>]  (* at the cusp, x = t^2 and y = t^3: the basis has poles t^-2 and t^-1 *)
```

### Notes

- L(D) = {h ∈ K(C) : div(h) + D ≥ 0} ∪ {0}. The basis is a list of rational
  functions in x and y, defined modulo the curve equation. For D = Σ m_P P a
  function in L(D) may have a pole of order at most m_P at P where m_P > 0,
  and must vanish to order at least −m_P where m_P < 0.
- D is a `CurveDivisor` of the same curve (`::curve` otherwise) or an
  Association or list of rules in the form `CurveDivisor` accepts, with the
  same messages (`::place`, `::pt`, `::notpt`, `::sing`). A divisor of
  negative degree gives `{}` at once.
- Algorithm: the Brill–Noether residue theorem. For the least degree
  m ≥ d − 3 at which one exists, choose an adjoint form B of degree m, not
  divisible by f, that vanishes on the positive part of D. Then
  L(D) = {A/B : A adjoint of degree m, v_P(A) ≥ v_P(B) − D(P) at every place P},
  modulo multiples of f. Noether's theorem (the adjoint series of degree
  m ≥ d − 3 is complete) makes this exact.
- Certificate: when deg D > 2g − 2 the dimension must be deg D − g + 1
  (Riemann–Roch), or the call gives `::intern`. Below that bound, ℓ(D)
  depends on the points (the Weierstrass gap example above). The certificate
  does not apply there, and the answer rests on the exactness of the
  construction.
- The curve must be absolutely irreducible, since the genus is needed.
  `::fail` means the construction could not complete, for example when no
  suitable adjoint B turned up within the degree search.
- The same as `c["RiemannRochBasis", D]` and `D["RiemannRochBasis"]`.
  `D["Dimension"]` gives ℓ(D).
- Attributes: `Protected`.
- See also: `CurveDivisor`, `HolomorphicDifferentials`, `AlgebraicCurveGenus`,
  `AlgebraicCurveIntersections`.
