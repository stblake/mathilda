### Worked examples

```mathematica
In[1]:= e = AlgebraicCurve[y^2 - x^3 - 1, {x, y}];  (* an elliptic curve with rational points (2, +-3), (0, +-1), (-1, 0) and the origin (0 : 1 : 0) *)
```

```mathematica
In[1]:= p1 = CurveDivisor[e, <|{2, 3} -> 1|>]  (* affine points are keyed by normalised projective coordinates *)
```

```mathematica
In[1]:= o = CurveDivisor[e, {{0, 1, 0} -> 1, {-1, 0} -> 0}]  (* a list of rules also works; zero multiplicities are dropped *)
```

```mathematica
In[1]:= 2 p1 - 3 o  (* integer combinations of divisors of one curve *)
```

```mathematica
In[1]:= d = p1 + 2 o; {d["Degree"], d["EffectiveQ"], d["Support"], d["Dimension"]}  (* properties of P + 2 O *)
```

```mathematica
In[1]:= d["RiemannRochBasis"]  (* L(P + 2 O): functions with at most a simple pole at P and a double pole at O *)
```

```mathematica
In[1]:= {(p1 - o)["Dimension"], (CurveDivisor[e, <|{2, -3} -> 1|>] + p1 - 2 o)["Dimension"]}  (* P - O is not principal; (2, -3) + (2, 3) - 2 O is the divisor of x - 2 *)
```

```mathematica
In[1]:= CurveDivisor[y^2 - x^3, {x, y}, <|{0, 0} -> 2|>]  (* the cusp is a singular point with one place, so it is allowed *)
```

```mathematica
In[1]:= Check[CurveDivisor[y^2 - x^2 (x + 1), {x, y}, <|{0, 0} -> 1|>], "not a single place"]  (* the node carries two places: ::sing *)
```

```mathematica
In[1]:= p1["Properties"]  (* the properties a divisor answers *)
```

### Notes

- A divisor is a finite formal sum Σ m_P P of places of the normalisation.
  Here every P is a rational point of the projective closure that carries a
  single place: a smooth point, or a singular point with one branch (a cusp,
  for instance). Points are given as `{x0, y0}` or `{x0, y0, z0}` with rational
  coordinates.
- Canonical form: the keys are normalised projective coordinates (`{x, y, 1}`,
  `{t, 1, 0}` or `{1, 0, 0}`), sorted. Repeated points are merged and zero
  multiplicities dropped. Every key is validated, zero multiplicity or not.
- Arithmetic: `D1 + D2`, `D1 - D2` and `n D` work through UpValues of
  `CurveDivisor`, installed on first use. They apply only to divisors of the
  same curve. The result is re-canonicalised.
- Properties `D["name"]`: `"Degree"` (Σ m_P), `"EffectiveQ"` (no negative
  m_P), `"Support"`, `"Curve"`, `"RiemannRochBasis"` (a basis of L(D)),
  `"Dimension"` (ℓ(D) = dim L(D)) and `"Properties"`. An unknown name gives
  `CurveDivisor::nomthd`.
- Messages: `::place` (an entry that is not point → integer), `::pt` (a point
  without rational coordinates, such as `{Sqrt[2], 0}`), `::notpt` (not on the
  curve), `::sing` (a singular point with several branches).
- Not yet supported: places at algebraic, non-rational points, and individual
  branches of a multi-branch singular point.
- Attributes: `Protected`.
- See also: `RiemannRochBasis`, `AlgebraicCurve`, `AlgebraicCurveIntersections`.
