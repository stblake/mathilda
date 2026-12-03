### Worked examples

```mathematica
In[1]:= PeriodMatrix[y^2 - x^3 + x, {x, y}]  (* genus 1: one row (A | B) for the differential dx/(2y) *)
```

```mathematica
In[1]:= {PeriodMatrix[y^2 - x^3 + x, {x, y}, WorkingPrecision -> 30][[1, 2]], N[Gamma[1/4]^2/(2 Sqrt[2 Pi]), 30]}  (* the B-period is the lemniscate constant ϖ, to 30 digits *)
```

```mathematica
In[1]:= c = AlgebraicCurve[y^2 - x^5 + 1, {x, y}]; P = PeriodMatrix[c]  (* genus 2: a 2 × 4 matrix (A | B) *)
```

```mathematica
In[1]:= Chop[Inverse[P[[All, 1 ;; 2]]] . P[[All, 3 ;; 4]] - c["RiemannMatrix"]]  (* the "RiemannMatrix" property is Ω = A^-1 B *)
```

```mathematica
In[1]:= W = c["RiemannMatrix", WorkingPrecision -> 30]; {Precision[W], Chop[W - Transpose[W]], Eigenvalues[Im[W]]}  (* the certificate: Ω is symmetric and Im Ω is positive definite, here at 30 digits *)
```

```mathematica
In[1]:= Chop[W[[1, 2]]^5 - 1]  (* the automorphism (x, y) -> (ζ5 x, y) shows in Ω: an off-diagonal entry is a 5th root of unity *)
```

```mathematica
In[1]:= e = AlgebraicCurve[y^2 + y - x^3 + x, {x, y}]; tau = e["RiemannMatrix", WorkingPrecision -> 30][[1, 1]]  (* the period ratio τ of the elliptic curve 37a1 *)
```

```mathematica
In[1]:= q = Exp[Pi I tau]; {32 (EllipticTheta[2, 0, q]^8 + EllipticTheta[3, 0, q]^8 + EllipticTheta[4, 0, q]^8)^3/(EllipticTheta[2, 0, q] EllipticTheta[3, 0, q] EllipticTheta[4, 0, q])^8, N[JInvariant[e], 30]}  (* j(τ) from theta constants equals the exact JInvariant 110592/37: the periods certify the algebra and vice versa *)
```

```mathematica
In[1]:= Im[AlgebraicCurve[x^3 y + y^3 + x, {x, y}]["RiemannMatrix"][[1, 1]]] - 3 Sqrt[7.]/8  (* the Klein quartic: a closed-form entry 3√7/8 *)
```

```mathematica
In[1]:= PeriodMatrix[y^2 - x^2 - 1, {x, y}]  (* genus 0 has no periods: ::genus *)
```

### Notes

- `PeriodMatrix[c]` is the g × 2g matrix (A | B), with A_jk = ∮_{a_k} ω_j and
  B_jk = ∮_{b_k} ω_j. Here ω_j = P_j dx/f_y are the differentials of
  `HolomorphicDifferentials[c]`, not a normalised basis, and a_k, b_k are the
  cycles of `HomologyBasis[c]`.
- `c["RiemannMatrix"]` is Ω = A⁻¹B. This is the period matrix of the normalised
  differentials A⁻¹ω, which have unit a-periods. Ω is symmetric with Im Ω
  positive definite, and both properties are checked on every call (`::riem`
  otherwise). Together they certify the cycles, the intersection numbers and the
  integrals at once. Ω is ready for `SiegelTheta`, `SiegelReduce` and `AbelMap`.
  Ω is unique only up to Sp(2g, Z), through the choice of homology basis.
- `WorkingPrecision -> p` (digits, default `MachinePrecision`) sets the
  quadrature accuracy, and the entries come back with `Precision` p. Machine
  precision runs entirely in doubles. Higher precision uses ball arithmetic and
  Gauss–Legendre on edge pieces short enough for geometric convergence. Entries
  below 2^−(¾ of the working bits) of the largest are returned as exact-zero
  components.
- Ω is returned exactly symmetric: each pair of transposed entries is replaced
  by its average, which keeps the ball enclosure rigorous because the true Ω is
  symmetric. It can be passed straight to `SiegelTheta` and `SiegelReduce`.
- Results are cached on the curve per precision. Messages: `::genus`,
  `::path` (the continuation failed, as for a near-node), `::quad`, `::homol`,
  `::riem`, `::wprec`.
- Attributes: `Protected`. Same as `c["PeriodMatrix"]`. Corresponds to Maple's
  `algcurves[periodmatrix]`.
- See also: `HomologyBasis`, `HolomorphicDifferentials`, `AbelMap`,
  `SiegelTheta`, `SiegelReduce`, `JInvariant`.
