### Worked examples

```mathematica
In[1]:= {SiegelTheta[{{0.5 + 1.2 I}}, {0.3}], N[EllipticTheta[3, Pi 0.3, Exp[Pi I (0.5 + 1.2 I)]]]}  (* genus 1: θ(τ, z) = θ3(πz, e^{iπτ}) *)
```

```mathematica
In[1]:= {SiegelTheta[{{1/2}, {1/2}}, {{1.0 I}}, {0.25}], N[-EllipticTheta[1, Pi/4, Exp[-Pi]]]}  (* the characteristic [1/2, 1/2] is -θ1 in the EllipticTheta normalisation *)
```

```mathematica
In[1]:= {SiegelTheta[{{I}}, {0}], N[SiegelTheta[{{I}}, {0}], 30]}  (* exact arguments stay unevaluated; N gives any precision *)
```

```mathematica
In[1]:= w = {{0.5 + 1.2 I}}; s = {0.3}; Chop[{SiegelTheta[w, s + {1}] - SiegelTheta[w, s], SiegelTheta[w, s + w . {1}]/SiegelTheta[w, s], Exp[-Pi I w[[1, 1]] - 2 Pi I s[[1]]]}]  (* periodic under s -> s + n; quasi-periodic under s -> s + W n with factor exp(-πi n.W.n - 2πi n.s) *)
```

```mathematica
In[1]:= SiegelTheta[{{1.0 I, 0.5}, {0.5, 1.0 I}}, {0.1, 0.2}]  (* genus 2 *)
```

```mathematica
In[1]:= W = AlgebraicCurve[y^2 - x^5 + 1, {x, y}]["RiemannMatrix", WorkingPrecision -> 30]; SiegelTheta[W, {0, 0}]  (* a theta constant of a genus-2 curve, at 30 digits *)
```

```mathematica
In[1]:= Chop[SiegelTheta[{{1/2, 0}, {1/2, 0}}, W, {0, 0}]]  (* an odd characteristic (4 a.b odd): θ[a, b] is an odd function and vanishes at 0 *)
```

```mathematica
In[1]:= c = AlgebraicCurve[y^2 - x^3 + x, {x, y}]; SiegelTheta[c["RiemannMatrix"], AbelMap[c, {1, 0}, {-1, 0}]]  (* the function vanishes at the half-period (1 + τ)/2, here the Abel image between two 2-torsion points *)
```

```mathematica
In[1]:= SiegelTheta[{{1.0 I, 0.5}, {0.4, 1.0 I}}, {0.1, 0.2}]  (* not symmetric: ::notsg *)
```

### Notes

- `SiegelTheta[W, s]` = Σ_{n ∈ Zᵍ} exp(πi n·W·n + 2πi n·s). W is a g × g complex
  symmetric matrix with Im W positive definite, a point of the Siegel upper half
  space. `SiegelTheta[{a, b}, W, s]` is the theta function with characteristics,
  Σ exp(πi (n + a)·W·(n + a) + 2πi (n + a)·(s + b)).
- Genus 1: `SiegelTheta[{{τ}}, {z}]` = `EllipticTheta[3, π z, e^{iπτ}]`. The
  characteristics [½, 0], [0, ½] and [½, ½] give θ₂, θ₄ and −θ₁.
- The function evaluates only when some argument is inexact, at the least
  precision among the arguments, with 30 guard bits. Machine input gives a
  machine number. Exact input stays unevaluated, so use `N`.
- Messages: `::dims` (shapes), `::notsg` (W not symmetric with Im W > 0),
  `::prec` (the series cannot be bounded at the input's precision). Transposed
  entries that differ only by rounding at the input's precision (within 2⁸ ulps
  of the largest entry) are averaged, so a computed Riemann matrix is accepted;
  a genuinely asymmetric W is refused.
- The algorithm is FLINT's `acb_theta` (Elkies–Kieffer), with rigorous ball
  arithmetic and quasi-linear cost in the precision.
- Attributes: `Protected`.
- See also: `SiegelReduce`, `PeriodMatrix`, `AbelMap`, `EllipticTheta`,
  `HyperellipticCurveQ`.
