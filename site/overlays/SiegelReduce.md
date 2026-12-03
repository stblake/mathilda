### Worked examples

```mathematica
In[1]:= SiegelReduce[{{0.3 + 0.1 I}}]  (* genus 1 is the classical reduction to the modular fundamental domain: τ -> 3 - 1/τ = i *)
```

```mathematica
In[1]:= SiegelReduce[{{2.7 + 0.05 I}}]  (* the image has |Re τ| ≤ 1/2 and |τ| ≥ 1; M is in SL(2, Z) *)
```

```mathematica
In[1]:= SiegelReduce[N[{{3/10 + I/10}}, 30]]  (* the input precision is kept *)
```

```mathematica
In[1]:= W = AlgebraicCurve[y^2 - x^5 + 1, {x, y}]["RiemannMatrix", WorkingPrecision -> 30]; {R, M} = SiegelReduce[W]; R  (* the reduced Riemann matrix of y^2 = x^5 - 1 *)
```

```mathematica
In[1]:= J = ArrayFlatten[{{0, IdentityMatrix[2]}, {-IdentityMatrix[2], 0}}]; Transpose[M] . J . M == J  (* M is symplectic *)
```

```mathematica
In[1]:= Chop[R - (M[[1 ;; 2, 1 ;; 2]] . W + M[[1 ;; 2, 3 ;; 4]]) . Inverse[M[[3 ;; 4, 1 ;; 2]] . W + M[[3 ;; 4, 3 ;; 4]]]]  (* and W' = (A W + B)(C W + D)^-1 with M = {{A, B}, {C, D}} *)
```

```mathematica
In[1]:= First[SiegelReduce[AlgebraicCurve[x^3 y + y^3 + x, {x, y}]["RiemannMatrix"]]]  (* the Klein quartic: real parts in [-1/2, 1/2] and equal diagonal entries *)
```

```mathematica
In[1]:= SiegelReduce[{{1.0 I, 0.5}, {0.5, 1.0 I}}]  (* an already reduced matrix: M is the identity *)
```

```mathematica
In[1]:= SiegelReduce[{{0.3 + 10^-40 I}}]  (* an imaginary part far below the input precision: ::prec instead of a meaningless answer *)
```

### Notes

- `SiegelReduce[W]` returns `{W', M}` with M ∈ Sp(2g, Z) written in blocks
  `{{A, B}, {C, D}}`, and W' = (A W + B)(C W + D)⁻¹. W' has Minkowski-reduced
  (LLL) imaginary part and real part in [−½, ½]. This is where theta series
  converge fastest, and `SiegelTheta` reduces internally the same way.
- W must be complex symmetric with Im W positive definite, and at least one entry
  must be inexact. Exact input stays unevaluated. The precision of the input is
  kept, with 40 guard bits internally.
- Messages: `::dims` (not square), `::notsg` (not in Siegel space),
  `::prec` (the reduction lost all digits). Transposed entries that differ only
  by rounding at the input's precision (within 2⁸ ulps of the largest entry) are
  averaged first, so a computed Riemann matrix is accepted as it is.
- The representative is reduced to FLINT's tolerance. Matrices that are
  Sp(2g, Z)-equivalent can reduce to different but equally reduced
  representatives.
- Attributes: `Protected`. Corresponds to Maple's `algcurves[Siegel]`.
- See also: `SiegelTheta`, `PeriodMatrix`, `HomologyBasis`, `LatticeReduce`.
