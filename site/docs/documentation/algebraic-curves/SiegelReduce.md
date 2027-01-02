# SiegelReduce

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SiegelReduce[W]`**

reduces a g x g Riemann matrix W (complex symmetric, positive-definite imaginary part, inexact entries) towards the Siegel fundamental domain, returning {W', M} with M an integer symplectic 2g x 2g matrix ({{A, B}, {C, D}} blocks) and W' = (A W + B)(C W + D)^-1 the transformed matrix, whose imaginary part is Minkowski-reduced and whose real part lies in \[-1/2, 1/2\]; the theta series converges fastest there. Algorithm: FLINT's acb\_siegel\_reduce (Siegel's algorithm with LLL); the image is checked to be in Siegel space and reduced. An invalid W gives ::notsg, a non-square argument ::dims, and an input whose imaginary part is too small for its precision ::prec (give W with more digits). Corresponds to Maple's algcurves\[Siegel\].

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

Genus 1 is the classical reduction to the modular fundamental domain: τ -> 3 - 1/τ = i

```mathematica
In[1]:= SiegelReduce[{{0.3 + 0.1 I}}]
Out[1]= {{{1.0*I}}, {{-3, 1}, {-1, 0}}}
```

The image has |Re τ| ≤ 1/2 and |τ| ≥ 1; M is in SL(2, Z)

```mathematica
In[2]:= SiegelReduce[{{2.7 + 0.05 I}}]
Out[2]= {{{0.307692 + 1.53846*I}}, {{-4, 11}, {-3, 8}}}
```

The input precision is kept

```mathematica
In[3]:= SiegelReduce[N[{{3/10 + I/10}}, 30]]
Out[3]= {{{1.00000000000000000000000000000*I}}, {{-3, 1}, {-1, 0}}}
```

The reduced Riemann matrix of y^2 = x^5 - 1

```mathematica
In[4]:= W = AlgebraicCurve[y^2 - x^5 + 1, {x, y}]["RiemannMatrix", WorkingPrecision -> 30]; {R, M} = SiegelReduce[W]; R
Out[4]= {{0.309016994374947424102293417183 + 0.951056516295153572116439333379*I, -0.500000000000000000000000000000 + 0.363271264002680442947733378740*I}, {-0.500000000000000000000000000000 + 0.363271264002680442947733378740*I, -0.309016994374947424102293417183 + 0.951056516295153572116439333379*I}}
```

M is symplectic

```mathematica
In[5]:= J = ArrayFlatten[{{0, IdentityMatrix[2]}, {-IdentityMatrix[2], 0}}]; Transpose[M] . J . M == J
Out[5]= True
```

And W' = (A W + B)(C W + D)^-1 with M = {{A, B}, {C, D}}

```mathematica
In[6]:= Chop[R - (M[[1 ;; 2, 1 ;; 2]] . W + M[[1 ;; 2, 3 ;; 4]]) . Inverse[M[[3 ;; 4, 1 ;; 2]] . W + M[[3 ;; 4, 3 ;; 4]]]]
Out[6]= {{0, 0}, {0, 0}}
```

The Klein quartic: real parts in [-1/2, 1/2] and equal diagonal entries

```mathematica
In[7]:= First[SiegelReduce[AlgebraicCurve[x^3 y + y^3 + x, {x, y}]["RiemannMatrix"]]]
Out[7]= {{-0.125 + 0.992157*I, -0.375 + 0.330719*I, 0.375 - 0.330719*I}, {-0.375 + 0.330719*I, -0.125 + 0.992157*I, -0.375 + 0.330719*I}, {0.375 - 0.330719*I, -0.375 + 0.330719*I, -0.125 + 0.992157*I}}
```

An already reduced matrix: M is the identity

```mathematica
In[8]:= SiegelReduce[{{1.0 I, 0.5}, {0.5, 1.0 I}}]
Out[8]= {{{1.0*I, 0.5}, {0.5, 1.0*I}}, {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}}}
```

An imaginary part far below the input precision: ::prec instead of a meaningless answer

```mathematica
In[9]:= SiegelReduce[{{0.3 + 10^-40 I}}]
Out[9]= SiegelReduce[{{0.3 + 1.0*^-40*I}}]
```

## Algorithm

ac_theta.c ---------- SiegelTheta (Riemann theta functions with characteristics) and SiegelReduce (reduction of a Riemann matrix to the Siegel fundamental domain), on FLINT's acb_theta (Elkies-Kieffer quasi-linear algorithm, rigorous ball arithmetic).

```text
  SiegelTheta[W, s]          = sum_(n in Z^g) exp(pi i n.W.n + 2 pi i n.s)
  SiegelTheta[{a, b}, W, s]  = sum_n exp(pi i (n+a).W.(n+a) + 2 pi i (n+a).(s+b))
                             = exp(pi i a.W.a + 2 pi i a.(s+b)) SiegelTheta[W, s + W.a + b]
```

W symmetric with positive-definite imaginary part.

## Implementation notes

**Algorithm.** `builtin_siegel_reduce` requires a square g × g list matrix (`::dims` otherwise) with at least one inexact entry. Exact input stays unevaluated. It reads W at the input's precision plus 40 guard bits makes it exactly symmetric (`siegel_symmetrize` first makes W exactly symmetric: transposed entries that agree to within 2⁸ ulps of the largest entry, at the input's precision, are replaced by their average, and a larger difference gives `::notsg`), and checks `siegel_ok`: W − Wᵀ must contain 0 and Im W must pass a Cholesky test, otherwise `::notsg`. FLINT's `acb_siegel_reduce` then computes an integer symplectic M = ((A, B), (C, D)) ∈ Sp(2g, Z). This is Siegel's reduction algorithm, in the form described by Deconinck et al. (2004). It alternates a lattice (LLL) reduction of Im W by a unimodular change of basis, integer translations that bring Re W into [−½, ½], and a quasi-inversion in the first coordinate while that entry has modulus below 1. `acb_siegel_transform` applies W' = (A W + B)(C W + D)⁻¹. The image is checked to lie in Siegel space and to be reduced to tolerance 2⁻¹⁰ (`acb_siegel_is_reduced`). If it is not, the input carried too few digits for its imaginary part, and the result is `::prec`. For example, `{{0.3 + 10^-40 I}}` at machine precision once returned a nonsense 77824.

**Data structures.** W and W' are `acb_mat_t`, and M is an `fmpz_mat_t` of size 2g × 2g. The output `{W', M}` holds W' at the input precision and M as integers. M uses the block convention ((A, B), (C, D)), with the action W ↦ (A W + B)(C W + D)⁻¹.

**Complexity / limits.** The cost is polynomial in g for each reduction round, dominated by LLL. In theory the number of rounds is bounded by the input's distance from the fundamental domain, and in practice it is a handful. The reduction is approximate: Minkowski reduction is done by LLL, so the result is "reduced" to FLINT's tolerance, not necessarily the unique point of the fundamental domain. Two inputs related by Sp(2g, Z) may reduce to different, equally good, representatives. The same rounding-level symmetrization as `SiegelTheta` applies, so a computed Riemann matrix is accepted as it is.

- `Protected`. `SiegelReduce` corresponds to Maple's `algcurves[Siegel]`.
- The functions evaluate on inexact input, at its precision.
- θ[½,½] = −θ₁ in the `EllipticTheta` normalisation.
- An inexact W whose transposed entries differ only by rounding (within 2⁸
  ulps of its largest entry, at its precision) is symmetrized; a genuinely
  asymmetric W gives `::notsg`. `c["RiemannMatrix"]` is returned exactly
  symmetric, so it can be passed straight to either function.
- Malformed shapes give `::dims`; a theta series that cannot be evaluated at
  the input's precision gives `::prec`. `SiegelReduce` checks that its image is
  in Siegel space and reduced, and gives `::prec` when the input's imaginary
  part is too small for its precision (`{{0.3 + 10^-40 I}}` at machine
  precision).

**Attributes:** `Protected`.

## References

**See also:** [SiegelTheta](../../algebraic-curves/SiegelTheta/), [Protected](../../expression-information/Protected/), [EllipticTheta](../../special-functions/EllipticTheta/)

- N. D. Elkies, J. Kieffer, Fast evaluation of Riemann theta functions in any dimension, arXiv:2505.22382 (2025).
- B. Deconinck, M. Heil, A. Bobenko, M. van Hoeij, M. Schmies, Computing Riemann theta functions, Math. Comp. 73 (2004) 1417-1442.
- B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package algcurves, in Computational Approach to Riemann Surfaces, LNM 2013, Springer (2011) 67-123.
- Source: [`src/alg_curves/ac_theta.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_theta.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_riemann.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_riemann.c)

## Notes & additional examples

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
