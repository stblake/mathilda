# SiegelTheta

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`SiegelTheta[W, s]`**

gives the Riemann (Siegel) theta function sum over n in Z^g of exp(Pi I n.W.n + 2 Pi I n.s) for a g x g complex symmetric matrix W with positive-definite imaginary part (a point of the Siegel upper half space) and a vector s of length g. SiegelTheta\[{a, b}, W, s\] gives the theta function with characteristics a, b (real vectors of length g): the sum of exp(Pi I (n + a).W.(n + a) + 2 Pi I (n + a).(s + b)), computed as exp(Pi I a.W.a + 2 Pi I a.(s + b)) SiegelTheta\[W, s + W.a + b\]. The function evaluates numerically when some argument is an inexact number, at the least precision among them (machine numbers give machine numbers), and stays unevaluated for exact arguments (use N). An invalid W gives ::notsg, mismatched shapes ::dims, and a series that cannot be evaluated at the input's precision (Im W tiny, s huge) ::prec. Algorithm: FLINT's acb\_theta (quasi-linear evaluation by Elkies and Kieffer with rigorous error bounds), after reduction of W to the Siegel fundamental domain; 30 guard bits are carried. Period matrices from PeriodMatrix and points from AbelMap plug in directly.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

Genus 1: θ(τ, z) = θ3(πz, e^{iπτ})

```mathematica
In[1]:= {SiegelTheta[{{0.5 + 1.2 I}}, {0.3}], N[EllipticTheta[3, Pi 0.3, Exp[Pi I (0.5 + 1.2 I)]]]}
Out[1]= {1.0 - 0.0142482*I, 1.0 - 0.0142482*I}
```

The characteristic [1/2, 1/2] is -θ1 in the EllipticTheta normalisation

```mathematica
In[2]:= {SiegelTheta[{{1/2}, {1/2}}, {{1.0 I}}, {0.25}], N[-EllipticTheta[1, Pi/4, Exp[-Pi]]]}
Out[2]= {-0.64359, -0.64359}
```

Exact arguments stay unevaluated; N gives any precision

```mathematica
In[3]:= {SiegelTheta[{{I}}, {0}], N[SiegelTheta[{{I}}, {0}], 30]}
Out[3]= {SiegelTheta[{{I}}, {0}], 1.08643481121330801457531612151}
```

Periodic under s -> s + n; quasi-periodic under s -> s + W n with factor exp(-πi n.W.n - 2πi n.s)

```mathematica
In[4]:= w = {{0.5 + 1.2 I}}; s = {0.3}; Chop[{SiegelTheta[w, s + {1}] - SiegelTheta[w, s], SiegelTheta[w, s + w . {1}]/SiegelTheta[w, s], Exp[-Pi I w[[1, 1]] - 2 Pi I s[[1]]]}]
Out[4]= {0, -41.2532 + 13.404*I, -41.2532 + 13.404*I}
```

Genus 2

```mathematica
In[5]:= SiegelTheta[{{1.0 I, 0.5}, {0.5, 1.0 I}}, {0.1, 0.2}]
Out[5]= 1.09476
```

A theta constant of a genus-2 curve, at 30 digits

```mathematica
In[6]:= W = AlgebraicCurve[y^2 - x^5 + 1, {x, y}]["RiemannMatrix", WorkingPrecision -> 30]; SiegelTheta[W, {0, 0}]
Out[6]= 1.06337820827259324582290267051
```

An odd characteristic (4 a.b odd): θ[a, b] is an odd function and vanishes at 0

```mathematica
In[7]:= Chop[SiegelTheta[{{1/2, 0}, {1/2, 0}}, W, {0, 0}]]
Out[7]= 0
```

The function vanishes at the half-period (1 + τ)/2, here the Abel image between two 2-torsion points

```mathematica
In[8]:= c = AlgebraicCurve[y^2 - x^3 + x, {x, y}]; SiegelTheta[c["RiemannMatrix"], AbelMap[c, {1, 0}, {-1, 0}]]
Out[8]= 0.0
```

Not symmetric: ::notsg

```mathematica
In[9]:= SiegelTheta[{{1.0 I, 0.5}, {0.4, 1.0 I}}, {0.1, 0.2}]
Out[9]= SiegelTheta[{{0.0 + 1.0*I, 0.5}, {0.4, 0.0 + 1.0*I}}, {0.1, 0.2}]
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

**Algorithm.** `builtin_siegel_theta` checks the shapes, a g × g matrix W and vectors s (and a, b) of length g, and answers `::dims` otherwise. It reads every argument into `acb` balls with `ac_expr_to_acb`, which also records the least precision among the inexact inputs. If every argument is exact, the call stays unevaluated, and `N` then supplies the precision. Otherwise all arguments are read again at that precision plus 30 guard bits. `siegel_symmetrize` first makes W exactly symmetric: transposed entries that agree to within 2⁸ ulps of the largest entry, at the input's precision, are replaced by their average, and a larger difference gives `::notsg`. `siegel_ok` then checks that W lies in the Siegel upper half space. W − Wᵀ must contain 0 entrywise, and Im W must have a Cholesky factor (`arb_mat_cho`). Failure gives `::notsg`. Characteristics are reduced to the plain function: θ[a, b](W, s) = exp(πi·a·W·a + 2πi·a·(s + b)) · θ(W, s + W·a + b). The prefactor is computed with `acb_exp_pi_i`. The theta value itself is one call of FLINT's `acb_theta_one`, which implements the Elkies–Kieffer quasi-linear algorithm with rigorous error bounds. Internally it reduces W to the Siegel fundamental domain before summing. A non-finite ball, as when Im W is tiny or s is huge for the available digits, gives `::prec`.

**Data structures.** W is an `acb_mat_t`, and s, a, b are `acb` vectors. The result is converted back with `ac_acb_to_expr` at the input precision. Machine input gives a machine number, and a 30-digit input gives 30 digits.

**Complexity / limits.** `acb_theta` runs in time quasi-linear in the precision for fixed g, and it grows exponentially in g, as every general theta algorithm does. Genus up to about 10 at machine precision is routine. The result is certified by FLINT's ball arithmetic but returned as a midpoint. There is no packed-array or `Compile[]` path, since this is a matrix-argument special function evaluated through FLINT.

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

**See also:** [SiegelReduce](../../algebraic-curves/SiegelReduce/), [Protected](../../expression-information/Protected/), [EllipticTheta](../../special-functions/EllipticTheta/)

- N. D. Elkies, J. Kieffer, Fast evaluation of Riemann theta functions in any dimension, arXiv:2505.22382 (2025).
- B. Deconinck, M. Heil, A. Bobenko, M. van Hoeij, M. Schmies, Computing Riemann theta functions, Math. Comp. 73 (2004) 1417-1442.
- C. Swierczewski, B. Deconinck, Computing Riemann theta functions in Sage with applications, Math. Comput. Simulation 127 (2016) 263-272.
- Source: [`src/alg_curves/ac_theta.c`](https://github.com/stblake/mathilda/blob/main/src/alg_curves/ac_theta.c)
- Specification: [`docs/spec/builtins/algebraic-curves.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/algebraic-curves.md)
- Tests: [`tests/test_alg_curves_riemann.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_riemann.c)

## Notes & additional examples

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
