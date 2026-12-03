---
references:
  - "J. R. Sendra, F. Winkler, S. Pérez-Díaz, Rational Algebraic Curves: A Computer Algebra Approach, Springer (2008), ch. 4."
  - "B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package algcurves, in Computational Approach to Riemann Surfaces, LNM 2013, Springer (2011) 67-123."
source: src/alg_curves/ac_forms.c
---
**Algorithm.** `builtin_implicitization` takes `{X(t), Y(t)}, t, {x, y}`. It brings X = p/q and Y = r/s to lowest terms with `Together` and first checks that p, q, r, s are polynomials in t. Without that check, `Resultant` of a transcendental input such as `Sin[t]` would stay unevaluated and be wrapped as a "curve". Elimination is one resultant, R(x, y) = Res_t(q·x − p, s·y − r). `FactorList` splits R, and the single irreducible factor that involves x or y is the curve. When the map t ↦ (X, Y) has degree k onto its image (an improper parametrization), R is that factor to the k-th power times constants, so the same curve comes back. The factor is passed through `ac_canonicalize`, which applies the same validation and normal form as `AlgebraicCurve[...]`: rational coefficients, positive y-degree, irreducibility over Q, cleared content, and a positive leading coefficient. A bad input therefore produces a message and an unevaluated call, not an inert object.

**Data structures.** The elimination is ordinary `Expr` code (`Together`, `Resultant`, `FactorList`). The result is a canonical `AlgebraicCurve[f, {x, y}]`, which is cached like any other curve, so later property queries reuse it.

**Complexity / limits.** There is a single Sylvester resultant in t, of size about deg X + deg Y, followed by one bivariate factorization. It is fast for the degrees that occur in practice. The parametrization must be rational over Q. Algebraic coefficients, and a constant pair (no curve), give `::fail`, and a malformed call gives `::args`. The Gröbner fallback mentioned in the plan is not implemented. If more than one factor of R involves x or y, the result is `::fail` rather than a guess.
