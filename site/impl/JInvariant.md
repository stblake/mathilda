---
references:
  - "M. van Hoeij, An algorithm for computing the Weierstrass normal form, Proc. ISSAC '95, 90-95."
  - "B. Deconinck, M. S. Patterson, Computing with plane algebraic curves and Riemann surfaces: the algorithms of the Maple package algcurves, in Computational Approach to Riemann Surfaces, LNM 2013, Springer (2011) 67-123."
source: src/alg_curves/ac_forms.c
---
**Algorithm.** `prop_jinvariant` requires geometric genus 1 (`::genus` otherwise) and tries four routes in order. Only the last one needs a rational point.

1. **y² = q(x) with deg q ≤ 4.** This route reads the `ac_bpoly_t` shape directly. For q = ax⁴ + bx³ + cx² + dx + e, it computes the classical invariants of the binary quartic, I = 12ae − 3bd + c² and J = 72ace + 9bcd − 27ad² − 27eb² − 2c³. Then j = 6912 I³/(4I³ − J²). A cubic q is treated as a quartic with a = 0.
2. **Degree 2 in y (or, on a second pass, in x).** The curve is a(x)y² + b(x)y + c(x). Completing the square gives w² = b² − 4ac. Squares are removed from its factorisation, and if the squarefree part s(x) is a cubic or quartic, then j is the I/J formula applied to s. Over the algebraic closure, a twist by a constant does not change j.
3. **Plane cubics** (total degree 3). These use the Aronhold invariants from the Hessian pencil. With F the homogenised cubic and H = Hess(F), the λ²μ-coefficient of Hess(λF + μH) is sF and the λμ²-coefficient is tF − sH. Here s is read off by `Together` and t by `SolveAlways`. On y²z = x³ + axz² + bz³ these are s = −576a and t = 41472b, so j = 1728·4a³/(4a³ + 27b²) with a = −s/576 and b = t/41472. The ratio is projectively invariant.
4. **Otherwise**, `weierstrass` (the engine behind `WeierstrassForm`) produces v² = u³ + Au + B at a rational place, and j = 1728·4A³/(4A³ + 27B²). Without a rational place the result is `::norat`.

A route's answer is accepted only if it is an exact rational number (`is_rational_expr`). If not, the next route is tried.

**Data structures.** The routes read the coefficients from the curve's `ac_bpoly_t` (`fmpz_poly` coefficients in x). The invariant formulas are evaluated as exact `Expr` arithmetic (`CoefficientList`, `FactorList`, `Det` of the Hessians). The result is a rational number.

**Complexity / limits.** Routes 1 to 3 cost one factorisation, or two 3 × 3 symbolic determinants, so they are effectively instant, and they need no rational point. Selmer's cubic 3x³ + 4y³ + 5 = 0 gives j = 0 without one. Route 4 costs a `WeierstrassForm` and is the only route that can fail for lack of a rational place. The answer is j of the Jacobian, an invariant of the curve over Q̄. It does not distinguish twists, and it says nothing about whether the curve has a rational point.
