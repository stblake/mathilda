---
source: src/numerical_calculus/fem.c
---
**Algorithm.** `NeumannValue[g, pred]` is an inert, `Protected` head. It appears inside the equation of a finite-element `NDSolve` as `op u == f + NeumannValue[g, pred]`. `fem_read_operator` collects the distinct `NeumannValue` subexpressions of the residual, reads each one's constant multiplier from the coefficient expansion, and requires `g` to be linear in `u`. A `g` linear in `u` is a Robin condition. At assembly, every boundary edge whose midpoint satisfies `pred` contributes `s ∫ (g0 + g1 u) v` to the weak form, integrated by 5-point Gauss–Legendre along the edge. This imposes the flux `n·(c ∇u) = g` there. Every other boundary edge without a Dirichlet condition keeps the natural zero-flux condition.

**Data structures.** The terms are stored on `FemPde` as `g0` and `g1` field expressions with the predicate and the sign or factor `s`. They are evaluated at the edge quadrature points.

**Complexity / limits.** O(boundary edges × 5) evaluations. `g` must be linear in `u`, the factor in front of the term must be a numeric constant, and the predicate must evaluate to `True` or `False`. Otherwise the solve fails with `::femfail`. A `NeumannValue` is not allowed in an eigenvalue operator, and `NDEigenvalues` stays unevaluated.
