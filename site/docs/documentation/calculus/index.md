# Calculus

28 built-in function(s) in this category.

- [`$BronsteinCascadeBudget`]($BronsteinCascadeBudget.md) — $BronsteinCascadeBudget is the CPU-time budget in seconds (default 10) of the Bronstein stage of the Automatic Integrate cascade. Past it the cascade moves on to its later stages, and if none of them closes the integral, Bronstein is resumed with no budget before the special-function stages. Infinity removes the budget. An explicit Method -> "Bronstein" is unbudgeted.  _(Stable)_
- [`$TragerCascadeBudget`]($TragerCascadeBudget.md) — $TragerCascadeBudget is the CPU-time budget in seconds (default 10) of the Trager stage of the Automatic Integrate cascade. Past it the cascade moves on to its later stages, and if none of them closes the integral, Trager is resumed with no budget before the special-function stages. Infinity removes the budget. An explicit Method -> "Trager" is unbudgeted.  _(Stable)_
- [`Curl`](Curl.md) — Curl[{f1, f2}, {x1, x2}]  _(Stable)_
- [`D`](D.md) — D[f, x] gives the partial derivative of f with respect to x.  _(Stable)_
- [`DSolve`](DSolve.md) — DSolve[eqn, y, x] solves a differential equation for the function y with  _(Stable)_
- [`Derivative`](Derivative.md) — f' represents the derivative of a function f of one argument.  _(Stable)_
- [`DifferenceDelta`](DifferenceDelta.md) — DifferenceDelta[f, i] gives the forward difference (f /. i -> i+1) - f, the discrete analogue of D. It is the left inverse of indefinite Sum.  _(Stable)_
- [`Div`](Div.md) — Div[{f1, ..., fn}, {x1, ..., xn}]  _(Stable)_
- [`Dt`](Dt.md) — Dt[f] gives the total derivative of f.  _(Stable)_
- [`FindRoot`](FindRoot.md) — FindRoot[f, {x, x0}]  _(Stable)_
- [`FourierCosTransform`](FourierCosTransform.md) — FourierCosTransform[f, t, w]  _(Stable)_
- [`FourierSinTransform`](FourierSinTransform.md) — FourierSinTransform[f, t, w]  _(Stable)_
- [`FourierTransform`](FourierTransform.md) — FourierTransform[f, t, w]  _(Stable)_
- [`Grad`](Grad.md) — Grad[f, {x1, ..., xn}]  _(Stable)_
- [`Integrate`](Integrate.md) — Integrate[f, x] gives the indefinite integral of f with respect to x.  _(Partial)_
- [`InverseFourierCosTransform`](InverseFourierCosTransform.md) — InverseFourierCosTransform[F, w, t]  _(Stable)_
- [`InverseFourierSinTransform`](InverseFourierSinTransform.md) — InverseFourierSinTransform[F, w, t]  _(Stable)_
- [`InverseFourierTransform`](InverseFourierTransform.md) — InverseFourierTransform[F, w, t]  _(Stable)_
- [`InverseLaplaceTransform`](InverseLaplaceTransform.md) — InverseLaplaceTransform[F, s, t]  _(Stable)_
- [`Laplacian`](Laplacian.md) — Laplacian[f, {x1, ..., xn}]  _(Stable)_
- [`Limit`](Limit.md) — Limit[f, x -> a]  _(Stable)_
- [`Maximize`](Maximize.md) — Maximize[f, x]  _(Stable)_
- [`Minimize`](Minimize.md) — Minimize[f, x]  _(Stable)_
- [`PolynomialQuotientRemainder`](PolynomialQuotientRemainder.md) — PolynomialQuotientRemainder[p, q, x] returns {Quotient, Remainder}  _(Stable)_
- [`Product`](Product.md) — Product[f, {i, imax}]  _(Stable)_
- [`Residue`](Residue.md) — Residue[f, {z, z0}]  _(Stable)_
- [`SubresultantPolynomialRemainders`](SubresultantPolynomialRemainders.md) — SubresultantPolynomialRemainders[a, b, x] gives the polynomial-remainder  _(Stable)_
- [`Sum`](Sum.md) — Sum[f, {i, imax}] gives the sum of f for i from 1 to imax. Sum[f, {i, imin, imax}], Sum[f, {i, imin, imax, di}] and Sum[f, {i, {i1, i2, ...}}] use the standard iterator forms; multiple iterators give nested sums. Sum[f, i] gives the indefinite sum (antidifference). Symbolic and infinite sums are evaluated in closed form via Method -> "Polynomial" | "Geometric" | "Gosper" | "Zeilberger" (creative telescoping with Hyper, for definite hypergeometric sums to a symbolic bound).  _(Partial)_
