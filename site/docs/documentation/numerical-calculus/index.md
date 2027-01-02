# Numerical Calculus

35 built-in function(s) in this category.

- [`AccuracyGoal`](AccuracyGoal.md) — AccuracyGoal  _(Stable)_
- [`DirichletCondition`](DirichletCondition.md) — DirichletCondition[u[x, y] == h, pred] represents the boundary condition u = h on the parts  _(Stable)_
- [`FindArgMax`](FindArgMax.md) — FindArgMax[f, {x, x0}] gives the position {x*} of a local maximum of f found from x = x0; FindArgMax[f, {{x, x0}, {y, y0}, ...}] the list {x*, y*, ...}; FindArgMax[{f, cons}, vars] subject to constraints.  The position part of FindMaximum[...], always a list, taking the same variable specifications and options.  _(Stable)_
- [`FindArgMin`](FindArgMin.md) — FindArgMin[f, {x, x0}] gives the position {x*} of a local minimum of f found from x = x0; FindArgMin[f, {{x, x0}, {y, y0}, ...}] the list {x*, y*, ...}; FindArgMin[{f, cons}, vars] subject to constraints.  The position part of FindMinimum[...], always a list, taking the same variable specifications and options; messages carry FindArgMin.  _(Stable)_
- [`FindFit`](FindFit.md) — FindFit[data, expr, pars, vars] finds numerical values of the parameters pars that make expr the best fit to data as a function of vars; the result is {p1 -> v1, ...}.  _(Stable)_
- [`FindMaxValue`](FindMaxValue.md) — FindMaxValue[f, {x, x0}] gives the value of f at a local maximum found from x = x0; FindMaxValue[{f, cons}, vars] subject to constraints.  The value part of FindMaximum[...], taking the same variable specifications and options.  _(Stable)_
- [`FindMaximum`](FindMaximum.md) — FindMaximum[f, {x, x0}]  _(Stable)_
- [`FindMinValue`](FindMinValue.md) — FindMinValue[f, {x, x0}] gives the value of f at a local minimum found from x = x0; FindMinValue[{f, cons}, vars] subject to constraints.  The value part of FindMinimum[...], taking the same variable specifications and options.  _(Stable)_
- [`FindMinimum`](FindMinimum.md) — FindMinimum[f, {x, x0}]  _(Stable)_
- [`FunctionInterpolation`](FunctionInterpolation.md) — FunctionInterpolation[expr, {x, xmin, xmax}] evaluates expr at numeric x, refining the sample grid adaptively, and returns an InterpolatingFunction approximating expr on [xmin, xmax].  _(Stable)_
- [`NArgMax`](NArgMax.md) — NArgMax[f, x] gives a position x* at which f is (numerically) globally maximised; NArgMax[f, {x, y, ...}] the list {x*, y*, ...}; NArgMax[{f, cons}, vars] or NArgMax[f, cons, vars] subject to constraints.  The position part of NMaximize[...], with the same options; a scalar for a single variable, Indeterminate (with ::nsol or ::ubnd) when there is no maximum.  _(Stable)_
- [`NArgMin`](NArgMin.md) — NArgMin[f, x] gives a position x* at which f is (numerically) globally minimised; NArgMin[f, {x, y, ...}] the list {x*, y*, ...}; NArgMin[{f, cons}, vars] or NArgMin[f, cons, vars] subject to constraints (x \[Element] Integers for an integer variable).  The position part of NMinimize[...], with the same options; a scalar for a single variable, Indeterminate (with ::nsol or ::ubnd) when there is no minimum.  _(Stable)_
- [`ND`](ND.md) — ND[expr, x, x0]  _(Stable)_
- [`NDEigensystem`](NDEigensystem.md) — NDEigensystem[{op, DirichletCondition[...]}, u[x, y], {x, y} ∈ reg, n] gives  _(Stable)_
- [`NDEigenvalues`](NDEigenvalues.md) — NDEigenvalues[{op, DirichletCondition[u[x, y] == 0, pred], ...}, u[x, y], {x, y} ∈ reg, n]  _(Stable)_
- [`NDSolve`](NDSolve.md) — NDSolve[eqns, u, {x, xmin, xmax}]  _(Stable)_
- [`NDSolveValue`](NDSolveValue.md) — NDSolveValue[eqns, expr, {x, xmin, xmax}]  _(Stable)_
- [`NIntegrate`](NIntegrate.md) — NIntegrate[f, {x, xmin, xmax}]  _(Stable)_
- [`NLimit`](NLimit.md) — NLimit[expr, z -> z0]  _(Stable)_
- [`NMaxValue`](NMaxValue.md) — NMaxValue[f, x] gives the (numerical) global maximum value of f over x; NMaxValue[f, {x, y, ...}], NMaxValue[{f, cons}, vars] or NMaxValue[f, cons, vars] over several variables or subject to constraints.  The value part of NMaximize[...], with the same options; -Infinity when the constraints cannot be met (::nsol), Infinity when f is unbounded above (::ubnd).  _(Stable)_
- [`NMaximize`](NMaximize.md) — NMaximize[f, x]  _(Stable)_
- [`NMinValue`](NMinValue.md) — NMinValue[f, x] gives the (numerical) global minimum value of f over x; NMinValue[f, {x, y, ...}], NMinValue[{f, cons}, vars] or NMinValue[f, cons, vars] over several variables or subject to constraints.  The value part of NMinimize[...], with the same options; Infinity when the constraints cannot be met (::nsol), -Infinity when f is unbounded below (::ubnd).  _(Stable)_
- [`NMinimize`](NMinimize.md) — NMinimize[f, x]  _(Stable)_
- [`NProduct`](NProduct.md) — NProduct[f, {i, imin, imax}]  _(Stable)_
- [`NResidue`](NResidue.md) — NResidue[expr, {z, z0}]  _(Stable)_
- [`NRoots`](NRoots.md) — NRoots[lhs == rhs, var]  _(Stable)_
- [`NSeries`](NSeries.md) — NSeries[f, {x, x0, n}]  _(Stable)_
- [`NSolve`](NSolve.md) — NSolve[expr, vars]  _(Stable)_
- [`NSum`](NSum.md) — NSum[f, {i, imin, imax}]  _(Stable)_
- [`NeumannValue`](NeumannValue.md) — NeumannValue[g, pred] represents the flux n . (c grad u) = g on the parts of the boundary  _(Stable)_
- [`ParametricFunction`](ParametricFunction.md) — ParametricFunction[...] is the result of ParametricNDSolveValue: pf[v1, ...]  _(Stable)_
- [`ParametricNDSolve`](ParametricNDSolve.md) — ParametricNDSolve[eqns, u, {t, tmin, tmax}, pars]  _(Stable)_
- [`ParametricNDSolveValue`](ParametricNDSolveValue.md) — ParametricNDSolveValue[eqns, expr, {t, tmin, tmax}, pars]  _(Stable)_
- [`PrecisionGoal`](PrecisionGoal.md) — PrecisionGoal  _(Experimental)_
- [`WhenEvent`](WhenEvent.md) — WhenEvent[event, action]  _(Stable)_
