---
source: src/ml/predict.c
---
**Algorithm.** `FittedModel` is the inert result head of two `LinearModelFit` forms. `lmf_basis_fit` handles `LinearModelFit[data, {f1, ...}, vars]`. It drops basis elements that do not mention the variables (`lmf_mentions`), because the constant `1` is always included. It evaluates the remaining basis functions numerically at each data point with `N[... /. rules]` (`lmf_basis_values`), and solves the centred least-squares problem with `ml_ols`. `lmf_design_fit` handles `LinearModelFit[{m, v}]`. It solves `m . c = v` with `LeastSquares` (QR) and writes the model in slots `#1, #2, ...`. Calls on the object go through `ml_model_apply`, which dispatches to `lmf_apply`:
- **Evaluation.** `model[v1, ...]` becomes `bestFit /. {x1 -> v1, ...}`.
- **Properties.** `"BestFit"`, `"BestFitParameters"` and `"BasisFunctions"` return the stored payload. `"Function"` builds `Function[vars, bestFit]`, or `Function[bestFit]` for a slot model.

**Data structures.** `FittedModel["Linear", {bestFit, params, basis, vars}, nvars, nbasis]`. `bestFit` is the `Plus` of `c_k f_k` with machine-real coefficients, `params` is a list of reals, `basis` starts with `1` (except in the design-matrix form), and `vars` holds the symbols or slots.

**Complexity / limits.** Fitting is O(n·p²) for n points and p basis functions, plus one evaluator call per data point to compute the basis values. The coefficients are machine reals even for exact data. Data coordinates must be read directly as numbers, so a symbolic constant such as `Pi/2` in the data leaves `LinearModelFit` unevaluated. Regression diagnostics (`"RSquared"`, standard errors, ANOVA) are not implemented, and asking for one leaves the call unevaluated.
