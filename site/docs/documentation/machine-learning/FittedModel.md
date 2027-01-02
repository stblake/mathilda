# FittedModel

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FittedModel["Linear", {bestFit, params, basis, vars}, nvars, nbasis]`**

is the model LinearModelFit\[data, funs, vars\] returns. model\[x, ...\] evaluates the fit; "BestFit", "BestFitParameters", "BasisFunctions" and "Function" are its properties.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= fm = LinearModelFit[{{0, 1}, {1, 3}, {2, 7}, {3, 13}}, {x, x^2}, x]
Out[1]= FittedModel["Linear", {1.0 + 1.0 x + 1.0 x^2, {1.0, 1.0, 1.0}, {1, x, x^2}, {x}}, 1, 3]

In[2]:= {fm[4], fm["BasisFunctions"]}
Out[2]= {21.0, {1, x, x^2}}

In[3]:= fm["Function"]
Out[3]= Function[{x}, 1.0 + 1.0 x + 1.0 x^2]

In[4]:= LinearModelFit[{{{1, 1}, {1, 2}, {1, 3}}, {3, 5, 7}}]["Function"]
Out[4]= 1.0 #1 + 2.0 #2 &
```

### Applications (8)

A quadratic fit returns a FittedModel

```mathematica
In[5]:= fm = LinearModelFit[{{0, 1}, {1, 3}, {2, 7}, {3, 13}}, {x, x^2}, x]
Out[5]= FittedModel["Linear", {1.0 + 1.0 x + 1.0 x^2, {1.0, 1.0, 1.0}, {1, x, x^2}, {x}}, 1, 3]
```

The stored properties; the constant basis function comes first

```mathematica
In[6]:= {fm["BestFit"], fm["BestFitParameters"], fm["BasisFunctions"]}
Out[6]= {1.0 + 1.0 x + 1.0 x^2, {1.0, 1.0, 1.0}, {1, x, x^2}}
```

Applying the model substitutes into the best fit

```mathematica
In[7]:= {fm[4], fm[t]}
Out[7]= {21.0, 1.0 + 1.0 t + 1.0 t^2}
```

The fit as a pure function

```mathematica
In[8]:= fm["Function"]
Out[8]= Function[{x}, 1.0 + 1.0 x + 1.0 x^2]
```

Any expressions can serve as basis functions

```mathematica
In[9]:= s = LinearModelFit[Table[{t, 2 + 3 Sin[t] - Cos[t]}, {t, 0., 6., 0.5}], {Sin[x], Cos[x]}, x];
```

Recovers the coefficients 2, 3, -1

```mathematica
In[10]:= Round[s["BestFitParameters"], 0.001]
Out[10]= {2.0, 3.0, -1.0}
```

The design-matrix form is written in slots

```mathematica
In[11]:= d = LinearModelFit[{{{1, 1}, {1, 2}, {1, 3}}, {3, 5, 7}}]
Out[11]= FittedModel["Linear", {1.0 #1 + 2.0 #2, {1.0, 2.0}, {#1, #2}, {#1, #2}}, 2, 2]
```

A slot function, applied to the columns

```mathematica
In[12]:= {d["Function"], d[1, 10]}
Out[12]= {1.0 #1 + 2.0 #2 &, 21.0}
```

## Implementation notes

**Algorithm.** `FittedModel` is the inert result head of two `LinearModelFit` forms. `lmf_basis_fit` handles `LinearModelFit[data, {f1, ...}, vars]`. It drops basis elements that do not mention the variables (`lmf_mentions`), because the constant `1` is always included. It evaluates the remaining basis functions numerically at each data point with `N[... /. rules]` (`lmf_basis_values`), and solves the centred least-squares problem with `ml_ols`. `lmf_design_fit` handles `LinearModelFit[{m, v}]`. It solves `m . c = v` with `LeastSquares` (QR) and writes the model in slots `#1, #2, ...`. Calls on the object go through `ml_model_apply`, which dispatches to `lmf_apply`:
- **Evaluation.** `model[v1, ...]` becomes `bestFit /. {x1 -> v1, ...}`.
- **Properties.** `"BestFit"`, `"BestFitParameters"` and `"BasisFunctions"` return the stored payload. `"Function"` builds `Function[vars, bestFit]`, or `Function[bestFit]` for a slot model.

**Data structures.** `FittedModel["Linear", {bestFit, params, basis, vars}, nvars, nbasis]`. `bestFit` is the `Plus` of `c_k f_k` with machine-real coefficients, `params` is a list of reals, `basis` starts with `1` (except in the design-matrix form), and `vars` holds the symbols or slots.

**Complexity / limits.** Fitting is O(n·p²) for n points and p basis functions, plus one evaluator call per data point to compute the basis values. The coefficients are machine reals even for exact data. Data coordinates must be read directly as numbers, so a symbolic constant such as `Pi/2` in the data leaves `LinearModelFit` unevaluated. Regression diagnostics (`"RSquared"`, standard errors, ANOVA) are not implemented, and asking for one leaves the call unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Function](../../functional-programming/Function/)

- Source: [`src/ml/predict.c`](https://github.com/stblake/mathilda/blob/main/src/ml/predict.c)
- Specification: [`docs/spec/builtins/machine-learning.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/machine-learning.md)

## Notes & additional examples

### Notes

- `LinearModelFit[data, funs, vars]` and `LinearModelFit[{m, v}]` return a `FittedModel`.
  `LinearModelFit[data]` without basis functions returns a `PredictorFunction` instead.
- Supported properties: `"BestFit"`, `"BestFitParameters"`, `"BasisFunctions"` and
  `"Function"`. Regression diagnostics such as `"RSquared"` are not implemented, and asking
  for one leaves the call unevaluated.
- The coefficients are machine reals even when the data are exact integers.
- Attributes: `Protected`. See also: `LinearModelFit`, `LeastSquares`, `Fit`.
