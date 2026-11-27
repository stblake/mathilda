### Worked examples

```mathematica
In[1]:= fm = LinearModelFit[{{0, 1}, {1, 3}, {2, 7}, {3, 13}}, {x, x^2}, x]  (* a quadratic fit returns a FittedModel *)
```

```mathematica
In[1]:= {fm["BestFit"], fm["BestFitParameters"], fm["BasisFunctions"]}  (* the stored properties; the constant basis function comes first *)
```

```mathematica
In[1]:= {fm[4], fm[t]}  (* applying the model substitutes into the best fit *)
```

```mathematica
In[1]:= fm["Function"]  (* the fit as a pure function *)
```

```mathematica
In[1]:= s = LinearModelFit[Table[{t, 2 + 3 Sin[t] - Cos[t]}, {t, 0., 6., 0.5}], {Sin[x], Cos[x]}, x];  (* any expressions can serve as basis functions *)
```

```mathematica
In[1]:= Round[s["BestFitParameters"], 0.001]  (* recovers the coefficients 2, 3, -1 *)
```

```mathematica
In[1]:= d = LinearModelFit[{{{1, 1}, {1, 2}, {1, 3}}, {3, 5, 7}}]  (* the design-matrix form is written in slots *)
```

```mathematica
In[1]:= {d["Function"], d[1, 10]}  (* a slot function, applied to the columns *)
```

### Notes

- `LinearModelFit[data, funs, vars]` and `LinearModelFit[{m, v}]` return a `FittedModel`.
  `LinearModelFit[data]` without basis functions returns a `PredictorFunction` instead.
- Supported properties: `"BestFit"`, `"BestFitParameters"`, `"BasisFunctions"` and
  `"Function"`. Regression diagnostics such as `"RSquared"` are not implemented, and asking
  for one leaves the call unevaluated.
- The coefficients are machine reals even when the data are exact integers.
- Attributes: `Protected`. See also: `LinearModelFit`, `LeastSquares`, `Fit`.
