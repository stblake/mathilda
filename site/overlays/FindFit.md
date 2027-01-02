### Worked examples

```mathematica
In[1]:= data = Table[{x, 2. Exp[0.3 x] + 0.05 (-1)^x}, {x, 0, 8}];
In[2]:= FindFit[data, a Exp[b x], {a, b}, x]  (* The parameters of a growth curve *)
In[3]:= FindFit[data, a Exp[b x], {a, b}, x, "BestFit"]  (* The fitted expression *)
In[4]:= FindFit[data, a Exp[b x], {a, b}, x, "Function"][10]  (* The fitted function, used to extrapolate *)
In[5]:= FindFit[data, {a Exp[b x], 0 < b < 0.29}, {a, b}, x]  (* A constraint on a parameter *)
```

```mathematica
In[1]:= FindFit[{1, 4, 9.2, 15.8}, a x^2 + c, {a, c}, x]  (* Plain values belong to x = 1, 2, 3, ... *)
In[2]:= FindFit[{{0, 0, 1.}, {1, 0, 3.1}, {0, 1, 4.}, {1, 1, 6.1}}, a + b x + c y, {a, b, c}, {x, y}]  (* Two variables *)
In[3]:= wave = Table[{t, 1.5 Sin[2. t + 0.4]}, {t, 0., 3., 0.25}];
In[4]:= FindFit[wave, A Sin[w t + p], {{A, 1}, {w, 1.8}, {p, 0}}, t]  (* Starting values matter for a sine wave *)
```

```mathematica
In[1]:= FindFit[data, a Exp[b x], {a, b}, x, NormFunction -> (Norm[#, Infinity] &)]  (* Make the largest error small *)
In[2]:= FindFit[data, a Exp[b x], {a, b}, x, FitRegularization -> {"Tikhonov", 1}]  (* Favour small parameters *)
In[3]:= FindFit[data, a Exp[b x], {a, b}, x, Method -> NMinimize]  (* A global search *)
In[4]:= FindFit[{1, 3, 5, 8}, a + b x, {a, b}, x, WorkingPrecision -> Infinity]  (* Exact, for a linear model *)
In[5]:= Fit[{1, 3, 5, 8}, {1, x}, x]  (* Linear models can also use Fit *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `AccuracyGoal` | `Automatic` | Digits of absolute accuracy of the parameters. `Automatic` is half the working precision. |
| `EvaluationMonitor` | `None` | An expression, given with `:>`, evaluated at each evaluation of the model. |
| `FitRegularization` | `None` | A penalty added to the error: `{"Tikhonov", k}` (sum of squares), `{"LASSO", k}` (sum of absolute values), `{"Variation", k}`, `{"Curvature", k}`, `{"TotalVariation", k}`, a function of the parameter list, or a list of these. |
| `Gradient` | `Automatic` | `Automatic`: derivatives from `D`. `"FiniteDifference"`: difference quotients. Or the list of derivatives of the model with respect to the parameters. |
| `MaxIterations` | `Automatic` | A positive integer, `Infinity`, or `Automatic` (500). When it is reached `FindFit::cvmit` is given. |
| `Method` | `Automatic` | See below. |
| `NormFunction` | `Norm` | The function of the residuals that is minimized: `Norm` (least squares), `Norm[#, 1] &`, `Norm[#, Infinity] &`, any other function of the residual list, or a penalty such as `{"HuberPenalty", h}` or `{"DeadzoneLinearPenalty", h}`. |
| `PrecisionGoal` | `Automatic` | Digits of relative accuracy of the parameters. `Automatic` is half the working precision. |
| `StepMonitor` | `None` | An expression, given with `:>`, evaluated after each step. |
| `WorkingPrecision` | `Automatic` | `Automatic` (that of the data, at least machine precision), a number of digits, or `Infinity` for an exact answer of a linear model. |

Values of `Method`:

| Method | Algorithm and use |
|---|---|
| `Automatic` | Linear least squares for a model that is linear in the parameters, Levenberg-Marquardt for other least-squares fits, a convex solver for the 1-norm and similar norms, and `FindMinimum` for the rest. |
| `"LevenbergMarquardt"`, `"GaussNewton"` | Damped Gauss-Newton steps. The standard method for nonlinear least squares. |
| `"Newton"` | Gauss-Newton for a sum of squares, Newton's method with second derivatives for other smooth norms. |
| `NMinimize`, `{"NMinimize", Method -> m}` | A global search. Use it when no good starting values are known. |
| `"QuasiNewton"`, `"ConjugateGradient"`, `"PrincipalAxis"`, ... | Any method of `FindMinimum`. |

### Notes

- A parameter is given as `a` (start at 1), `{a, a0}` (start at `a0`) or `{a, a0, lo, hi}` (start at `a0` and stay in the interval).
- A fifth argument asks for a property: `"BestFitParameters"` (default), `"BestFit"`, `"Function"`, `"FitResiduals"`, `"PredictedResponse"`, `"Coordinates"`, `"Response"`, or a list of them. The residuals are prediction minus data.
- The answer for a linear model is the best one. For other models it can be a local optimum that depends on the start.
- See also `Fit`, `LeastSquares`, `FindMinimum`, `NMinimize`, `Interpolation`.
