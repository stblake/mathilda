### Worked examples

```mathematica
In[1]:= FindMaximum[x Exp[-x], {x, 0}]  (* The maximum value and its position *)
In[2]:= FindMaximum[Sin[x] Sin[2 y], {{x, 1}, {y, 1}}]  (* Two variables *)
In[3]:= FindMaximum[{x y, x + 2 y == 8}, {x, y}]  (* With a constraint *)
In[4]:= FindMaximum[x (10 - x), {x, 1, 0, 3}]  (* Start at 1 and stay between 0 and 3 *)
```

```mathematica
In[1]:= FindMaximum[Exp[-(x - 1)^2 - (y - 2)^2], {{x, 0}, {y, 1}}, Method -> "ConjugateGradient"]  (* Choose the method *)
In[2]:= FindMaximum[Sin[x], {x, 1}, WorkingPrecision -> 20]  (* Twenty digits *)
In[3]:= FindMaximum[x Exp[-x], {x, 0}, AccuracyGoal -> 5, PrecisionGoal -> 5]  (* Lower accuracy is enough *)
In[4]:= First[FindMaximum[Sin[x], {x, 1}]] == -First[FindMinimum[-Sin[x], {x, 1}]]  (* Relation to FindMinimum *)
```

```mathematica
In[1]:= FindMaximum[Log[p^7 (1 - p)^3], {p, 0.5}]  (* Maximum likelihood for 7 successes in 10 trials: p = 0.7 *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `AccuracyGoal` | `Automatic` | Digits of absolute accuracy. `Automatic` is half the working precision, `Infinity` turns the test off. |
| `Compiled` | `Automatic` | `True` and `Automatic` compile the function when possible. `False` always uses the interpreter. |
| `EvaluationMonitor` | `None` | An expression, given with `:>`, evaluated at each evaluation of the function. |
| `Gradient` | `Automatic` | `Automatic`: derivatives from `D`, or difference quotients where that fails. Or the list of derivatives itself. |
| `MaxIterations` | `Automatic` | A positive integer, `Infinity`, or `Automatic` (500). |
| `Method` | `Automatic` | See below. |
| `PerformanceGoal` | `$PerformanceGoal` | `"Speed"`, `"Quality"` or `Automatic`. Accepted. It does not change the search. |
| `PrecisionGoal` | `Automatic` | Digits of relative accuracy. `Automatic` is half the working precision, `Infinity` turns the test off. |
| `StepMonitor` | `None` | An expression, given with `:>`, evaluated after each step. |
| `WorkingPrecision` | `MachinePrecision` | The number of digits used in the computation. |

Values of `Method`. Settings go in a list, such as `{"Newton", "StepControl" -> "TrustRegion"}`.

| Method | Algorithm and use |
|---|---|
| `Automatic` | `"Brent"` for one variable without constraints, `"LevenbergMarquardt"` for a sum of squares, `"PrincipalAxis"` if every variable has two starting values, `"QuasiNewton"` otherwise. Linear constraints use `"SLSQP"`. |
| `"Brent"` | Golden-section search with parabolic interpolation. One variable, no derivatives. |
| `"QuasiNewton"` | BFGS: builds an approximate second derivative from gradients. The general choice. `"StepMemory" -> m` keeps only `m` steps. |
| `"LBFGSB"`, `"LBFGS"`, `"LimitedMemoryBFGS"` | BFGS with a memory of 10 steps and bounds. For many variables. |
| `"Newton"` | Newton's method with exact second derivatives. Few variables, fast near the optimum. Settings `"Hessian"` and `"StepControl"` (`"LineSearch"` or `"TrustRegion"`). |
| `"ConjugateGradient"` | Polak-Ribiere conjugate gradients. Many variables, little memory. |
| `"Gradient"`, `"SteepestDescent"` | Steps along the gradient. Simple and slow. |
| `"LevenbergMarquardt"`, `"GaussNewton"` | For a sum of squares only. Other functions use `"QuasiNewton"`, with a message. |
| `"TNC"`, `"TruncatedNewton"` | Newton steps solved approximately by conjugate gradients, with bounds. Many variables. |
| `"NewtonCG"`, `"TrustNCG"`, `"TrustKrylov"` | The same idea without bounds, with a line search or a trust region. Only products with the second derivative are needed. |
| `"Dogleg"`, `"TrustExact"` | Trust-region methods with the full matrix of second derivatives. `"TrustExact"` copes with saddle points. |
| `"PrincipalAxis"`, `"Powell"` | Line searches along changing directions, without derivatives. No general constraints. |
| `"NelderMead"` | A moving simplex, without derivatives. For functions that are not smooth. No general constraints. |
| `"SLSQP"`, `"SequentialQuadraticProgramming"`, `"InteriorPoint"` | Sequential quadratic programming. For smooth problems with general constraints. |
| `"COBYLA"` | Linear models in a trust region, without derivatives. Accepts all constraints. |
| `"COBYQA"` | Quadratic models in a trust region, without derivatives. Accepts all constraints, and is more accurate than `"COBYLA"`. |

### Notes

- The result is `{fmax, {x -> x0, ...}}`. Only a local maximum is found, and which one depends on the start. Use `NMaximize` to search globally and `Maximize` for an exact answer.
- The variable forms are those of `FindMinimum`. Plain names start at 1.
- A function without a maximum gives `FindMaximum::cvmit` and a meaningless large point.
- See also `FindMinimum`, `FindArgMax`, `FindMaxValue`, `NMaximize`, `Maximize`.
