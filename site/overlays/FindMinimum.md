### Worked examples

```mathematica
In[1]:= FindMinimum[x^2 - 4 x + 7, {x, 0}]  (* The minimum value and its position, searching from 0 *)
In[2]:= FindMinimum[x Cos[x], {x, 2}]  (* A local minimum *)
In[3]:= FindMinimum[x Cos[x], {x, 5, 8}]  (* Two starting values lead to another one *)
In[4]:= FindMinimum[(1 - x)^2 + 100 (y - x^2)^2, {{x, -1.2}, {y, 1}}]  (* Rosenbrock's curved valley *)
In[5]:= FindMinimum[Sum[(v[i] - i)^2, {i, 3}], Table[v[i], {i, 3}]]  (* Indexed variables *)
```

```mathematica
In[1]:= FindMinimum[{x + y, x^2 + y^2 <= 1}, {x, y}]  (* With a constraint *)
In[2]:= FindMinimum[{(a - 2)^2 + (b - 0.3)^2, a > 2.5 || b > 0.35}, {a, b}]  (* Alternatives in the constraint *)
In[3]:= FindMinimum[{x^2 + y^2, x + y == 1}, {x, y}, Method -> "COBYLA"]  (* A method without derivatives that accepts constraints *)
```

```mathematica
In[1]:= FindMinimum[x^4 + y^4 - x y, {{x, 1}, {y, 1}}, Method -> "Newton"]
In[2]:= FindMinimum[x^2 + y^4 + x y, {{x, 1}, {y, 1}}, Method -> {"QuasiNewton", "StepMemory" -> 5}]  (* A method with its own setting *)
In[3]:= FindMinimum[Gamma[x], {x, 1.5}, WorkingPrecision -> 20]  (* Twenty digits *)
In[4]:= FindMinimum[Cosh[x - 1] + y^2, {{x, 0}, {y, 1}}, Gradient -> {Sinh[x - 1], 2 y}]  (* Supply the gradient *)
In[5]:= Reap[FindMinimum[(x - 1)^2 + Exp[y] - y, {{x, 0}, {y, 1}}, StepMonitor :> Sow[1]]][[2, 1]] // Length // Positive  (* A monitor runs at every step *)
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

- The result is `{fmin, {x -> x0, ...}}`. Only a local minimum is found, and which one depends on the start. Use `NMinimize` to search globally and `Minimize` for an exact answer.
- Variable forms: `{x, x0}`, `{x, x0, x1}` (two first points), `{x, x0, xmin, xmax}` (stay in the interval), a list of these, or plain names, which start at 1.
- `FindMinimum` has the attribute `HoldAll`. Values that the variables have outside are ignored.
- `FindMinimum::cvmit` means that the iteration limit was reached, `FindMinimum::lstol` that no step reduced the function. `FindMinimum::nsol` means contradictory bounds.
- See also `FindMaximum`, `FindArgMin`, `FindMinValue`, `NMinimize`, `Minimize`, `FindFit`.
