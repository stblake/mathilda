### Worked examples

```mathematica
In[1]:= FindRoot[Cos[x] == x, {x, 1}]  (* A root near the starting value 1 *)
In[2]:= FindRoot[x^3 - 2 x - 5, {x, 2}]  (* An expression is set equal to zero *)
In[3]:= FindRoot[BesselJ[0, x], {x, 2, 3}]  (* Two starting values: no derivative is used *)
In[4]:= FindRoot[x^3 - 2 x - 5, {x, 2, 1, 3}]  (* Start at 2 and stay between 1 and 3 *)
In[5]:= FindRoot[{x^2 + y^2 == 1, x == y}, {{x, 1}, {y, 1}}]  (* A system *)
In[6]:= FindRoot[v . v == 2 && v[[1]] == v[[2]], {v, {1, 0.5}}]  (* A vector as the unknown *)
In[7]:= FindRoot[x^2 + 1, {x, 1 + I/2}]  (* A complex start finds a complex root *)
```

```mathematica
In[1]:= FindRoot[Sin[x] == 0, {x, 3}, WorkingPrecision -> 40]  (* Pi to 40 digits *)
In[2]:= FindRoot[x^2 - 2, {x, 1, 2}, Method -> "Brent"]  (* Choose the method *)
In[3]:= FindRoot[ArcTan[x], {x, 3}, Method -> "AffineCovariantNewton"]  (* Plain Newton steps would diverge from here *)
In[4]:= FindRoot[x^2 - 2, {x, 1}, Jacobian -> 2 x]  (* Supply the derivative *)
In[5]:= FindRoot[(x - 1)^3, {x, 2}, DampingFactor -> 3]  (* A factor of 3 suits a triple root *)
In[6]:= Reap[FindRoot[x^2 - 2, {x, 1.}, StepMonitor :> Sow[x]]][[2, 1]]  (* Watch the steps *)
```

```mathematica
In[1]:= f[a_?NumericQ] := NIntegrate[Exp[-t^2], {t, 0, a}];
In[2]:= FindRoot[f[a] == 1/2, {a, 1}]  (* The equation can contain a numerical integral *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `AccuracyGoal` | `Automatic` | Digits of absolute accuracy, for the root and for the residual. `Automatic` is half the working precision, `Infinity` turns the test off. |
| `Compiled` | `Automatic` | `True` and `Automatic` compile the function when possible. `False` always uses the interpreter. |
| `DampingFactor` | `1` | A positive number that multiplies every Newton step. |
| `EvaluationMonitor` | `None` | An expression, given with `:>`, evaluated at each evaluation of the function. |
| `Jacobian` | `Automatic` | `Automatic` or `"Symbolic"`: derivatives from `D`. `"FiniteDifference"`: difference quotients. Otherwise the derivative, or the matrix of derivatives, itself. |
| `MaxIterations` | `100` | A positive integer. When it is reached, `FindRoot::cvmit` is given with the last point. |
| `Method` | `Automatic` | See below. |
| `PrecisionGoal` | `Automatic` | Digits of relative accuracy. `Automatic` is half the working precision, `Infinity` turns the test off. |
| `StepMonitor` | `None` | An expression, given with `:>`, evaluated after each step. |
| `WorkingPrecision` | `MachinePrecision` | The number of digits used in the computation. |

Values of `Method`. Settings go in a list: `{"Newton", "StepControl" -> None}`.

| Method | Algorithm and use |
|---|---|
| `Automatic` | Newton for one starting value and for systems, secant for `{x, x0, x1}`, Brent for `{x, x0, xmin, xmax}`. |
| `"Newton"` | Newton's method with a line search that shortens a step until the residual falls. `"StepControl"` is `"LineSearch"`, `"TrustRegion"` (the same line search) or `None` (full steps). `"UpdateJacobian" -> n` recomputes the matrix of a system every `n` steps. |
| `"Secant"` | The derivative is replaced by a difference quotient. Once the values change sign, Brent's method continues in that interval. Takes `"StepControl"`. |
| `"Brent"` | Bisection combined with interpolation. It cannot fail, but needs two real starting values with values of opposite sign. |
| `"AffineCovariantNewton"` | Damped Newton that measures progress in the unknowns instead of the residual. For badly scaled systems. `"InitialDampingFactor"` (default 1) and `"MinimumDampingFactor"` (default 1/10000) control the damping. |

### Notes

- The result is a list of rules. Use `x /. FindRoot[...]` to get the value.
- `FindRoot` has the attribute `HoldAll`. Values that `x` has outside are ignored.
- Only one root is found, and it depends on the start. Use `NSolve` for all roots of a polynomial.
- At a multiple root Newton's method converges slowly and only about half of the digits are reliable.
- `FindRoot::lstol` means that no further step reduced the residual. `FindRoot::jsing` means a singular Jacobian. The last point is returned: check it.
- See also `NSolve`, `Solve`, `NRoots`, `FindMinimum`, `Reduce`.
