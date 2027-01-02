# FindMaxValue

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FindMaxValue[f, {x, x0}]`**

gives the value of f at a local maximum found from x = x0; FindMaxValue\[{f, cons}, vars\] subject to constraints.  The value part of FindMaximum\[...\], taking the same variable specifications and options.

## Examples (13)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (4)

```mathematica
In[1]:= {FindArgMin[(x - 2)^2, {x, 0}], FindMinValue[(x - 2)^2 + 1, {x, 0}], NArgMin[(x - 2)^2, x], NArgMin[(x - 2)^2, {x}], NMaxValue[-(x - 2)^2 + 1, x]}
Out[1]= {{2.0}, 1.0, 2.0, {2.0}, 1.0}

In[2]:= FindArgMin[(x - 2)^2 + (y - 1)^2, {{x, 0}, {y, 0}}]
Out[2]= {2.0, 1.0}

In[3]:= NArgMin[(x - 2)^2, x <= 1, x]
Out[3]= 1.0

In[4]:= NArgMin[(x - 2.3)^2 + (y - 1.6)^2, Element[x | y, Integers], {x, y}]
Out[4]= {2, 2}
```

### Options (1)

```mathematica
In[5]:= FindMinValue[(x - 2)^2 + 1, {x, 0}, WorkingPrecision -> 20]
Out[5]= 1.0000000000000000000
```

### Applications (8)

The value only: 1/E

```mathematica
In[6]:= FindMaxValue[x Exp[-x], {x, 0}]
Out[6]= 0.367879
```

Two variables

```mathematica
In[7]:= FindMaxValue[Sin[x] Sin[2 y], {{x, 1}, {y, 1}}]
Out[7]= 1.0
```

With a constraint

```mathematica
In[8]:= FindMaxValue[{x y, x + 2 y == 8}, {x, y}]
Out[8]= 8.0
```

Start at 1 and stay between 0 and 3

```mathematica
In[9]:= FindMaxValue[x (10 - x), {x, 1, 0, 3}]
Out[9]= 21.0
```

The peak of a density

```mathematica
In[10]:= FindMaxValue[PDF[NormalDistribution[0, 1], x], {x, 1}]
Out[10]= 0.398942
```

```mathematica
In[11]:= FindMaxValue[x Exp[-x], {x, 0}, WorkingPrecision -> 20]
Out[11]= 0.36787944117144232160

In[12]:= FindMaxValue[Exp[-x^2 - y^2], {{x, 1}, {y, 1}}, Method -> "NelderMead"]
Out[12]= 1.0
```

Relation to FindMaximum

```mathematica
In[13]:= FindMaxValue[Cos[x], {x, 1}] === First[FindMaximum[Cos[x], {x, 1}]]
Out[13]= True
```

## Implementation notes

**Algorithm.** `builtin_findmaxvalue` calls `av_find`, which runs `findmax_driver_named` on a copy of the call under the name `FindMaxValue`, and `av_extract` returns the first part of the result. The driver minimizes the negated function: Brent's method for one free variable, BFGS for several, and the constrained methods of `FindMinimum` otherwise.

**Data structures.** Nothing beyond the result `{value, rules}` of the driver.

**Complexity / limits.** The cost is that of `FindMaximum`, since the position is computed too and then dropped. Above machine precision the search runs at the working precision. A failed search leaves the input unevaluated. All its options and methods apply. Messages carry the name `FindMaxValue`. The attributes are `HoldAll` and `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [FindArgMin](../../numerical-calculus/FindArgMin/), [FindMinValue](../../numerical-calculus/FindMinValue/), [FindArgMax](../../numerical-calculus/FindArgMax/), [NArgMin](../../numerical-calculus/NArgMin/), [NMinValue](../../numerical-calculus/NMinValue/), [NArgMax](../../numerical-calculus/NArgMax/), [NMaxValue](../../numerical-calculus/NMaxValue/), [FindMinimum](../../numerical-calculus/FindMinimum/)

- Source: [`src/numerical_calculus/findmin_argvalue.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/findmin_argvalue.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_findmin_argvalue.c`](https://github.com/stblake/mathilda/blob/main/tests/test_findmin_argvalue.c)

## Notes & additional examples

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

- Only a local maximum is found, and which one depends on the start.
- When the search fails the input is returned unevaluated.
- See also `FindMaximum`, `FindArgMax`, `FindMinValue`, `NMaxValue`, `MaxValue`.
