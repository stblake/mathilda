# FindFit

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`FindFit[data, expr, pars, vars]`**

finds numerical values of the parameters pars that make expr the best fit to data as a function of vars; the result is {p1 -\> v1, ...}.

**`FindFit[data, {expr, cons}, pars, vars]`**

fits subject to the parameter constraints cons (equations, inequalities, logical combinations).

**`FindFit[data, exprspec, pars, vars, "prop"]`**

gives a property: "BestFitParameters", "BestFit", "Function", "Coordinates", "Response", "PredictedResponse", "FitResiduals", or a list of them.

<details>
<summary>Notes</summary>

Data: {f1, f2, ...} (coordinates 1, 2, ...) or {{x1, y1, ..., f1}, ...}, as a List, packed List or NDArray. A parameter is p (start 1), {p, p0}, or {p, p0, lo, hi}. A model linear in the parameters is solved exactly as Fit does; otherwise least squares uses Levenberg-Marquardt, and other norms, constraints and methods FindMinimum or NMinimize. Options: AccuracyGoal, PrecisionGoal, MaxIterations (Automatic = 100), Method (Automatic, "LevenbergMarquardt", "Newton", "QuasiNewton", "ConjugateGradient", "PrincipalAxis", NMinimize, any FindMinimum method), Gradient (Automatic, {d/dp1 expr, ...}, "FiniteDifference"), EvaluationMonitor, StepMonitor, WorkingPrecision, NormFunction and FitRegularization (as for Fit).

</details>

## Examples (23)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (9)

```mathematica
In[1]:= d = Table[{x, 2. Exp[0.3 x] + 0.05 (-1)^x}, {x, 0, 8}];

In[2]:= FindFit[d, a Exp[b x], {a, b}, x]
Out[2]= {a -> 1.99743, b -> 0.300281}

In[3]:= FindFit[{1, 4, 9.2, 15.8}, a x^2 + c, {a, c}, x]
Out[3]= {a -> 0.989147, c -> 0.0813953}

In[4]:= FindFit[Table[{t, 1.5 Sin[2. t + 0.4]}, {t, 0., 3., 0.25}], A Sin[w t + p], {{A, 1}, {w, 1.8}, {p, 0}}, t]
Out[4]= {A -> 1.5, w -> 2.0, p -> 0.4}

In[5]:= FindFit[d, {a Exp[b x], 0 < b < 0.29}, {a, b}, x]
Out[5]= {a -> 2.14183, b -> 0.29}

In[6]:= FindFit[d, a Exp[b x], {a, b}, x, NormFunction -> (Norm[#, Infinity] &)]
Out[6]= {a -> 2.0, b -> 0.3}

In[7]:= FindFit[d, a Exp[b x], {a, b}, x, WorkingPrecision -> 30]
Out[7]= {a -> 1.9974328293012756333528457992, b -> 0.30028050275104368607220671136}

In[8]:= FindFit[{1, 3, 5, 8}, a + b x, {a, b}, x, WorkingPrecision -> Infinity]
Out[8]= {a -> -3/2, b -> 23/10}

In[9]:= FindFit[d, a Exp[b x], {a, b}, x, {"BestFit", "FitResiduals"}]
Out[9]= {1.99743 E^(0.300281 x), {-0.0525672, 0.0472911, -0.0526353, 0.0478218, -0.0510783, 0.0510587, -0.0451762, 0.0610952, -0.0288339}}
```

### Applications (14)

```mathematica
In[10]:= data = Table[{x, 2. Exp[0.3 x] + 0.05 (-1)^x}, {x, 0, 8}];
```

The parameters of a growth curve

```mathematica
In[11]:= FindFit[data, a Exp[b x], {a, b}, x]
Out[11]= {a -> 1.99743, b -> 0.300281}
```

The fitted expression

```mathematica
In[12]:= FindFit[data, a Exp[b x], {a, b}, x, "BestFit"]
Out[12]= 1.99743 E^(0.300281 x)
```

The fitted function, used to extrapolate

```mathematica
In[13]:= FindFit[data, a Exp[b x], {a, b}, x, "Function"][10]
Out[13]= 40.2322
```

A constraint on a parameter

```mathematica
In[14]:= FindFit[data, {a Exp[b x], 0 < b < 0.29}, {a, b}, x]
Out[14]= {a -> 2.14183, b -> 0.29}
```

Plain values belong to x = 1, 2, 3, ...

```mathematica
In[15]:= FindFit[{1, 4, 9.2, 15.8}, a x^2 + c, {a, c}, x]
Out[15]= {a -> 0.989147, c -> 0.0813953}
```

Two variables

```mathematica
In[16]:= FindFit[{{0, 0, 1.}, {1, 0, 3.1}, {0, 1, 4.}, {1, 1, 6.1}}, a + b x + c y, {a, b, c}, {x, y}]
Out[16]= {a -> 1.0, b -> 2.1, c -> 3.0}
```

```mathematica
In[17]:= wave = Table[{t, 1.5 Sin[2. t + 0.4]}, {t, 0., 3., 0.25}];
```

Starting values matter for a sine wave

```mathematica
In[18]:= FindFit[wave, A Sin[w t + p], {{A, 1}, {w, 1.8}, {p, 0}}, t]
Out[18]= {A -> 1.5, w -> 2.0, p -> 0.4}
```

Make the largest error small

```mathematica
In[19]:= FindFit[data, a Exp[b x], {a, b}, x, NormFunction -> (Norm[#, Infinity] &)]
Out[19]= {a -> 2.0, b -> 0.3}
```

Favour small parameters

```mathematica
In[20]:= FindFit[data, a Exp[b x], {a, b}, x, FitRegularization -> {"Tikhonov", 1}]
Out[20]= {a -> 1.86123, b -> 0.310104}
```

A global search

```mathematica
In[21]:= FindFit[data, a Exp[b x], {a, b}, x, Method -> NMinimize]
Out[21]= {a -> 1.99743, b -> 0.300281}
```

Exact, for a linear model

```mathematica
In[22]:= FindFit[{1, 3, 5, 8}, a + b x, {a, b}, x, WorkingPrecision -> Infinity]
Out[22]= {a -> -3/2, b -> 23/10}
```

Linear models can also use Fit

```mathematica
In[23]:= Fit[{1, 3, 5, 8}, {1, x}, x]
Out[23]= -1.5 + 2.3 x
```

## Implementation notes

**Algorithm.** The first route that applies is taken. If every derivative with respect to a parameter is free of the parameters, the model is linear: the design matrix is built and solved by the code of `Fit`. A least-squares fit, with at most bounds on single parameters, uses Levenberg-Marquardt with Nielsen's damping rule and projection onto the bounds. An ill-conditioned step uses a QR factorization of the Jacobian. The 1-norm, Huber, deadzone and LASSO problems without constraints use iteratively reweighted least squares and an exact final step (`fit_convex`). Everything else goes to `FindMinimum` or `NMinimize`. Derivatives come from `D`, from `Gradient`, or from central differences.

**Data structures.** The data are columns of doubles. The model and its derivatives are compiled over whole columns when possible, and otherwise evaluated point by point.

**Complexity / limits.** An iteration costs `O(n k^2)` for `n` points and `k` parameters. Above machine precision a machine fit is refined at the working precision. The fit is local unless the model is linear or the method is `NMinimize`. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [List](../../lists-and-iteration/List/), [NDArray](../../linear-algebra/NDArray/), [Fit](../../linear-algebra/Fit/), [FindMinimum](../../numerical-calculus/FindMinimum/), [NMinimize](../../numerical-calculus/NMinimize/), [Abs](../../arithmetic/Abs/), [Max](../../data-structures/Max/), [Xor](../../control-flow/Xor/)

- K. Madsen, H. B. Nielsen, O. Tingleff, *Methods for Non-Linear Least Squares Problems*, 2nd ed. (Technical University of Denmark, 2004).
- J. Nocedal, S. J. Wright, *Numerical Optimization*, 2nd ed. (Springer, 2006), chapter 10.
- Source: [`src/find_fit.c`](https://github.com/stblake/mathilda/blob/main/src/find_fit.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_find_fit.c`](https://github.com/stblake/mathilda/blob/main/tests/test_find_fit.c)
- Tests: [`tests/test_find_fit_stress.c`](https://github.com/stblake/mathilda/blob/main/tests/test_find_fit_stress.c)
- Tests: [`tests/test_findmin.c`](https://github.com/stblake/mathilda/blob/main/tests/test_findmin.c)
- Tests: [`tests/test_setoptions_dispatch.c`](https://github.com/stblake/mathilda/blob/main/tests/test_setoptions_dispatch.c)

## Notes & additional examples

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
