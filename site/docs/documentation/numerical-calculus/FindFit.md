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

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (6)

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

In[6]:= FindFit[d, a Exp[b x], {a, b}, x, {"BestFit", "FitResiduals"}]
Out[6]= {1.99743 E^(0.300281 x), {-0.0525672, 0.0472911, -0.0526353, 0.0478218, -0.0510783, 0.0510587, -0.0451762, 0.0610952, -0.0288339}}
```

### Options (3)

```mathematica
In[7]:= FindFit[d, a Exp[b x], {a, b}, x, NormFunction -> (Norm[#, Infinity] &)]
Out[7]= {a -> 2.0, b -> 0.3}

In[8]:= FindFit[d, a Exp[b x], {a, b}, x, WorkingPrecision -> 30]
Out[8]= {a -> 1.9974328293012756333528457992, b -> 0.30028050275104368607220671136}

In[9]:= FindFit[{1, 3, 5, 8}, a + b x, {a, b}, x, WorkingPrecision -> Infinity]
Out[9]= {a -> -3/2, b -> 23/10}
```

## Implementation notes

**Attributes:** `Protected`.

## References

**See also:** [List](../../other-advanced/List/), [NDArray](../../linear-algebra/NDArray/), [Fit](../../linear-algebra/Fit/), [FindMinimum](../../numerical-calculus/FindMinimum/), [NMinimize](../../numerical-calculus/NMinimize/), [Abs](../../arithmetic/Abs/), [Max](../../data-structures/Max/), [Xor](../../control-flow/Xor/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_find_fit.c`](https://github.com/stblake/mathilda/blob/main/tests/test_find_fit.c)
- Tests: [`tests/test_find_fit_stress.c`](https://github.com/stblake/mathilda/blob/main/tests/test_find_fit_stress.c)
- Tests: [`tests/test_findmin.c`](https://github.com/stblake/mathilda/blob/main/tests/test_findmin.c)
- Tests: [`tests/test_setoptions_dispatch.c`](https://github.com/stblake/mathilda/blob/main/tests/test_setoptions_dispatch.c)
