# NDSolveValue

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NDSolveValue[eqns, expr, {x, xmin, xmax}]`**

solves the differential equations eqns numerically, as NDSolve does, for every function they differentiate, and gives expr with the solution substituted: NDSolveValue\[eqns, y, ...\] is the InterpolatingFunction, NDSolveValue\[eqns, y\[1\], ...\] a number, NDSolveValue\[eqns, {y\[1\], y'\[1\]}, ...\] a list.  PDE ranges {t, ...}, {x, ...} and every NDSolve option are accepted.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= NDSolveValue[{y'[x] == y[x], y[0] == 1}, y[1], {x, 0, 1}]
Out[1]= 2.71828
```

InterpolatingFunction

```mathematica
In[2]:= NDSolveValue[{y'[x] == y[x], y[0] == 1}, y, {x, 0, 1}]
Out[2]= InterpolatingFunction[{{0.0, 1.0}}, <>]
```

```mathematica
In[3]:= NDSolveValue[{y'[x] == y[x], y[0] == 1}, {y[1], y'[1]}, {x, 0, 1}]
Out[3]= {2.71828, 2.71828}
```

### Applications (8)

A number: E to machine precision

```mathematica
In[4]:= NDSolveValue[{y'[x] == y[x], y[0] == 1}, y[1], {x, 0, 1}]
Out[4]= 2.71828
```

Any expression in the solution

```mathematica
In[5]:= NDSolveValue[{y'[x] == y[x], y[0] == 1}, {y[1], y'[1]}, {x, 0, 1}]
Out[5]= {2.71828, 2.71828}
```

The bare function gives an InterpolatingFunction

```mathematica
In[6]:= f = NDSolveValue[{y''[t] == -y[t], y[0] == 1, y'[0] == 0}, y, {t, 0, 10}];
```

The exact value is Cos[Pi] = -1

```mathematica
In[7]:= Round[f[Pi], 0.00001]
Out[7]= -1.0
```

A boundary-value problem: Sin[Pi/4]

```mathematica
In[8]:= Round[NDSolveValue[{y''[x] == -y[x], y[0] == 0, y[Pi/2] == 1}, y[Pi/4], {x, 0, Pi/2}], 0.00001]
Out[8]= 0.70711
```

An event ends the domain at Log[2]

```mathematica
In[9]:= NDSolveValue[{y'[t] == y[t], y[0] == 1, WhenEvent[y[t] == 2, "StopIntegration"]}, y["Domain"], {t, 0, 5}]
Out[9]= {{0.0, 0.693147}}
```

The heat equation; the exact value is Exp[-Pi^2/10]

```mathematica
In[10]:= Round[NDSolveValue[{D[u[t, x], t] == D[u[t, x], x, x], u[0, x] == Sin[Pi x], u[t, 0] == 0, u[t, 1] == 0}, u[0.1, 0.5], {t, 0, 0.1}, {x, 0, 1}], 0.0001]
Out[10]= 0.3727
```

A Poisson problem on the disk by finite elements; the exact value is 1/4

```mathematica
In[11]:= Round[NDSolveValue[{-Laplacian[u[x, y], {x, y}] == 1, DirichletCondition[u[x, y] == 0, True]}, u, {x, y} \[Element] Disk[]][0, 0], 0.0001]
Out[11]= 0.25
```

## Implementation notes

**Algorithm.** `builtin_ndsolvevalue` is a thin wrapper over `NDSolve`. `nd_and_to_list` first turns an `And` of equations into a list. `nd_collect_unknowns` then gathers every function the equations differentiate (`Derivative[...][u][...]`, in order of appearance; `WhenEvent` items are skipped). If there are none, it emits `NDSolveValue::dvnf` and returns unevaluated. Otherwise it calls `NDSolve[eqns, {u1, ...}, ranges..., opts]` with the remaining arguments passed through unchanged. While the solve runs, `g_nd_value_depth` is incremented so that diagnostics are issued under `NDSolveValue`. The counter is registered with `tc_register_unwind_counter`, so it is restored if a `TimeConstrained` abort fires. Finally the second argument is evaluated with `ReplaceAll` and the first rule set. An unevaluated `NDSolve` gives an unevaluated `NDSolveValue`.

**Data structures.** None of its own. The solution is the `{{u -> InterpolatingFunction[...]}, ...}` rule list returned by `NDSolve`. `Options[NDSolveValue]` is a copy of `Options[NDSolve]`, made at init.

**Complexity / limits.** The cost is that of the underlying `NDSolve`: ODE initial- and boundary-value problems, method-of-lines PDEs, and finite elements over a region (`{x, y} ∈ reg`). Every form, option and event that `NDSolve` accepts is accepted here. Only the first solution branch is used.

**Attributes:** `Protected`.

## References

**See also:** [NDSolve](../../numerical-calculus/NDSolve/), [WhenEvent](../../numerical-calculus/WhenEvent/)

- Source: [`src/numerical_calculus/ndsolve.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/ndsolve.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_fem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem.c)
- Tests: [`tests/test_fem_evolution.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem_evolution.c)
- Tests: [`tests/test_ndsolve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndsolve.c)

## Notes & additional examples

### Notes

- The unknowns are found automatically, as every function the equations differentiate.
  The second argument can be the function itself or any expression in it.
- Every `NDSolve` form and option is accepted, and `Options[NDSolveValue]` is `Options[NDSolve]`.
- Equations with no derivative raise `NDSolveValue::dvnf`. When `NDSolve` stays
  unevaluated, so does `NDSolveValue`.
- Attributes: `Protected`. See also: `NDSolve`, `WhenEvent`, `DirichletCondition`.
