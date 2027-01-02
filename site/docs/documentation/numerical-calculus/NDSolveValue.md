# NDSolveValue

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NDSolveValue[eqns, expr, {x, xmin, xmax}]`**

solves the differential equations eqns numerically, as NDSolve does, for every function they differentiate, and gives expr with the solution substituted: NDSolveValue\[eqns, y, ...\] is the InterpolatingFunction, NDSolveValue\[eqns, y\[1\], ...\] a number, NDSolveValue\[eqns, {y\[1\], y'\[1\]}, ...\] a list.  PDE ranges {t, ...}, {x, ...} and every NDSolve option are accepted.

## Examples (17)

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

### Applications (14)

A number: E

```mathematica
In[4]:= NDSolveValue[{y'[x] == y[x], y[0] == 1}, y[1], {x, 0, 1}]
Out[4]= 2.71828
```

The solution as a function

```mathematica
In[5]:= f = NDSolveValue[{y''[t] == -y[t], y[0] == 1, y'[0] == 0}, y, {t, 0, 10}]
Out[5]= InterpolatingFunction[{{0.0, 10.0}}, <>]
```

Cos[2] and -Sin[2]

```mathematica
In[6]:= {f[2.], f'[2.]}
Out[6]= {-0.416147, -0.909297}
```

Any expression in the solution

```mathematica
In[7]:= NDSolveValue[{y''[t] == -y[t], y[0] == 1, y'[0] == 0}, y[1]^2 + y'[1]^2, {t, 0, 1}]
Out[7]= 1.0
```

Predator and prey after 5 time units

```mathematica
In[8]:= NDSolveValue[{x'[t] == x[t] - x[t] y[t], y'[t] == x[t] y[t] - y[t], x[0] == 2, y[0] == 1}, {x[5], y[5]}, {t, 0, 5}]
Out[8]= {1.00513, 0.406385}
```

Conditions at both ends: Sin[Pi/4]

```mathematica
In[9]:= NDSolveValue[{y''[x] == -y[x], y[0] == 0, y[Pi/2] == 1}, y[Pi/4], {x, 0, Pi/2}]
Out[9]= 0.707107
```

One equation has no derivative

```mathematica
In[10]:= NDSolveValue[{x'[t] == -x[t] + y[t], x[t] + y[t] == 1, x[0] == 0}, {x[1], y[1]}, {t, 0, 1}]
Out[10]= {0.432332, 0.567668}
```

Stop at an event: the time is Log[2]

```mathematica
In[11]:= NDSolveValue[{y'[t] == y[t], y[0] == 1, WhenEvent[y[t] == 2, "StopIntegration"]}, y, {t, 0, 5}]["Domain"]
Out[11]= {{0.0, 0.693147}}
```

A speed that changes sign at 1/2

```mathematica
In[12]:= NDSolveValue[{x'[t] == a[t], a[0] == 1, x[0] == 0, WhenEvent[t == 1/2, a[t] -> -1]}, x, {t, 0, 1}, DiscreteVariables -> {a}][0.75]
Out[12]= 0.25
```

A vibrating string after half a period

```mathematica
In[13]:= NDSolveValue[{D[u[t, x], {t, 2}] == D[u[t, x], {x, 2}], u[0, x] == Sin[Pi x], Derivative[1, 0][u][0, x] == 0, u[t, 0] == 0, u[t, 1] == 0}, u[1, 0.5], {t, 0, 1}, {x, 0, 1}]
Out[13]= -1.0
```

Finite elements on an interval: 1/8

```mathematica
In[14]:= NDSolveValue[{-u''[x] == 1, DirichletCondition[u[x] == 0, True]}, u[1/2], {x, 0, 1}, Method -> "FiniteElement"]
Out[14]= 0.125
```

The number of points

```mathematica
In[15]:= Length[NDSolveValue[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 100}]["Grid"]]
Out[15]= 59
```

Lower goals need fewer steps

```mathematica
In[16]:= Length[NDSolveValue[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 100}, PrecisionGoal -> 4, AccuracyGoal -> 4]["Grid"]]
Out[16]= 28
```

Small steps on request

```mathematica
In[17]:= Length[NDSolveValue[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, MaxStepSize -> 0.01]["Grid"]]
Out[17]= 101
```

## Implementation notes

**Algorithm.** `builtin_ndsolvevalue` is a wrapper around `NDSolve`. `nd_and_to_list` turns equations joined by `&&` into a list. `nd_collect_unknowns` gathers every function that the equations differentiate. Then `NDSolve` is called with these unknowns and the remaining arguments unchanged. The first solution is substituted into the second argument with `ReplaceAll`, and the result is evaluated. If `NDSolve` cannot solve the problem, the input is returned. During the solution a depth counter makes the messages appear under the name `NDSolveValue`.

**Data structures.** None of its own. The solution is the list of rules from `NDSolve`. `Options[NDSolveValue]` is a copy of `Options[NDSolve]`.

**Complexity / limits.** The cost is that of `NDSolve`. All its problem types, methods and options are available, and its precision behaviour is the same. The second argument is evaluated before the call, so a function such as `Length[y["Grid"]]` must be applied to the result instead. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [NDSolve](../../numerical-calculus/NDSolve/), [WhenEvent](../../numerical-calculus/WhenEvent/), [Protected](../../expression-information/Protected/)

- Source: [`src/numerical_calculus/ndsolve.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/ndsolve.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_fem.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem.c)
- Tests: [`tests/test_fem_evolution.c`](https://github.com/stblake/mathilda/blob/main/tests/test_fem_evolution.c)
- Tests: [`tests/test_ndsolve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndsolve.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `AccuracyGoal` | `Automatic` | Digits of absolute accuracy for each step: a number, `Infinity`, `MachinePrecision` or `Automatic` (machine precision for ordinary equations, half the working precision otherwise). |
| `Compiled` | `Automatic` | Read for partial differential equations. `False` uses the interpreter in place of the compiled solver. |
| `DependentVariables` | `Automatic` | Accepted. The unknown functions are always found from the equations. |
| `DiscreteVariables` | `{}` | A list of functions that are constant between events and change only when a `WhenEvent` resets them. |
| `EvaluationMonitor` | `None` | An expression, given with `:>`, evaluated at each evaluation of the equations. Switches compilation off. |
| `InterpolationOrder` | `Automatic` | `Automatic`: high-degree pieces where possible. `All`: the method's own interpolation. An integer up to `3`: cubic pieces. |
| `MaxStepFraction` | `1/10` | The largest step as a fraction of the interval, in `(0, 1]`, or `Infinity`. |
| `MaxSteps` | `Automatic` | A positive integer, `Infinity`, or `Automatic` (2000000). When it is reached the solution ends there, with `NDSolve::mxst`. |
| `MaxStepSize` | `Automatic` | The largest step: a positive number or `Infinity`. |
| `Method` | `Automatic` | See below. |
| `NormFunction` | `Automatic` | Accepted. Errors are always measured with a weighted root mean square. |
| `PrecisionGoal` | `Automatic` | Digits of relative accuracy for each step. `Automatic` is about half the working precision, 8 for machine numbers. |
| `StartingStepSize` | `Automatic` | The first step. The simple methods with a fixed step keep it, unless `MaxStepFraction` makes it smaller. |
| `StepMonitor` | `None` | An expression, given with `:>`, evaluated after each step with the variables set to their current values. |
| `WorkingPrecision` | `MachinePrecision` | The number of digits used in the computation. |

Values of `Method`. Settings go in a list, such as `{"BDF", "MaxDifferenceOrder" -> 2}`.

| Method | Algorithm and use |
|---|---|
| `Automatic` | An explicit Runge-Kutta pair whose order follows the precision goal. If the problem turns out to be stiff, it changes to `"BDF"` or `"Radau"`. Above machine precision, a Taylor series method. |
| `"ExplicitRungeKutta"` | Runge-Kutta pairs of order 1 to 9, set by `"DifferenceOrder"`. For problems that are not stiff. |
| `"RK23"`, `"DOPRI5"` or `"RK45"`, `"DOP853"` | The particular pairs of order 3, 5 and 8. |
| `"ExplicitEuler"`, `"ExplicitMidpoint"`, `"ExplicitModifiedMidpoint"`, `"RK4"` or `"RungeKutta"` | Simple explicit formulas. With `StartingStepSize` they use that fixed step. For teaching and comparison. |
| `"Extrapolation"` | Extrapolates results with smaller and smaller steps. For high accuracy. The base formula is set with `Method`. |
| `"Adams"` | Adams multistep formulas of order 1 to 12. For smooth problems whose equations are expensive to evaluate. |
| `"BDF"`, `"NDF"` | Backward differentiation formulas of order 1 to 5. The first choice for stiff problems. |
| `"Radau"`, `"ImplicitRungeKutta"` | Implicit Runge-Kutta. For stiff problems with oscillations or high accuracy. `"Coefficients"` and `"DifferenceOrder"` choose the formula. |
| `"BackwardEuler"`, `"ImplicitMidpoint"`, `"ImplicitTrapezoid"` | Implicit formulas of order 1 and 2. Robust, with low accuracy. |
| `"LinearlyImplicitEuler"`, `"LinearlyImplicitMidpoint"`, `"LinearlyImplicitModifiedMidpoint"` | One linear system for each step, no iteration. Used for stiff problems, mostly as the base of `"Extrapolation"`. |
| `"LSODA"`, `"StiffnessSwitching"`, `"VODE"` | `"LSODA"` switches between Adams and BDF, `"StiffnessSwitching"` between Runge-Kutta and a stiff method. `"VODE"` is BDF, or Adams on request. |
| `"SymplecticPartitionedRungeKutta"` | Keeps the energy error of a mechanical system bounded over long times. `"PositionVariables"` names the positions. |
| `"Projection"`, `"OrthogonalProjection"` | Runs another method and restores `"Invariants"`, or the orthogonality of a matrix, after each step. |
| `"Composition"`, `"Splitting"` | Combine several methods in one step, or solve the parts of the equation in turn. |
| `"LocallyExact"` | Solves the linearized equation exactly in each step. Exact for linear equations with constant coefficients. |
| `"DoubleStep"`, `"FixedStep"` | Run the one-step method given with `Method` with error control by step doubling, or with a fixed step. |
| `"Taylor"` | Taylor series of high order. Needs `WorkingPrecision` above machine precision. |
| `"EventLocator"` | An older form of `WhenEvent`, with `"Event"`, `"EventAction"` and `"Direction"`. |
| `"Collocation"`, `"Shooting"`, `"Chasing"` | Boundary-value problems: piecewise cubics on a refined mesh (the default), repeated initial-value problems, or transfer of the conditions (linear only). `"Shooting"` takes `"StartingInitialConditions"`. |
| `"IDA"`, `"IndexReduction"` | Differential-algebraic equations: BDF for implicit equations. `"IndexReduction" -> Automatic` handles constraints such as a pendulum of fixed length. |
| `"MethodOfLines"` | Partial differential equations with time: finite differences in space, then one of the methods above. Settings go in `"SpatialDiscretization" -> {"TensorProductGrid", "MinPoints" -> n, "MaxPoints" -> n, "DifferenceOrder" -> p}`. |
| `"FiniteElement"` | Problems on a region: quadratic finite elements. The mesh is set with `"MeshOptions" -> {"MaxCellMeasure" -> a}`. |

### Notes

- `NDSolveValue[eqns, expr, {t, a, b}]` gives `expr` with the solution inserted. `NDSolve` gives rules instead.
- The unknown functions are found in the equations. The second argument can be any expression in them.
- If there are several solutions the first one is used.
- Derivatives must occur in the equations. Otherwise `NDSolveValue::dvnf` is given.
- See also `NDSolve`, `ParametricNDSolveValue`, `DSolve`, `WhenEvent`, `DirichletCondition`.
