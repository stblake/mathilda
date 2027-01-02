# NDSolve

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NDSolve[eqns, u, {x, xmin, xmax}]`**

solves the ordinary differential equations eqns numerically for the function u over xmin \<= x \<= xmax, returning {{u -\> InterpolatingFunction\[...\]}}.

**`NDSolve[eqns, {u1, u2, ...}, {x, xmin, xmax}]`**

solves a system.

**`NDSolve[eqns, u[x], {x, xmin, xmax}]`**

gives u\[x\] -\> InterpolatingFunction\[...\]\[x\]. Higher-order equations (u''\[x\] == ...) are reduced to first order. Conditions at two or more points (u\[0\] == 0, u'\[1\] == 0), or coupling values (u\[0\] + u'\[0\] == 1, u\[0\] == u\[1\]), pose a boundary-value problem, solved by shooting with Newton's method. WhenEvent\[event, action\] items among eqns are events (see WhenEvent).

**`NDSolve[eqns, u, {t, tmin, tmax}, {x, xmin, xmax}]`**

solves a partial differential equation over a rectangular region by the method of lines, giving a 2-D InterpolatingFunction applied as u\[t, x\]. The arguments are evaluated (equations may be held in a symbol). At WorkingPrecision above machine precision the Automatic method is a Taylor-series integrator when the right-hand side is elementary. Options: Method, WorkingPrecision, AccuracyGoal, PrecisionGoal, MaxSteps, MaxStepSize, MaxStepFraction, StartingStepSize, InterpolationOrder, StepMonitor, EvaluationMonitor.

## Examples (26)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= (y /. First[NDSolve[{y'[t] == y[t], y[0] == 1, WhenEvent[y[t] == 2, "StopIntegration"]}, y, {t, 0, 5}]])["Domain"]
Out[1]= {{0.0, 0.693147}}

In[2]:= Reap[NDSolve[{y''[t] == -y[t], y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, Sow[t]]}, y, {t, 0, 10}]][[2]]
Out[2]= {{1.5708, 4.71239, 7.85398}}
```

Bouncing ball

```mathematica
In[3]:= NDSolve[{y''[t] == -9.8, y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, y'[t] -> -0.9 y'[t]]}, y, {t, 0, 2}]
Out[3]= {{y -> InterpolatingFunction[{{0.0, 2.0}}, <>]}}
```

### Scope (7)

```mathematica
In[4]:= sol = NDSolve[{y'[x] == -y[x], y[0] == 1}, y, {x, 0, 5}]; y[1] /. sol
Out[4]= {0.367879}
```

= Cos[3]

```mathematica
In[5]:= NDSolve[{y''[x] + y[x] == 0, y[0] == 1, y'[0] == 0}, y, {x, 0, 6}]; y[3.0] /. %
Out[5]= y[3.0] /. Out[-1]
```

Circle: {Cos t, -Sin t}

```mathematica
In[6]:= NDSolve[{x'[t] == y[t], y'[t] == -x[t], x[0] == 1, y[0] == 0}, {x, y}, {t, 0, 6}]
Out[6]= {{x -> InterpolatingFunction[{{0.0, 6.0}}, <>], y -> InterpolatingFunction[{{0.0, 6.0}}, <>]}}
```

Stiff

```mathematica
In[7]:= NDSolve[{y'[x] == -1000 (y[x] - Cos[x]) - Sin[x], y[0] == 1}, y, {x, 0, 3}, Method -> "BackwardEuler"]
Out[7]= {{y -> InterpolatingFunction[{{0.0, 3.0}}, <>]}}
```

```mathematica
In[8]:= NDSolve[{y'[x] == y[x], y[0] == 1}, y, {x, 0, 1}, WorkingPrecision -> 30, PrecisionGoal -> 22, MaxSteps -> 200000]
Out[8]= {{y -> InterpolatingFunction[{{0.*^-30, 1.00000000000000000000000000000}}, <>]}}
```

~ E^(-Pi^2 0.05) Sin[Pi/2]

```mathematica
In[9]:= (* heat equation u_t = u_xx, Dirichlet, method of lines *) sol = NDSolve[{D[u[t, x], t] == D[u[t, x], {x, 2}], u[0, x] == Sin[Pi x], u[t, 0] == 0, u[t, 1] == 0}, u, {t, 0, 0.05}, {x, 0, 1}, Method -> "BDF"]; u[0.05, 0.5] /. sol
Out[9]= {0.610498}
```

Wave equation u_tt = u_xx (default adaptive DOPRI5)

```mathematica
In[10]:= NDSolve[{D[u[t, x], {t, 2}] == D[u[t, x], {x, 2}], u[0, x] == Sin[Pi x], Derivative[1, 0][u][0, x] == 0, u[t, 0] == 0, u[t, 1] == 0}, u, {t, 0, 0.5}, {x, 0, 1}]
Out[10]= {{u -> InterpolatingFunction[{{0.0, 0.5}, {0.0, 1.0}}, <>]}}
```

### Applications (16)

A list of rules with an approximate function

```mathematica
In[11]:= sol = NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 5}]
Out[11]= {{y -> InterpolatingFunction[{{0.0, 5.0}}, <>]}}
```

The value at 1 is 1/E

```mathematica
In[12]:= y[1] /. sol
Out[12]= {0.367879}
```

A system

```mathematica
In[13]:= NDSolve[{x'[t] == y[t], y'[t] == -x[t], x[0] == 1, y[0] == 0}, {x, y}, {t, 0, 10}]
Out[13]= {{x -> InterpolatingFunction[{{0.0, 10.0}}, <>], y -> InterpolatingFunction[{{0.0, 10.0}}, <>]}}
```

A second-order equation: Sin[1.5]

```mathematica
In[14]:= First[y[1.5] /. NDSolve[{y''[x] + y[x] == 0, y[0] == 0, y'[0] == 1}, y, {x, 0, 10}]]
Out[14]= 0.997495
```

This equation has two solutions

```mathematica
In[15]:= Length[NDSolve[{y'[t]^2 + y[t]^2 == 1, y[0] == 0}, y, {t, 0, 1}]]
Out[15]= 2
```

Conditions at both ends

```mathematica
In[16]:= First[y[0.5] /. NDSolve[{y''[x] == -Exp[y[x]], y[0] == 0, y[1] == 0}, y, {x, 0, 1}]]
Out[16]= 0.140539
```

A delay equation

```mathematica
In[17]:= First[y[3] /. NDSolve[{y'[t] == -y[t - 1], y[t /; t <= 0] == 1}, y, {t, 0, 3}]]
Out[17]= -0.166667
```

```mathematica
In[18]:= ball = First[y /. NDSolve[{y''[t] == -9.8, y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, y'[t] -> -0.9 y'[t]]}, y, {t, 0, 2}]];
```

A bouncing ball

```mathematica
In[19]:= ball[{0, 0.5, 1, 1.5}]
Out[19]= {1.0, 0.180829, 0.711659, 0.572227}
```

The heat equation

```mathematica
In[20]:= heat = First[u /. NDSolve[{D[u[t, x], t] == D[u[t, x], {x, 2}], u[0, x] == Sin[Pi x], u[t, 0] == 0, u[t, 1] == 0}, u, {t, 0, 0.1}, {x, 0, 1}]]
Out[20]= InterpolatingFunction[{{0.0, 0.1}, {0.0, 1.0}}, <>]
```

```mathematica
In[21]:= {heat[0.1, 0.5], Exp[-Pi^2/10.]}
Out[21]= {0.372708, 0.372708}

In[22]:= disk = First[u /. NDSolve[{-Laplacian[u[x, y], {x, y}] == 1, DirichletCondition[u[x, y] == 0, True]}, u, Element[{x, y}, Disk[]]]];
```

Poisson's equation on the unit disk: 1/4 in the center

```mathematica
In[23]:= disk[0, 0]
Out[23]= 0.25
```

A stiff equation

```mathematica
In[24]:= First[y[1] /. NDSolve[{y'[t] == -1000 (y[t] - Cos[t]), y[0] == 0}, y, {t, 0, 1}, Method -> "BDF"]]
Out[24]= 0.541143
```

More digits: E

```mathematica
In[25]:= First[y[1] /. NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, WorkingPrecision -> 30]]
Out[25]= 2.71828182845904523536028747135
```

A fixed step

```mathematica
In[26]:= First[y /. NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, Method -> "RK4", StartingStepSize -> 0.25, MaxStepFraction -> 1]]["Grid"]
Out[26]= {{0.0}, {0.25}, {0.5}, {0.75}, {1.0}}
```

## Implementation notes

**Algorithm.** `builtin_ndsolve` reduces the equations to a first-order system and recognizes the problem class. Initial-value problems go to a time-stepping method. `Automatic` is an explicit Runge-Kutta pair: Verner 6(5) below a precision goal of 4, and Verner 9(8) from there on. A power iteration estimates the largest eigenvalue, and a stiff problem moves to BDF, or to Radau if it oscillates. Switches such as `Sign` are located as events, and the solution may slide along them. Two-point problems use collocation with a fallback to shooting. Equations without a derivative use implicit BDF. Delay equations use the method of steps. Equations with a second range use finite differences in space, and regions use finite elements.

**Data structures.** An `NdProblem` holds the system, an `NdStepper` the method. The right-hand side is compiled when possible. Jacobians are stored dense, banded or sparse. The result stores values and derivatives at each step and interpolates with Hermite polynomials.

**Complexity / limits.** An explicit step costs a fixed number of evaluations. An implicit step also solves linear systems. Above machine precision the time stepping uses MPFR numbers, with a Taylor series method by default. Finite elements and delay equations run at machine precision only. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [InterpolatingFunction](../../functional-programming/InterpolatingFunction/), [PrecisionGoal](../../numerical-calculus/PrecisionGoal/), [Method](../../expression-information/Method/), [Protected](../../expression-information/Protected/), [HoldAll](../../expression-information/HoldAll/), [Block](../../scoping-constructs/Block/), [Derivative](../../calculus/Derivative/), [Dt](../../calculus/Dt/)

- E. Hairer, S. P. Norsett, G. Wanner, *Solving Ordinary Differential Equations I*, 2nd ed. (Springer, 1993).
- E. Hairer, G. Wanner, *Solving Ordinary Differential Equations II*, 2nd ed. (Springer, 1996).
- B. Fornberg, Generation of finite difference formulas on arbitrarily spaced grids, Math. Comp. 51 (1988) 699-706.
- Source: [`src/numerical_calculus/ndsolve.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/ndsolve.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_autocompile.c`](https://github.com/stblake/mathilda/blob/main/tests/test_autocompile.c)
- Tests: [`tests/test_compile_mpfr_special.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_mpfr_special.c)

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

Any list can also contain `"DiscontinuityProcessing" -> False`, which stops the special treatment of `Sign`, `If`, `Abs` and similar functions.

### Notes

- The result is `{{y -> InterpolatingFunction[...]}}`, one list for each solution. Ask for `y[t]` instead of `y` to get an expression in `t`.
- The number of conditions must match the order of the equations. Otherwise `NDSolve::ndnco` is given.
- The problem type is recognized from the equations: initial values, conditions at two ends, delays `y[t - 1]`, equations without derivatives, a second range for a partial differential equation, or a region.
- The arguments are evaluated first. Clear the variables, or use new names.
- `PrecisionGoal` and `AccuracyGoal` control the error of one step, not of the whole solution.
- `NDSolve::ndsz` means that the step became too small, often near a singularity. The solution ends there.
- See also `NDSolveValue`, `ParametricNDSolve`, `DSolve`, `WhenEvent`, `NDEigensystem`, `InterpolatingFunction`.
