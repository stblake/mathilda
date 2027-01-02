### Worked examples

```mathematica
In[1]:= NDSolveValue[{y'[x] == y[x], y[0] == 1}, y[1], {x, 0, 1}]  (* A number: E *)
In[2]:= f = NDSolveValue[{y''[t] == -y[t], y[0] == 1, y'[0] == 0}, y, {t, 0, 10}]  (* The solution as a function *)
In[3]:= {f[2.], f'[2.]}  (* Cos[2] and -Sin[2] *)
In[4]:= NDSolveValue[{y''[t] == -y[t], y[0] == 1, y'[0] == 0}, y[1]^2 + y'[1]^2, {t, 0, 1}]  (* Any expression in the solution *)
In[5]:= NDSolveValue[{x'[t] == x[t] - x[t] y[t], y'[t] == x[t] y[t] - y[t], x[0] == 2, y[0] == 1}, {x[5], y[5]}, {t, 0, 5}]  (* Predator and prey after 5 time units *)
```

```mathematica
In[1]:= NDSolveValue[{y''[x] == -y[x], y[0] == 0, y[Pi/2] == 1}, y[Pi/4], {x, 0, Pi/2}]  (* Conditions at both ends: Sin[Pi/4] *)
In[2]:= NDSolveValue[{x'[t] == -x[t] + y[t], x[t] + y[t] == 1, x[0] == 0}, {x[1], y[1]}, {t, 0, 1}]  (* One equation has no derivative *)
In[3]:= NDSolveValue[{y'[t] == y[t], y[0] == 1, WhenEvent[y[t] == 2, "StopIntegration"]}, y, {t, 0, 5}]["Domain"]  (* Stop at an event: the time is Log[2] *)
In[4]:= NDSolveValue[{x'[t] == a[t], a[0] == 1, x[0] == 0, WhenEvent[t == 1/2, a[t] -> -1]}, x, {t, 0, 1}, DiscreteVariables -> {a}][0.75]  (* A speed that changes sign at 1/2 *)
```

```mathematica
In[1]:= NDSolveValue[{D[u[t, x], {t, 2}] == D[u[t, x], {x, 2}], u[0, x] == Sin[Pi x], Derivative[1, 0][u][0, x] == 0, u[t, 0] == 0, u[t, 1] == 0}, u[1, 0.5], {t, 0, 1}, {x, 0, 1}]  (* A vibrating string after half a period *)
In[2]:= NDSolveValue[{-u''[x] == 1, DirichletCondition[u[x] == 0, True]}, u[1/2], {x, 0, 1}, Method -> "FiniteElement"]  (* Finite elements on an interval: 1/8 *)
```

```mathematica
In[1]:= Length[NDSolveValue[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 100}]["Grid"]]  (* The number of points *)
In[2]:= Length[NDSolveValue[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 100}, PrecisionGoal -> 4, AccuracyGoal -> 4]["Grid"]]  (* Lower goals need fewer steps *)
In[3]:= Length[NDSolveValue[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, MaxStepSize -> 0.01]["Grid"]]  (* Small steps on request *)
```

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
