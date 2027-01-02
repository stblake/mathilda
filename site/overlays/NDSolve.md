### Worked examples

```mathematica
In[1]:= sol = NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 5}]  (* A list of rules with an approximate function *)
In[2]:= y[1] /. sol  (* The value at 1 is 1/E *)
In[3]:= NDSolve[{x'[t] == y[t], y'[t] == -x[t], x[0] == 1, y[0] == 0}, {x, y}, {t, 0, 10}]  (* A system *)
In[4]:= First[y[1.5] /. NDSolve[{y''[x] + y[x] == 0, y[0] == 0, y'[0] == 1}, y, {x, 0, 10}]]  (* A second-order equation: Sin[1.5] *)
In[5]:= Length[NDSolve[{y'[t]^2 + y[t]^2 == 1, y[0] == 0}, y, {t, 0, 1}]]  (* This equation has two solutions *)
```

```mathematica
In[1]:= First[y[0.5] /. NDSolve[{y''[x] == -Exp[y[x]], y[0] == 0, y[1] == 0}, y, {x, 0, 1}]]  (* Conditions at both ends *)
In[2]:= First[y[3] /. NDSolve[{y'[t] == -y[t - 1], y[t /; t <= 0] == 1}, y, {t, 0, 3}]]  (* A delay equation *)
In[3]:= ball = First[y /. NDSolve[{y''[t] == -9.8, y[0] == 1, y'[0] == 0, WhenEvent[y[t] == 0, y'[t] -> -0.9 y'[t]]}, y, {t, 0, 2}]];
In[4]:= ball[{0, 0.5, 1, 1.5}]  (* A bouncing ball *)
```

```mathematica
In[1]:= heat = First[u /. NDSolve[{D[u[t, x], t] == D[u[t, x], {x, 2}], u[0, x] == Sin[Pi x], u[t, 0] == 0, u[t, 1] == 0}, u, {t, 0, 0.1}, {x, 0, 1}]]  (* The heat equation *)
In[2]:= {heat[0.1, 0.5], Exp[-Pi^2/10.]}
In[3]:= disk = First[u /. NDSolve[{-Laplacian[u[x, y], {x, y}] == 1, DirichletCondition[u[x, y] == 0, True]}, u, Element[{x, y}, Disk[]]]];
In[4]:= disk[0, 0]  (* Poisson's equation on the unit disk: 1/4 in the center *)
```

```mathematica
In[1]:= First[y[1] /. NDSolve[{y'[t] == -1000 (y[t] - Cos[t]), y[0] == 0}, y, {t, 0, 1}, Method -> "BDF"]]  (* A stiff equation *)
In[2]:= First[y[1] /. NDSolve[{y'[t] == y[t], y[0] == 1}, y, {t, 0, 1}, WorkingPrecision -> 30]]  (* More digits: E *)
In[3]:= First[y /. NDSolve[{y'[t] == -y[t], y[0] == 1}, y, {t, 0, 1}, Method -> "RK4", StartingStepSize -> 0.25, MaxStepFraction -> 1]]["Grid"]  (* A fixed step *)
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

Any list can also contain `"DiscontinuityProcessing" -> False`, which stops the special treatment of `Sign`, `If`, `Abs` and similar functions.

### Notes

- The result is `{{y -> InterpolatingFunction[...]}}`, one list for each solution. Ask for `y[t]` instead of `y` to get an expression in `t`.
- The number of conditions must match the order of the equations. Otherwise `NDSolve::ndnco` is given.
- The problem type is recognized from the equations: initial values, conditions at two ends, delays `y[t - 1]`, equations without derivatives, a second range for a partial differential equation, or a region.
- The arguments are evaluated first. Clear the variables, or use new names.
- `PrecisionGoal` and `AccuracyGoal` control the error of one step, not of the whole solution.
- `NDSolve::ndsz` means that the step became too small, often near a singularity. The solution ends there.
- See also `NDSolveValue`, `ParametricNDSolve`, `DSolve`, `WhenEvent`, `NDEigensystem`, `InterpolatingFunction`.
