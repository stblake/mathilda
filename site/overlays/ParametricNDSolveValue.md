### Worked examples

```mathematica
In[1]:= pf = ParametricNDSolveValue[{y'[t] == a y[t], y[0] == 1}, y[1], {t, 0, 1}, {a}];
In[2]:= pf[2]  (* Solves the equation with a = 2: the value is E^2 *)
In[3]:= pf /@ {0, 1, 2}  (* Several parameter values *)
In[4]:= pf'[2]  (* The derivative with respect to the parameter *)
In[5]:= FindRoot[pf[a] == 5, {a, 1}]  (* Which growth rate gives 5? Log[5] *)
```

```mathematica
In[1]:= two = ParametricNDSolveValue[{y'[t] == a y[t], y[0] == b}, y[1], {t, 0, 1}, {a, b}];
In[2]:= {two[1, 3], Derivative[0, 1][two][1, 3]}  (* Two parameters, and the derivative with respect to b *)
```

```mathematica
In[1]:= pendulum = ParametricNDSolveValue[{y''[t] == -k Sin[y[t]], y[0] == 1/10, y'[0] == 0}, y, {t, 0, 5}, {k}];
In[2]:= pendulum[1][5.]  (* Here each parameter value gives a function *)
In[3]:= shoot = ParametricNDSolveValue[{y''[x] == -y[x], y[0] == 0, y'[0] == s}, y[1], {x, 0, 1}, {s}];
In[4]:= FindRoot[shoot[s] == 1, {s, 1}]  (* Find the initial slope that reaches height 1 *)
In[5]:= heat = ParametricNDSolveValue[{D[u[t, x], t] == c D[u[t, x], {x, 2}], u[0, x] == Sin[Pi x], u[t, 0] == 0, u[t, 1] == 0}, u[0.1, 0.5], {t, 0, 0.1}, {x, 0, 1}, {c}];
In[6]:= {heat[1], heat[2]}  (* The heat equation for two conductivities *)
In[7]:= ParametricNDSolveValue[{y'[t] == a y[t], y[0] == 1}, y[1], {t, 0, 1}, {a}, WorkingPrecision -> 30][1]  (* Options are passed to the solver *)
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

- The result is a `ParametricFunction`. Nothing is solved until it gets numbers.
- Parameters are given as `{a, b}`, or with a range as `{{a, 0, 1}, b}`. The range is not enforced.
- Every call solves the equation again. Store the results you need more than once.
- First derivatives with respect to one parameter are available if the second argument is an expression such as `y[1]`, and the equations contain no `WhenEvent`.
- See also `ParametricNDSolve`, `ParametricFunction`, `NDSolveValue`, `FindRoot`, `Manipulate`.
