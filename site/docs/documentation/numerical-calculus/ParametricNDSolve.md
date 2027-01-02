# ParametricNDSolve

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ParametricNDSolve[eqns, u, {t, tmin, tmax}, pars]`**

gives {u -\> pf} with pf\[v1, ...\] the InterpolatingFunction solving eqns with the parameters pars set to v1, ...; a list of functions gives one rule each.  See ParametricNDSolveValue.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

```mathematica
In[1]:= sol = ParametricNDSolve[{y'[t] == a y[t], y[0] == 1}, y, {t, 0, 1}, {a}];
```

The result is a list of rules, here for y

```mathematica
In[2]:= First /@ sol
Out[2]= {y}
```

```mathematica
In[3]:= growth = y /. sol;
```

A number for the parameter gives a function of t

```mathematica
In[4]:= growth[2]
Out[4]= InterpolatingFunction[{{0.0, 1.0}}, <>]
```

The solution for a = 2 at t = 1: E^2

```mathematica
In[5]:= growth[2][1]
Out[5]= 7.38906
```

Several parameter values

```mathematica
In[6]:= Table[growth[a][1], {a, 0, 2}]
Out[6]= {1.0, 2.71828, 7.38906}
```

```mathematica
In[7]:= osc = ParametricNDSolve[{x'[t] == w y[t], y'[t] == -w x[t], x[0] == 1, y[0] == 0}, {x, y}, {t, 0, 1}, {w}];
```

A system: Cos[2] and -Sin[2]

```mathematica
In[8]:= {x[2][1], y[2][1]} /. osc
Out[8]= {-0.416147, -0.909297}
```

```mathematica
In[9]:= decay = ParametricNDSolve[{y'[t] == -k y[t], y[0] == c}, y, {t, 0, 2}, {k, c}, Method -> "BDF"];
```

Two parameters and a chosen method: 5/E^2

```mathematica
In[10]:= (y /. decay)[1, 5][2]
Out[10]= 0.676676
```

Relation to NDSolveValue

```mathematica
In[11]:= (y /. decay)[1, 5][2] == NDSolveValue[{y'[t] == -y[t], y[0] == 5}, y[2], {t, 0, 2}, Method -> "BDF"]
Out[11]= True
```

## Implementation notes

**Algorithm.** The C builtin in `ndsolve.c` loads `NDSolveParametric.m` on first use and separates ranges, parameters and options. For each requested function `Make` builds a `ParametricFunction` that stores the unevaluated problem, and the result is a list of rules. When such a function gets numbers, `solveAt` replaces the parameters in the equations, ranges and expression and calls `NDSolveValue`. The result is then an `InterpolatingFunction`.

**Data structures.** One `ParametricFunction` for each unknown, with the equations, the ranges, the parameter names, and the options.

**Complexity / limits.** Building the rules costs almost nothing. Each call costs one `NDSolveValue`, and a system of several functions is solved again for each of them. Results are not cached. Method choice and precision are those of `NDSolve`. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/internal/NDSolveParametric.m`](https://github.com/stblake/mathilda/blob/main/src/internal/NDSolveParametric.m)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_ndsolve_core.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ndsolve_core.c)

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

- The result has one rule `y -> ParametricFunction[...]` for each function. Use `ParametricNDSolveValue` to get the function directly, or to get a number such as `y[1]`.
- Nothing is solved until the parameters get numbers, and every call solves the equation again.
- Parameters are given as `{a, b}`, or with a range as `{{a, 0, 1}, b}`. The range is not enforced.
- For derivatives with respect to a parameter use `ParametricNDSolveValue` with an expression such as `y[1]`.
- See also `ParametricNDSolveValue`, `ParametricFunction`, `NDSolve`.
