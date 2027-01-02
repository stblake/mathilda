# NArgMax

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NArgMax[f, x]`**

gives a position x\* at which f is (numerically) globally maximised; NArgMax\[f, {x, y, ...}\] the list {x\*, y\*, ...}; NArgMax\[{f, cons}, vars\] or NArgMax\[f, cons, vars\] subject to constraints.  The position part of NMaximize\[...\], with the same options; a scalar for a single variable, Indeterminate (with ::nsol or ::ubnd) when there is no maximum.

## Examples (14)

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

### Applications (9)

The position of the global maximum

```mathematica
In[6]:= NArgMax[x Exp[-x], x]
Out[6]= 1.0
```

A list of variables gives a list

```mathematica
In[7]:= NArgMax[x Exp[-x], {x}]
Out[7]= {1.0}
```

With a constraint

```mathematica
In[8]:= NArgMax[{x y, x + 2 y == 8}, {x, y}]
Out[8]= {4.0, 2.0}
```

The constraint can be a separate argument

```mathematica
In[9]:= NArgMax[x y, x + 2 y == 8, {x, y}]
Out[9]= {4.0, 2.0}
```

Integer variables

```mathematica
In[10]:= NArgMax[{5 x + 4 y, 6 x + 4 y <= 24, x + 2 y <= 6, x >= 0, y >= 0, Element[{x, y}, Integers]}, {x, y}]
Out[10]= {4, 0}
```

The higher of two peaks

```mathematica
In[11]:= NArgMax[Exp[-(x - 2)^2] + 2 Exp[-4 (x + 1)^2], x, Method -> "SimulatedAnnealing"]
Out[11]= -0.999954
```

```mathematica
In[12]:= NArgMax[x - x^4, x, WorkingPrecision -> 20]
Out[12]= 0.62996052494743658238
```

Unbounded: a message and Indeterminate

```mathematica
In[13]:= NArgMax[x^2, x]
Out[13]= Indeterminate
```

An interval only tells where to start searching

```mathematica
In[14]:= NArgMax[x^5/(Exp[x] - 1), {x, 0, 20}]
Out[14]= {4.96511}
```

## Implementation notes

**Algorithm.** `builtin_nargmax` calls `av_nopt`. The form with three arguments is rewritten as `{f, cons}`. Then `nm_maximize_driver` minimizes the negated function with the global search of `NMinimize`, by default several runs of differential evolution, and refines the best point with BFGS or an augmented Lagrangian. `av_rule_values` extracts the values from the rules. A single variable outside a list gives the bare value.

**Data structures.** Nothing beyond the result `{value, rules}` of the driver.

**Complexity / limits.** The cost is that of `NMaximize`. Above machine precision the search runs in doubles and only the final refinement uses the working precision. The random numbers have a fixed seed. Messages carry the name `NArgMax`. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [FindArgMin](../../numerical-calculus/FindArgMin/), [FindMinValue](../../numerical-calculus/FindMinValue/), [FindArgMax](../../numerical-calculus/FindArgMax/), [FindMaxValue](../../numerical-calculus/FindMaxValue/), [NArgMin](../../numerical-calculus/NArgMin/), [NMinValue](../../numerical-calculus/NMinValue/), [NMaxValue](../../numerical-calculus/NMaxValue/), [FindMinimum](../../numerical-calculus/FindMinimum/)

- R. Storn, K. Price, Differential Evolution - a simple and efficient heuristic for global optimization over continuous spaces, J. Global Optim. 11 (1997) 341-359.
- Source: [`src/numerical_calculus/findmin_argvalue.c`](https://github.com/stblake/mathilda/blob/main/src/numerical_calculus/findmin_argvalue.c)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)
- Tests: [`tests/test_findmin_argvalue.c`](https://github.com/stblake/mathilda/blob/main/tests/test_findmin_argvalue.c)

## Notes & additional examples

### Options

| Option | Default | Meaning |
|---|---|---|
| `AccuracyGoal` | `Automatic` | Digits of absolute accuracy. `Automatic` is half the working precision. |
| `EvaluationMonitor` | `None` | An expression, given with `:>`, evaluated at the function evaluations of the final local search. |
| `MaxIterations` | `Automatic` | A positive integer, or `Automatic`. `Infinity` is the same as `Automatic`. |
| `Method` | `Automatic` | See below. |
| `PrecisionGoal` | `Automatic` | Digits of relative accuracy. `Automatic` is half the working precision. |
| `StepMonitor` | `None` | An expression, given with `:>`, evaluated at the steps of the final local search. |
| `WorkingPrecision` | `MachinePrecision` | The number of digits of the result. The global search itself uses machine numbers. |

Values of `Method`. Settings go in a list, such as `{"NelderMead", "RandomSeed" -> 5}`. All methods accept `"SearchPoints"`, `"RandomSeed"`, `"PostProcess"` (`False` skips the final local search) and `"PenaltyFunction"`.

| Method | Algorithm and use |
|---|---|
| `Automatic` | Several runs of differential evolution with a larger population. The best run is kept. |
| `"DifferentialEvolution"` | A population of points that mutate and recombine. Good for many local optima. Settings `"ScalingFactor"`, `"CrossProbability"`, `"Tolerance"`, `"InitialPoints"`. |
| `"NelderMead"` | A moving simplex, restarted from several points. Fast for few variables. Settings `"ReflectRatio"`, `"ExpandRatio"`, `"ContractRatio"`, `"ShrinkRatio"`, `"Tolerance"`, `"InitialPoints"`. |
| `"RandomSearch"` | Local searches from random starts. Can miss the optimum if there are many local ones. |
| `"SimulatedAnnealing"` | Random moves that are accepted less and less often when they make things worse. Settings `"PerturbationScale"`, `"LevelIterations"`, `"BoltzmannExponent"`. |
| `"DualAnnealing"` | Annealing with long jumps, combined with local searches. Settings `"InitialTemperature"`, `"VisitingParameter"`, `"AcceptanceParameter"`, `"RestartTemperatureRatio"`, `"LocalSearch"`. |
| `"BasinHopping"` | Random jumps from one local optimum to the next. Settings `"Temperature"`, `"StepSize"`, `"StepInterval"`, `"TargetAcceptanceRate"`, `"StepFactor"`, `"SuccessIterations"`. |
| `"SHGO"` | Samples the region and starts one local search for each promising area. Settings `"SamplingMethod"`, `"Iterations"`. |
| `"DIRECT"` | Divides the region into smaller and smaller boxes. Uses no random numbers. Settings `"LocallyBiased"`, `"Epsilon"`, `"MaxFunctionEvaluations"`, `"MaxIterations"`, `"VolumeTolerance"`, `"LengthTolerance"`, `"MinValue"`, `"MinValueTolerance"`. |

### Notes

- One variable gives a number. A list of variables gives a list.
- The search is a heuristic. It is reliable on small problems, but the result is not proved to be the global maximum. Use `ArgMax` for a proof.
- The result is the same in every run. Change `"RandomSeed"` to try other random points.
- An unbounded problem gives `NArgMax::ubnd`, and one without feasible points `NArgMax::nsol`. Both return `Indeterminate`.
- See also `NMaximize`, `NMaxValue`, `NArgMin`, `ArgMax`, `FindArgMax`.
