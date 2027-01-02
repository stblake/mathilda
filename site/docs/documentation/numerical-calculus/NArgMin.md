# NArgMin

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NArgMin[f, x]`**

gives a position x\* at which f is (numerically) globally minimised; NArgMin\[f, {x, y, ...}\] the list {x\*, y\*, ...}; NArgMin\[{f, cons}, vars\] or NArgMin\[f, cons, vars\] subject to constraints (x \\[Element\] Integers for an integer variable).  The position part of NMinimize\[...\], with the same options; a scalar for a single variable, Indeterminate (with ::nsol or ::ubnd) when there is no minimum.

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

The position of the global minimum

```mathematica
In[6]:= NArgMin[(x - 2)^2, x]
Out[6]= 2.0
```

A list of variables gives a list

```mathematica
In[7]:= NArgMin[(x - 2)^2, {x}]
Out[7]= {2.0}
```

The deeper of two wells

```mathematica
In[8]:= NArgMin[x^4 - 3 x^2 + x, x]
Out[8]= -1.30084
```

With a constraint

```mathematica
In[9]:= NArgMin[{x + y, x^2 + y^2 <= 1}, {x, y}]
Out[9]= {-0.707107, -0.707107}
```

The constraint can be a separate argument

```mathematica
In[10]:= NArgMin[x + y, x^2 + y^2 <= 1, {x, y}]
Out[10]= {-0.707107, -0.707107}
```

An integer variable

```mathematica
In[11]:= NArgMin[{(x - 3.4)^2, Element[x, Integers]}, x]
Out[11]= 3
```

Many local minima

```mathematica
In[12]:= NArgMin[x^2 + y^2 - Cos[18 x] - Cos[18 y], {x, y}, Method -> "NelderMead"] // Chop[#, 10^-6] &
Out[12]= {0, 0}
```

No feasible point: a message and Indeterminate

```mathematica
In[13]:= NArgMin[{x^2, x > 3 && x < 1}, x]
Out[13]= Indeterminate
```

Relation to NMinimize

```mathematica
In[14]:= NArgMin[x^4 - 3 x^2 + x, x] == (x /. Last[NMinimize[x^4 - 3 x^2 + x, x]])
Out[14]= True
```

## Implementation notes

**Algorithm.** `builtin_nargmin` calls `av_nopt`. The form with three arguments is rewritten as `{f, cons}`. Then `nm_minimize_driver` runs the global search of `NMinimize`, by default several runs of differential evolution, and refines the best point with BFGS or an augmented Lagrangian. `av_rule_values` extracts the values from the rules. A single variable outside a list gives the bare value.

**Data structures.** Nothing beyond the result `{value, rules}` of the driver.

**Complexity / limits.** The cost is that of `NMinimize`. Above machine precision the search runs in doubles and only the final refinement uses the working precision. The random numbers have a fixed seed. Messages carry the name `NArgMin`. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [FindArgMin](../../numerical-calculus/FindArgMin/), [FindMinValue](../../numerical-calculus/FindMinValue/), [FindArgMax](../../numerical-calculus/FindArgMax/), [FindMaxValue](../../numerical-calculus/FindMaxValue/), [NMinValue](../../numerical-calculus/NMinValue/), [NArgMax](../../numerical-calculus/NArgMax/), [NMaxValue](../../numerical-calculus/NMaxValue/), [FindMinimum](../../numerical-calculus/FindMinimum/)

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
- The search is a heuristic. It is reliable on small problems, but the result is not proved to be the global minimum. Use `ArgMin` for a proof.
- The result is the same in every run. Change `"RandomSeed"` to try other random points.
- An unbounded problem gives `NArgMin::ubnd`, and one without feasible points `NArgMin::nsol`. Both return `Indeterminate`.
- See also `NMinimize`, `NMinValue`, `NArgMax`, `ArgMin`, `FindArgMin`.
