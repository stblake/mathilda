# NMaxValue

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`NMaxValue[f, x]`**

gives the (numerical) global maximum value of f over x; NMaxValue\[f, {x, y, ...}\], NMaxValue\[{f, cons}, vars\] or NMaxValue\[f, cons, vars\] over several variables or subject to constraints.  The value part of NMaximize\[...\], with the same options; -Infinity when the constraints cannot be met (::nsol), Infinity when f is unbounded above (::ubnd).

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

The global maximum value: 1/E

```mathematica
In[6]:= NMaxValue[x Exp[-x], x]
Out[6]= 0.367879
```

With a constraint

```mathematica
In[7]:= NMaxValue[{x + y, x^2 + y^2 <= 1}, {x, y}]
Out[7]= 1.41421
```

The constraint can be a separate argument

```mathematica
In[8]:= NMaxValue[x + y, x^2 + y^2 <= 1, {x, y}]
Out[8]= 1.41421
```

A linear program

```mathematica
In[9]:= NMaxValue[{3 x + 2 y, x + y <= 4, x + 3 y <= 6, x >= 0, y >= 0}, {x, y}]
Out[9]= 12.0
```

An interval tells where to start searching

```mathematica
In[10]:= NMaxValue[Sin[x] + Sin[3 x], {x, 0, 6}]
Out[10]= 1.5396
```

```mathematica
In[11]:= NMaxValue[x - x^4, x, WorkingPrecision -> 20]
Out[11]= 0.47247039371057743679
```

A method without random numbers

```mathematica
In[12]:= NMaxValue[Sin[x] + Sin[3 x], {x, 0, 6}, Method -> "DIRECT"]
Out[12]= 1.5396
```

Unbounded: a message and Infinity

```mathematica
In[13]:= NMaxValue[x^2, x]
Out[13]= Infinity
```

Relation to NMaximize

```mathematica
In[14]:= NMaxValue[x Exp[-x], x] == First[NMaximize[x Exp[-x], x]]
Out[14]= True
```

## Implementation notes

**Algorithm.** `builtin_nmaxvalue` calls `av_nopt`. The form with three arguments is rewritten as `{f, cons}`. Then `nm_maximize_driver` minimizes the negated function with the global search of `NMinimize`, by default several runs of differential evolution, and refines the best point with BFGS or an augmented Lagrangian. `av_extract` returns the first part of the result.

**Data structures.** Nothing beyond the result `{value, rules}` of the driver.

**Complexity / limits.** The cost is that of `NMaximize`. Above machine precision the search runs in doubles and only the final refinement uses the working precision. The random numbers have a fixed seed. Messages carry the name `NMaxValue`. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [FindArgMin](../../numerical-calculus/FindArgMin/), [FindMinValue](../../numerical-calculus/FindMinValue/), [FindArgMax](../../numerical-calculus/FindArgMax/), [FindMaxValue](../../numerical-calculus/FindMaxValue/), [NArgMin](../../numerical-calculus/NArgMin/), [NMinValue](../../numerical-calculus/NMinValue/), [NArgMax](../../numerical-calculus/NArgMax/), [FindMinimum](../../numerical-calculus/FindMinimum/)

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

- The search is a heuristic. The result is not proved to be the global maximum. Use `MaxValue` for a proof.
- An unbounded problem gives `NMaxValue::ubnd` and `Infinity`. One without feasible points gives `NMaxValue::nsol` and `-Infinity`.
- See also `NMaximize`, `NArgMax`, `NMinValue`, `MaxValue`, `FindMaxValue`.
