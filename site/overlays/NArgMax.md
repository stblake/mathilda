### Worked examples

```mathematica
In[1]:= NArgMax[x Exp[-x], x]  (* The position of the global maximum *)
In[2]:= NArgMax[x Exp[-x], {x}]  (* A list of variables gives a list *)
In[3]:= NArgMax[{x y, x + 2 y == 8}, {x, y}]  (* With a constraint *)
In[4]:= NArgMax[x y, x + 2 y == 8, {x, y}]  (* The constraint can be a separate argument *)
In[5]:= NArgMax[{5 x + 4 y, 6 x + 4 y <= 24, x + 2 y <= 6, x >= 0, y >= 0, Element[{x, y}, Integers]}, {x, y}]  (* Integer variables *)
In[6]:= NArgMax[Exp[-(x - 2)^2] + 2 Exp[-4 (x + 1)^2], x, Method -> "SimulatedAnnealing"]  (* The higher of two peaks *)
In[7]:= NArgMax[x - x^4, x, WorkingPrecision -> 20]
In[8]:= NArgMax[x^2, x]  (* Unbounded: a message and Indeterminate *)
```

```mathematica
In[1]:= NArgMax[x^5/(Exp[x] - 1), {x, 0, 20}]  (* An interval only tells where to start searching *)
```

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
