### Worked examples

```mathematica
In[1]:= NMinValue[x^4 - 3 x^2 + x, x]  (* The value in the deeper of two wells *)
In[2]:= NMinValue[{x + y, x^2 + y^2 <= 1}, {x, y}]  (* With a constraint *)
In[3]:= NMinValue[x + y, x^2 + y^2 <= 1, {x, y}]  (* The constraint can be a separate argument *)
In[4]:= NMinValue[{(x - 3.4)^2, Element[x, Integers]}, x]  (* An integer variable *)
In[5]:= NMinValue[x^2 + y^2 - Cos[18 x] - Cos[18 y], {x, y}]  (* Hundreds of local minima *)
In[6]:= NMinValue[x^2 + y^2 - Cos[18 x] - Cos[18 y], {x, y}, Method -> {"DifferentialEvolution", "SearchPoints" -> 40, "RandomSeed" -> 3}]  (* A method with settings *)
In[7]:= NMinValue[x^4 - 3 x^2 + x, x, WorkingPrecision -> 30]
In[8]:= NMinValue[{x^2, x > 3 && x < 1}, x]  (* No feasible point: a message and Infinity *)
In[9]:= NMinValue[x^3, x]  (* Unbounded: a message and -Infinity *)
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

- The search is a heuristic. The result is not proved to be the global minimum. Use `MinValue` for a proof.
- An unbounded problem gives `NMinValue::ubnd` and `-Infinity`. One without feasible points gives `NMinValue::nsol` and `Infinity`.
- See also `NMinimize`, `NArgMin`, `NMaxValue`, `MinValue`, `FindMinValue`.
