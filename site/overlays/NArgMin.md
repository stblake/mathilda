### Worked examples

```mathematica
In[1]:= NArgMin[(x - 2)^2, x]  (* The position of the global minimum *)
In[2]:= NArgMin[(x - 2)^2, {x}]  (* A list of variables gives a list *)
In[3]:= NArgMin[x^4 - 3 x^2 + x, x]  (* The deeper of two wells *)
In[4]:= NArgMin[{x + y, x^2 + y^2 <= 1}, {x, y}]  (* With a constraint *)
In[5]:= NArgMin[x + y, x^2 + y^2 <= 1, {x, y}]  (* The constraint can be a separate argument *)
In[6]:= NArgMin[{(x - 3.4)^2, Element[x, Integers]}, x]  (* An integer variable *)
In[7]:= NArgMin[x^2 + y^2 - Cos[18 x] - Cos[18 y], {x, y}, Method -> "NelderMead"] // Chop[#, 10^-6] &  (* Many local minima *)
In[8]:= NArgMin[{x^2, x > 3 && x < 1}, x]  (* No feasible point: a message and Indeterminate *)
In[9]:= NArgMin[x^4 - 3 x^2 + x, x] == (x /. Last[NMinimize[x^4 - 3 x^2 + x, x]])  (* Relation to NMinimize *)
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
- The search is a heuristic. It is reliable on small problems, but the result is not proved to be the global minimum. Use `ArgMin` for a proof.
- The result is the same in every run. Change `"RandomSeed"` to try other random points.
- An unbounded problem gives `NArgMin::ubnd`, and one without feasible points `NArgMin::nsol`. Both return `Indeterminate`.
- See also `NMinimize`, `NMinValue`, `NArgMax`, `ArgMin`, `FindArgMin`.
