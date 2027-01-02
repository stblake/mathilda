### Worked examples

```mathematica
In[1]:= Maximize[{x y, x + y == 10}, {x, y}]  (* The largest product for a given sum *)
In[2]:= Maximize[-x^4 + 2 x^2 + 1, x]  (* Two points tie, and one is reported *)
In[3]:= Maximize[Sin[x], x]  (* A periodic function *)
In[4]:= Maximize[Max[-x^2, -1], x]  (* A piecewise function *)
```

```mathematica
In[1]:= Maximize[{3 x + 2 y, x + y <= 4 && x + 3 y <= 6 && x >= 0 && y >= 0}, {x, y}]  (* A linear program *)
In[2]:= Maximize[{5 x + 4 y, 6 x + 4 y <= 24 && x + 2 y <= 6 && x >= 0 && y >= 0}, {x, y}, Integers]  (* An integer program *)
In[3]:= Maximize[{Sqrt[x] + Sqrt[1 - x], 0 <= x <= 1}, x]  (* A function with radicals *)
In[4]:= Maximize[{x y z, x + y + z == 3 && x >= 0 && y >= 0 && z >= 0}, {x, y, z}]  (* The inequality of the arithmetic and geometric means *)
```

```mathematica
In[1]:= Maximize[x^3 - x, x]  (* Unbounded above: a message and Infinity *)
In[2]:= Maximize[3. x - x^2, x]  (* Inexact numbers: the answer comes from NMaximize *)
In[3]:= Maximize[x - x^2, x, TimeConstraint -> 5]  (* Give up after 5 seconds *)
In[4]:= First[Maximize[x - x^2, x]] == -First[Minimize[x^2 - x, x]]  (* Relation to Minimize *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | Used only for inexact input, where it goes to `NMaximize`, with names such as `"NelderMead"` or `"DifferentialEvolution"`. Exact input ignores it. |
| `TimeConstraint` | `30` | CPU seconds for the whole call. When they are used up the input is returned. `Infinity` removes the limit. |
| `WorkingPrecision` | `MachinePrecision` | Used only for inexact input, where it goes to `NMaximize`. |

An exact problem is solved by minimizing the negative of the function. The table on the `Minimize` page lists the method for each kind of problem.

### Notes

- The result is `{fmax, {x -> x0, ...}}`. The argument forms and the domains are those of `Minimize`.
- An answer is given only when it is proved to be the global maximum. Otherwise the input is returned unevaluated.
- An unbounded problem gives `Infinity` with `Maximize::natt`. One without feasible points gives `-Infinity` with `Maximize::infeas`.
- See also `Minimize`, `MaxValue`, `ArgMax`, `NMaximize`, `FindMaximum`.
