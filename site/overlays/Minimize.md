### Worked examples

```mathematica
In[1]:= Minimize[x^2 - 4 x + 1, x]  (* The minimum value and a point where it is reached *)
In[2]:= Minimize[{x^2 + y^2, x + 2 y == 5}, {x, y}]  (* With a constraint *)
In[3]:= Minimize[{x^2 + y^2, (x - 2)^2 + (y - 3)^2 <= 1}, {x, y}]  (* Nearest point of a disk to the origin, in exact form *)
In[4]:= Minimize[{x + y, x^2 + y^2 == 25}, {x, y}, Integers]  (* Over the integers *)
```

```mathematica
In[1]:= N[Minimize[x^4 - 3 x^2 + x, x]]  (* The global minimum of a curve with two wells *)
In[2]:= Minimize[Abs[x - 1] + Abs[x - 4] + Abs[x - 6], x]  (* A sum of distances is smallest at the median *)
In[3]:= Minimize[{(x^2 + 1)/(x + 2), x >= 0}, x]  (* A rational function *)
In[4]:= Minimize[Exp[x] + Exp[-x], x]  (* A transcendental function of one variable *)
```

```mathematica
In[1]:= Minimize[x^3, x]  (* Unbounded below: a message and -Infinity *)
In[2]:= Minimize[{x, x^2 + 1 <= 0}, x]  (* No point satisfies the constraint *)
In[3]:= Minimize[{x, x > 0}, x]  (* The lower bound 0 is not reached: the input is returned *)
```

```mathematica
In[1]:= Minimize[2.5 x^2 - 3 x, x]  (* Inexact numbers: the answer comes from NMinimize *)
In[2]:= Minimize[x^2 + y^2 + x y - 3 x, {x, y}, TimeConstraint -> 5]  (* Give up after 5 seconds *)
In[3]:= x^2 + y^2 /. Last[Minimize[{x^2 + y^2, x + 2 y == 5}, {x, y}]]  (* Put the point back into the function *)
```

### Options

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | Used only for inexact input, where it goes to `NMinimize`: `"NelderMead"`, `"DifferentialEvolution"`, `"SimulatedAnnealing"`, `"RandomSearch"` and so on. Exact input ignores it: the method follows from the form of the problem. |
| `TimeConstraint` | `30` | CPU seconds for the whole call. When they are used up the input is returned. `Infinity` removes the limit. |
| `WorkingPrecision` | `MachinePrecision` | Used only for inexact input, where it goes to `NMinimize`. |

How an exact problem is solved:

| Problem | Method |
|---|---|
| Polynomial in one variable | The sign of the leading term, and the real roots of the derivative. |
| `Abs`, `Max`, `Min`, `Piecewise` in one variable | Each piece is solved on its own interval. |
| Sine, cosine, exponential and similar, one variable | The real zeros of the derivative, and the limits at infinity. |
| Sum of parts with no common variable | Each part on its own. |
| Polynomial in several variables | The points where the gradient vanishes, and a proof with `Reduce` that the least value found is a lower bound. |
| Polynomial constraints | The Karush-Kuhn-Tucker equations for every choice of active inequalities, at most 6 of them. |
| Radicals or a quotient | New variables turn the problem into a polynomial one. |
| `Integers` | `Solve` over the integers, or a search of a bounded box. |

### Notes

- The result is `{fmin, {x -> x0, ...}}`. Constraints can be joined with `&&` or listed after the function.
- An answer is given only when it is proved to be the global minimum. Otherwise the input is returned unevaluated.
- If several points reach the minimum, one of them is returned.
- An unbounded problem gives `-Infinity` with `Minimize::natt`. One without feasible points gives `Infinity` with `Minimize::infeas`. In both cases the variables are `Indeterminate`.
- The domain is `Reals` (default) or `Integers`. A mixture of integer and real variables is not supported. Neither are symbolic parameters.
- See also `Maximize`, `MinValue`, `ArgMin`, `NMinimize`, `FindMinimum`, `Reduce`.
