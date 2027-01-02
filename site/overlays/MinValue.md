### Worked examples

```mathematica
In[1]:= MinValue[x^2 + 3 x, x]  (* The smallest value of the function *)
In[2]:= MinValue[{(x - 5)^2 + (y - 5)^2, x + y <= 4}, {x, y}]  (* The squared distance from a point to a half-plane *)
In[3]:= MinValue[{x + y, x^2 + y^2 == 25}, {x, y}, Integers]  (* Over the integers *)
In[4]:= MinValue[Abs[x - 1] + Abs[x - 4] + Abs[x - 6], x]
In[5]:= MinValue[x^3, x]  (* Unbounded: a message and -Infinity *)
In[6]:= MinValue[{x, x^2 + 1 <= 0}, x]  (* No feasible point: Infinity *)
In[7]:= MinValue[2.5 x^2 - 3 x, x]  (* Inexact input is solved numerically *)
In[8]:= MinValue[x^2 - x, x] === First[Minimize[x^2 - x, x]]  (* Relation to Minimize *)
```

```mathematica
In[1]:= MinValue[{x + 1/x, x > 0}, x]  (* So x + 1/x >= 2 for positive x *)
```

### Options

`Options[MinValue]` is empty, but the options of `Minimize` are passed on to it:

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | Used only for inexact input, which `NMinimize` solves. |
| `TimeConstraint` | `30` | CPU seconds for the whole call, or `Infinity`. |
| `WorkingPrecision` | `MachinePrecision` | Used only for inexact input. |

### Notes

- The value is exact for exact input and proved to be the global minimum. Otherwise the input is returned unevaluated.
- See also `ArgMin`, `Minimize`, `MaxValue`, `FindMinValue`, `NMinValue`.
