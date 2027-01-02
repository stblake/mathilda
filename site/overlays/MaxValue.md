### Worked examples

```mathematica
In[1]:= MaxValue[6 x - x^2, x]  (* The largest value of the function *)
In[2]:= MaxValue[{x + y, x^2 + y^2 <= 1}, {x, y}]  (* On the unit disk *)
In[3]:= MaxValue[{x + y, x^2 + y^2 <= 2}, {x, y}, Integers]  (* Over the integers *)
In[4]:= MaxValue[Sin[x], x]
In[5]:= MaxValue[x^2, x]  (* Unbounded: a message and Infinity *)
In[6]:= MaxValue[{x, x^2 + 1 <= 0}, x]  (* No feasible point: -Infinity *)
In[7]:= MaxValue[3. x - x^2, x]  (* Inexact input is solved numerically *)
In[8]:= MaxValue[x - x^2, x] === First[Maximize[x - x^2, x]]  (* Relation to Maximize *)
```

```mathematica
In[1]:= MaxValue[{x y, x^2 + y^2 == 2}, {x, y}]  (* So x y <= 1 on this circle *)
```

### Options

`Options[MaxValue]` is empty, but the options of `Maximize` are passed on to it:

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | Used only for inexact input, which `NMaximize` solves. |
| `TimeConstraint` | `30` | CPU seconds for the whole call, or `Infinity`. |
| `WorkingPrecision` | `MachinePrecision` | Used only for inexact input. |

### Notes

- The value is exact for exact input and proved to be the global maximum. Otherwise the input is returned unevaluated.
- See also `ArgMax`, `Maximize`, `MinValue`, `FindMaxValue`, `NMaxValue`.
