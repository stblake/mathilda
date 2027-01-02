### Worked examples

```mathematica
In[1]:= ArgMin[x^2 - 6 x, x]  (* The point where the function is smallest *)
In[2]:= ArgMin[{x^2 + y^2, x + y == 1}, {x, y}]  (* The point of a line nearest to the origin *)
In[3]:= ArgMin[x^4 - 3 x^2 + x, x]  (* An exact algebraic number *)
In[4]:= N[ArgMin[x^4 - 3 x^2 + x, x]]
In[5]:= ArgMin[{x + y, x^2 + y^2 == 25}, {x, y}, Integers]  (* Over the integers *)
In[6]:= ArgMin[x^3, x]  (* Unbounded: there is no such point *)
In[7]:= ArgMin[2.5 x^2 - 3 x, x]  (* Inexact input is solved numerically *)
In[8]:= ArgMin[x^2 - x, x] === (x /. Last[Minimize[x^2 - x, x]])  (* Relation to Minimize *)
```

```mathematica
In[1]:= ArgMin[(m - 2)^2 + (m - 3)^2 + (m - 10)^2, m] == Mean[{2, 3, 10}]  (* The mean minimizes the sum of squares *)
```

### Options

`Options[ArgMin]` is empty, but the options of `Minimize` are passed on to it:

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | Used only for inexact input, which `NMinimize` solves. |
| `TimeConstraint` | `30` | CPU seconds for the whole call, or `Infinity`. |
| `WorkingPrecision` | `MachinePrecision` | Used only for inexact input. |

### Notes

- If several points reach the minimum, one of them is returned.
- The input stays unevaluated when `Minimize` cannot prove an answer.
- See also `MinValue`, `Minimize`, `ArgMax`, `FindArgMin`, `NArgMin`.
