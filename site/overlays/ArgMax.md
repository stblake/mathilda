### Worked examples

```mathematica
In[1]:= ArgMax[-(x - 3)^2, x]  (* The point where the function is largest *)
In[2]:= ArgMax[{x y, x + 2 y == 8}, {x, y}]  (* A list of variables gives a list *)
In[3]:= ArgMax[Sin[x], x]
In[4]:= ArgMax[{5 x + 4 y, 6 x + 4 y <= 24 && x + 2 y <= 6 && x >= 0 && y >= 0}, {x, y}, Integers]  (* Over the integers *)
In[5]:= ArgMax[x^2, x]  (* Unbounded: there is no such point *)
In[6]:= ArgMax[3. x - x^2, x]  (* Inexact input is solved numerically *)
In[7]:= ArgMax[x - x^4, x, TimeConstraint -> 5]  (* The options of Maximize are accepted *)
In[8]:= ArgMax[x - x^2, x] === (x /. Last[Maximize[x - x^2, x]])  (* Relation to Maximize *)
```

```mathematica
In[1]:= ArgMax[{a b, 2 a + 2 b == 20}, {a, b}]  (* The best rectangle with perimeter 20 is a square *)
```

### Options

`Options[ArgMax]` is empty, but the options of `Maximize` are passed on to it:

| Option | Default | Meaning |
|---|---|---|
| `Method` | `Automatic` | Used only for inexact input, which `NMaximize` solves. |
| `TimeConstraint` | `30` | CPU seconds for the whole call, or `Infinity`. |
| `WorkingPrecision` | `MachinePrecision` | Used only for inexact input. |

### Notes

- If several points reach the maximum, one of them is returned.
- The input stays unevaluated when `Maximize` cannot prove an answer.
- See also `MaxValue`, `Maximize`, `ArgMin`, `FindArgMax`, `NArgMax`.
