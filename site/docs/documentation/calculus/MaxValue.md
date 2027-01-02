# MaxValue

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MaxValue[f, x] / MaxValue[{f, cons}, vars]`**

gives the global maximum value of f (from Maximize).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The largest value of the function

```mathematica
In[1]:= MaxValue[6 x - x^2, x]
Out[1]= 9
```

On the unit disk

```mathematica
In[2]:= MaxValue[{x + y, x^2 + y^2 <= 1}, {x, y}]
Out[2]= Sqrt[2]
```

Over the integers

```mathematica
In[3]:= MaxValue[{x + y, x^2 + y^2 <= 2}, {x, y}, Integers]
Out[3]= 2
```

```mathematica
In[4]:= MaxValue[Sin[x], x]
Out[4]= 1
```

Unbounded: a message and Infinity

```mathematica
In[5]:= MaxValue[x^2, x]
Out[5]= Infinity
```

No feasible point: -Infinity

```mathematica
In[6]:= MaxValue[{x, x^2 + 1 <= 0}, x]
Out[6]= -Infinity
```

Inexact input is solved numerically

```mathematica
In[7]:= MaxValue[3. x - x^2, x]
Out[7]= 2.25
```

Relation to Maximize

```mathematica
In[8]:= MaxValue[x - x^2, x] === First[Maximize[x - x^2, x]]
Out[8]= True
```

So x y <= 1 on this circle

```mathematica
In[9]:= MaxValue[{x y, x^2 + y^2 == 2}, {x, y}]
Out[9]= 1
```

## Implementation notes

**Algorithm.** `builtin_maxvalue` calls `mz_wrapper`, which evaluates `Maximize` with the same arguments, options included, and returns the first part of the result. `Maximize` minimizes `-f` with exact methods: critical points, the Karush-Kuhn-Tucker equations, and proofs by `Reduce`. Inexact input is solved by `NMaximize`.

**Data structures.** Nothing beyond the result of `Maximize`.

**Complexity / limits.** The cost is that of `Maximize`: the point is always computed too. If `Maximize` stays unevaluated, so does `MaxValue`. An unbounded problem gives `Infinity` and an infeasible one `-Infinity`, each with a message from `Maximize`. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/calculus/minimize.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/minimize.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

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
