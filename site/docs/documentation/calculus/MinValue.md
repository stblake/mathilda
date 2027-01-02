# MinValue

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`MinValue[f, x] / MinValue[{f, cons}, vars]`**

gives the global minimum value of f: the first part of the Minimize answer (it stays unevaluated when Minimize does).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The smallest value of the function

```mathematica
In[1]:= MinValue[x^2 + 3 x, x]
Out[1]= -9/4
```

The squared distance from a point to a half-plane

```mathematica
In[2]:= MinValue[{(x - 5)^2 + (y - 5)^2, x + y <= 4}, {x, y}]
Out[2]= 18
```

Over the integers

```mathematica
In[3]:= MinValue[{x + y, x^2 + y^2 == 25}, {x, y}, Integers]
Out[3]= -7
```

```mathematica
In[4]:= MinValue[Abs[x - 1] + Abs[x - 4] + Abs[x - 6], x]
Out[4]= 5
```

Unbounded: a message and -Infinity

```mathematica
In[5]:= MinValue[x^3, x]
Out[5]= -Infinity
```

No feasible point: Infinity

```mathematica
In[6]:= MinValue[{x, x^2 + 1 <= 0}, x]
Out[6]= Infinity
```

Inexact input is solved numerically

```mathematica
In[7]:= MinValue[2.5 x^2 - 3 x, x]
Out[7]= -0.9
```

Relation to Minimize

```mathematica
In[8]:= MinValue[x^2 - x, x] === First[Minimize[x^2 - x, x]]
Out[8]= True
```

So x + 1/x >= 2 for positive x

```mathematica
In[9]:= MinValue[{x + 1/x, x > 0}, x]
Out[9]= 2
```

## Implementation notes

**Algorithm.** `builtin_minvalue` calls `mz_wrapper`, which evaluates `Minimize` with the same arguments, options included, and returns the first part of the result. `Minimize` works with exact methods: critical points, the Karush-Kuhn-Tucker equations, and proofs by `Reduce`. Inexact input is solved by `NMinimize`.

**Data structures.** Nothing beyond the result of `Minimize`.

**Complexity / limits.** The cost is that of `Minimize`: the point is always computed too. If `Minimize` stays unevaluated, so does `MinValue`. An unbounded problem gives `-Infinity` and an infeasible one `Infinity`, each with a message from `Minimize`. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/calculus/minimize.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/minimize.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_minimize.c`](https://github.com/stblake/mathilda/blob/main/tests/test_minimize.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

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
