# ArgMin

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArgMin[f, x] / ArgMin[{f, cons}, {x, y, ...}]`**

gives a point where f attains its global minimum: the value of x, or the list of values of {x, y, ...} (from Minimize).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The point where the function is smallest

```mathematica
In[1]:= ArgMin[x^2 - 6 x, x]
Out[1]= 3
```

The point of a line nearest to the origin

```mathematica
In[2]:= ArgMin[{x^2 + y^2, x + y == 1}, {x, y}]
Out[2]= {1/2, 1/2}
```

An exact algebraic number

```mathematica
In[3]:= ArgMin[x^4 - 3 x^2 + x, x]
Out[3]= Root[1 - 6 #1 + 4 #1^3 &, 1]
```

```mathematica
In[4]:= N[ArgMin[x^4 - 3 x^2 + x, x]]
Out[4]= -1.30084
```

Over the integers

```mathematica
In[5]:= ArgMin[{x + y, x^2 + y^2 == 25}, {x, y}, Integers]
Out[5]= {-4, -3}
```

Unbounded: there is no such point

```mathematica
In[6]:= ArgMin[x^3, x]
Out[6]= Indeterminate
```

Inexact input is solved numerically

```mathematica
In[7]:= ArgMin[2.5 x^2 - 3 x, x]
Out[7]= 0.6
```

Relation to Minimize

```mathematica
In[8]:= ArgMin[x^2 - x, x] === (x /. Last[Minimize[x^2 - x, x]])
Out[8]= True
```

The mean minimizes the sum of squares

```mathematica
In[9]:= ArgMin[(m - 2)^2 + (m - 3)^2 + (m - 10)^2, m] == Mean[{2, 3, 10}]
Out[9]= True
```

## Implementation notes

**Algorithm.** `builtin_argmin` calls `mz_wrapper`, which evaluates `Minimize` with the same arguments, options included. From the result `{value, rules}` it applies the rules to the second argument, so a single variable gives a value and a list of variables gives a list. `Minimize` works with exact methods: critical points, the Karush-Kuhn-Tucker equations, and proofs by `Reduce`. Inexact input is solved by `NMinimize`.

**Data structures.** Nothing beyond the result of `Minimize`.

**Complexity / limits.** The cost is that of `Minimize`. If `Minimize` stays unevaluated, so does `ArgMin`. An unbounded or infeasible problem gives `Indeterminate`, with a message from `Minimize`. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/calculus/minimize.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/minimize.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_minimize.c`](https://github.com/stblake/mathilda/blob/main/tests/test_minimize.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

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
