# ArgMax

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArgMax[f, x] / ArgMax[{f, cons}, {x, y, ...}]`**

gives a point where f attains its global maximum (from Maximize).

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The point where the function is largest

```mathematica
In[1]:= ArgMax[-(x - 3)^2, x]
Out[1]= 3
```

A list of variables gives a list

```mathematica
In[2]:= ArgMax[{x y, x + 2 y == 8}, {x, y}]
Out[2]= {4, 2}
```

```mathematica
In[3]:= ArgMax[Sin[x], x]
Out[3]= 1/2 Pi
```

Over the integers

```mathematica
In[4]:= ArgMax[{5 x + 4 y, 6 x + 4 y <= 24 && x + 2 y <= 6 && x >= 0 && y >= 0}, {x, y}, Integers]
Out[4]= {4, 0}
```

Unbounded: there is no such point

```mathematica
In[5]:= ArgMax[x^2, x]
Out[5]= Indeterminate
```

Inexact input is solved numerically

```mathematica
In[6]:= ArgMax[3. x - x^2, x]
Out[6]= 1.5
```

The options of Maximize are accepted

```mathematica
In[7]:= ArgMax[x - x^4, x, TimeConstraint -> 5]
Out[7]= 1/2^(2/3)
```

Relation to Maximize

```mathematica
In[8]:= ArgMax[x - x^2, x] === (x /. Last[Maximize[x - x^2, x]])
Out[8]= True
```

The best rectangle with perimeter 20 is a square

```mathematica
In[9]:= ArgMax[{a b, 2 a + 2 b == 20}, {a, b}]
Out[9]= {5, 5}
```

## Implementation notes

**Algorithm.** `builtin_argmax` calls `mz_wrapper`, which evaluates `Maximize` with the same arguments, options included. From the result `{value, rules}` it applies the rules to the second argument, so a single variable gives a value and a list of variables gives a list. `Maximize` minimizes `-f` with exact methods: critical points, the Karush-Kuhn-Tucker equations, and proofs by `Reduce`. Inexact input is solved by `NMaximize`.

**Data structures.** Nothing beyond the result of `Maximize`.

**Complexity / limits.** The cost is that of `Maximize`. If `Maximize` stays unevaluated, so does `ArgMax`. An unbounded or infeasible problem gives `Indeterminate`, with a message from `Maximize`. The attribute is `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/calculus/minimize.c`](https://github.com/stblake/mathilda/blob/main/src/calculus/minimize.c)
- Specification: [`docs/spec/builtins/calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/calculus.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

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
