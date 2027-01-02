# ParametricFunction

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ParametricFunction[...]`**

is the result of ParametricNDSolveValue: pf\[v1, ...\] solves the equations at the parameter values v1, ....

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

```mathematica
In[1]:= pf = ParametricNDSolveValue[{y'[t] == -k y[t], y[0] == 1}, y[1], {t, 0, 1}, {k}];

In[2]:= Head[pf]
Out[2]= ParametricFunction
```

A number starts the solver: the value is 1/E^2

```mathematica
In[3]:= pf[2]
Out[3]= 0.135335
```

With a symbol the call stays as it is, since there is nothing to solve

```mathematica
In[4]:= Head[Head[pf[q]]]
Out[4]= ParametricFunction
```

The derivative with respect to k is -1/E^2

```mathematica
In[5]:= pf'[2]
Out[5]= -0.135335
```

The decay rate that halves the value in one time unit: Log[2]

```mathematica
In[6]:= FindRoot[pf[k] == 1/2, {k, 1}]
Out[6]= {k -> 0.693147}
```

## Implementation notes

**Algorithm.** `ParametricFunction` is a container with rules for two cases. Applied to as many numbers as it has parameters, it calls `solveAt`, which inserts the numbers in the stored problem and runs `NDSolveValue`. `Derivative` with a single 1 turns it into a sensitivity function, and `sensitivityAt` solves the equations together with their derivatives with respect to that parameter.

**Data structures.** The parts are the kind, the held equations, the held expression, the ranges, the parameter names, the parameter specifications, and the options.

**Complexity / limits.** One `NDSolveValue` for each call, without a cache. Arguments that are not numbers leave it unevaluated. The attributes are `HoldAll` and `Protected`.

**Attributes:** `Protected`.

## References

- Source: [`src/internal/NDSolveParametric.m`](https://github.com/stblake/mathilda/blob/main/src/internal/NDSolveParametric.m)
- Specification: [`docs/spec/builtins/numerical-calculus.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/numerical-calculus.md)

## Notes & additional examples

### Notes

- A `ParametricFunction` is made by `ParametricNDSolveValue` and `ParametricNDSolve`. It is not written by hand.
- It needs as many numbers as there are parameters. Every call solves the equation again.
- `Derivative` works for first derivatives when the function gives a number such as `y[1]`. Mixed and higher derivatives stay unevaluated.
- It has no options of its own. The options of the call that made it are stored inside.
- See also `ParametricNDSolveValue`, `ParametricNDSolve`, `InterpolatingFunction`.
