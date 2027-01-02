# C

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`C[i]`**

<details>
<summary>Notes</summary>

the default form for the i-th constant or parameter generated in a result by DSolve, Solve, Reduce and related functions (GeneratedParameters -\> C).

</details>

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

Constants of integration

```mathematica
In[1]:= DSolve[y''[x] + y[x] == 0, y[x], x]
Out[1]= {{y[x] -> C[1] Cos[x] + C[2] Sin[x]}}
```

Give a constant a value by replacement

```mathematica
In[2]:= DSolve[y'[x] == y[x], y[x], x] /. C[1] -> 3
Out[2]= {{y[x] -> 3 E^x}}
```

For a partial differential equation C[1] stands for an arbitrary function

```mathematica
In[3]:= DSolve[D[u[x, y], x] + D[u[x, y], y] == 0, u[x, y], {x, y}]
Out[3]= {{u[x, y] -> C[1][-x + y]}}
```

An integer parameter numbers the solutions

```mathematica
In[4]:= Solve[E^x == 2, x]
Out[4]= {{x -> ConditionalExpression[(2*I) Pi C[1] + Log[2], Element[C[1], Integers]]}}
```

```mathematica
In[5]:= Reduce[3 x + 5 y == 1, {x, y}, Integers]
Out[5]= Element[C[1], Integers] && x == 2 + 5 C[1] && y == -1 - 3 C[1]
```

Another name for the constants

```mathematica
In[6]:= DSolve[y'[x] == y[x], y[x], x, GeneratedParameters -> k]
Out[6]= {{y[x] -> E^x k[1]}}
```

Collect the constants of a result

```mathematica
In[7]:= Cases[DSolve[y''[x] == 0, y[x], x], _C, Infinity]
Out[7]= {C[1], C[2]}
```

The index is not turned into a real number

```mathematica
In[8]:= N[a C[1] + Pi C[2]]
Out[8]= a C[1] + 3.14159 C[2]
```

## Implementation notes

**What it is.** `C` is a symbol without an evaluation rule. `core_init` in `src/core.c` gives it its usage text and the attributes `NHoldAll` and `Protected`. Because of `NHoldAll`, `N` leaves the index alone: `N[C[1]]` is `C[1]` and not `C[1.]`, so a later replacement of `C[1]` still works.

**Who uses it.** `DSolve` and `RSolve` use it for constants and arbitrary functions, `Solve` for the integer parameter of a periodic solution (`src/solve/solveinv.h`), and `Reduce` for integer parameters (`src/solve/reduce_int.c`). It is the default of the option `GeneratedParameters`. `Reduce` works with `C` throughout and renames the head at the end when the option asks for another one; `reduce_opts.c` holds the default.

**Printing.** `TeXForm` writes `C[1]` as the subscripted letter `c_1`; this is done in `src/print.c`.

**Attributes:** `NHoldAll`, `Protected`.

## References

**See also:** [DSolve](../../calculus/DSolve/), [Solve](../../solutions-of-equations/Solve/), [Reduce](../../solutions-of-equations/Reduce/), [Integers](../../expression-information/Integers/), [Rationals](../../expression-information/Rationals/), [N](../../arithmetic/N/), [ReadProtected](../../expression-information/ReadProtected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/solutions-of-equations.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/solutions-of-equations.md)
- Tests: [`tests/test_audit_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_calculus.c)
- Tests: [`tests/test_audit_numerical_calculus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_numerical_calculus.c)
- Tests: [`tests/test_audit_solutions_of_equations.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_solutions_of_equations.c)
- Tests: [`tests/test_dsolve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dsolve.c)

## Notes & additional examples

### Notes

- `C[1]`, `C[2]`, ... are the names given to constants and parameters that a result introduces. They have no value and mean something only inside the result they came from: the `C[1]` of two separate calls are unrelated, although they look the same.
- `C` is `Protected`, so it cannot be used as a variable of your own. Give a constant a value with a rule, `/. C[1] -> 3`, not with an assignment.
- Choose another head with `GeneratedParameters -> head` when the results of several calls are combined.
- See also `DSolve`, `RSolve`, `Solve`, `Reduce`, `GeneratedParameters`.
