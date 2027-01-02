# Activate

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Activate[expr]`**

reactivates every Inactive\[h\] in expr (replacing Inactive\[h\] by h) and re-evaluates, so an inactive integral Inactive\[Integrate\]\[g,x\] becomes Integrate\[g,x\] and evaluates.

## Examples (10)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (1)

```mathematica
In[1]:= Activate[Inactive[Integrate][2 y, y]]
Out[1]= y^2
```

### Applications (9)

An inactive head does nothing

```mathematica
In[2]:= Inactive[Plus][2, 3]
Out[2]= Inactive[Plus][2, 3]
```

Activate makes it a sum again, which evaluates

```mathematica
In[3]:= Activate[Inactive[Plus][2, 3]]
Out[3]= 5
```

Compute a formally written integral

```mathematica
In[4]:= Activate[Inactive[Integrate][x^2, x]]
Out[4]= 1/3 x^3
```

All inactive heads are replaced, at every level

```mathematica
In[5]:= Activate[Inactive[Plus][2, Inactive[Times][3, 4]]]
Out[5]= 14
```

Inside a larger expression

```mathematica
In[6]:= Activate[Inactive[Plus][1, 2]^2 + y]
Out[6]= 9 + y
```

Work with derivatives as formal objects

```mathematica
In[7]:= step = Inactive[D][Sin[x] x^2, x] /. Inactive[D][u_ v_, x] -> u Inactive[D][v, x] + v Inactive[D][u, x]
Out[7]= Sin[x] Inactive[D][x^2, x] + x^2 Inactive[D][Sin[x], x]
```

Then carry them out

```mathematica
In[8]:= Activate[step]
Out[8]= x^2 Cos[x] + 2 x Sin[x]
```

The head is replaced under Hold too, but the sum is not evaluated

```mathematica
In[9]:= Activate[Hold[Inactive[Plus][1, 2]]]
Out[9]= Hold[1 + 2]
```

Nothing to do

```mathematica
In[10]:= Activate[x + y]
Out[10]= x + y
```

## Implementation notes

**Algorithm.** `builtin_activate` accepts exactly one argument and calls `activate_recursive`,
which copies the expression tree. A node of the form `Inactive[h]` with one argument is replaced
by the activated copy of `h`; every other function node is rebuilt from its activated head and
arguments. Since a call such as `Inactive[Integrate][f, x]` has the node `Inactive[Integrate]` as
its head, the walk handles calls without a special case. The evaluator then evaluates the
returned expression, and the functions run.

**Data structures.** Plain recursion over the expression tree. Atoms are shared by reference
count.

**Complexity / limits.** One visit per node, plus the cost of evaluating the activated functions. A
call with another number of arguments stays unevaluated. Attribute: `Protected`.

- `Protected`.
- Reverses `Inactive`: `Activate[Inactive[Integrate][g, x]]` becomes `Integrate[g, x]` and evaluates.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/), [Inactive](../../expression-information/Inactive/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_dsolve.c`](https://github.com/stblake/mathilda/blob/main/tests/test_dsolve.c)
- Tests: [`tests/test_inactive.c`](https://github.com/stblake/mathilda/blob/main/tests/test_inactive.c)
- Tests: [`tests/test_meijergreduce.c`](https://github.com/stblake/mathilda/blob/main/tests/test_meijergreduce.c)

## Notes & additional examples

### Notes

`Activate[expr]` replaces every head `Inactive[h]` in `expr` by `h` and evaluates the result. Use
`Inactive` to write integrals, sums and derivatives that should be transformed by rules before
they are computed, and `Activate` for the last step.

There is no second argument: all inactive heads are activated together.
