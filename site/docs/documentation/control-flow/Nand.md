# Nand

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Nand[e1, e2, ...]`**

is the logical NAND function, Not\[And\[e1, e2, ...\]\]: True if any ei is False, False if all are True. True arguments drop; Nand\[e\] is !e; Nand\[\] is False.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

False only when every argument is True

```mathematica
In[1]:= {Nand[True, True], Nand[True, False], Nand[False, False]}
Out[1]= {False, True, True}
```

The truth table, from True, True to False, False

```mathematica
In[2]:= BooleanTable[Nand[a, b], {a, b}]
Out[2]= {False, True, True, True}
```

A True argument does not matter and is dropped

```mathematica
In[3]:= Nand[a, True, b]
Out[3]= Nand[a, b]
```

One False settles the value

```mathematica
In[4]:= Nand[a, False, b]
Out[4]= True
```

One argument left over is negated

```mathematica
In[5]:= Nand[True, a]
Out[5]= !a
```

The arguments are sorted

```mathematica
In[6]:= Nand[b, a, c]
Out[6]= Nand[a, b, c]
```

```mathematica
In[7]:= Nand[2 > 1, x > 3] /. x -> 5
Out[7]= False
```

The definition

```mathematica
In[8]:= TautologyQ[Equivalent[Nand[p, q], !(p && q)]]
Out[8]= True
```

And built from Nand alone

```mathematica
In[9]:= TautologyQ[Equivalent[Nand[Nand[p, q], Nand[p, q]], p && q]]
Out[9]= True
```

The same as p implies q

```mathematica
In[10]:= BooleanMinimize[Nand[p, Nand[q, q]]]
Out[10]= !p || q
```

```mathematica
In[11]:= Nand[]
Out[11]= False

In[12]:= Attributes[Nand]
Out[12]= {Orderless, Protected}
```

## Implementation notes

**Algorithm.** `builtin_nand` scans its evaluated arguments once. The first `False` gives `True` at once. `True` arguments are dropped and the others kept. If none is kept, every argument was `True` and the result is `False`, which also covers `Nand[]`. If one is kept, the result is its negation `Not[e]`. If some were dropped and two or more remain, the call is rebuilt with those that remain. If nothing changed, `NULL` is returned and the call stays unevaluated.

The head is not `HoldAll`, so there is no short circuit: all arguments are evaluated before the scan. The decision functions of the same file (`TautologyQ`, `SatisfiableQ`, `BooleanMinimize`) do not call this handler. They know `Nand` as a connective and evaluate it with word operations in `bp_eval`.

**Data structures.** A temporary array of pointers to the kept arguments.

**Complexity / limits.** Linear in the number of arguments, after the sort that `Orderless` causes. Attributes: `Orderless`, `Protected`.

**Attributes:** `Orderless`, `Protected`.

## References

**See also:** [Nor](../../control-flow/Nor/), [Xnor](../../control-flow/Xnor/), [True](../../control-flow/True/), [False](../../control-flow/False/), [Orderless](../../expression-information/Orderless/), [Protected](../../expression-information/Protected/)

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_solutions_of_equations.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_solutions_of_equations.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `Nand[e1, e2, ...]` is `Not[And[e1, e2, ...]]`. Every Boolean function can be written with `Nand` alone.
- Unlike `And`, it evaluates all of its arguments before it looks at them, so `Nand[False, e]` still evaluates `e`.
- Equal symbolic arguments are not merged: `Nand[a, a]` stays. `BooleanMinimize` reduces it to `!a`.
- Attributes: `Orderless`, `Protected`. It is not associative, so nested calls are not flattened.
