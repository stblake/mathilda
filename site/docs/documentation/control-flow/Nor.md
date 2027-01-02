# Nor

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Nor[e1, e2, ...]`**

is the logical NOR function, Not\[Or\[e1, e2, ...\]\]: False if any ei is True, True if all are False. False arguments drop; Nor\[e\] is !e; Nor\[\] is True.

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (12)

True only when every argument is False

```mathematica
In[1]:= {Nor[False, False], Nor[True, False], Nor[True, True]}
Out[1]= {True, False, False}
```

The truth table, from True, True to False, False

```mathematica
In[2]:= BooleanTable[Nor[a, b], {a, b}]
Out[2]= {False, False, False, True}
```

A False argument does not matter and is dropped

```mathematica
In[3]:= Nor[a, False, b]
Out[3]= Nor[a, b]
```

One True settles the value

```mathematica
In[4]:= Nor[a, True, b]
Out[4]= False
```

One argument left over is negated

```mathematica
In[5]:= Nor[False, a]
Out[5]= !a
```

True when n lies in the allowed range

```mathematica
In[6]:= Nor[n < 0, n > 10] /. {{n -> 5}, {n -> 12}}
Out[6]= {True, False}
```

The numbers divisible neither by 2 nor by 3

```mathematica
In[7]:= Select[Range[20], Nor[Mod[#, 2] == 0, Mod[#, 3] == 0] &]
Out[7]= {1, 5, 7, 11, 13, 17, 19}
```

The law of De Morgan

```mathematica
In[8]:= TautologyQ[Equivalent[Nor[p, q], !p && !q]]
Out[8]= True
```

And built from Nor alone

```mathematica
In[9]:= TautologyQ[Equivalent[Nor[Nor[p, p], Nor[q, q]], p && q]]
Out[9]= True
```

```mathematica
In[10]:= BooleanMinimize[Nor[p, Nor[q, r]]]
Out[10]= !p && q || !p && r

In[11]:= Nor[]
Out[11]= True

In[12]:= Attributes[Nor]
Out[12]= {Orderless, Protected}
```

## Implementation notes

**Algorithm.** `builtin_nor` scans its evaluated arguments once. The first `True` gives `False` at once. `False` arguments are dropped and the others kept. If none is kept, every argument was `False` and the result is `True`, which also covers `Nor[]`. If one is kept, the result is its negation `Not[e]`. If some were dropped and two or more remain, the call is rebuilt with those that remain. If nothing changed, `NULL` is returned and the call stays unevaluated.

The head is not `HoldAll`, so there is no short circuit: all arguments are evaluated before the scan. The truth-table functions of the same file do not call this handler; `bp_eval` treats `Nor` as a connective and computes it for 64 assignments at once.

**Data structures.** A temporary array of pointers to the kept arguments.

**Complexity / limits.** Linear in the number of arguments, after the sort that `Orderless` causes. Attributes: `Orderless`, `Protected`.

**Attributes:** `Orderless`, `Protected`.

## References

**See also:** [Nand](../../control-flow/Nand/), [Xnor](../../control-flow/Xnor/), [True](../../control-flow/True/), [False](../../control-flow/False/), [Orderless](../../expression-information/Orderless/), [Protected](../../expression-information/Protected/)

- Source: [`src/logic.c`](https://github.com/stblake/mathilda/blob/main/src/logic.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_solutions_of_equations.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_solutions_of_equations.c)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

- `Nor[e1, e2, ...]` is `Not[Or[e1, e2, ...]]`. Every Boolean function can be written with `Nor` alone.
- Unlike `Or`, it evaluates all of its arguments before it looks at them, so `Nor[True, e]` still evaluates `e`.
- Equal symbolic arguments are not merged: `Nor[a, a]` stays. `BooleanMinimize` reduces it to `!a`.
- Attributes: `Orderless`, `Protected`. It is not associative, so nested calls are not flattened.
