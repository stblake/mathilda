# CompoundExpression

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

expr1; expr2; ... evaluates its arguments in sequence, returning the last result.

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (11)

The value is that of the last expression

```mathematica
In[1]:= a = 2; b = 3; a + b
Out[1]= 5
```

The steps run from left to right, and the assignment stays in force

```mathematica
In[2]:= {t = 1; t + 1, t}
Out[2]= {2, 1}
```

A trailing semicolon adds Null as the last element

```mathematica
In[3]:= FullForm[Hold[a; b;]]
Out[3]= Hold[CompoundExpression[a, b, Null]]
```

That is why such an input has no value to show, although it ran

```mathematica
In[4]:= {x = 7;, x}
Out[4]= {Null, 7}
```

Return stops the sequence

```mathematica
In[5]:= h[n_] := (If[n < 0, Return["negative"]]; "the rest ran"); {h[-1], h[1]}
Out[5]= {"negative", "the rest ran"}
```

Throw leaves it too: the last step never runs

```mathematica
In[6]:= Catch[log = {}; AppendTo[log, 1]; Throw[log]; AppendTo[log, 2]]
Out[6]= {1}
```

Goto continues after the matching Label of the same sequence

```mathematica
In[7]:= k = 0; Label[top]; k++; If[k < 4, Goto[top]]; k
Out[7]= 4
```

The semicolon binds more loosely than an assignment

```mathematica
In[8]:= f[x_] := x + 1; x^2; f[10]
Out[8]= 11
```

So a body of several steps needs parentheses

```mathematica
In[9]:= g[x_] := (y = 2 x; y + 1); g[5]
Out[9]= 11
```

```mathematica
In[10]:= CompoundExpression[]

In[11]:= Attributes[CompoundExpression]
Out[11]= {HoldAll, Protected}
```

## Implementation notes

**Algorithm.** `builtin_compoundexpression` receives its arguments held and calls `evaluate` on each in order. It frees the previous value before it computes the next, so only the last one survives. An empty `CompoundExpression[]` gives `Null`.

After each step the head of the value is inspected. `Return`, `Break`, `Continue`, `Throw`, `Abort` and an accepted `Quit` are control-flow sentinels: the loop stops and returns the sentinel unchanged, for the enclosing function, loop or `Catch` to consume. For `Goto[tag]` the function scans its own held arguments for a literal `Label[tag]`, compared with `expr_eq`, and continues with the statement after it. The jump may go forwards or backwards. If there is no such label the `Goto` is returned, and an enclosing `CompoundExpression` repeats the search.

**Data structures.** None beyond one pointer to the current value. The labels are read from the held argument list, so a `Label` produced by evaluation is not found.

**Complexity / limits.** O(n) dispatch over n statements, plus one scan of the list for each `Goto`. Attributes: `HoldAll`, `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/assignment-and-rules.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/assignment-and-rules.md)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)
- Tests: [`tests/test_boxes.c`](https://github.com/stblake/mathilda/blob/main/tests/test_boxes.c)
- Tests: [`tests/test_intrat.c`](https://github.com/stblake/mathilda/blob/main/tests/test_intrat.c)
- Tests: [`tests/test_linalg.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linalg.c)

## Notes & additional examples

### Notes

- `e1; e2; ...` evaluates each expression in turn and gives the value of the last one. The other values are discarded; only their side effects remain.
- `;` has the lowest precedence of the common operators. `f[x_] := a; b` is the definition `f[x_] := a` followed by `b`.
- `e;` is `CompoundExpression[e, Null]`. A `Null` result is not displayed in an interactive session.
- `Return`, `Break`, `Continue`, `Throw` and `Abort` end the sequence at once and are passed to the construct that handles them. `Goto[tag]` continues after the `Label[tag]` of this sequence, or of an enclosing one.
- Attributes: `HoldAll`, `Protected`.
