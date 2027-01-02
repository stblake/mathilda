# ComposeList

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ComposeList[{f1, f2, ...}, x]`**

generates a list of the form {x, f1\[x\], f2\[f1\[x\]\], ...}.

<details>
<summary>Notes</summary>

ComposeList applies its functions innermost-first and accumulates the intermediate results. The output list has one more element than the input list of functions. Function applications are evaluated in the normal way after construction: ComposeList\[{a, b, c}, x\]  -\>  {x, a\[x\], b\[a\[x\]\], c\[b\[a\[x\]\]\]}. ComposeList has the attribute Protected.

</details>

## Examples (11)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (3)

```mathematica
In[1]:= ComposeList[{a, b, c, d}, x]
Out[1]= {x, a[x], b[a[x]], c[b[a[x]]], d[c[b[a[x]]]]}

In[2]:= ComposeList[{f, g}[[{1, 2, 1, 1, 2}]], x]
Out[2]= {x, f[x], g[f[x]], f[g[f[x]]], f[f[g[f[x]]]], g[f[f[g[f[x]]]]]}

In[3]:= ComposeList[{1 - # &, 1/# &}[[{2, 2, 1, 2, 2, 1}]], x]
Out[3]= {x, 1/x, x, 1 - x, 1/(1 - x), 1 - x, x}
```

### Applications (8)

The argument and the result after each function

```mathematica
In[4]:= ComposeList[{f, g, h}, x]
Out[4]= {x, f[x], g[f[x]], h[g[f[x]]]}
```

Follow a calculation step by step

```mathematica
In[5]:= ComposeList[{# + 1 &, #^2 &, 2 # &}, 3]
Out[5]= {3, 4, 16, 32}
```

The last element applies all the functions

```mathematica
In[6]:= Last[ComposeList[{f, g}, x]]
Out[6]= g[f[x]]
```

Without functions only the argument is left

```mathematica
In[7]:= ComposeList[{}, x]
Out[7]= {x}
```

Repeated derivatives

```mathematica
In[8]:= ComposeList[Table[D[#, t] &, {3}], t^4]
Out[8]= {t^4, 4 t^3, 12 t^2, 24 t}
```

Intermediate forms of an expression

```mathematica
In[9]:= ComposeList[{Expand, Factor}, (x + 1)^2 - 1]
Out[9]= {-1 + (1 + x)^2, 2 x + x^2, x (2 + x)}
```

Partial sums of the series for E

```mathematica
In[10]:= ComposeList[Table[With[{k = k}, # + 1/k! &], {k, 0, 4}], 0]
Out[10]= {0, 1, 2, 5/2, 8/3, 65/24}
```

The same function each time

```mathematica
In[11]:= ComposeList[{f, f, f}, x] === NestList[f, x, 3]
Out[11]= True
```

## Implementation notes

**Algorithm.** `builtin_compose_list` starts the result with `x`. For each function `fi` it builds the call
`fi[previous]`, evaluates it at once and appends the value. Because each step starts from the
evaluated previous result, every function is called exactly once and the nesting depth does not
grow with the number of functions.

If a step produces an `Abort[]` or an uncaught `Throw`, the partial results are released and the signal
is passed on.

**Data structures.** An array with `n + 1` elements. The functions can also be given as a `LinkedList`; the
result is then a `LinkedList`.

**Complexity / limits.** `n` evaluations. The call stays unevaluated if it does not have two arguments or if the
first is not a list. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_audit_expression_information.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_expression_information.c)
- Tests: [`tests/test_linkedlist_sets.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linkedlist_sets.c)

## Notes & additional examples

### Notes

`ComposeList[{f1, ..., fn}, x]` gives `{x, f1[x], f2[f1[x]], ...}`, a list with one element more than the list
of functions. Use `NestList` to repeat one function, and `FoldList` when each step also takes an
element of a list. `ComposeList` is the same as `FoldList` with the function applied to the previous
result.
