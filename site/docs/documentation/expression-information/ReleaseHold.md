# ReleaseHold

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ReleaseHold[expr]`**

removes Hold, HoldForm, HoldPattern, and HoldComplete in expr.

<details>
<summary>Notes</summary>

ReleaseHold removes only one layer of Hold etc.; it does not remove inner occurrences in nested Hold etc. functions.

</details>

## Examples (16)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (8)

```mathematica
In[1]:= Hold[1+1]
Out[1]= Hold[1 + 1]

In[2]:= ReleaseHold[Hold[1+1]]
Out[2]= 2

In[3]:= ReleaseHold /@ {Hold[1+2], HoldForm[2+3], HoldComplete[3+4]}
Out[3]= {3, 5, 7}

In[4]:= ReleaseHold[f[Hold[1+2]]]
Out[4]= f[3]

In[5]:= ReleaseHold[f[Hold[1+g[Hold[2+3]]]]]
Out[5]= f[1 + g[Hold[2 + 3]]]

In[6]:= ReleaseHold[Hold[Hold[1+1]]]
Out[6]= Hold[1 + 1]

In[7]:= ReleaseHold[Hold[Sin[Pi/6]]]
Out[7]= 1/2

In[8]:= ReleaseHold[{f[Hold[1+2]], g[HoldForm[3+4]]}]
Out[8]= {f[3], g[7]}
```

### Applications (8)

Remove the wrapper and evaluate

```mathematica
In[9]:= ReleaseHold[Hold[1 + 1]]
Out[9]= 2
```

The hold wrappers

```mathematica
In[10]:= ReleaseHold /@ {Hold[1 + 2], HoldForm[2 + 3], HoldComplete[3 + 4]}
Out[10]= {3, 5, 7}
```

Wrappers inside an expression are removed too

```mathematica
In[11]:= ReleaseHold[f[Hold[1 + 2], 5]]
Out[11]= f[3, 5]
```

Only the outer layer

```mathematica
In[12]:= ReleaseHold[Hold[Hold[1 + 1]]]
Out[12]= Hold[1 + 1]
```

Several held arguments are spliced in

```mathematica
In[13]:= ReleaseHold[g[Hold[1 + 1, 2 + 2]]]
Out[13]= g[2, 4]
```

Change a held expression, then evaluate it

```mathematica
In[14]:= ReleaseHold[Hold[x + x] /. x -> 3]
Out[14]= 6
```

A held head

```mathematica
In[15]:= ReleaseHold[Hold[Plus][1, 2]]
Out[15]= 3
```

Nothing to remove

```mathematica
In[16]:= ReleaseHold[42]
Out[16]= 42
```

## Implementation notes

**Algorithm.** `builtin_releasehold` calls `release_hold_recursive` on its argument. At each node:

- if the head is `Hold`, `HoldForm`, `HoldPattern` or `HoldComplete` (`is_hold_head`), the node is
  replaced by its argument, or by `Sequence[...]` if it does not have exactly one, and the
  contents are not searched;
- otherwise the head and all arguments are processed in the same way, and the node is rebuilt
  only if one of them changed.

The evaluator then evaluates the returned expression, which is where the released code runs.

**Data structures.** Plain recursion over the expression tree. Unchanged parts are shared by
reference count.

**Complexity / limits.** The walk visits every node outside the wrappers, and compares rebuilt
parts with the originals. A call without exactly one argument stays unevaluated. Attribute:
`Protected`.

- `Protected`.
- `ReleaseHold` removes only one layer of `Hold` etc.; it does not remove inner occurrences in nested `Hold` etc. functions.
- `ReleaseHold` traverses into subexpressions of `expr`, heads included, and strips any hold wrapper it finds, but does not recurse into the contents of the stripped wrapper: `ReleaseHold[Hold[f][x]]` is `f[x]` and `ReleaseHold[Hold[Hold[f]][x]]` is `Hold[f][x]`, as in the reference (v0.6014).
- When `expr` does not contain any hold wrappers, `ReleaseHold` acts as identity.
- `ReleaseHold` removes all standard unevaluated containers: `Hold`, `HoldForm`, `HoldComplete`, and `HoldPattern`.

**Attributes:** `Protected`.

## References

**See also:** [Hold](../../expression-information/Hold/), [HoldForm](../../expression-information/HoldForm/), [HoldPattern](../../pattern-matching/HoldPattern/), [HoldComplete](../../expression-information/HoldComplete/), [Protected](../../expression-information/Protected/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_abort.c`](https://github.com/stblake/mathilda/blob/main/tests/test_abort.c)
- Tests: [`tests/test_audit_scoping_constructs.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_scoping_constructs.c)
- Tests: [`tests/test_eval_timestamps.c`](https://github.com/stblake/mathilda/blob/main/tests/test_eval_timestamps.c)
- Tests: [`tests/test_extreme_definite_corpus.c`](https://github.com/stblake/mathilda/blob/main/tests/test_extreme_definite_corpus.c)

## Notes & additional examples

### Notes

`ReleaseHold[expr]` removes the wrappers `Hold`, `HoldForm`, `HoldComplete` and `HoldPattern` from
`expr`, at any depth, and the result is evaluated. What was inside a removed wrapper is not
searched again, so nested wrappers lose one layer per call. `Unevaluated` is not removed.
