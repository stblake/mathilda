# RightComposition

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`RightComposition[f1, f2, f3, ...]`**

represents a composition on the right of the functions f1, f2, f3, ....

<details>
<summary>Notes</summary>

Applied to arguments it acts left to right, f1 first: RightComposition\[f, g, h\]\[x, y\]  -\>  h\[g\[f\[x, y\]\]\]. RightComposition can be entered as f1 /\* f2 /\* ...; it binds one step looser than @\*. It has the attributes Flat and OneIdentity and the same simplifications as Composition (Identity dropped, adjacent f / InverseFunction\[f\] pairs cancelled, RightComposition\[\] -\> Identity).

</details>

## Examples (12)

Every input below was run against the current Mathilda build and its output recorded.

### Basic examples (2)

```mathematica
In[1]:= (f /* g /* h)[x]
Out[1]= h[g[f[x]]]

In[2]:= (f @* g /* h)[x]
Out[2]= h[f[g[x]]]
```

### Worked examples (1)

```mathematica
In[3]:= RightComposition[f, g, h][x, y]
Out[3]= h[g[f[x, y]]]
```

### Applications (9)

The first function is applied first

```mathematica
In[4]:= RightComposition[f, g, h][x]
Out[4]= h[g[f[x]]]
```

Infix form; the first function gets all the arguments

```mathematica
In[5]:= (f /* g)[x, y]
Out[5]= g[f[x, y]]
```

Make a list, then add it up

```mathematica
In[6]:= (Range /* Total)[10]
Out[6]= 55
```

The number of digits

```mathematica
In[7]:= Map[ToString /* StringLength, {1, 22, 333}]
Out[7]= {1, 2, 3}
```

Identity is dropped

```mathematica
In[8]:= RightComposition[f, Identity, g]
Out[8]= RightComposition[f, g]
```

A function and its inverse cancel

```mathematica
In[9]:= RightComposition[f, InverseFunction[f]]
Out[9]= Identity
```

The opposite order to Composition

```mathematica
In[10]:= {(f @* g)[x], (f /* g)[x]}
Out[10]= {f[g[x]], g[f[x]]}
```

A chain of steps with a name

```mathematica
In[11]:= clean = Sort /* DeleteDuplicates /* Reverse; clean[{3, 1, 3, 2, 1}]
Out[11]= {3, 2, 1}
```

The inverses in reverse order

```mathematica
In[12]:= InverseFunction[RightComposition[Exp, Sin]]
Out[12]= RightComposition[ArcSin, Log]
```

## Implementation notes

**Algorithm.** `builtin_right_composition` shares the function `composition_simplify` with `Composition`:
`Identity` is removed, adjacent pairs of `f` and `InverseFunction[f]` cancel until none is left, no
arguments give `Identity`, and one argument gives the function itself.

The application is handled in `evaluate_step_core` in `src/eval.c`, in the same branch as for
`Composition`. The functions are taken from the front of the list instead of the back: the first one
receives all the arguments, and each following one receives the previous result.

**Attributes.** `Flat`, `OneIdentity` and `Protected`.

**Complexity / limits.** Linear in the number of functions. The operator `/*` binds less tightly than `@*`, so
`f @* g /* h` applies `f @* g` first and then `h`. A mixture of the two heads is not rewritten into one.

**Attributes:** `Flat`, `OneIdentity`, `Protected`.

## References

**See also:** [Flat](../../expression-information/Flat/), [OneIdentity](../../expression-information/OneIdentity/), [Protected](../../expression-information/Protected/), [Composition](../../expression-information/Composition/), [Identity](../../expression-information/Identity/), [Map](../../data-structures/Map/), [Nest](../../functional-programming/Nest/), [Fold](../../functional-programming/Fold/)

- Source: [`src/core.c`](https://github.com/stblake/mathilda/blob/main/src/core.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)

## Notes & additional examples

### Notes

`RightComposition[f1, ..., fn]`, or `f1 /* ... /* fn`, is the function that applies `f1` first and `fn` last.
It reads in the order of execution, like a pipeline. `Composition` is the same with the order
reversed. `RightComposition[]` is `Identity`.
