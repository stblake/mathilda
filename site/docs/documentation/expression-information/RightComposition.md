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

## Examples (3)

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

## Implementation notes

**Attributes:** `Flat`, `OneIdentity`, `Protected`.

## References

**See also:** [Flat](../../expression-information/Flat/), [OneIdentity](../../expression-information/OneIdentity/), [Composition](../../expression-information/Composition/), [Identity](../../expression-information/Identity/), [Map](../../data-structures/Map/), [Nest](../../functional-programming/Nest/), [Fold](../../functional-programming/Fold/)

- Source: [`src/info.c`](https://github.com/stblake/mathilda/blob/main/src/info.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)
- Tests: [`tests/test_review2_builtins.c`](https://github.com/stblake/mathilda/blob/main/tests/test_review2_builtins.c)
