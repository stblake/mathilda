# PVectorQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PVectorQ[e]`**

Gives True if e is a persistent vector, and False otherwise.

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

True for a persistent vector

```mathematica
In[1]:= PVectorQ[PVector[{1, 2, 3}]]
Out[1]= True
```

A List with the same elements is not one

```mathematica
In[2]:= PVectorQ[{1, 2, 3}]
Out[2]= False
```

The empty vector counts

```mathematica
In[3]:= PVectorQ[PVector[]]
Out[3]= True
```

Converting with Normal gives a List again

```mathematica
In[4]:= PVectorQ[Normal[PVector[{1, 2}]]]
Out[4]= False
```

Operations on a vector return a vector

```mathematica
In[5]:= PVectorQ[Append[PVector[{1}], 2]]
Out[5]= True
```

The equivalent pattern test

```mathematica
In[6]:= MatchQ[PVector[{1}], _PVector]
Out[6]= True
```

## Implementation notes

**Algorithm.** `builtin_pvectorq` takes exactly one argument and returns `True` when it is an `EXPR_PVEC` atom, otherwise `False`. It only checks the expression type and never inspects the elements. With any other argument count the call stays unevaluated.

**Data structures.** None. The test reads the tag of the tagged-union `Expr`.

**Complexity / limits.** `O(1)`. A List with the same elements is `False`, and so is `Normal[v]`. The pattern `_PVector` gives the same answer through `MatchQ`. Registered in `pvec_init` with `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [PVector](../../data-structures/PVector/), [List](../../other-advanced/List/), [Length](../../structural-manipulation/Length/), [Dimensions](../../structural-manipulation/Dimensions/), [Append](../../data-structures/Append/), [AppendTo](../../structural-manipulation/AppendTo/), [Most](../../data-structures/Most/), [Prepend](../../data-structures/Prepend/)

- Source: [`src/pvec_ops.c`](https://github.com/stblake/mathilda/blob/main/src/pvec_ops.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_compile_pvec.c`](https://github.com/stblake/mathilda/blob/main/tests/test_compile_pvec.c)
- Tests: [`tests/test_ds_ops.c`](https://github.com/stblake/mathilda/blob/main/tests/test_ds_ops.c)
- Tests: [`tests/test_pvector.c`](https://github.com/stblake/mathilda/blob/main/tests/test_pvector.c)

## Notes & additional examples

### Notes

- Returns `True` only for a persistent vector (`PVector`). Lists, packed arrays and LinkedLists give `False`.
- It checks the expression type in `O(1)` and never looks at the elements. It is equivalent to `MatchQ[e, _PVector]`.
- Attributes: `Protected`. See also: `PVector`.
