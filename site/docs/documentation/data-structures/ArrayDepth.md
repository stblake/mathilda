# ArrayDepth

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArrayDepth[expr]`**

gives the depth to which expr is a full array (0 for an atom).

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

A matrix has depth 2

```mathematica
In[1]:= ArrayDepth[{{1, 2}, {3, 4}}]
Out[1]= 2
```

A ragged list is an array only to depth 1

```mathematica
In[2]:= ArrayDepth[{{1, 2}, {3}}]
Out[2]= 1
```

An atom has depth 0

```mathematica
In[3]:= ArrayDepth[5]
Out[3]= 0
```

A rank-3 array

```mathematica
In[4]:= ArrayDepth[{{{1}, {2}}, {{3}, {4}}}]
Out[4]= 3
```

A SparseArray reports its rank

```mathematica
In[5]:= ArrayDepth[SparseArray[{1, 1, 1} -> 1, {2, 3, 4}]]
Out[5]= 3
```

Any head counts, not only List

```mathematica
In[6]:= ArrayDepth[f[f[1], f[2]]]
Out[6]= 2
```

A list of equal-shape SparseArrays counts through them

```mathematica
In[7]:= ArrayDepth[{SparseArray[{1, 2}], SparseArray[{3, 4}]}]
Out[7]= 2
```

## Implementation notes

**Algorithm.** `builtin_arraydepth` takes exactly one argument. A SparseArray answers its stored rank and an `NDArray` its `ndarray.rank`, both in `O(1)`. For any other expression it evaluates `Dimensions[expr]`, which gives the prefix shape of a possibly ragged nest under any head (not only `List`), and returns its length. An atom gives `0`. There is one correction afterwards: if the part reached by descending `depth` levels is itself a SparseArray or `NDArray`, the depth is raised to `rect_depth(e)`. `rect_depth` walks `prefix_shape` one level at a time, so a List of equal-shape SparseArrays counts through them.

**Data structures.** No storage. The `Dimensions` result is read and freed, and `prefix_shape` checks shapes level by level into a stack array of at most `SP_MAX_RANK` dimensions.

**Complexity / limits.** `O(size)` for a boxed nest (one `Dimensions` walk) and `O(1)` for buffers and SparseArrays. A ragged nest reports the deepest level at which all parts agree: `{{1, 2}, {3}}` has depth 1. The head registers with `Protected` only.

**Attributes:** `Protected`.

## References

- Source: [`src/sparse/sparse_builtins.c`](https://github.com/stblake/mathilda/blob/main/src/sparse/sparse_builtins.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)
- Tests: [`tests/test_audit_random_number_generation.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_random_number_generation.c)
- Tests: [`tests/test_number_atomicity.c`](https://github.com/stblake/mathilda/blob/main/tests/test_number_atomicity.c)
- Tests: [`tests/test_sparsearray.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sparsearray.c)

## Notes & additional examples

### Notes

- Gives the deepest level at which every part has the same length: `0` for an atom, and `1` for a ragged list such as `{{1, 2}, {3}}`.
- Works for any head, not only `List`. SparseArray and `NDArray` arguments report their rank in constant time.
- Attributes: `Protected`. See also: `ArrayQ`, `Dimensions`.
