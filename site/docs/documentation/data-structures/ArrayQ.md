# ArrayQ

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArrayQ[expr]`**

gives True if expr is a full array (a list, or a SparseArray, with every element at the same depth).

**`ArrayQ[expr, patt]`**

requires the depth to match patt.

**`ArrayQ[expr, patt, test]`**

requires test to give True on every part at the level tested (Lists included): level n for an integer patt n, else the deepest level to which expr is rectangular.

## Examples (8)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (8)

A full rectangular array

```mathematica
In[1]:= ArrayQ[{{1, 2}, {3, 4}}]
Out[1]= True
```

A ragged list is not

```mathematica
In[2]:= ArrayQ[{{1, 2}, {3}}]
Out[2]= False
```

The second argument tests the depth

```mathematica
In[3]:= ArrayQ[{{1, 2}, {3, 4}}, 2]
Out[3]= True
```

The depth may be any pattern

```mathematica
In[4]:= ArrayQ[{{1, 2}, {3, 4}}, 1 | 2]
Out[4]= True
```

A third argument tests every element

```mathematica
In[5]:= ArrayQ[{{1, 2}, {3, 4}}, _, IntegerQ]
Out[5]= True
```

One element fails the test

```mathematica
In[6]:= ArrayQ[{{1, 2.5}, {3, 4}}, 2, IntegerQ]
Out[6]= False
```

At depth 1 the elements are the rows

```mathematica
In[7]:= ArrayQ[{{1, 2}, {3, 4}}, 1, VectorQ]
Out[7]= True
```

The empty list is an array; an atom is not; a SparseArray is

```mathematica
In[8]:= {ArrayQ[{}], ArrayQ[x], ArrayQ[SparseArray[{{1, 0}, {0, 1}}]]}
Out[8]= {True, False, True}
```

## Implementation notes

**Algorithm.** `builtin_arrayq` accepts one to three arguments. `ArrayQ[e]` and `ArrayQ[e, patt]` require a full rectangular array: every leaf at the same depth and no List below it. For a plain nested List, `core_nest_dims` (uncapped depth) gives the rank and whether the nest is full. Other structures (`NDArray`, SparseArray, LinkedList, or a nest containing them) go through `array_shape`, which recurses with the `SP_MAX_RANK` cap. With `patt`, the rank must also satisfy `MatchQ[rank, patt]` (`depth_matches`). `ArrayQ[e, patt, test]` treats the parts at the chosen level as leaves, Lists included. An integer `patt` `n` requires `prefix_shape(e, n)`, and then `level_parts_pass` applies `test` to every level-`n` part. Any other `patt` is matched against `rect_depth(e)`, the deepest rectangular level, and the parts there must pass. A SparseArray hands its parts to `test` as Lists. A LinkedList is read element by element from an `ll_copy` snapshot (`ll_elem_view`), never converted to a List.

**Data structures.** Shapes are compared in fixed stack arrays of `int64_t` dimensions. `test` is called through the evaluator once per part, with early exit on the first failure.

**Complexity / limits.** `O(size)` for the shape check plus one `test` call per level part. `ArrayQ[{}]` is `True` (rank 1). An atom is `False`. The result is always `True` or `False`.

**Attributes:** `Protected`.

## References

**See also:** [True](../../control-flow/True/), [False](../../control-flow/False/)

- Source: [`src/sparse/sparse_builtins.c`](https://github.com/stblake/mathilda/blob/main/src/sparse/sparse_builtins.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_audit_data_structures.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_data_structures.c)
- Tests: [`tests/test_linalg_conformance.c`](https://github.com/stblake/mathilda/blob/main/tests/test_linalg_conformance.c)
- Tests: [`tests/test_sparsearray.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sparsearray.c)

## Notes & additional examples

### Notes

- `ArrayQ[e]` is `True` for a full rectangular array: every leaf at the same depth with no List below it. `{}` is an array, and an atom is not.
- `ArrayQ[e, patt]` also requires the depth to match `patt`. `ArrayQ[e, patt, test]` additionally requires `test` to give `True` on every part at that depth.
- SparseArray, `NDArray` and LinkedList arguments are checked without converting them to Lists. Attributes: `Protected`.
