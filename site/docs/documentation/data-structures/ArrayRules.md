# ArrayRules

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`ArrayRules[s]`**

gives the rules {pos1 -\> v1, ..., {\_, \_, ...} -\> val} specifying the sparse array s (or the array a list represents).

**`ArrayRules[s, val]`**

gives the rules with val as the default element.

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The nonzero positions, then the default

```mathematica
In[1]:= ArrayRules[{0, 3, 0, 5}]
Out[1]= {{2} -> 3, {4} -> 5, {_} -> 0}
```

A matrix: positions are {row, column}

```mathematica
In[2]:= ArrayRules[{{1, 0}, {0, 2}}]
Out[2]= {{1, 1} -> 1, {2, 2} -> 2, {_, _} -> 0}
```

The explicit rules of a SparseArray

```mathematica
In[3]:= ArrayRules[SparseArray[{{1, 1} -> a, {2, 3} -> b}, {2, 3}]]
Out[3]= {{1, 1} -> a, {2, 3} -> b, {_, _} -> 0}
```

A second argument sets the default value

```mathematica
In[4]:= ArrayRules[{1, 1, 2, 1}, 1]
Out[4]= {{3} -> 2, {_} -> 1}
```

A nonzero background appears in the last rule

```mathematica
In[5]:= ArrayRules[SparseArray[{1 -> 5}, 3, 7]]
Out[5]= {{1} -> 5, {_} -> 7}
```

An all-zero array has only the default rule

```mathematica
In[6]:= ArrayRules[{{0, 0}, {0, 0}}]
Out[6]= {{_, _} -> 0}
```

Rebuilding with SparseArray gives the array back

```mathematica
In[7]:= Normal[SparseArray[ArrayRules[{0, 3, 0, 5}]]]
Out[7]= {0, 3, 0, 5}
```

## Implementation notes

**Algorithm.** `builtin_arrayrules` turns its argument into a SparseArray and then lists the explicit entries. A SparseArray is used as is. `ArrayRules[s, val]` rebuilds it as `SparseArray[s, dims, val]` so that `val` becomes the background. A List, `NDArray` or LinkedList goes through `to_sparse`, which evaluates `SparseArray[list]` (or `SparseArray[list, dims, val]` for the two-argument form). The dense builder stores only the entries that differ from the background. `array_rules` then walks the compressed pattern row by row (`rowptr`). For each stored entry it emits `position -> value` (`entry_position`, `sp_value_expr`), and it ends with the background rule `{_, …, _} -> bg`, one `Blank[]` per dimension.

**Data structures.** The SparseArray's CSR-style `SparsePattern` (`nrows`, `rowptr`, column indices) plus its value store. The output is a plain List of `Rule`s.

**Complexity / limits.** `O(size)` to build the sparse form from a dense argument, then `O(nnz)` to list the rules. Rules come in row-major position order. An all-background array gives only the background rule. The output is a List of rules, so it carries no packed or `NDArray` fast path.

**Attributes:** `Protected`.

## References

- Source: [`src/sparse/sparse_builtins.c`](https://github.com/stblake/mathilda/blob/main/src/sparse/sparse_builtins.c)
- Specification: [`docs/spec/builtins/data-structures.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/data-structures.md)
- Tests: [`tests/test_coefficient_rules.c`](https://github.com/stblake/mathilda/blob/main/tests/test_coefficient_rules.c)
- Tests: [`tests/test_sparse_dot.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sparse_dot.c)
- Tests: [`tests/test_sparsearray.c`](https://github.com/stblake/mathilda/blob/main/tests/test_sparsearray.c)

## Notes & additional examples

### Notes

- The result lists one `position -> value` rule per explicitly stored entry, in row-major order, then the background rule `{_, …, _} -> default`.
- A dense argument is first converted to a SparseArray, so only entries that differ from the background (default `0`) appear. `ArrayRules[a, val]` uses `val` as the background.
- `SparseArray[ArrayRules[a]]` rebuilds `a`. Attributes: `Protected`.
