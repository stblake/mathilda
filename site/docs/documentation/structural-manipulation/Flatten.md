# Flatten

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Flatten[list]`**

flattens out nested lists, collapsing every level into a flat list with the same head as the top level.

**`Flatten[list, n]`**

flattens only the top n levels.

**`Flatten[list, n, h]`**

flattens only sublists whose head matches h, leaving other heads in place.

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

```mathematica
In[1]:= Flatten[{{1, 2}, {3, {4}}}]
Out[1]= {1, 2, 3, 4}

In[2]:= Flatten[{{1, {2, 3}}, {4, {5}}}, 1]
Out[2]= {1, {2, 3}, 4, {5}}

In[3]:= Flatten[Table[{i, j}, {i, 2}, {j, 2}], 1]
Out[3]= {{1, 1}, {1, 2}, {2, 1}, {2, 2}}

In[4]:= Flatten[f[a, f[b, f[c, d]]], 2, f]
Out[4]= f[a, b, c, d]
```

Lists of levels rearrange an array: this is the transpose

```mathematica
In[5]:= Flatten[{{a, b}, {c, d}}, {{2}, {1}}]
Out[5]= {{a, c}, {b, d}}
```

The same for rows of unequal length, collecting the columns

```mathematica
In[6]:= Flatten[{{a, b, c}, {d, e}, {f}}, {{2}, {1}}]
Out[6]= {{a, d, f}, {b, e}, {c}}
```

Only the head of the whole expression is flattened, here List; f is not entered

```mathematica
In[7]:= Flatten[{p, f[q, {r}]}]
Out[7]= {p, f[q, {r}]}
```

The rule holds for any head

```mathematica
In[8]:= Flatten[g[g[p], g[q, g[r]]]]
Out[8]= g[p, q, r]
```

An array is reshaped to one dimension

```mathematica
In[9]:= Flatten[NDArray[{{1., 2.}, {3., 4.}}]]
Out[9]= NDArray[{1.0, 2.0, 3.0, 4.0}]
```

## Implementation notes

**Algorithm.** `builtin_flatten` checks the level argument first. For the plain and the numbered form, `flatten_rec` walks the expression from left to right: a part whose head is the one being flattened is replaced by its elements as long as levels remain, and anything else is collected. The head defaults to the head of the first argument; a third argument names another.

For a list of lists of levels, `fg_parse` reads the groups and adds the levels not mentioned as groups of their own. `fg_collect` lists every part at the deepest level named, with its position; `fg_sort` orders them by the position read in the order of the groups (a merge sort); and `fg_build` cuts the sorted sequence into the nested result. Nothing requires the rows to have equal length.

**Data structures.** A growing array of references to the collected parts; the parts themselves are shared, not copied. A packed list or `NDArray` is reshaped on its buffer by `ndstruct_flatten`. A `LinkedList` gives a `LinkedList`.

**Complexity / limits.** Linear in the number of parts for the ordinary form, with constant stack use for nesting in the last argument; `O(n log n)` for the regrouping form. Attribute: `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [Infinity](../../mathematical-constants/Infinity/), [List](../../lists-and-iteration/List/), [SparseArray](../../data-structures/SparseArray/)

- Source: [`src/list/flatten.c`](https://github.com/stblake/mathilda/blob/main/src/list/flatten.c)
- Specification: [`docs/spec/builtins/structural-manipulation.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/structural-manipulation.md)
- Tests: [`tests/test_alg_curves_modp.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_modp.c)
- Tests: [`tests/test_audit_graphs.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_graphs.c)
- Tests: [`tests/test_audit_image_processing.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_image_processing.c)
- Tests: [`tests/test_audit_linear_algebra.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_linear_algebra.c)

## Notes & additional examples

### Notes

- `Flatten[expr]` removes all nesting of the head of `expr`, usually `List`; `Flatten[expr, n]` removes only the top `n` levels. `Infinity` means all levels and 0 none.
- `Flatten[expr, {{s11, s12, ...}, {s21, ...}, ...}]` makes a new array whose first level runs through the levels `s11, s12, ...` of `expr`, and so on. `{{1, 2}}` is the same as the level 1, and `{{2}, {1}}` is a transpose that also accepts rows of unequal length.
- `Flatten[expr, n, h]` flattens the head `h`.
- A negative or non-integer level gives `Flatten::flev`, and an atom as first argument an error message; the call then stays unevaluated.
- `Join @@ list` is another way to remove one level. `ArrayFlatten` assembles a matrix from blocks.
