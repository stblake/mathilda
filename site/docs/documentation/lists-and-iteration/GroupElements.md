# GroupElements

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GroupElements[group]`**

gives every element of the permutation group, as Cycles, ordered by image list.

**`GroupElements[group, {k1, k2, ...}]`**

gives the elements at positions ki of that list (negative positions count from the end).

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

All six elements of S3, ordered by image list

```mathematica
In[1]:= G = PermutationGroup[{Cycles[{{1, 2}}], Cycles[{{1, 2, 3}}]}]; GroupElements[G]
Out[1]= {Cycles[{}], Cycles[{{2, 3}}], Cycles[{{1, 2}}], Cycles[{{1, 2, 3}}], Cycles[{{1, 3, 2}}], Cycles[{{1, 3}}]}
```

Selected positions; negative counts from the end

```mathematica
In[2]:= GroupElements[G, {1, -1}]
Out[2]= {Cycles[{}], Cycles[{{1, 3}}]}
```

A named group is expanded to its generators

```mathematica
In[3]:= GroupElements[CyclicGroup[4]]
Out[3]= {Cycles[{}], Cycles[{{1, 2, 3, 4}}], Cycles[{{1, 3}, {2, 4}}], Cycles[{{1, 4, 3, 2}}]}
```

The eight symmetries of a square

```mathematica
In[4]:= GroupElements[DihedralGroup[4]]
Out[4]= {Cycles[{}], Cycles[{{2, 4}}], Cycles[{{1, 2}, {3, 4}}], Cycles[{{1, 2, 3, 4}}], Cycles[{{1, 3}}], Cycles[{{1, 3}, {2, 4}}], Cycles[{{1, 4, 3, 2}}], Cycles[{{1, 4}, {2, 3}}]}
```

No generators: the trivial group

```mathematica
In[5]:= GroupElements[PermutationGroup[{}]]
Out[5]= {Cycles[{}]}
```

The ordering is lexicographic in the full image lists

```mathematica
In[6]:= PermutationList[#, 3] & /@ GroupElements[G]
Out[6]= {{1, 2, 3}, {1, 3, 2}, {2, 1, 3}, {2, 3, 1}, {3, 1, 2}, {3, 2, 1}}
```

## Implementation notes

**Algorithm.** `builtin_groupelements` calls `perm_group_elements`, which first turns a named group into a `PermutationGroup` (`named_group_to_permgroup`: symmetric from (1 2) and (1 ... n), alternating from (1 2 k), cyclic from (1 ... n), dihedral from a rotation and a reflection). It widens every generator's image array to the group degree, seeds a hash set with the identity, and closes breadth-first: each element in insertion order times each generator, added with `permset_add` when new. The cells are then sorted lexicographically (`perm_cmp`) and each is rendered with `images_to_cycles`. Optional positions select from that list, negative from the end.

**Data structures.** `PermSet`: a contiguous `uint32_t` cell array of `count x deg` images in insertion order plus an open-addressing slot table hashed by `perm_hash`.

**Complexity / limits.** O(|G| x generators x degree) time and O(|G| x degree) memory. When elements x degree exceeds `PERM_MAX_CELLS` (2^27, about 512 MB) the call is left unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [PermutationGroup](../../lists-and-iteration/PermutationGroup/), [GroupOrder](../../lists-and-iteration/GroupOrder/), [Cycles](../../lists-and-iteration/Cycles/)

- Source: [`src/permutations.c`](https://github.com/stblake/mathilda/blob/main/src/permutations.c)
- Specification: [`docs/spec/builtins/lists-and-iteration.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/lists-and-iteration.md)
- Tests: [`tests/test_audit_lists_and_iteration.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_lists_and_iteration.c)
- Tests: [`tests/test_setpredicates.c`](https://github.com/stblake/mathilda/blob/main/tests/test_setpredicates.c)

## Notes & additional examples

### Notes

- `GroupElements[group]` lists every element as `Cycles`, ordered lexicographically by image list; `GroupElements[group, {k...}]` picks positions, negative from the end.
- The group is a `PermutationGroup` or a named `SymmetricGroup`, `AlternatingGroup`, `CyclicGroup` or `DihedralGroup`, which is turned into generators first.
- Elements are found by breadth-first closure of the generators under composition with a hash set of image arrays: O(|G| x generators x degree). Past about 2^27 cells (elements x degree) the call is left unevaluated.
- Attributes: `Protected`.
