# GroupOrder

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`GroupOrder[group]`**

gives the number of elements of the permutation group.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

The order of S3

```mathematica
In[1]:= GroupOrder[PermutationGroup[{Cycles[{{1, 2}}], Cycles[{{1, 2, 3}}]}]]
Out[1]= 6
```

A 5-cycle and a transposition generate S5

```mathematica
In[2]:= GroupOrder[PermutationGroup[{Cycles[{{1, 2, 3, 4, 5}}], Cycles[{{1, 2}}]}]]
Out[2]= 120
```

Named groups use the closed form, so the size is no obstacle

```mathematica
In[3]:= GroupOrder[SymmetricGroup[20]]
Out[3]= 2432902008176640000
```

N!/2, 2n and n

```mathematica
In[4]:= {GroupOrder[AlternatingGroup[5]], GroupOrder[DihedralGroup[6]], GroupOrder[CyclicGroup[7]]}
Out[4]= {60, 12, 7}
```

The trivial group

```mathematica
In[5]:= GroupOrder[PermutationGroup[{}]]
Out[5]= 1
```

## Implementation notes

**Algorithm.** `builtin_grouporder` first checks `named_group_kind`: `CyclicGroup[n]` is n, `DihedralGroup[n]` 2n, and `SymmetricGroup[n]`/`AlternatingGroup[n]` are n! (halved for the alternating group) computed with GMP's `mpz_fac_ui` and normalised. Any other group is enumerated by `perm_group_elements` (the closure `GroupElements` uses) and its element count returned.

**Data structures.** For named groups only a GMP integer; otherwise the `PermSet` closure, freed after counting.

**Complexity / limits.** Closed forms are O(1) or one factorial at any degree up to 100000. A `PermutationGroup` costs a full enumeration, bounded by `PERM_MAX_CELLS`, since no Schreier-Sims order computation is implemented.

**Attributes:** `Protected`.

## References

**See also:** [PermutationGroup](../../lists-and-iteration/PermutationGroup/), [GroupElements](../../lists-and-iteration/GroupElements/), [Cycles](../../lists-and-iteration/Cycles/)

- Source: [`src/permutations.c`](https://github.com/stblake/mathilda/blob/main/src/permutations.c)
- Specification: [`docs/spec/builtins/lists-and-iteration.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/lists-and-iteration.md)
- Tests: [`tests/test_audit_lists_and_iteration.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_lists_and_iteration.c)
- Tests: [`tests/test_setpredicates.c`](https://github.com/stblake/mathilda/blob/main/tests/test_setpredicates.c)

## Notes & additional examples

### Notes

- `GroupOrder[group]` is the number of elements.
- Named groups use closed forms (n!, n!/2, n, 2n) at any degree. A `PermutationGroup` is enumerated by the same closure as `GroupElements`, so its order is limited to groups whose elements fit in memory (no Schreier-Sims).
- Attributes: `Protected`.
