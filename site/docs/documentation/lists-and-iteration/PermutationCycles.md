# PermutationCycles

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PermutationCycles[list]`**

gives the canonical Cycles of the permutation list list.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

A 3-cycle and a transposition

```mathematica
In[1]:= PermutationCycles[{2, 3, 1, 5, 4}]
Out[1]= Cycles[{{1, 2, 3}, {4, 5}}]
```

The identity has no cycles

```mathematica
In[2]:= PermutationCycles[{1, 2, 3}]
Out[2]= Cycles[{}]
```

A second argument replaces the Cycles head

```mathematica
In[3]:= PermutationCycles[{3, 1, 2}, List]
Out[3]= {{{1, 3, 2}}}
```

Round trip back to the list

```mathematica
In[4]:= PermutationList[PermutationCycles[{4, 1, 3, 2}]]
Out[4]= {4, 1, 3, 2}
```

A list that is not a permutation is refused

```mathematica
In[5]:= PermutationCycles[{1, 1, 2}]
Out[5]= PermutationCycles[{1, 1, 2}]
```

## Implementation notes

**Algorithm.** `builtin_permutationcycles` validates the list with `list_images` (entries a permutation of `1..n`, else `PermutationCycles::permlist`), producing a 0-based image array, and converts it with `images_to_cycles`, the same canonical builder `Cycles` uses. With a second argument it moves the cycle list under that head instead of `Cycles`.

**Data structures.** A `uint32_t` image array of length n.

**Complexity / limits.** O(n).

**Attributes:** `Protected`.

## References

**See also:** [PermutationList](../../lists-and-iteration/PermutationList/), [Cycles](../../lists-and-iteration/Cycles/)

- Source: [`src/permutations.c`](https://github.com/stblake/mathilda/blob/main/src/permutations.c)
- Specification: [`docs/spec/builtins/lists-and-iteration.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/lists-and-iteration.md)
- Tests: [`tests/test_audit_lists_and_iteration.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_lists_and_iteration.c)
- Tests: [`tests/test_setpredicates.c`](https://github.com/stblake/mathilda/blob/main/tests/test_setpredicates.c)

## Notes & additional examples

### Notes

- `PermutationCycles[list]` converts the image list `{p1, ..., pn}` to canonical `Cycles`; `PermutationCycles[list, h]` puts the cycle list under head `h` instead.
- A list that is not a permutation of `1..n` gives `PermutationCycles::permlist` and stays unevaluated.
- `PermutationList` is the inverse conversion.
- Attributes: `Protected`.
