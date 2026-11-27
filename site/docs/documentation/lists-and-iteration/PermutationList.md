# PermutationList

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`PermutationList[perm]`**

gives the image list {perm(1), ..., perm(m)} of the Cycles perm, up to its largest moved point.

**`PermutationList[perm, n]`**

gives the list of length n.

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

The images of 1, 2, 3

```mathematica
In[1]:= PermutationList[Cycles[{{1, 3, 2}}]]
Out[1]= {3, 1, 2}
```

Padded with fixed points to length 5

```mathematica
In[2]:= PermutationList[Cycles[{{1, 3}}], 5]
Out[2]= {3, 2, 1, 4, 5}
```

A permutation list is returned as is

```mathematica
In[3]:= PermutationList[{2, 1, 3}]
Out[3]= {2, 1, 3}
```

A length shorter than the support is refused

```mathematica
In[4]:= PermutationList[Cycles[{{1, 4}}], 2]
Out[4]= PermutationList[Cycles[{{1, 4}}], 2]
```

Without a length each list stops at the largest moved point, so the identity is {}

```mathematica
In[5]:= PermutationList /@ GroupElements[PermutationGroup[{Cycles[{{1, 2, 3}}]}]]
Out[5]= {{}, {2, 3, 1}, {3, 1, 2}}
```

## Implementation notes

**Algorithm.** `builtin_permutationlist` gets an image array from `list_images` (a permutation list, validated) or `cycles_expr_images` (a `Cycles`). The support is trimmed to the largest moved point; with a requested length n shorter than that it emits `PermutationList::lowlen`, otherwise it pads with fixed points and returns the list via `images_to_list`.

**Data structures.** A `uint32_t` image array and an output copy of the requested length.

**Complexity / limits.** O(max(n, support)). Without a length the identity gives `{}`, and a permutation list is returned at its own length.

**Attributes:** `Protected`.

## References

**See also:** [PermutationCycles](../../lists-and-iteration/PermutationCycles/), [Cycles](../../lists-and-iteration/Cycles/)

- Source: [`src/permutations.c`](https://github.com/stblake/mathilda/blob/main/src/permutations.c)
- Specification: [`docs/spec/builtins/lists-and-iteration.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/lists-and-iteration.md)
- Tests: [`tests/test_setpredicates.c`](https://github.com/stblake/mathilda/blob/main/tests/test_setpredicates.c)

## Notes & additional examples

### Notes

- `PermutationList[perm]` gives the image list `{perm(1), ..., perm(m)}` up to the largest moved point; `PermutationList[perm, n]` pads to length n with fixed points.
- A length shorter than the support gives `PermutationList::lowlen`. A permutation list is accepted and returned as is.
- The identity `Cycles[{}]` gives `{}` without a length.
- Attributes: `Protected`.
