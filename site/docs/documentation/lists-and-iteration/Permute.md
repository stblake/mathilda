# Permute

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Permute[expr, perm]`**

permutes the elements of expr: the element at position i moves to position perm\[\[i\]\].

<details>
<summary>Notes</summary>

perm is a permutation list {p1, ..., pk} or Cycles\[{{c1, c2, ...}, ...}\], under which the element at c1 moves to c2, c2 to c3, and the last back to c1.  The head of expr is kept.

</details>

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

The element at position i moves to the position given by the i-th entry

```mathematica
In[1]:= Permute[{a, b, c, d}, {2, 3, 1, 4}]
Out[1]= {c, a, b, d}
```

A cycle form swaps positions 1 and 3

```mathematica
In[2]:= Permute[{a, b, c, d}, Cycles[{{1, 3}}]]
Out[2]= {c, b, a, d}
```

The head is kept

```mathematica
In[3]:= Permute[f[a, b, c], {3, 1, 2}]
Out[3]= f[b, c, a]
```

Positions outside the cycles stay put

```mathematica
In[4]:= Permute[Range[5], Cycles[{{1, 5}}]]
Out[4]= {5, 2, 3, 4, 1}
```

A group gives the list permuted by every element

```mathematica
In[5]:= Permute[{a, b, c}, PermutationGroup[{Cycles[{{1, 2}}]}]]
Out[5]= {{a, b, c}, {b, a, c}}
```

A permutation that moves a position past the end is refused

```mathematica
In[6]:= Permute[{a, b}, {3, 1, 2}]
Out[6]= Permute[{a, b}, {3, 1, 2}]
```

## Implementation notes

**Algorithm.** `builtin_permute` (in `funcprog.c`) builds `dest[i]`, the 0-based target of the element at position i. For a permutation list it validates distinct entries in `1..k` (`Permute::permlist`), finds the largest moved position (`Permute::lowlen` if past the end) and copies the images; for `Cycles` it validates disjointness and maps each c_j to c_{j+1}. The output places each element at its destination, keeping the head. For a `PermutationGroup` it calls `perm_group_elements` (in `permutations.c`) and emits one rearranged copy per group element, built directly from the element's image array. A visible `NDArray` is delisted and re-evaluated.

**Data structures.** A `size_t` destination array, a `seen` byte map for validation, and for groups the contiguous image array returned by the closure.

**Complexity / limits.** O(n) for one permutation; O(|G| x n) for a group. Named groups (`CyclicGroup[n]` and so on) are recognised by `GroupElements` but not by `Permute`, which leaves such a call unevaluated.

**Attributes:** `Protected`.

## References

**See also:** [PermutationGroup](../../lists-and-iteration/PermutationGroup/), [GroupElements](../../lists-and-iteration/GroupElements/), [Protected](../../expression-information/Protected/)

- Source: [`src/funcprog.c`](https://github.com/stblake/mathilda/blob/main/src/funcprog.c)
- Specification: [`docs/spec/builtins/lists-and-iteration.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/lists-and-iteration.md)
- Tests: [`tests/test_setpredicates.c`](https://github.com/stblake/mathilda/blob/main/tests/test_setpredicates.c)

## Notes & additional examples

### Notes

- `Permute[expr, perm]` moves the element at position i to position perm(i). `perm` is a permutation list or a `Cycles` object; positions beyond its support stay put, and the head of `expr` is kept.
- An invalid permutation list gives `Permute::permlist`; one that moves a position past the end gives `Permute::lowlen`.
- With a `PermutationGroup` the result is the list of `expr` rearranged by every group element. Named groups such as `CyclicGroup[3]` are not accepted there and leave the call unevaluated.
- Attributes: `Protected`.
