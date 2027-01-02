# Cycles

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`Cycles[{{c11, c12, ...}, {c21, ...}, ...}]`**

represents a permutation in disjoint cycle form: c11 goes to c12, ..., the last back to c11.

<details>
<summary>Notes</summary>

Evaluates to canonical form: each cycle starts at its smallest point, fixed points are dropped and cycles are ordered by their first point (Cycles\[{{3, 1, 2}}\] is Cycles\[{{1, 2, 3}}\]).

</details>

## Examples (6)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (6)

Each cycle is rotated to start at its smallest point

```mathematica
In[1]:= Cycles[{{3, 1, 2}}]
Out[1]= Cycles[{{1, 2, 3}}]
```

Fixed points are dropped and cycles ordered by first point

```mathematica
In[2]:= Cycles[{{5, 2}, {1, 4, 3}, {6}}]
Out[2]= Cycles[{{1, 4, 3}, {2, 5}}]
```

The identity

```mathematica
In[3]:= Cycles[{}]
Out[3]= Cycles[{}]
```

The image list: 1 goes to 3, 3 to 2, 2 to 1

```mathematica
In[4]:= PermutationList[Cycles[{{1, 3, 2}}]]
Out[4]= {3, 1, 2}
```

A cycle form acting on positions

```mathematica
In[5]:= Permute[{a, b, c, d}, Cycles[{{1, 2}, {3, 4}}]]
Out[5]= {b, a, d, c}
```

Cycles that are not disjoint are not a permutation and stay as given

```mathematica
In[6]:= Cycles[{{1, 2}, {2, 3}}]
Out[6]= Cycles[{{1, 2}, {2, 3}}]
```

## Implementation notes

**Algorithm.** `builtin_cycles` validates the cycle list with `cycles_check` (lists of distinct positive integers, disjoint across cycles). For a dense support it expands the cycles into a 0-based image array with `cycles_images` and rebuilds the canonical form with `images_to_cycles`, which walks each unvisited moved point, so cycles start at their smallest point, fixed points vanish and cycles are ordered by first point; a very sparse support is canonicalised directly by `cycles_canonical_sparse`. If the canonical form equals the input it returns `NULL`, so `Cycles` is a fixed point.

**Data structures.** A `uint32_t` image array of length equal to the largest point (point i+1 goes to `img[i]+1`).

**Complexity / limits.** O(max point) per canonicalisation (O(m log m) on the sparse path). Invalid input stays unevaluated.

**Attributes:** `NHoldAll`, `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/permutations.c`](https://github.com/stblake/mathilda/blob/main/src/permutations.c)
- Specification: [`docs/spec/builtins/lists-and-iteration.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/lists-and-iteration.md)
- Tests: [`tests/test_alg_curves_object.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_object.c)
- Tests: [`tests/test_alg_curves_riemann.c`](https://github.com/stblake/mathilda/blob/main/tests/test_alg_curves_riemann.c)
- Tests: [`tests/test_audit_lists_and_iteration.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_lists_and_iteration.c)
- Tests: [`tests/test_graph_algos.c`](https://github.com/stblake/mathilda/blob/main/tests/test_graph_algos.c)

## Notes & additional examples

### Notes

- `Cycles[{{c1, c2, ...}, ...}]` is a permutation in disjoint cycle form: c1 goes to c2, ..., the last back to c1.
- It evaluates only to its canonical form: each cycle starts at its smallest point, fixed points (length-1 cycles) are dropped, and cycles are sorted by first point. Invalid input (repeated points) stays as given.
- It is used by `PermutationList`, `Permute` and as the generators and elements of a `PermutationGroup`.
- Attributes: `NHoldAll`, `Protected`.
