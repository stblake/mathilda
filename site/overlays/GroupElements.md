### Worked examples

```mathematica
In[1]:= G = PermutationGroup[{Cycles[{{1, 2}}], Cycles[{{1, 2, 3}}]}]; GroupElements[G]  (* all six elements of S3, ordered by image list *)
```

```mathematica
In[1]:= GroupElements[G, {1, -1}]  (* selected positions; negative counts from the end *)
```

```mathematica
In[1]:= GroupElements[CyclicGroup[4]]  (* a named group is expanded to its generators *)
```

```mathematica
In[1]:= GroupElements[DihedralGroup[4]]  (* the eight symmetries of a square *)
```

```mathematica
In[1]:= GroupElements[PermutationGroup[{}]]  (* no generators: the trivial group *)
```

```mathematica
In[1]:= PermutationList[#, 3] & /@ GroupElements[G]  (* the ordering is lexicographic in the full image lists *)
```

### Notes

- `GroupElements[group]` lists every element as `Cycles`, ordered lexicographically by image list; `GroupElements[group, {k...}]` picks positions, negative from the end.
- The group is a `PermutationGroup` or a named `SymmetricGroup`, `AlternatingGroup`, `CyclicGroup` or `DihedralGroup`, which is turned into generators first.
- Elements are found by breadth-first closure of the generators under composition with a hash set of image arrays: O(|G| x generators x degree). Past about 2^27 cells (elements x degree) the call is left unevaluated.
- Attributes: `Protected`.
