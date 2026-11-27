### Worked examples

```mathematica
In[1]:= GroupOrder[PermutationGroup[{Cycles[{{1, 2}}], Cycles[{{1, 2, 3}}]}]]  (* the order of S3 *)
```

```mathematica
In[1]:= GroupOrder[PermutationGroup[{Cycles[{{1, 2, 3, 4, 5}}], Cycles[{{1, 2}}]}]]  (* a 5-cycle and a transposition generate S5 *)
```

```mathematica
In[1]:= GroupOrder[SymmetricGroup[20]]  (* named groups use the closed form, so the size is no obstacle *)
```

```mathematica
In[1]:= {GroupOrder[AlternatingGroup[5]], GroupOrder[DihedralGroup[6]], GroupOrder[CyclicGroup[7]]}  (* n!/2, 2n and n *)
```

```mathematica
In[1]:= GroupOrder[PermutationGroup[{}]]  (* the trivial group *)
```

### Notes

- `GroupOrder[group]` is the number of elements.
- Named groups use closed forms (n!, n!/2, n, 2n) at any degree. A `PermutationGroup` is enumerated by the same closure as `GroupElements`, so its order is limited to groups whose elements fit in memory (no Schreier-Sims).
- Attributes: `Protected`.
