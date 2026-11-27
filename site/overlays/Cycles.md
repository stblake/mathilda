### Worked examples

```mathematica
In[1]:= Cycles[{{3, 1, 2}}]  (* each cycle is rotated to start at its smallest point *)
```

```mathematica
In[1]:= Cycles[{{5, 2}, {1, 4, 3}, {6}}]  (* fixed points are dropped and cycles ordered by first point *)
```

```mathematica
In[1]:= Cycles[{}]  (* the identity *)
```

```mathematica
In[1]:= PermutationList[Cycles[{{1, 3, 2}}]]  (* the image list: 1 goes to 3, 3 to 2, 2 to 1 *)
```

```mathematica
In[1]:= Permute[{a, b, c, d}, Cycles[{{1, 2}, {3, 4}}]]  (* a cycle form acting on positions *)
```

```mathematica
In[1]:= Cycles[{{1, 2}, {2, 3}}]  (* cycles that are not disjoint are not a permutation and stay as given *)
```

### Notes

- `Cycles[{{c1, c2, ...}, ...}]` is a permutation in disjoint cycle form: c1 goes to c2, ..., the last back to c1.
- It evaluates only to its canonical form: each cycle starts at its smallest point, fixed points (length-1 cycles) are dropped, and cycles are sorted by first point. Invalid input (repeated points) stays as given.
- It is used by `PermutationList`, `Permute` and as the generators and elements of a `PermutationGroup`.
- Attributes: `NHoldAll`, `Protected`.
