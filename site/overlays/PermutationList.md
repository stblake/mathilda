### Worked examples

```mathematica
In[1]:= PermutationList[Cycles[{{1, 3, 2}}]]  (* the images of 1, 2, 3 *)
```

```mathematica
In[1]:= PermutationList[Cycles[{{1, 3}}], 5]  (* padded with fixed points to length 5 *)
```

```mathematica
In[1]:= PermutationList[{2, 1, 3}]  (* a permutation list is returned as is *)
```

```mathematica
In[1]:= PermutationList[Cycles[{{1, 4}}], 2]  (* a length shorter than the support is refused *)
```

```mathematica
In[1]:= PermutationList /@ GroupElements[PermutationGroup[{Cycles[{{1, 2, 3}}]}]]  (* without a length each list stops at the largest moved point, so the identity is {} *)
```

### Notes

- `PermutationList[perm]` gives the image list `{perm(1), ..., perm(m)}` up to the largest moved point; `PermutationList[perm, n]` pads to length n with fixed points.
- A length shorter than the support gives `PermutationList::lowlen`. A permutation list is accepted and returned as is.
- The identity `Cycles[{}]` gives `{}` without a length.
- Attributes: `Protected`.
