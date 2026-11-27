### Worked examples

```mathematica
In[1]:= G = PermutationGroup[{Cycles[{{1, 2}}], Cycles[{{1, 2, 3}}]}]  (* the group is inert: its generators are the group *)
```

```mathematica
In[1]:= GroupOrder[G]  (* the order by closure *)
```

```mathematica
In[1]:= GroupElements[G]  (* every element as Cycles *)
```

```mathematica
In[1]:= Sort[Permute[{a, b, c}, G]] === Permutations[{a, b, c}]  (* the group moves three items into every arrangement *)
```

```mathematica
In[1]:= GroupOrder[PermutationGroup[{Cycles[{{1, 2}, {3, 4}}], Cycles[{{1, 3}, {2, 4}}]}]]  (* the Klein four-group *)
```

### Notes

- `PermutationGroup[{g1, g2, ...}]` is inert: the generators (each a `Cycles`) represent the group, and nothing is computed until a group function asks.
- `GroupOrder`, `GroupElements` and `Permute` read it through `perm_group_elements`, which closes the generators under composition.
- The degree is the largest point any generator moves. `PermutationGroup[{}]` is the trivial group.
- Attributes: `Protected`.
