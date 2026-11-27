### Worked examples

```mathematica
In[1]:= Permute[{a, b, c, d}, {2, 3, 1, 4}]  (* the element at position i moves to the position given by the i-th entry *)
```

```mathematica
In[1]:= Permute[{a, b, c, d}, Cycles[{{1, 3}}]]  (* a cycle form swaps positions 1 and 3 *)
```

```mathematica
In[1]:= Permute[f[a, b, c], {3, 1, 2}]  (* the head is kept *)
```

```mathematica
In[1]:= Permute[Range[5], Cycles[{{1, 5}}]]  (* positions outside the cycles stay put *)
```

```mathematica
In[1]:= Permute[{a, b, c}, PermutationGroup[{Cycles[{{1, 2}}]}]]  (* a group gives the list permuted by every element *)
```

```mathematica
In[1]:= Permute[{a, b}, {3, 1, 2}]  (* a permutation that moves a position past the end is refused *)
```

### Notes

- `Permute[expr, perm]` moves the element at position i to position perm(i). `perm` is a permutation list or a `Cycles` object; positions beyond its support stay put, and the head of `expr` is kept.
- An invalid permutation list gives `Permute::permlist`; one that moves a position past the end gives `Permute::lowlen`.
- With a `PermutationGroup` the result is the list of `expr` rearranged by every group element. Named groups such as `CyclicGroup[3]` are not accepted there and leave the call unevaluated.
- Attributes: `Protected`.
