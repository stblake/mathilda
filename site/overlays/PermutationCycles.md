### Worked examples

```mathematica
In[1]:= PermutationCycles[{2, 3, 1, 5, 4}]  (* a 3-cycle and a transposition *)
```

```mathematica
In[1]:= PermutationCycles[{1, 2, 3}]  (* the identity has no cycles *)
```

```mathematica
In[1]:= PermutationCycles[{3, 1, 2}, List]  (* a second argument replaces the Cycles head *)
```

```mathematica
In[1]:= PermutationList[PermutationCycles[{4, 1, 3, 2}]]  (* round trip back to the list *)
```

```mathematica
In[1]:= PermutationCycles[{1, 1, 2}]  (* a list that is not a permutation is refused *)
```

### Notes

- `PermutationCycles[list]` converts the image list `{p1, ..., pn}` to canonical `Cycles`; `PermutationCycles[list, h]` puts the cycle list under head `h` instead.
- A list that is not a permutation of `1..n` gives `PermutationCycles::permlist` and stays unevaluated.
- `PermutationList` is the inverse conversion.
- Attributes: `Protected`.
