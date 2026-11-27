### Worked examples

```mathematica
In[1]:= PVectorQ[PVector[{1, 2, 3}]]  (* true for a persistent vector *)
```

```mathematica
In[1]:= PVectorQ[{1, 2, 3}]  (* a List with the same elements is not one *)
```

```mathematica
In[1]:= PVectorQ[PVector[]]  (* the empty vector counts *)
```

```mathematica
In[1]:= PVectorQ[Normal[PVector[{1, 2}]]]  (* converting with Normal gives a List again *)
```

```mathematica
In[1]:= PVectorQ[Append[PVector[{1}], 2]]  (* operations on a vector return a vector *)
```

```mathematica
In[1]:= MatchQ[PVector[{1}], _PVector]  (* the equivalent pattern test *)
```

### Notes

- Returns `True` only for a persistent vector (`PVector`). Lists, packed arrays and LinkedLists give `False`.
- It checks the expression type in `O(1)` and never looks at the elements. It is equivalent to `MatchQ[e, _PVector]`.
- Attributes: `Protected`. See also: `PVector`.
