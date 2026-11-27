### Worked examples

```mathematica
In[1]:= ArrayDepth[{{1, 2}, {3, 4}}]  (* a matrix has depth 2 *)
```

```mathematica
In[1]:= ArrayDepth[{{1, 2}, {3}}]  (* a ragged list is an array only to depth 1 *)
```

```mathematica
In[1]:= ArrayDepth[5]  (* an atom has depth 0 *)
```

```mathematica
In[1]:= ArrayDepth[{{{1}, {2}}, {{3}, {4}}}]  (* a rank-3 array *)
```

```mathematica
In[1]:= ArrayDepth[SparseArray[{1, 1, 1} -> 1, {2, 3, 4}]]  (* a SparseArray reports its rank *)
```

```mathematica
In[1]:= ArrayDepth[f[f[1], f[2]]]  (* any head counts, not only List *)
```

```mathematica
In[1]:= ArrayDepth[{SparseArray[{1, 2}], SparseArray[{3, 4}]}]  (* a list of equal-shape SparseArrays counts through them *)
```

### Notes

- Gives the deepest level at which every part has the same length: `0` for an atom, and `1` for a ragged list such as `{{1, 2}, {3}}`.
- Works for any head, not only `List`. SparseArray and `NDArray` arguments report their rank in constant time.
- Attributes: `Protected`. See also: `ArrayQ`, `Dimensions`.
