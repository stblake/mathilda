### Worked examples

```mathematica
In[1]:= ArrayRules[{0, 3, 0, 5}]  (* the nonzero positions, then the default *)
```

```mathematica
In[1]:= ArrayRules[{{1, 0}, {0, 2}}]  (* a matrix: positions are {row, column} *)
```

```mathematica
In[1]:= ArrayRules[SparseArray[{{1, 1} -> a, {2, 3} -> b}, {2, 3}]]  (* the explicit rules of a SparseArray *)
```

```mathematica
In[1]:= ArrayRules[{1, 1, 2, 1}, 1]  (* a second argument sets the default value *)
```

```mathematica
In[1]:= ArrayRules[SparseArray[{1 -> 5}, 3, 7]]  (* a nonzero background appears in the last rule *)
```

```mathematica
In[1]:= ArrayRules[{{0, 0}, {0, 0}}]  (* an all-zero array has only the default rule *)
```

```mathematica
In[1]:= Normal[SparseArray[ArrayRules[{0, 3, 0, 5}]]]  (* rebuilding with SparseArray gives the array back *)
```

### Notes

- The result lists one `position -> value` rule per explicitly stored entry, in row-major order, then the background rule `{_, …, _} -> default`.
- A dense argument is first converted to a SparseArray, so only entries that differ from the background (default `0`) appear. `ArrayRules[a, val]` uses `val` as the background.
- `SparseArray[ArrayRules[a]]` rebuilds `a`. Attributes: `Protected`.
