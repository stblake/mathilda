### Worked examples

```mathematica
In[1]:= Flatten[{{1, 2}, {3, {4}}}]
Out[1]= {1, 2, 3, 4}
```

```mathematica
In[1]:= Flatten[{{1, {2, 3}}, {4, {5}}}, 1]
Out[1]= {1, {2, 3}, 4, {5}}
```

```mathematica
In[1]:= Flatten[Table[{i, j}, {i, 2}, {j, 2}], 1]
Out[1]= {{1, 1}, {1, 2}, {2, 1}, {2, 2}}
```

```mathematica
In[1]:= Flatten[f[a, f[b, f[c, d]]], 2, f]
Out[1]= f[a, b, c, d]
```

```mathematica
In[5]:= Flatten[{{a, b}, {c, d}}, {{2}, {1}}]  (* lists of levels rearrange an array: this is the transpose *)
In[6]:= Flatten[{{a, b, c}, {d, e}, {f}}, {{2}, {1}}]  (* the same for rows of unequal length, collecting the columns *)
In[7]:= Flatten[{p, f[q, {r}]}]  (* only the head of the whole expression is flattened, here List; f is not entered *)
In[8]:= Flatten[g[g[p], g[q, g[r]]]]  (* the rule holds for any head *)
In[9]:= Flatten[NDArray[{{1., 2.}, {3., 4.}}]]  (* an array is reshaped to one dimension *)
```

### Notes

- `Flatten[expr]` removes all nesting of the head of `expr`, usually `List`; `Flatten[expr, n]` removes only the top `n` levels. `Infinity` means all levels and 0 none.
- `Flatten[expr, {{s11, s12, ...}, {s21, ...}, ...}]` makes a new array whose first level runs through the levels `s11, s12, ...` of `expr`, and so on. `{{1, 2}}` is the same as the level 1, and `{{2}, {1}}` is a transpose that also accepts rows of unequal length.
- `Flatten[expr, n, h]` flattens the head `h`.
- A negative or non-integer level gives `Flatten::flev`, and an atom as first argument an error message; the call then stays unevaluated.
- `Join @@ list` is another way to remove one level. `ArrayFlatten` assembles a matrix from blocks.
