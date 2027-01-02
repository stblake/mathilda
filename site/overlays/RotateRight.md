### Worked examples

```mathematica
In[1]:= RotateRight[{a, b, c, d}]  (* by one place: the last element moves to the front *)
In[2]:= RotateRight[{a, b, c, d, e}, 2]
In[3]:= RotateRight[{a, b, c, d}, -1]  (* a negative amount rotates to the left *)
In[4]:= RotateRight[{{1, 2, 3}, {4, 5, 6}}, {0, 1}]  (* one amount for each level: here the columns move *)
In[5]:= NestList[RotateRight, {1, 0, 0}, 2]  (* the rows of the identity matrix, as a circulant matrix *)
In[6]:= u = {0, 0, 1, 0, 0, 0}; RotateRight[u] + RotateLeft[u]  (* the sum of the two neighbours of each cell on a ring *)
In[7]:= RotateLeft[RotateRight[{a, b, c, d}, 3], 3]  (* the two functions undo each other *)
```

### Notes

- `RotateRight[expr, n]` moves every element `n` places to the right; those that leave the end come back at the front. The default is `n = 1`.
- `RotateRight[expr, {n1, n2, ...}]` rotates by `n1` at the first level, `n2` at the second, and so on.
- `RotateRight[expr, n]` is the same as `RotateLeft[expr, -n]`.
- To shift without wrapping, pad and cut instead, for instance with `PadLeft`.
