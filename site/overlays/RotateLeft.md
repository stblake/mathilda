### Worked examples

```mathematica
In[1]:= RotateLeft[{a, b, c, d}]  (* by one place: the first element moves to the end *)
In[2]:= RotateLeft[{a, b, c, d, e}, 2]
In[3]:= RotateLeft[{a, b, c, d}, -1]  (* a negative amount rotates to the right *)
In[4]:= RotateLeft[{a, b, c, d}, 6]  (* amounts are taken modulo the length, so 6 acts as 2 *)
In[5]:= RotateLeft[{{1, 2, 3}, {4, 5, 6}}, {0, 1}]  (* one amount for each level: here the columns move *)
In[6]:= RotateLeft[f[a, b, c]]  (* any head *)
In[7]:= StringJoin[RotateLeft[CharacterRange["a", "z"], 3]]  (* the alphabet of a Caesar cipher with shift 3 *)
In[8]:= v = {1, 4, 9, 16, 25}; RotateLeft[v] - v  (* differences of neighbours, with the last one wrapping round *)
```

### Notes

- `RotateLeft[expr, n]` moves every element `n` places to the left; those that leave the front come back at the end. The default is `n = 1`.
- `RotateLeft[expr, {n1, n2, ...}]` rotates by `n1` at the first level, `n2` at the second, and so on.
- `RotateLeft[expr, n]` is the same as `RotateRight[expr, -n]`.
- A symbolic amount leaves the call unevaluated; a number that is not an integer does so with the message `RotateLeft::rspec`.
