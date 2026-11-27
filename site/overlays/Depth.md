### Worked examples

```mathematica
In[1]:= Depth[x]  (* an atom has depth 1 *)
```

```mathematica
In[1]:= {Depth[{1, 2}], Depth[{{1, {2}}, 3}]}  (* one more than the deepest part *)
```

```mathematica
In[1]:= Depth[f[g[h[x]]]]  (* any head counts as a level *)
```

```mathematica
In[1]:= Depth[1/2 + I]  (* rational and complex numbers are atoms *)
```

```mathematica
In[1]:= {Depth[f[x][y]], Depth[f[x][y], Heads -> True]}  (* heads are included only on request *)
```

```mathematica
In[1]:= Depth[<|"a" -> {1}|>]  (* an association counts its values *)
```

```mathematica
In[1]:= Depth[Nest[List, 1, 10000]]  (* the walk is iterative, so deep nesting is safe *)
```

### Notes

- `Depth[expr]` is one more than the maximum number of indices needed to reach any part; an atom has depth 1.
- `Rational` and `Complex` numbers are atoms. Heads are ignored unless `Heads -> True`. An association counts its values.
- The walk uses an explicit heap stack, so arbitrarily deep expressions are measured without exhausting the C stack.
- Attributes: `Protected`.
