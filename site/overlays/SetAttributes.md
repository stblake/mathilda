### Worked examples

```mathematica
In[1]:= SetAttributes[f, Listable]; f[{1, 2, 3}]  (* The function now threads over lists *)
In[2]:= SetAttributes[g, Orderless]; g[3, 1, 2]  (* Arguments are sorted *)
In[3]:= SetAttributes[h, {Flat, OneIdentity}]; h[a, h[b, c]]  (* Several attributes at once *)
In[4]:= Attributes[h]  (* The attributes that are now set *)
In[5]:= SetAttributes[h, Orderless]; Attributes[h]  (* New attributes are added to the old ones *)
In[6]:= SetAttributes[{p, q}, HoldAll]; {p[1 + 1], q[2 + 2]}  (* Several symbols at once *)
In[7]:= SetAttributes[swap, HoldAll]; swap[x_, y_] := ({x, y} = {y, x};); u = 1; v = 2; swap[u, v]; {u, v}  (* Holding lets a function change the variables it is given *)
In[8]:= SetAttributes["r", NumericFunction]; NumericQ[r[2]]  (* The symbol can be given by its name *)
```

### Notes

`SetAttributes[s, attr]` adds attributes to those that `s` has and returns `Null`. The first
argument is a symbol, a string or a list of them; the second is an attribute or a list. Use
`Attributes[s] = {...}` to replace the whole set, and `ClearAttributes` to remove some.

Set attributes before making definitions: `Flat`, `Orderless` and `Listable` affect how the
left-hand side of a definition is read, and the hold attributes decide what a definition
receives. An unknown name gives the message `SetAttributes::attnf` and nothing is changed. The
attributes of a `Locked` symbol cannot be changed.
