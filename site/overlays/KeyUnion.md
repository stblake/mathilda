### Worked examples

```mathematica
In[1]:= KeyUnion[{<|a -> 1, b -> 2|>, <|b -> 3, c -> 4|>}]  (* pad both to keys a, b, c *)
```

```mathematica
In[2]:= KeyUnion[{<|a -> 1|>, <|b -> 2|>}, 0 &]  (* Fill the gaps with 0 *)
In[3]:= KeyUnion[{<|a -> 1|>, <|b -> 2|>}, f]  (* The function is given the key *)
In[4]:= KeyUnion[{{a -> 1}, b -> 2}, 0 &]  (* Rules and lists of rules will do *)
In[5]:= KeyUnion[{<|b -> 1, a -> 2|>, <|a -> 3, b -> 4|>}]  (* Brings the keys into the same order *)
In[6]:= rows = {<|"x" -> 1, "y" -> 2|>, <|"y" -> 5, "z" -> 6|>};
In[7]:= Map[Values, KeyUnion[rows, "-" &]]  (* A rectangular table from uneven records *)
In[8]:= Total[KeyUnion[{<|a -> 1, b -> 2|>, <|b -> 3, c -> 4|>}, 0 &]]  (* Add records with different keys *)
In[9]:= KeyUnion[{}]
```

### Notes

Every returned association carries the same keys, in first-appearance order across
the inputs, so the list is ready for tabular / row-wise processing. A key missing
from a given association is filled with `Missing["KeyAbsent", key]`; the two-argument
`KeyUnion[{…}, f]` fills it with `f[key]` instead.
