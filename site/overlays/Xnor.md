### Worked examples

```mathematica
In[1]:= {Xnor[True, True], Xnor[True, False], Xnor[False, False]}  (* With two arguments: True when they agree *)
In[2]:= BooleanTable[Xnor[a, b], {a, b}]  (* The truth table, from True, True to False, False *)
In[3]:= {Xnor[True, True, True], Xnor[True, True, False]}  (* With more arguments: True when an even number of them are True *)
In[4]:= {Xnor[a, False, b], Xnor[a, True, b]}  (* A False is dropped; a True turns the rest into Xor *)
In[5]:= Xnor[a, b, a]  (* Two equal arguments cancel, which leaves the negation of b *)
In[6]:= {Xnor[], Xnor[a]}
In[7]:= TautologyQ[Equivalent[Xnor[p, q], Equivalent[p, q]]]  (* For two arguments it is the same as Equivalent *)
In[8]:= BooleanTable[{Xnor[p, q, r], Equivalent[p, q, r]}, {p, q, r}]  (* For three arguments it is not *)
In[9]:= BooleanMinimize[Xnor[a, b]]
In[10]:= evenParity[bits_] := Xnor @@ Thread[bits == 1]; evenParity /@ {{1, 0, 1}, {1, 1, 1}}  (* A parity check *)
In[11]:= Attributes[Xnor]
```

### Notes

- `Xnor[e1, e2, ...]` is `Not[Xor[e1, e2, ...]]`.
- `Equivalent[e1, e2, ...]` is `True` when all arguments have the same value, which is a different question once there are three or more.
- Attributes: `Orderless`, `Protected`.
