### Worked examples

```mathematica
In[1]:= {Nand[True, True], Nand[True, False], Nand[False, False]}  (* False only when every argument is True *)
In[2]:= BooleanTable[Nand[a, b], {a, b}]  (* The truth table, from True, True to False, False *)
In[3]:= Nand[a, True, b]  (* A True argument does not matter and is dropped *)
In[4]:= Nand[a, False, b]  (* One False settles the value *)
In[5]:= Nand[True, a]  (* One argument left over is negated *)
In[6]:= Nand[b, a, c]  (* The arguments are sorted *)
In[7]:= Nand[2 > 1, x > 3] /. x -> 5
In[8]:= TautologyQ[Equivalent[Nand[p, q], !(p && q)]]  (* The definition *)
In[9]:= TautologyQ[Equivalent[Nand[Nand[p, q], Nand[p, q]], p && q]]  (* And built from Nand alone *)
In[10]:= BooleanMinimize[Nand[p, Nand[q, q]]]  (* The same as p implies q *)
In[11]:= Nand[]
In[12]:= Attributes[Nand]
```

### Notes

- `Nand[e1, e2, ...]` is `Not[And[e1, e2, ...]]`. Every Boolean function can be written with `Nand` alone.
- Unlike `And`, it evaluates all of its arguments before it looks at them, so `Nand[False, e]` still evaluates `e`.
- Equal symbolic arguments are not merged: `Nand[a, a]` stays. `BooleanMinimize` reduces it to `!a`.
- Attributes: `Orderless`, `Protected`. It is not associative, so nested calls are not flattened.
