### Worked examples

```mathematica
In[1]:= {Nor[False, False], Nor[True, False], Nor[True, True]}  (* True only when every argument is False *)
In[2]:= BooleanTable[Nor[a, b], {a, b}]  (* The truth table, from True, True to False, False *)
In[3]:= Nor[a, False, b]  (* A False argument does not matter and is dropped *)
In[4]:= Nor[a, True, b]  (* One True settles the value *)
In[5]:= Nor[False, a]  (* One argument left over is negated *)
In[6]:= Nor[n < 0, n > 10] /. {{n -> 5}, {n -> 12}}  (* True when n lies in the allowed range *)
In[7]:= Select[Range[20], Nor[Mod[#, 2] == 0, Mod[#, 3] == 0] &]  (* The numbers divisible neither by 2 nor by 3 *)
In[8]:= TautologyQ[Equivalent[Nor[p, q], !p && !q]]  (* The law of De Morgan *)
In[9]:= TautologyQ[Equivalent[Nor[Nor[p, p], Nor[q, q]], p && q]]  (* And built from Nor alone *)
In[10]:= BooleanMinimize[Nor[p, Nor[q, r]]]
In[11]:= Nor[]
In[12]:= Attributes[Nor]
```

### Notes

- `Nor[e1, e2, ...]` is `Not[Or[e1, e2, ...]]`. Every Boolean function can be written with `Nor` alone.
- Unlike `Or`, it evaluates all of its arguments before it looks at them, so `Nor[True, e]` still evaluates `e`.
- Equal symbolic arguments are not merged: `Nor[a, a]` stays. `BooleanMinimize` reduces it to `!a`.
- Attributes: `Orderless`, `Protected`. It is not associative, so nested calls are not flattened.
