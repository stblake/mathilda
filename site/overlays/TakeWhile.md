### Worked examples

```mathematica
In[1]:= TakeWhile[{2, 4, 6, 1, 8}, EvenQ]  (* stops at 1; the trailing 8 is not taken *)
In[2]:= TakeWhile[{1, 2, 3, 4}, # < 3 &]
```

```mathematica
In[3]:= TakeWhile[<|a -> 1, b -> 3, c -> 4|>, OddQ]  (* An association keeps its keys *)
In[4]:= TakeWhile[f[1, 2, 3], # < 3 &]  (* The head is kept *)
In[5]:= TakeWhile[{5, 2, 4}, EvenQ]  (* Empty when the first element fails *)
In[6]:= TakeWhile[Table[Fibonacci[n], {n, 1, 30}], # < 100 &]
In[7]:= TakeWhile[{{1, a}, {1, b}, {2, c}}, First[#] == 1 &]  (* Rows up to the first change *)
In[8]:= StringJoin[TakeWhile[Characters["2024-05-17"], # != "-" &]]  (* The text before the first hyphen *)
In[9]:= Select[{2, 4, 6, 1, 8}, EvenQ]  (* Select does not stop at a failure *)
In[10]:= With[{list = {1, 2, 5, 3}}, Drop[list, LengthWhile[list, # < 4 &]]]  (* The part that is left *)
```

### Notes

`TakeWhile` returns the leading run of passing elements and stops at the first
failure — later passing elements are not included. Over an association it tests the
values and returns an association. `LengthWhile` gives the length of the same run.
