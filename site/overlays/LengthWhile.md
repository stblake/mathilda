### Worked examples

```mathematica
In[1]:= LengthWhile[{1, 2, 3, -1, 5}, Positive]  (* leading run stops at -1 *)
In[2]:= LengthWhile[{2, 4, 6, 7, 8}, EvenQ]  (* stops at 7, even though 8 follows *)
```

```mathematica
In[3]:= LengthWhile[{1, 2, 3}, # < 10 &]  (* All of them *)
In[4]:= LengthWhile[{5, 1}, EvenQ]  (* The first already fails *)
In[5]:= LengthWhile[<|a -> 1, b -> 3, c -> 4|>, OddQ]  (* The values of an association are tested *)
In[6]:= LengthWhile[f[1, 1, 2], # == 1 &]  (* Any head *)
In[7]:= LengthWhile[Accumulate[1/Range[100]], # < 4 &] + 1  (* Terms of the harmonic series needed to reach 4 *)
In[8]:= LengthWhile[IntegerDigits[11101, 10], # == 1 &]
In[9]:= LengthWhile[{a, b}, # > 0 &]  (* An undecided test counts as a failure *)
In[10]:= With[{list = {2, 4, 5, 6}}, Take[list, LengthWhile[list, EvenQ]] === TakeWhile[list, EvenQ]]
```

### Notes

Only the *leading* run counts: the scan halts at the first element failing the
predicate, so later passing elements are not counted. A numeric predicate takes a
compiled buffer scan that builds nothing. `TakeWhile` returns that leading run as a
collection instead of its length.
