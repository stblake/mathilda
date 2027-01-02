### Worked examples

```mathematica
In[1]:= Rest[{a, b, c, d}]
In[2]:= Rest[f[x, y, z]]  (* The head is kept *)
In[3]:= Rest[a + b + c]
In[4]:= Rest[<|a -> 1, b -> 2, c -> 3|>]  (* An association without its first entry *)
In[5]:= Rest[{x}]
In[6]:= Rest[{{"name", "age"}, {"Ann", 31}, {"Bob", 27}}]  (* A table without its header *)
In[7]:= Rest[{1, 3, 6, 10}]/Most[{1, 3, 6, 10}]  (* Ratios of neighbours *)
In[8]:= total[{}] = 0; total[list_] := First[list] + total[Rest[list]]; total[{3, 4, 5}]  (* Recursion over a list *)
In[9]:= Quiet[Rest[{}]]  (* Nothing to drop, so it stays as it is, with a message *)
In[10]:= Rest[Range[6]] === Drop[Range[6], 1]
```

### Notes

- `Rest[expr]` is `expr` without its first element, the same as `Drop[expr, 1]`. `Prepend[Rest[list], First[list]]` is the list again.
- An expression without elements gives the message `Rest::norest`, and an atom `Rest::normal`.
- See also `First`, `Most`, `Last`, `Drop`.
