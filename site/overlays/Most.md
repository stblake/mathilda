### Worked examples

```mathematica
In[1]:= Most[{a, b, c, d}]
In[2]:= Most[f[x, y, z]]  (* The head is kept *)
In[3]:= Most[a + b + c]
In[4]:= Most[<|a -> 1, b -> 2, c -> 3|>]  (* An association without its last entry *)
In[5]:= Most[{x}]
In[6]:= Most[{{1, 2}, {3, 4}, {5, 6}}]  (* Without the last row *)
In[7]:= Map[Most, {{1, 2, 3}, {4, 5, 6}}]  (* Without the last column *)
In[8]:= Rest[{1, 4, 9, 16, 25}] - Most[{1, 4, 9, 16, 25}]  (* Differences of neighbours *)
In[9]:= Most[Divisors[28]]  (* The proper divisors *)
In[10]:= Quiet[Most[{}]]  (* Nothing to drop, so it stays as it is, with a message *)
```

### Notes

- `Most[expr]` is `expr` without its last element, the same as `Drop[expr, -1]`. `Join[Most[list], {Last[list]}]` is the list again.
- An expression without elements gives the message `Most::norest`, and an atom `Most::normal`.
- See also `Last`, `Rest`, `First`, `Drop`.
