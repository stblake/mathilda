### Worked examples

```mathematica
In[1]:= ComposeList[{f, g, h}, x]  (* The argument and the result after each function *)
In[2]:= ComposeList[{# + 1 &, #^2 &, 2 # &}, 3]  (* Follow a calculation step by step *)
In[3]:= Last[ComposeList[{f, g}, x]]  (* The last element applies all the functions *)
In[4]:= ComposeList[{}, x]  (* Without functions only the argument is left *)
In[5]:= ComposeList[Table[D[#, t] &, {3}], t^4]  (* Repeated derivatives *)
In[6]:= ComposeList[{Expand, Factor}, (x + 1)^2 - 1]  (* Intermediate forms of an expression *)
In[7]:= ComposeList[Table[With[{k = k}, # + 1/k! &], {k, 0, 4}], 0]  (* Partial sums of the series for E *)
In[8]:= ComposeList[{f, f, f}, x] === NestList[f, x, 3]  (* The same function each time *)
```

### Notes

`ComposeList[{f1, ..., fn}, x]` gives `{x, f1[x], f2[f1[x]], ...}`, a list with one element more than the list
of functions. Use `NestList` to repeat one function, and `FoldList` when each step also takes an
element of a list. `ComposeList` is the same as `FoldList` with the function applied to the previous
result.
