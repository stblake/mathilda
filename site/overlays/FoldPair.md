### Worked examples

```mathematica
In[1]:= FoldPair[{p[#1, #2], q[#1, #2]} &, y0, {a, b}]  (* Of each pair, the second element is passed on; the first element of the last pair is the result *)
In[2]:= FoldPair[{#1 + #2, #1 #2} &, 1, {2, 3, 4}]  (* The products 2 and 6 are passed on, and 6 + 4 is the result *)
In[3]:= FoldPairList[{#1 + #2, #1 #2} &, 1, {2, 3, 4}]  (* The first elements of all the pairs *)
In[4]:= FoldPair[QuotientRemainder, 123, {100, 10, 1}]  (* The last digit of 123 *)
In[5]:= FoldPair[QuotientRemainder, 123, {100, 10}, Last]  (* A fourth argument is applied to the whole last pair: here the remainder *)
In[6]:= FoldPair[QuotientRemainder, 123, {100, 10}, Identity]  (* The pair itself *)
In[7]:= FoldPair[{{#1, #2}, #1 + #2} &, 0, {5, 6, 7}]  (* The state before the last step, and the last element *)
In[8]:= FoldPair[f, x, {1}]  (* It stays as it is, because f does not give a pair *)
In[9]:= FoldPair[{#1, #2} &, 0, {}]  (* For an empty list there is no last pair, so this stays too *)
In[10]:= Attributes[FoldPair]
```

### Notes

- The function is called as `f[state, element]` and must give a list `{out, next}`. `next` is the state for the following element.
- `FoldPair[f, y, list]` gives the last `out`, and `FoldPairList` gives all of them. `FoldPair[f, y, list, g]` gives `g[{out, next}]` for the last pair.
- If `f` gives something that is not a list of two elements, the whole call stays unevaluated.
- Attributes: `Protected`.
