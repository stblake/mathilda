### Worked examples

```mathematica
In[1]:= FoldPairList[{p[#1, #2], q[#1, #2]} &, y0, {a, b}]  (* Each step gives a pair: an output and the next state *)
In[2]:= FoldPairList[QuotientRemainder, 123, {100, 10, 1}]  (* The digits of a number: quotients come out, remainders go on *)
In[3]:= FoldPairList[QuotientRemainder, 287, {100, 25, 10, 5, 1}]  (* Paying 287 with coins of these values *)
In[4]:= FoldPairList[QuotientRemainder, 123, {100, 10, 1}, Last]  (* A fourth argument chooses what to collect: here the remainders *)
In[5]:= FoldPairList[QuotientRemainder, 123, {100, 10, 1}, Identity]  (* Or the pairs *)
In[6]:= FoldPairList[{#1 + #2, #1 + #2} &, 0, {1, 2, 3, 4}]  (* Running sums *)
In[7]:= FoldPairList[{Take[#1, #2], Drop[#1, #2]} &, Range[6], {1, 2, 3}]  (* Cutting a list into pieces of given lengths *)
In[8]:= FoldPairList[If[#2 === "pop", {Last[#1], Most[#1]}, {Null, Append[#1, #2]}] &, {}, {1, 2, "pop", 3, "pop", "pop"}]  (* A stack: the state is the list of stored elements *)
In[9]:= FoldPairList[f, x, {1, 2}]  (* It stays as it is, because f does not give a pair *)
In[10]:= FoldPairList[f, x, {}]
In[11]:= Attributes[FoldPairList]
```

### Notes

- The function is called as `f[state, element]` and must give a list `{out, next}`. `next` is the state for the following element, and the values `out` form the result.
- `FoldPairList[f, y, list, g]` collects `g[{out, next}]`.
- It suits a computation whose output differs from what it has to remember. If the two are the same, `FoldList` is enough.
- The result has as many elements as `list`; the starting state is not part of it.
- Attributes: `Protected`.
