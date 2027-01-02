### Worked examples

```mathematica
In[1]:= FoldWhileList[Plus, 0, Range[10], # < 20 &]  (* The values up to and including the first that fails the test *)
In[2]:= FoldWhileList[f, x, {a, b, c}, True &]  (* With a test that always holds it is FoldList *)
In[3]:= FoldWhileList[Plus, 0, {1, 2, 3}, # < 100 &]  (* Here the list runs out first *)
In[4]:= FoldWhileList[Plus, 50, {1, 2, 3}, # < 20 &]  (* The starting value fails already *)
In[5]:= FoldWhileList[Times, 1, Prime[Range[100]], # < 1000 &]
In[6]:= FoldWhileList[StringJoin, "", {"a", "b", "c", "d"}, StringLength[#] < 3 &]
In[7]:= Most[FoldWhileList[Plus, 0, {3, 1, 4, 1, 5, 9}, # <= 10 &]]  (* Most removes the value that broke the limit *)
In[8]:= balance = FoldWhileList[#1 - #2 &, 100, {30, 45, 50, 10}, # >= 0 &]  (* An account until it is overdrawn *)
In[9]:= Last[balance] === FoldWhile[#1 - #2 &, 100, {30, 45, 50, 10}, # >= 0 &]
In[10]:= FoldWhileList[Plus, 0, {}, # < 20 &]
In[11]:= Attributes[FoldWhileList]
```

### Notes

- `FoldWhileList[f, x, list, test]` gives `{x, f[x, e1], f[f[x, e1], e2], ...}` and stops after the first value for which `test` does not give `True`, or when the list runs out.
- The value that fails the test is the last element of the result. Use `Most` to drop it, or `TakeWhile` on the result to keep only the values that pass.
- Attributes: `Protected`.
