### Worked examples

```mathematica
In[1]:= Cases[{1, "a", 2, x}, _?NumberQ]  (* The pattern must match and the test must give True *)
In[2]:= Cases[Range[10], _?(# > 7 &)]  (* A pure function needs parentheses *)
In[3]:= root[n_?Positive] := Sqrt[n]; {root[4], root[-4], root[z]}  (* Undecided is not True, so root[z] stays as well *)
In[4]:= MatchQ[{2, 4, 6}, {__?EvenQ}]  (* For a sequence the test is applied to each element *)
In[5]:= c = 0; test[x_] := (c++; x > 2); {Cases[{1, a, 3, b}, _Integer?test], c}  (* The test is called only for the two elements that match the pattern *)
In[6]:= fact[0] = 1; fact[n_Integer?Positive] := n fact[n - 1]; {fact[5], fact[-1]}
In[7]:= Count[{1, 2, 3, 4}, _?OddQ]
In[8]:= DeleteCases[{x^2, y^2, x y, 3}, _?(FreeQ[#, x] &)]  (* Keeping the elements that contain x *)
In[9]:= Cases[{{1, 2}, {3, 1}}, {a_, b_} /; a < b]  (* A test on two parts together needs a condition *)
In[10]:= FullForm[x_?EvenQ]
In[11]:= Attributes[PatternTest]
```

### Notes

- `p?test` matches what `p` matches if `test[expression]` gives `True`.
- `?` binds very tightly, so write `_?(# > 7 &)`. `x_?EvenQ` is `(x_)?EvenQ`.
- The test gets the matched expression only. For a test that uses several names write `patt /; test`.
- A head is checked faster with `_h` than with a test.
- Attributes: `HoldRest`, `Protected`.
