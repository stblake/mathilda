### Worked examples

```mathematica
In[1]:= Cases[{f[1, 2], f[2, 1], f[3, 4]}, f[OrderlessPatternSequence[1, 2]]]  (* The arguments may come in any order *)
In[2]:= MatchQ[f[1, 2, 3], f[OrderlessPatternSequence[3, 1, 2]]]
In[3]:= Replace[f["x", 5], f[OrderlessPatternSequence[n_Integer, s_String]] :> {n, s}]  (* Each name gets the argument that fits *)
In[4]:= scale[OrderlessPatternSequence[v_List, k_?NumberQ]] := k v; {scale[3, {1, 2}], scale[{1, 2}, 3]}  (* One definition for both orders *)
In[5]:= MatchQ[f[0, 2, 1, 9], f[0, OrderlessPatternSequence[1, 2], 9]]  (* Only the part in the middle is free *)
In[6]:= MatchQ[{5, 1, 7, 2}, {OrderlessPatternSequence[1, 2, ___]}]  (* Testing that a list contains 1 and 2 *)
In[7]:= Replace[{5, 1, 7}, {OrderlessPatternSequence[1, r___]} :> {r}]  (* The other elements *)
In[8]:= MatchQ[f[1, 1], f[OrderlessPatternSequence[1, 2]]]  (* Every pattern needs an argument of its own *)
In[9]:= MatchQ[f[2, 1], f[PatternSequence[1, 2]]]  (* PatternSequence keeps the order *)
In[10]:= Attributes[OrderlessPatternSequence]
```

### Notes

- `OrderlessPatternSequence[p1, p2, ...]` matches a sequence of arguments that matches the patterns in some order.
- The arguments themselves are not rearranged. To make a function ignore the order of its arguments in general, give it the attribute `Orderless`.
- `x : OrderlessPatternSequence[...]` names the whole sequence, in the order in which the arguments stand.
- The number of orders grows quickly with the number of patterns; the construct is meant for a few.
- Attributes: `Protected`.
