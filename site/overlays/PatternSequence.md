### Worked examples

```mathematica
In[1]:= MatchQ[f[1, 2, 3], f[PatternSequence[1, 2], 3]]  (* The patterns are put in place one after the other *)
In[2]:= Replace[{a, b, c, d}, {x : PatternSequence[_, _], y___} :> {{x}, {y}}]  (* A name for several arguments together *)
In[3]:= Cases[{g[1, 2], g[1, 3], g[2, 1]}, g[PatternSequence[1, _]]]
In[4]:= MatchQ[{1, 0, 1, 0}, {PatternSequence[1, 0] ..}]  (* Repeating a group of elements *)
In[5]:= Cases[{h[1], h[a, b], h[1, 2]}, h[_Integer | PatternSequence[_Symbol, _Symbol]]]  (* One argument or two *)
In[6]:= Replace[{1, 2, 3}, {x : PatternSequence[y_, _], _} :> {y, {x}}]  (* Names inside and outside *)
In[7]:= MatchQ[f[], f[PatternSequence[]]]  (* The empty sequence of patterns matches no argument *)
In[8]:= MatchQ[f[2, 1], f[PatternSequence[1, 2]]]  (* The order counts; see OrderlessPatternSequence *)
In[9]:= Attributes[PatternSequence]
```

### Notes

- `PatternSequence[p1, p2, ...]` matches a sequence of neighbouring arguments that match the patterns in this order.
- Without a name, `..` or `|` around it, it is the same as writing the patterns directly.
- A name given to it stands for a sequence. Write `{x}` to get a list.
- It has a meaning only in a pattern; elsewhere it stays as it is. `Sequence` is the corresponding object in ordinary expressions.
- Attributes: `Protected`.
