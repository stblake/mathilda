### Worked examples

```mathematica
In[1]:= {a, b, c} /. {x__, y__} :> {{x}, {y}}  (* Normally the first sequence is made as short as possible *)
In[2]:= {a, b, c} /. {Longest[x__], y__} :> {{x}, {y}}  (* With Longest as long as possible *)
In[3]:= ReplaceList[{a, b, c}, {Longest[x__], y__} :> {{x}, {y}}]  (* The same matches exist, in another order *)
In[4]:= Replace[{a, a, a, b}, {Longest[a ..], rest___} :> {"run", rest}]  (* The whole run is taken *)
In[5]:= Replace[{a, a, a, b}, {a .., rest___} :> {"run", rest}]  (* And without it only one element *)
In[6]:= Replace[{1, 2, 3, x, 4}, {Longest[n___Integer], rest___} :> {{n}, {rest}}]  (* All the integers at the beginning *)
In[7]:= StringCases["<a><b>", "<" ~~ x__ ~~ ">" :> x]  (* In strings the long match is already the default *)
In[8]:= StringCases["<a><b>", "<" ~~ Shortest[x__] ~~ ">" :> x]
In[9]:= {a, b, c, d} /. {Longest[x__, 1], Longest[y__, 2]} :> {{x}, {y}}  (* Two wishes: the one with the higher priority is met first *)
In[10]:= Attributes[Longest]
```

### Notes

- `Longest[p]` asks for the longest sequence that allows the whole pattern to match. It decides which match is found first and does not change which matches exist.
- `Longest[p, priority]` orders several such requests in one pattern; the largest number is served first.
- In list patterns short sequences are tried first, so `Longest` has an effect there. In string patterns long matches are the default, and `Shortest` is the one that changes something.
- Attributes: `Protected`.
