### Worked examples

```mathematica
In[1]:= {MatchQ[f[1, 2], f[__]], MatchQ[f[], f[__]]}  (* One or more arguments *)
In[2]:= MatchQ[{1, 2, a}, {__Integer}]  (* With a head: every one of them must have it *)
In[3]:= total[x__] := Plus[x]; {total[1, 2, 3], total[]}  (* The name stands for all the arguments; without an argument the definition does not apply *)
In[4]:= Replace[{1, 2, 3, 4}, {first_, mid__, last_} :> {last, mid, first}]  (* The sequence is inserted without braces *)
In[5]:= ReplaceList[{a, b, c}, {x__, y__} :> {{x}, {y}}]  (* All the ways to divide a list into two parts *)
In[6]:= {a, b, c} /. {x__, y__} :> {{x}, {y}}  (* One replacement takes the first of them: the shortest x *)
In[7]:= {a, b, c} /. {Longest[x__], y__} :> {{x}, {y}}
In[8]:= Cases[{f[1], f[1, 2], f[]}, f[x__] :> Length[{x}]]
In[9]:= StringCases["ab12cd", x__ ~~ "1" :> x]  (* In string patterns: one or more characters *)
In[10]:= MatchQ[{2, 4, 6}, {__?EvenQ}]  (* A test is applied to each element *)
In[11]:= FullForm[x__h]
In[12]:= Attributes[BlankSequence]
```

### Notes

- `__` is `BlankSequence[]` and `__h` is `BlankSequence[h]`. It matches one or more neighbouring arguments or list elements.
- `x__` stands for a sequence. Write `{x}` to get a list, and `Length[{x}]` for the number of elements.
- If several divisions are possible, the shortest one for the first sequence is tried first. `Longest` changes that.
- `___` also matches no argument at all.
- Attributes: `Protected`.
