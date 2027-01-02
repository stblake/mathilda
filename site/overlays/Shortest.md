### Worked examples

```mathematica
In[1]:= StringCases["<a><b>", "<" ~~ Shortest[x__] ~~ ">" :> x]  (* The text up to the next closing bracket *)
In[2]:= StringCases["<a><b>", "<" ~~ x__ ~~ ">" :> x]  (* Without it the match in a string is as long as possible *)
In[3]:= StringReplace["a /*x*/ b /*y*/ c", "/*" ~~ Shortest[___] ~~ "*/" -> ""]  (* Removing comments one by one *)
In[4]:= {a, b, c} /. {Shortest[x__], y__} :> {{x}, {y}}  (* In lists short sequences are tried first anyway *)
In[5]:= {a, b, c} /. {Longest[x__], y__} :> {{x}, {y}}
In[6]:= ReplaceList[{a, b, c}, {Shortest[x__], y__} :> {{x}, {y}}]  (* All matches, the shortest x first *)
In[7]:= {a, b, c, d} /. {Shortest[x__, 1], Shortest[y__, 2]} :> {{x}, {y}}  (* Two wishes: the one with the higher priority is met first *)
In[8]:= {1, 2, 0, 3, 0, 4} /. {Shortest[x___], 0, y___} :> {{x}, {y}}  (* Cutting at the first zero *)
In[9]:= Attributes[Shortest]
```

### Notes

- `Shortest[p]` asks for the shortest sequence that allows the whole pattern to match. It decides which match is found first and does not change which matches exist.
- `Shortest[p, priority]` orders several such requests in one pattern; the largest number is served first.
- It is used mostly in string patterns, where long matches are the default. In a list pattern it has an effect only together with a priority, or inside `Longest`.
- Attributes: `Protected`.
