### Worked examples

```mathematica
In[1]:= {MatchQ[5, _], MatchQ[f[x, y], _]}  (* Matches any single expression *)
In[2]:= {MatchQ[5, _Integer], MatchQ[5., _Integer], MatchQ[g[a], _g]}  (* With a head: only expressions with that head *)
In[3]:= Cases[{1, 2.5, "a", x, 1/2, 2 + I}, _Rational | _Complex]  (* Numbers have the heads Integer, Rational, Real and Complex *)
In[4]:= {FullForm[_], FullForm[_h], FullForm[x_], FullForm[x_h]}  (* How it is stored; the name adds Pattern *)
In[5]:= Replace[{1, {2}, 3}, {_, x_, _} :> x]  (* One blank for each element that is not needed *)
In[6]:= area[circle[r_]] := Pi r^2; area[square[a_]] := a^2; {area[circle[2]], area[square[3]], area[line[1]]}  (* Blanks inside a structure *)
In[7]:= MatchQ[{1, 2}, {_}]  (* One blank is exactly one element *)
In[8]:= Count[{{1, 2}, {3}, x, {4, 5}}, {_, _}]
In[9]:= DeleteCases[{1, "a", 2, "b"}, _String]
In[10]:= Position[{x, 5, {6, y}}, _Integer]
In[11]:= Attributes[Blank]
```

### Notes

- `_` is `Blank[]` and `_h` is `Blank[h]`. `x_` gives the matched expression the name `x`.
- `_h` compares the head only. It does not test a property: for that use `_?EvenQ` or a condition with `/;`.
- `_h` needs `h` exactly: `_Real` does not match an integer, and no head stands for all kinds of numbers. Use `_?NumberQ` for that.
- `__` matches one or more expressions and `___` any number.
- Attributes: `Protected`.
