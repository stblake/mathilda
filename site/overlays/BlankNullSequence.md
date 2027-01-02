### Worked examples

```mathematica
In[1]:= {MatchQ[f[], f[___]], MatchQ[f[1, 2], f[___]]}  (* Any number of arguments, also none *)
In[2]:= {MatchQ[{}, {___}], MatchQ[{}, {__}]}  (* The difference from the double blank *)
In[3]:= {1, 5, x, 2, 7} /. {a___, x, b___} :> {{a}, {b}}  (* Cutting a list at an element *)
In[4]:= opt[x_, rest___] := {x, {rest}}; {opt[1], opt[1, 2, 3]}  (* Optional further arguments *)
In[5]:= MatchQ[{3, 5, 4}, {___, x_, y_, ___} /; x > y]  (* Somewhere two neighbours are in falling order *)
In[6]:= ReplaceList[{a, b}, {x___, y___} :> {{x}, {y}}]  (* The parts may be empty *)
In[7]:= {3, 1, 3, 2, 1} //. {u___, v_, w___, v_, z___} :> {u, v, w, z}  (* Removing repeated elements *)
In[8]:= Cases[{g[], g[1], g[1, a]}, g[___Integer]]  (* With a head: the condition holds trivially for no argument *)
In[9]:= MemberQ[{{1, 2}, {5, 0}, {0, 3}}, {___, 0, ___}]
In[10]:= StringReplace["f(x) = 1 [old]", " [" ~~ ___ ~~ "]" -> ""]  (* In string patterns: any number of characters *)
In[11]:= FullForm[x___]
In[12]:= Attributes[BlankNullSequence]
```

### Notes

- `___` is `BlankNullSequence[]` and `___h` is `BlankNullSequence[h]`. It matches any number of neighbouring arguments or list elements, including none.
- If `x___` matches nothing, `x` is an empty sequence: `f[x]` becomes `f[]` and `{x}` becomes `{}`.
- If several divisions are possible, the shortest one for the first sequence is tried first. `Longest` changes that.
- Attributes: `Protected`.
