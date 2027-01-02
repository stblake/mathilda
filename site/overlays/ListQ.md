### Worked examples

```mathematica
In[1]:= ListQ[{1, 2, 3}]  (* A list *)
In[2]:= ListQ[{}]  (* The empty list too *)
In[3]:= ListQ[5]  (* A number is not a list *)
In[4]:= ListQ[f[1, 2]]  (* Another head *)
In[5]:= ListQ[Range[5]]  (* The argument is evaluated first *)
In[6]:= ListQ /@ {{1, {2}}, a + b, <|a -> 1|>}  (* Elements are not examined; an association is not a list *)
In[7]:= total[x_?ListQ] := Total[x]; total[x_] := x; {total[{1, 2, 3}], total[7]}  (* Separate treatment of lists *)
In[8]:= flat[x_] := If[ListQ[x], Join @@ (flat /@ x), {x}]; flat[{1, {2, {3, 4}}, 5}]  (* A recursive flatten *)
```

### Notes

`ListQ[expr]` gives `True` if the head of `expr` is `List`. It does not look at the elements;
use `VectorQ` for a list without sublists and `MatrixQ` for a rectangular list of lists. In a
pattern, `x_List` accepts the same expressions as `x_?ListQ`.
