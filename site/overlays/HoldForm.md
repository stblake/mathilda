### Worked examples

```mathematica
In[1]:= HoldForm[1 + 1]  (* Kept unevaluated and displayed without the wrapper *)
In[2]:= FullForm[HoldForm[1 + 1]]  (* The wrapper is there *)
In[3]:= ReleaseHold[HoldForm[1 + 1]]  (* Remove it and evaluate *)
In[4]:= HoldForm[Integrate[x^2, x]] == Integrate[x^2, x]  (* A statement whose left side is not computed *)
In[5]:= Table[HoldForm[a b] /. {a -> i, b -> i + 1}, {i, 3}]  (* Products shown but not multiplied *)
In[6]:= Table[With[{i = i}, HoldForm[i^2] -> i^2], {i, 3}]  (* With inserts a value into the held form *)
In[7]:= HoldForm[1 + 1] + 1  (* The wrapper stays in a larger expression, so nothing is added *)
In[8]:= ToString[HoldForm[2 + 3]]  (* As text *)
```

### Notes

`HoldForm[expr]` is displayed as `expr` and is not evaluated. Use it to show a formula beside its
value, or to show intermediate steps. Because the wrapper is invisible in output, a result that
looks as if it should simplify further may contain `HoldForm`; `FullForm` shows it and
`ReleaseHold` removes it. Use `Hold` when the wrapper should be seen.
