### Worked examples

```mathematica
In[1]:= Hold[1 + 1]  (* The argument is kept as it was typed *)
In[2]:= ReleaseHold[Hold[1 + 1]]  (* Remove the wrapper and evaluate *)
In[3]:= Hold[1 + 1, 2 + 2]  (* Any number of arguments *)
In[4]:= x = 5; Hold[x + 1]  (* Values of symbols are not used *)
In[5]:= Hold[Evaluate[x + 1], x + 1]  (* Evaluate makes an exception for one argument *)
In[6]:= Hold[x^2 + x] /. HoldPattern[x] -> y  (* Replacement works inside; HoldPattern stops x from becoming 5 in the rule *)
In[7]:= Length[Hold[1 + 1, 2 + 2, 3 + 3]]  (* The parts can be counted and taken *)
In[8]:= Hold[1 + 1, 2 + 2][[{2}]]  (* Taking parts in a list keeps the head *)
In[9]:= Hold[Sequence[a, b]]  (* Sequence is still spliced; HoldComplete prevents that *)
In[10]:= Map[FullForm, Hold[a - b, a/b]]  (* The form in which input is stored, before evaluation *)
```

### Notes

`Hold[expr]` keeps `expr` unevaluated and displays the wrapper. The related wrappers are
`HoldForm`, which is not displayed, `HoldComplete`, which also stops `Sequence`, `Evaluate`
and upvalues, `HoldPattern` for patterns, and `Unevaluated`, which protects an argument for one
call only. `ReleaseHold` removes any of the first four.
