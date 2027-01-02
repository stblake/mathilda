### Worked examples

```mathematica
In[1]:= ReleaseHold[Hold[1 + 1]]  (* Remove the wrapper and evaluate *)
In[2]:= ReleaseHold /@ {Hold[1 + 2], HoldForm[2 + 3], HoldComplete[3 + 4]}  (* The hold wrappers *)
In[3]:= ReleaseHold[f[Hold[1 + 2], 5]]  (* Wrappers inside an expression are removed too *)
In[4]:= ReleaseHold[Hold[Hold[1 + 1]]]  (* Only the outer layer *)
In[5]:= ReleaseHold[g[Hold[1 + 1, 2 + 2]]]  (* Several held arguments are spliced in *)
In[6]:= ReleaseHold[Hold[x + x] /. x -> 3]  (* Change a held expression, then evaluate it *)
In[7]:= ReleaseHold[Hold[Plus][1, 2]]  (* A held head *)
In[8]:= ReleaseHold[42]  (* Nothing to remove *)
```

### Notes

`ReleaseHold[expr]` removes the wrappers `Hold`, `HoldForm`, `HoldComplete` and `HoldPattern` from
`expr`, at any depth, and the result is evaluated. What was inside a removed wrapper is not
searched again, so nested wrappers lose one layer per call. `Unevaluated` is not removed.
