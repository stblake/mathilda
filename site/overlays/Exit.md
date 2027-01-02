### Worked examples

```mathematica
In[1]:= Hold[Exit[3]]  (* A valid call ends the session, so here it is only shown held *)
In[2]:= Hold[Exit[]] /. Exit -> Quit  (* When evaluated, a valid call becomes this call of Quit *)
In[3]:= Quiet[Exit["a"]]  (* The status must be an integer; otherwise Exit::intm is issued and the session goes on *)
In[4]:= Quiet[Check[Exit[2.5], "not an integer"]]
In[5]:= Quiet[Check[Exit[1, 2], "too many arguments"]]
In[6]:= finish[errors_] := Hold[Exit[n]] /. n -> Min[errors, 1]; {finish[0], finish[7]}  (* A script usually reports 0 for success and 1 for failure *)
In[7]:= Cases[Hold[If[bad, Exit[1]]; Exit[0]], HoldPattern[Exit[n_]] :> n, Infinity]  (* HoldPattern keeps the Exit in the pattern from being evaluated *)
In[8]:= Attributes[Exit]  (* The argument is evaluated, so Exit[1 - 1] has the status 0 *)
```

### Notes

- `Exit[]` ends the session with status 0 and `Exit[n]` with the status `n`. It does the same as `Quit`. The value of `$Epilog`, if there is one, is evaluated first.
- In a script run with `-file`, and in a file read with `Get`, nothing after the `Exit` is evaluated.
- An argument that is not an integer issues `Exit::intm`, and more than one argument issues `Exit::argt`. In both cases the call stays unevaluated and the session continues.
- The pipe protocol used by notebooks ignores the request.
- Attributes: `Protected`.
