### Worked examples

```mathematica
In[1]:= g[x_] := x^2; SetAttributes[g, ReadProtected]; Definition[g]  (* The rule is not shown *)
In[2]:= g[3]  (* Evaluation is not affected *)
In[3]:= DownValues[g]  (* The rules can still be read as an expression *)
In[4]:= ClearAttributes[g, ReadProtected]; Definition[g]  (* Visible again *)
In[5]:= h[x_] := x + 1; SetAttributes[h, {Protected, ReadProtected}]; Definition[h]  (* Typical for a finished package function *)
```

### Notes

`ReadProtected` is an attribute. `Definition[s]`, `?s` and `??s` then show the usage message, the
attributes, the default values and the options of `s`, but not its rules. It keeps long
definitions off the screen. It is not a security measure: `DownValues[s]` and the related
functions still return the rules. No builtin Mathilda symbol has it.
