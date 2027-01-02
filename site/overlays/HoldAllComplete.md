### Worked examples

```mathematica
In[1]:= SetAttributes[h, HoldAllComplete]; h[1 + 1]  (* Arguments are not evaluated *)
In[2]:= Attributes[HoldComplete]  (* The builtin wrapper with this attribute *)
In[3]:= SetAttributes[g, HoldAll]; {g[Evaluate[1 + 1]], h[Evaluate[1 + 1]]}  (* Evaluate works under HoldAll but not here *)
In[4]:= {g[Sequence[a, b]], h[Sequence[a, b]]}  (* Sequence is not spliced either *)
In[5]:= argc[x___] := Length[HoldComplete[x]]; SetAttributes[argc, HoldAllComplete]; argc[1/0, Sequence[a, b]]  (* Count arguments exactly as typed *)
```

### Notes

`HoldAllComplete` is an attribute. A function that has it receives its arguments exactly as
they were written: they are not evaluated, `Evaluate` and `Sequence` have no effect in them,
`Unevaluated` is not removed, and upvalues of the arguments are not used. Definitions of the
function itself still apply. `HoldAll` is the weaker form that most control structures have.
