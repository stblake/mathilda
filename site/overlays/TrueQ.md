### Worked examples

```mathematica
In[1]:= {TrueQ[True], TrueQ[False], TrueQ[x]}  (* Anything but True gives False *)
In[2]:= TrueQ[1 < 2]  (* The argument is evaluated first *)
In[3]:= {TrueQ[a == b], a == b}  (* An undecided test counts as not true *)
In[4]:= {If[flag, "on", "off"], If[TrueQ[flag], "on", "off"]}  (* With TrueQ an If always chooses a branch *)
In[5]:= f[x_] := "verbose" /; TrueQ[$verbose]; f[x_] := "short"; {f[1], Block[{$verbose = True}, f[1]]}  (* A switch that is off unless it is set *)
In[6]:= TrueQ[{True, True}]  (* A list is not the symbol True *)
In[7]:= TrueQ[Sin[x]^2 + Cos[x]^2 == 1]  (* False means not known to be true: this equation is an identity *)
In[8]:= TrueQ[Simplify[Sin[x]^2 + Cos[x]^2 == 1]]
In[9]:= Select[{1, a, 5, b}, TrueQ[# > 2] &]
In[10]:= Attributes[TrueQ]
```

### Notes

- `TrueQ[expr]` is `True` if `expr` evaluates to the symbol `True`, and `False` in every other case. It never stays unevaluated.
- `If` with an undecided condition stays unevaluated; `TrueQ` around the condition sends such cases to the second branch. Note that `False` then also covers "could not be decided".
- Attributes: `Protected`.
