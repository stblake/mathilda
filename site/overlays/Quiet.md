### Worked examples

```mathematica
In[1]:= Quiet[1/0]  (* The value is unchanged; the message Power::infy is not shown *)
In[2]:= Quiet[{1/0, Log[0]}]  (* All messages of the evaluation are silenced *)
In[3]:= Quiet[1/0, Power::infy]  (* Only the named message *)
In[4]:= Quiet[1/0, {Power::infy, Power::indet}]  (* Or a list of names *)
In[5]:= Quiet[1/0, General::infy]  (* With General the tag is silenced for every function *)
In[6]:= Quiet[Check[1/0, "caught"]]  (* A Check inside still notices the message *)
In[7]:= Check[Quiet[1/0]; "fine", "caught"]  (* A Check outside does not *)
In[8]:= Check[Quiet[1/0, Sin::argx]; "fine", "caught"]  (* Here another message was silenced, so Check sees this one *)
In[9]:= safeDiv[a_, b_] := Quiet[Check[a/b, $Failed]]; {safeDiv[6, 3], safeDiv[1, 0]}  (* The usual combination: a failure value and no output *)
In[10]:= Quiet[x + 1]  (* Without messages it has no effect *)
In[11]:= Attributes[Quiet]  (* The argument must be held until the messages are switched off *)
```

### Notes

- `Quiet[expr]` and `Quiet[expr, All]` evaluate `expr` with all messages silenced. `Quiet[expr, spec]` silences `f::tag`, `General::tag` or a list of such names, and `Quiet[expr, None]` silences nothing.
- A specification that is none of these issues `Quiet::anmlist` and the call stays unevaluated.
- Text written by `Print` is not a message and still appears.
- The effect ends with the evaluation, also when it is left by `Throw` or `Abort`.
- Attributes: `HoldAll`, `Protected`.
