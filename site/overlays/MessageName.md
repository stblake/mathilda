### Worked examples

```mathematica
In[1]:= f::usage = "f[x] gives twice x."; f::usage  (* Define the description of a function and read it *)
In[2]:= FullForm[Hold[f::usage]]  (* What the operator :: stands for *)
In[3]:= f::neg = "The argument `1` is negative."; f[x_] := If[x < 0, Message[f::neg, x]; $Failed, 2 x]; {f[3], Quiet[f[-3]]}  (* A message of your own, suppressed here *)
In[4]:= Check[f[-3], "failed", f::neg]  (* React to one particular message *)
In[5]:= Quiet[f[-3], {f::neg}]  (* Suppress one particular message *)
In[6]:= StringTake[Sin::usage, 6]  (* Builtin functions have usage messages *)
In[7]:= f::other  (* A message that has no text stays as it is *)
In[8]:= f::neg =.; f::neg  (* Remove the definition *)
```

### Notes

`symbol::tag`, or `MessageName[symbol, "tag"]`, is the name of a message. Its value is the text, in which `` `1` ``,
`` `2` `` and so on stand for the arguments given to `Message`. The tag is written without quotes after
`::`. `usage` is the message that `?symbol` shows.

If a message has no text of its own, `Message` uses the text of `General::tag`. `Off[s::tag]` and `On[s::tag]` switch a message
off and on. `Quiet` and `Check` accept message names or lists of them.
