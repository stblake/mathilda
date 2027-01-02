### Worked examples

```mathematica
In[1]:= SetAttributes[f, {Listable, Locked}]; Attributes[f]  (* Lock a symbol after giving it its attributes *)
In[2]:= SetAttributes[f, Orderless]; Attributes[f]  (* A further change is refused with a message *)
In[3]:= ClearAttributes[f, Locked]; Attributes[f]  (* The lock cannot be removed *)
In[4]:= f[x_] := x^2; f[{1, 2, 3}]  (* Values can still be assigned, unless the symbol is also protected *)
In[5]:= Unprotect[True]  (* A builtin that is protected and locked; nothing is changed *)
```

### Notes

`Locked` is an attribute that fixes the attributes of a symbol for the rest of the session. After it
is set, `SetAttributes`, `ClearAttributes`, `Protect`, `Unprotect` and an assignment to
`Attributes[s]` are refused with a `locked` message. `ClearAll` and `Remove` are refused too, and
`Block` cannot localise the symbol. Values are not frozen by `Locked`; set `Protected` together
with it for that.

The builtin symbols that are locked include `True`, `False`, `List`, `I` and `Symbol`.
