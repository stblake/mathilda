### Worked examples

```mathematica
In[1]:= f::m = "message `1`"; Check[Message[f::m, 1]; ok, caught]  (* while on, Check sees the message *)
```

```mathematica
In[1]:= Off[f::m]; Check[Message[f::m, 1]; ok, caught]  (* switched off, it is neither printed nor seen by Check *)
```

```mathematica
In[1]:= Off[Power::infy]; Check[1/0, caught]  (* works for builtin messages too *)
```

```mathematica
In[1]:= On[Power::infy]; Off[General::infy]; Check[1/0, caught]  (* General::tag switches tag off for every symbol *)
```

```mathematica
In[1]:= On[General::infy]; g::a = "a"; g::b = "b"; Off[g]; Check[Message[g::a]; Message[g::b]; ok, caught]  (* a bare symbol switches off all of its messages *)
```

```mathematica
In[1]:= On[g]; Off[{f::m, g::a}]; {Check[Message[f::m, 2]; 1, 0], Check[Message[g::a]; 1, 0]}  (* a list of specs *)
```

```mathematica
In[1]:= Check[Off["Global`*"], "unsupported"]  (* message groups are not supported: Off::mgre *)
```

### Notes

- `Off[sym::tag]` switches a message off for the rest of the session. It is not printed, not seen by `Check`, and not added to `$MessageList`. This applies to messages from builtins as well as from `Message`.
- `Off[General::tag]` switches `tag` off under every symbol, and `Off[sym]` switches off every message of `sym`. `Off[s1, s2, ...]` and `Off[{s1, ...}]` take several specs. Message-group strings are not supported (`Off::mgre`).
- `Off` is session-wide, whereas `Quiet` covers a single evaluation. `Off[General::stop]` lifts the limit of three printings of one message per calculation.
- Attributes: `HoldAll`, `Protected`. Returns `Null`.
- See also: `On`, `Quiet`, `Check`, `Message`, `$MessageList`.
