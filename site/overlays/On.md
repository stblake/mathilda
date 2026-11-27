### Worked examples

```mathematica
In[1]:= f::m = "message `1`"; Off[f::m]; Check[Message[f::m, 1]; ok, caught]  (* switched off *)
```

```mathematica
In[1]:= On[f::m]; Check[Message[f::m, 1]; ok, caught]  (* On undoes the Off *)
```

```mathematica
In[1]:= Off[Power::infy]; On[Power::infy]; Check[1/0, caught]  (* builtin messages too *)
```

```mathematica
In[1]:= Off[f]; On[f::m]; Check[Message[f::m, 1]; ok, caught]  (* On only undoes the matching spec: Off[f] still applies *)
```

```mathematica
In[1]:= On[f]; Check[Message[f::m, 1]; ok, caught]
```

```mathematica
In[1]:= g::a = "a"; Off[f::m, g::a]; On[f::m, g::a]; {Check[Message[f::m, 2]; 1, 0], Check[Message[g::a]; 1, 0]}  (* several specs at once: both are back on, so each Check catches its message *)
```

### Notes

- `On[spec]` removes exactly the setting a matching `Off[spec]` made. Specs are `sym::tag`, `General::tag`, a bare symbol (all its messages), or a list of these.
- `On` does not override a broader `Off`: after `Off[f]`, `On[f::m]` leaves `f::m` off until `On[f]`, and likewise for `Off[General::m]` and `On[General::m]`.
- Turning on a message that was never off does nothing. Message-group strings are not supported (`On::mgre`).
- Attributes: `HoldAll`, `Protected`. Returns `Null`.
- See also: `Off`, `Quiet`, `Check`, `Message`.
