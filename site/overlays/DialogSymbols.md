### Worked examples

```mathematica
In[1]:= Options[Dialog, DialogSymbols]  (* the default: no local symbols *)
```

```mathematica
In[1]:= Hold[Dialog[x + 1, DialogSymbols :> {x = 10, y}]] // FullForm  (* x starts at 10, y starts with no value *)
```

```mathematica
In[1]:= SetOptions[Dialog, DialogSymbols :> {tmp}]  (* localise tmp in every dialog *)
```

```mathematica
In[1]:= SetOptions[Dialog, DialogSymbols -> {}]  (* back to the default *)
```

```mathematica
In[1]:= Attributes[DialogSymbols]
```

### Notes

- `DialogSymbols :> {x, y = y0, ...}` is an option of `Dialog`. The listed symbols get `Block`-style local values for the dialog (`y` starting at `y0`), and their outer values come back on exit, including when a `TimeConstrained` timeout unwinds through the dialog.
- The value must be a list of symbols and `sym = value` assignments, each symbol once. Otherwise `Dialog::lvlist` (not a list), `Dialog::lvsym` (a bad entry) or `Dialog::dup` (a repeated symbol) is emitted, and the `Dialog` call stays unevaluated.
- `$Line`, `$MessageList` and `$Epilog` are always localised, whatever this option says.
- Attributes: `Protected`.
- See also: `Dialog`, `DialogProlog`, `Block`.
