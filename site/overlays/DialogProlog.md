### Worked examples

```mathematica
In[1]:= Options[Dialog, DialogProlog]  (* the default does nothing *)
```

```mathematica
In[1]:= SetOptions[Dialog, DialogProlog :> Print["entering a dialog"]]  (* a session-wide default prolog *)
```

```mathematica
In[1]:= SetOptions[Dialog, DialogProlog -> Null]  (* back to the default *)
```

```mathematica
In[1]:= Hold[Dialog[DialogProlog :> (start = AbsoluteTime[])]] // FullForm  (* a prolog that records when the dialog opened *)
```

```mathematica
In[1]:= Attributes[DialogProlog]
```

```mathematica
In[1]:= Context[DialogProlog]
```

### Notes

- `DialogProlog :> expr` is an option of `Dialog`: `expr` is evaluated once, after `$Line`, `$MessageList`, `$Epilog` and the `DialogSymbols` have been localised and before the dialog's argument. A prolog that assigns a `DialogSymbols` variable therefore sets the local value.
- `Dialog` is `HoldAll`, so the prolog is not evaluated before the dialog starts with either `->` or `:>`. If the same option is given twice, the first setting wins, and `Options[Dialog]` supplies the default (`Null`, which is skipped).
- A `Throw` or abort out of the prolog leaves `Dialog` before it prompts and propagates to the caller.
- Attributes: `Protected`.
- See also: `Dialog`, `DialogSymbols`, `$IgnoreEOF`.
