### Worked examples

```mathematica
In[1]:= Options[Dialog]  (* the two options and their defaults *)
```

```mathematica
In[1]:= Attributes[Dialog]  (* HoldAll: the argument and options are not evaluated before the dialog opens *)
```

```mathematica
In[1]:= Hold[Dialog[x + 1, DialogSymbols :> {x = 10}]] // FullForm  (* the call shape, with a local x starting at 10 *)
```

```mathematica
In[1]:= $IgnoreEOF  (* an end of input ends a dialog by default *)
```

```mathematica
In[1]:= StringQ[Information[Dialog]]  (* the usage text documents the exit rules *)
```

### Notes

- `Dialog[]` and `Dialog[expr]` open a nested session inside an evaluation, reading lines from the terminal (or from stdin under `-file`). The input `Return[x]` exits with value `x`. `Return[]`, or an end of input, exits with the value of the last line, which is `Null` if no line ran. Only an input that *is* `Return[...]` exits.
- On entry, `$Line`, `$MessageList`, `$Epilog` and the `DialogSymbols` are localised, then `DialogProlog` runs, then `expr` is evaluated and becomes the first `Out`. Numbering continues from `$Line` and reverts on exit. Each dialog line is its own top level, so an uncaught `Throw`, `Abort[]` or `Break[]` does not leave the dialog.
- With no input source (the notebook pipe protocol that runs these examples, or an embedding host), a dialog sees an end of input at once. It localises, runs `DialogProlog`, evaluates `expr` and returns its value without prompting, which is why no example here calls it.
- Messages: `Dialog::nonopt`, `Dialog::optx`, `Dialog::lvlist`, `Dialog::lvsym`, `Dialog::dup`; each leaves the call unevaluated. Attributes: `HoldAll`, `Protected`.
- See also: `DialogSymbols`, `DialogProlog`, `$IgnoreEOF`, `Return`, `Block`.
