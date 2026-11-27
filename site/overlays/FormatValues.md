### Worked examples

```mathematica
In[1]:= Format[pt[x_]] := "P"; FormatValues[pt] // Length  (* an untagged Format installs two rules: a MakeBoxes pair and the plain rule the printer uses *)
```

```mathematica
In[1]:= pt[1]  (* the plain rule in action *)
```

```mathematica
In[1]:= FormatValues[pt] = {}; pt[1]  (* assigning an empty list removes every display rule *)
```

```mathematica
In[1]:= h /: MakeBoxes[h[x_], StandardForm] := RowBox[{"h", x}]; FormatValues[h]  (* a tagged MakeBoxes definition is stored here, never in UpValues *)
```

```mathematica
In[1]:= UpValues[h]  (* nothing went to UpValues *)
```

```mathematica
In[1]:= FormatValues[Plus]  (* a symbol with no display rules gives an empty list *)
```

```mathematica
In[1]:= FormatValues["h"]  (* a string naming an existing symbol is accepted *)
```

### Notes

- `FormatValues[s]` lists the display rules of `s` as `HoldPattern[lhs] :> rhs`. An untagged `Format[lhs] := rhs` stores two: `MakeBoxes[lhs, FormatType_] :> Format[rhs, FormatType]` and the plain `lhs :> rhs` the printer applies.
- `FormatValues[s] = {...}` replaces the list, and `Clear`/`ClearAll` remove it. `s /: MakeBoxes[...] := ...` and `s /: Format[...] := ...` store here, not in `UpValues`.
- The printer applies format rules inside `HoldPattern` too, so a listing whose plain rule matches its own left-hand side (for example a pattern `f[t_]` against `Format[f[t_]] := ...`) shows that left-hand side in its formatted form.
- Attributes: `HoldAll`, `Protected`.
