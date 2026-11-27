### Worked examples

```mathematica
In[1]:= h /: MakeBoxes[h[x_], StandardForm] := RowBox[{"h", x}]; MakeBoxes[h[1], StandardForm]  (* a tagged box rule is used when MakeBoxes is called *)
```

```mathematica
In[1]:= FormatValues[h]  (* the rule is kept among the display rules of h *)
```

```mathematica
In[1]:= h[1]  (* there is no box typesetting, so the REPL output is not rendered through the box rule *)
```

```mathematica
In[1]:= MakeBoxes[q[1], StandardForm]  (* without a box rule the call stays unevaluated *)
```

```mathematica
In[1]:= Attributes[MakeBoxes]  (* the argument is held completely *)
```

### Notes

- `MakeBoxes[expr, form]` evaluates through a box rule stored with `tag /: MakeBoxes[...] := boxes` in the tag's `FormatValues`; otherwise it stays unevaluated.
- There is no box typesetting, so box rules are stored and returned by `MakeBoxes` but never used to render output. The `Format[..., form]` pairs a `Format` assignment installs are the printer's and are skipped here.
- An untagged `MakeBoxes[...] := ...` is an ordinary DownValue of `MakeBoxes`.
- Attributes: `HoldAllComplete`.
