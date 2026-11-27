### Worked examples

```mathematica
In[1]:= Attributes[Exit]
```

```mathematica
In[1]:= Hold[Exit[3]] // FullForm  (* exit with status 3, held so it does not run *)
```

```mathematica
In[1]:= Head[Unevaluated[Exit[]]]
```

```mathematica
In[1]:= Hold[Exit[3]] /. Exit -> Quit  (* a valid Exit call is rewritten to this Quit call when evaluated *)
```

### Notes

- `Exit[]` and `Exit[n]` are synonyms for `Quit[]` and `Quit[n]`: they end the session (status `n`, default 0) after running `$Epilog`. Evaluation rewrites a valid `Exit` call to `Quit`, which carries out the request.
- A non-integer argument emits `Exit::intm` and leaves `Exit[x]` unevaluated. More than one argument is `Exit::argt`. Neither ends the session.
- The notebook pipe protocol ignores the request, so these examples only hold the expression.
- Attributes: `Protected`. See also: `Quit`, `$Epilog`.
