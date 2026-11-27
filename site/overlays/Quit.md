### Worked examples

```mathematica
In[1]:= Attributes[Quit]
```

```mathematica
In[1]:= Hold[If[done, Quit[]]] // FullForm  (* a conditional quit, held so it does not run *)
```

```mathematica
In[1]:= Head[Unevaluated[Quit[]]]
```

```mathematica
In[1]:= MatchQ[Hold[Quit[2]], Hold[Quit[_Integer]]]  (* the status form takes a machine integer *)
```

```mathematica
In[1]:= Context[Quit]
```

### Notes

- `Quit[]` ends the session with exit status 0, running `$Epilog` first. `Quit[n]` exits with status `n`, a machine integer. It works wherever it is evaluated: at the REPL (including inside `If`), in a `-file` script, and inside a file read with `Get`, where it ends the outer script too.
- `Quit[...]` stays unevaluated, so `CompoundExpression` and the loops stop at it as they stop at `Abort[]`. Nothing after it in the current input runs.
- A non-integer argument is `Quit::intm`, and more than one argument is `Quit::argt`; neither quits. A bare `Quit` symbol does nothing.
- The notebook pipe protocol ignores the request, so a cell cannot end its kernel. For the same reason, these examples only hold the expression.
- Attributes: `Protected`. See also: `Exit`, `$Epilog`, `Abort`.
