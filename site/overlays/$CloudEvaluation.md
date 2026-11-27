### Worked examples

```mathematica
In[1]:= $CloudEvaluation  (* a standalone kernel never runs in the cloud *)
```

```mathematica
In[1]:= If[TrueQ[$CloudEvaluation], "cloud", "local"]  (* the usual way a package branches on it *)
```

```mathematica
In[1]:= {$CloudEvaluation, $Notebooks, $FrontEnd}  (* the three session-environment flags together *)
```

```mathematica
In[1]:= Attributes[$CloudEvaluation]  (* a read-only system constant *)
```

### Notes

- `$CloudEvaluation` is always `False`: Mathilda has no cloud kernel. It exists so that packages which test it take their local code path.
- It is `Protected`. An assignment such as `$CloudEvaluation = True` emits `Set::wrsym` and the value stays `False`.
