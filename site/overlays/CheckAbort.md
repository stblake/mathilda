### Worked examples

```mathematica
In[1]:= CheckAbort[Map[If[# == 2, Abort[], #] &, {1, 2, 3}], "aborted"]  (* the handler value replaces the aborted computation *)
```

```mathematica
In[1]:= CheckAbort[2 + 3, "never"]  (* without an abort, the value of the body *)
```

```mathematica
In[1]:= CheckAbort[x = 1; Abort[]; x = 2, x]  (* side effects before the abort remain *)
```

```mathematica
In[1]:= Catch[CheckAbort[Throw[7], "not an abort"]]  (* a Throw passes through *)
```

```mathematica
In[1]:= CheckAbort[CheckAbort[Abort[], "inner"], "outer"]  (* the default absorbs an Abort[] *)
```

```mathematica
In[1]:= CheckAbort[CheckAbort[Abort[], "inner", PropagateAborts -> True], "outer"]  (* PropagateAborts -> True passes it on after the handler *)
```

```mathematica
In[1]:= CheckAbort[TimeConstrained[CheckAbort[Pause[1], "inner"], 0.1, "timed out"], "outer"]  (* the default passes a timeout on to its TimeConstrained *)
```

```mathematica
In[1]:= r = {}; CheckAbort[CheckAbort[Abort[], Abort[]; AppendTo[r, "handler finished"]], r]  (* the handler itself is abort-protected *)
```

### Notes

- `CheckAbort[expr, failexpr]` gives the value of `expr`, or of `failexpr` if an abort occurs while `expr` runs. Scoping constructs inside `expr` are unwound before `failexpr` runs, and a `Throw` passes through unchanged.
- `failexpr` is abort-protected: an abort raised inside it waits until it ends and then propagates.
- `Options[CheckAbort]` is `{PropagateAborts -> Automatic}`. `True` re-raises the caught abort after `failexpr`, and `False` absorbs it. `Automatic` absorbs `Abort[]` and Ctrl-C but passes a `TimeConstrained`/`MemoryConstrained` abort on to the constraint that owns it. An absorbed timeout never fires again.
- Attributes: `HoldAll`, `Protected`.
- See also: `Abort`, `AbortProtect`, `Check`, `Catch`, `TimeConstrained`, `MemoryConstrained`.
