### Worked examples

```mathematica
In[1]:= ap = 0; CheckAbort[AbortProtect[Abort[]; ap = 1]; ap = 2, {"aborted", ap}]  (* the protected body finishes, then the abort skips the rest *)
```

```mathematica
In[1]:= CheckAbort[AbortProtect[2 + 3], "never"]  (* with no abort it is transparent *)
```

```mathematica
In[1]:= log = {}; CheckAbort[AbortProtect[AbortProtect[Abort[]; AppendTo[log, 1]]; AppendTo[log, 2]]; AppendTo[log, 3], log]  (* nested: the abort waits for the outermost protection *)
```

```mathematica
In[1]:= AbortProtect[CheckAbort[Abort[], "caught inside"]; "rest runs"]  (* a CheckAbort inside absorbs the abort it catches *)
```

```mathematica
In[1]:= done = False; MemoryConstrained[AbortProtect[Range[10^5]; done = True], 10^4, {"constraint", done}]  (* a constraint abort also waits for the protected body *)
```

```mathematica
In[1]:= done = False; MemoryConstrained[Range[10^5]; done = True, 10^4, {"constraint", done}]  (* without the protection the body is cut short *)
```

```mathematica
In[1]:= Attributes[AbortProtect]
```

### Notes

- `AbortProtect[expr]` evaluates `expr` to completion even if `Abort[]` is called inside it, where `Abort[]` then yields `Null`. The recorded abort takes effect when the outermost `AbortProtect` returns.
- An interactive Ctrl-C, and a `MemoryConstrained` or `TimeConstrained` abort raised inside the body, are deferred the same way. A constraint opened inside the protected body still fires normally within it.
- A `CheckAbort` inside the body runs its own body unprotected and absorbs the abort it catches, so nothing is left pending afterwards.
- Attributes: `HoldAll`, `Protected`.
- See also: `Abort`, `CheckAbort`, `MemoryConstrained`, `TimeConstrained`.
