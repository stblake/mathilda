### Worked examples

```mathematica
In[1]:= TimeConstrained[While[True], 0.05]  (* The time limit stopped the loop *)
In[2]:= TimeConstrained[While[True], 0.05, "too slow"]  (* A third argument replaces $Aborted *)
In[3]:= MemoryConstrained[Range[10^7]; 1, 1000]  (* The same for a limit in bytes *)
In[4]:= {1, Abort[], 2}  (* An abort ends the whole input, not only the element *)
In[5]:= CheckAbort[Abort[]; 1, "stopped"]  (* CheckAbort catches it before it becomes $Aborted *)
In[6]:= tryFor[t_] := If[TimeConstrained[Pause[0.3]; "done", t] === $Aborted, "timed out", "finished"]; {tryFor[0.05], tryFor[5]}  (* Testing for it *)
In[7]:= Attributes[$Aborted]
```

### Notes

- `$Aborted` is a symbol without a value. It is the result of an input stopped by `Abort[]` or by an interrupt (Ctrl-C), and of `TimeConstrained` and `MemoryConstrained` when their limit is reached and no replacement was given.
- Returning `$Aborted` from a function does not abort anything; `Abort[]` does.
- Attributes: `Locked`, `Protected`.
