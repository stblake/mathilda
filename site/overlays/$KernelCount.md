### Worked examples

```mathematica
In[1]:= $KernelCount  (* no parallel subkernels are ever launched *)
```

```mathematica
In[1]:= If[$KernelCount == 0, "serial", "parallel"]  (* the branch a package takes on a single kernel *)
```

```mathematica
In[1]:= {$KernelID, $KernelCount}  (* the main kernel has ID 0 and no subkernels *)
```

```mathematica
In[1]:= Attributes[$KernelCount]  (* a read-only system constant *)
```

### Notes

- `$KernelCount` is always `0`. Mathilda runs one kernel and does not launch subkernels.
- It is `Protected`. `$KernelCount = 3` emits `Set::wrsym` and the value stays `0`.
- It is not `$ProcessorCount`, which counts the logical processors on the machine.
