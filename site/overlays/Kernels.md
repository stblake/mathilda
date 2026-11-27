### Worked examples

```mathematica
In[1]:= Kernels[]  (* the running subkernels: none *)
```

```mathematica
In[1]:= Length[Kernels[]] == $KernelCount
```

```mathematica
In[1]:= Quiet[LaunchKernels[2]]; Kernels[]  (* launching does not add any *)
```

```mathematica
In[1]:= If[Kernels[] === {}, "serial", "parallel"]  (* code that checks for subkernels takes its serial branch *)
```

```mathematica
In[1]:= Attributes[Kernels]
```

### Notes

- Mathilda has no parallel subkernels: `Kernels[]` is always `{}`, `$KernelCount` is `0` and `$KernelID` is `0`.
- `Kernels` takes no arguments, and any argument leaves the call unevaluated.
- Attributes: `Protected`.
- See also: `LaunchKernels`, `ParallelEvaluate`, `ParallelMap`, `DistributeDefinitions`.
