### Worked examples

```mathematica
In[1]:= DistributeDefinitions[f, g]  (* there is no subkernel to distribute to *)
```

```mathematica
In[1]:= f[x_] := x^2; DistributeDefinitions[f]; ParallelMap[f, {1, 2, 3}]  (* the definitions are already where the parallel heads run *)
```

```mathematica
In[1]:= DistributeDefinitions[]
```

```mathematica
In[1]:= {$KernelCount, Kernels[]}  (* a single kernel, no subkernels *)
```

```mathematica
In[1]:= Attributes[DistributeDefinitions]
```

### Notes

- Mathilda runs a single kernel, so there are no subkernels to send definitions to. `DistributeDefinitions[s1, ...]` returns `{}` without evaluating its arguments, and the definitions stay in the only kernel, where `ParallelMap`, `ParallelTable` and the other parallel heads run serially.
- It is kept so that code written for several kernels runs unchanged.
- Attributes: `HoldAll`, `Protected`.
- See also: `ParallelMap`, `ParallelTable`, `ParallelEvaluate`, `Kernels`, `LaunchKernels`.
