### Worked examples

```mathematica
In[1]:= Check[LaunchKernels[4], "message"]  (* it emits LaunchKernels::nopar *)
```

```mathematica
In[1]:= Quiet[LaunchKernels[4]]  (* and gives the empty list of launched kernels *)
```

```mathematica
In[1]:= Quiet[LaunchKernels[]]; {Kernels[], $KernelCount}  (* nothing was started *)
```

```mathematica
In[1]:= Attributes[LaunchKernels]
```

### Notes

- Mathilda runs a single kernel. `LaunchKernels[...]` starts nothing: it emits `LaunchKernels::nopar` ("Parallel subkernels are not available; evaluation remains serial.") and returns `{}` for any arguments.
- The message goes through the message system, so `Quiet` silences it and `Check` sees it.
- Attributes: `Protected`.
- See also: `Kernels`, `ParallelEvaluate`, `ParallelMap`, `ParallelTable`.
