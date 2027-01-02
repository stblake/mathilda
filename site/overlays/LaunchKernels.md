### Worked examples

```mathematica
In[1]:= Quiet[Check[LaunchKernels[4], "nothing was launched"]]  (* The message is LaunchKernels::nopar *)
In[2]:= Quiet[LaunchKernels[4]]  (* The value is the list of launched kernels, which is empty *)
In[3]:= Quiet[LaunchKernels[]]; {Kernels[], $KernelCount}  (* Nothing was started *)
In[4]:= Quiet[Length[LaunchKernels["localhost"]]]  (* Any arguments are accepted, with the same result *)
In[5]:= Quiet[ParallelMap[#^2 &, {1, 2, 3}]]  (* The parallel functions work without kernels: they evaluate one after the other *)
In[6]:= Quiet[ParallelTable[i^2, {i, 4}]]
In[7]:= Quiet[ParallelEvaluate[1 + 1]]  (* One result per kernel, so none *)
In[8]:= If[Quiet[LaunchKernels[2]] === {}, "serial", "parallel"]  (* A program can test which case it is in *)
In[9]:= Attributes[LaunchKernels]
```

### Notes

- Mathilda runs a single kernel. `LaunchKernels[...]` starts nothing: it issues `LaunchKernels::nopar` and returns `{}` for any arguments.
- Programs written for several kernels still run, because `ParallelMap`, `ParallelTable` and the related functions evaluate serially.
- Some numerical functions on packed arrays use several threads on their own. That does not depend on `LaunchKernels`.
- Attributes: `Protected`. See also `Kernels`, `ParallelEvaluate`, `ParallelMap`, `ParallelTable`.
