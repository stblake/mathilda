### Worked examples

```mathematica
In[1]:= ParallelEvaluate[$KernelID]  (* one result per subkernel, and there are none *)
```

```mathematica
In[1]:= c = 0; ParallelEvaluate[c = 1]; c  (* the expression is not evaluated at all *)
```

```mathematica
In[1]:= ParallelEvaluate[$KernelID, Kernels[]]  (* the kernel-list form *)
```

```mathematica
In[1]:= Check[ParallelEvaluate[1, 2, 3], "argt"]  (* at most two arguments *)
```

```mathematica
In[1]:= Attributes[ParallelEvaluate]
```

### Notes

- `ParallelEvaluate[expr]` would evaluate `expr` on every parallel subkernel and list the results. Mathilda has no subkernels, so the result is `{}` and `expr` is never evaluated: any side effects in it do not happen.
- `ParallelEvaluate[expr, kernels]` also gives `{}`. More than two arguments is `ParallelEvaluate::argt`, and the call stays unevaluated.
- Attributes: `HoldFirst`, `Protected`.
- See also: `Kernels`, `ParallelMap`, `ParallelTable`, `DistributeDefinitions`.
