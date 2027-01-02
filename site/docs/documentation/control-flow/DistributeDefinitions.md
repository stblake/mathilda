# DistributeDefinitions

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

_No description available._

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

There is no subkernel to distribute to

```mathematica
In[1]:= DistributeDefinitions[f, g]
Out[1]= {}
```

The definitions are already where the parallel heads run

```mathematica
In[2]:= f[x_] := x^2; DistributeDefinitions[f]; ParallelMap[f, {1, 2, 3}]
Out[2]= {1, 4, 9}
```

```mathematica
In[3]:= DistributeDefinitions[]
Out[3]= {}
```

A single kernel, no subkernels

```mathematica
In[4]:= {$KernelCount, Kernels[]}
Out[4]= {0, {}}
```

```mathematica
In[5]:= Attributes[DistributeDefinitions]
Out[5]= {HoldAll, Protected}
```

## Implementation notes

**Algorithm.** `builtin_distributedefinitions` (`HoldAll`) would copy the definitions of its arguments to every subkernel. Mathilda has none, so it returns `{}` for any arguments without evaluating them. The definitions stay where they already are, in the only kernel, which is where `ParallelMap`, `ParallelTable` and the other parallel heads run.

**Data structures.** None: a fresh empty `List`.

**Complexity / limits.** O(1). Kept so that code written for a multi-kernel session runs unchanged. `HoldAll`, `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [ParallelTable](../../control-flow/ParallelTable/), [ParallelEvaluate](../../control-flow/ParallelEvaluate/), [Kernels](../../control-flow/Kernels/), [LaunchKernels](../../control-flow/LaunchKernels/), [$KernelCount](../../expression-information/$KernelCount/), [$KernelID](../../expression-information/$KernelID/), [HoldAll](../../expression-information/HoldAll/), [HoldFirst](../../expression-information/HoldFirst/)

- Source: [`src/parallel.c`](https://github.com/stblake/mathilda/blob/main/src/parallel.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_parallel.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parallel.c)

## Notes & additional examples

### Notes

- Mathilda runs a single kernel, so there are no subkernels to send definitions to. `DistributeDefinitions[s1, ...]` returns `{}` without evaluating its arguments, and the definitions stay in the only kernel, where `ParallelMap`, `ParallelTable` and the other parallel heads run serially.
- It is kept so that code written for several kernels runs unchanged.
- Attributes: `HoldAll`, `Protected`.
- See also: `ParallelMap`, `ParallelTable`, `ParallelEvaluate`, `Kernels`, `LaunchKernels`.
