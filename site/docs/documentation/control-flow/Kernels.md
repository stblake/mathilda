# Kernels

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

_No description available._

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

The running subkernels: none

```mathematica
In[1]:= Kernels[]
Out[1]= {}
```

```mathematica
In[2]:= Length[Kernels[]] == $KernelCount
Out[2]= True
```

Launching does not add any

```mathematica
In[3]:= Quiet[LaunchKernels[2]]; Kernels[]
Out[3]= {}
```

Code that checks for subkernels takes its serial branch

```mathematica
In[4]:= If[Kernels[] === {}, "serial", "parallel"]
Out[4]= "serial"
```

```mathematica
In[5]:= Attributes[Kernels]
Out[5]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_kernels` returns the list of running parallel subkernels. Mathilda never launches any, so `Kernels[]` is always `{}`. Any argument leaves the call unevaluated.

**Data structures.** None: a fresh empty `List`.

**Complexity / limits.** O(1). Consistent with `$KernelCount` (`0`) and with `LaunchKernels`, which launches nothing, so code that tests `Kernels[] === {}` or `Length[Kernels[]]` takes its serial branch. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [ParallelTable](../../control-flow/ParallelTable/), [ParallelEvaluate](../../control-flow/ParallelEvaluate/), [LaunchKernels](../../control-flow/LaunchKernels/), [DistributeDefinitions](../../control-flow/DistributeDefinitions/), [$KernelCount](../../expression-information/$KernelCount/), [$KernelID](../../expression-information/$KernelID/), [HoldAll](../../expression-information/HoldAll/), [HoldFirst](../../expression-information/HoldFirst/)

- Source: [`src/parallel.c`](https://github.com/stblake/mathilda/blob/main/src/parallel.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_protected.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_protected.c)
- Tests: [`tests/test_parallel.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parallel.c)

## Notes & additional examples

### Notes

- Mathilda has no parallel subkernels: `Kernels[]` is always `{}`, `$KernelCount` is `0` and `$KernelID` is `0`.
- `Kernels` takes no arguments, and any argument leaves the call unevaluated.
- Attributes: `Protected`.
- See also: `LaunchKernels`, `ParallelEvaluate`, `ParallelMap`, `DistributeDefinitions`.
