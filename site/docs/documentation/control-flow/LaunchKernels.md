# LaunchKernels

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

_No description available._

## Examples (4)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (4)

It emits LaunchKernels::nopar

```mathematica
In[1]:= Check[LaunchKernels[4], "message"]
Out[1]= "message"
```

And gives the empty list of launched kernels

```mathematica
In[2]:= Quiet[LaunchKernels[4]]
Out[2]= {}
```

Nothing was started

```mathematica
In[3]:= Quiet[LaunchKernels[]]; {Kernels[], $KernelCount}
Out[3]= {{}, 0}
```

```mathematica
In[4]:= Attributes[LaunchKernels]
Out[4]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_launchkernels` accepts any arguments, emits `LaunchKernels::nopar` ("Parallel subkernels are not available; evaluation remains serial.") through the message funnel `mth_message`, and returns `{}`. No process or thread is started, so `Kernels[]` stays `{}` and `$KernelCount` stays `0` afterwards.

**Data structures.** None: a fresh empty `List`.

**Complexity / limits.** O(1). The message routes through the funnel, so `Quiet` silences it and `Check` sees it. Mathilda's own multithreading (packed-array kernels, linear algebra) does not go through subkernels and is not affected. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [ParallelTable](../../control-flow/ParallelTable/), [ParallelEvaluate](../../control-flow/ParallelEvaluate/), [Kernels](../../control-flow/Kernels/), [DistributeDefinitions](../../control-flow/DistributeDefinitions/), [$KernelCount](../../expression-information/$KernelCount/), [$KernelID](../../expression-information/$KernelID/), [HoldAll](../../expression-information/HoldAll/), [HoldFirst](../../other-advanced/HoldFirst/)

- Source: [`src/parallel.c`](https://github.com/stblake/mathilda/blob/main/src/parallel.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_parallel.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parallel.c)

## Notes & additional examples

### Notes

- Mathilda runs a single kernel. `LaunchKernels[...]` starts nothing: it emits `LaunchKernels::nopar` ("Parallel subkernels are not available; evaluation remains serial.") and returns `{}` for any arguments.
- The message goes through the message system, so `Quiet` silences it and `Check` sees it.
- Attributes: `Protected`.
- See also: `Kernels`, `ParallelEvaluate`, `ParallelMap`, `ParallelTable`.
