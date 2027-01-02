# LaunchKernels

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

_No description available._

## Examples (9)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (9)

The message is LaunchKernels::nopar

```mathematica
In[1]:= Quiet[Check[LaunchKernels[4], "nothing was launched"]]
Out[1]= "nothing was launched"
```

The value is the list of launched kernels, which is empty

```mathematica
In[2]:= Quiet[LaunchKernels[4]]
Out[2]= {}
```

Nothing was started

```mathematica
In[3]:= Quiet[LaunchKernels[]]; {Kernels[], $KernelCount}
Out[3]= {{}, 0}
```

Any arguments are accepted, with the same result

```mathematica
In[4]:= Quiet[Length[LaunchKernels["localhost"]]]
Out[4]= 0
```

The parallel functions work without kernels: they evaluate one after the other

```mathematica
In[5]:= Quiet[ParallelMap[#^2 &, {1, 2, 3}]]
Out[5]= {1, 4, 9}
```

```mathematica
In[6]:= Quiet[ParallelTable[i^2, {i, 4}]]
Out[6]= {1, 4, 9, 16}
```

One result per kernel, so none

```mathematica
In[7]:= Quiet[ParallelEvaluate[1 + 1]]
Out[7]= {}
```

A program can test which case it is in

```mathematica
In[8]:= If[Quiet[LaunchKernels[2]] === {}, "serial", "parallel"]
Out[8]= "serial"
```

```mathematica
In[9]:= Attributes[LaunchKernels]
Out[9]= {Protected}
```

## Implementation notes

**Algorithm.** `builtin_launchkernels` accepts any arguments, emits `LaunchKernels::nopar` ("Parallel subkernels are not available; evaluation remains serial.") through the message funnel `mth_message`, and returns `{}`. No process or thread is started, so `Kernels[]` stays `{}` and `$KernelCount` stays `0` afterwards.

**Data structures.** None: a fresh empty `List`.

**Complexity / limits.** O(1). The message routes through the funnel, so `Quiet` silences it and `Check` sees it. Mathilda's own multithreading (packed-array kernels, linear algebra) does not go through subkernels and is not affected. `Protected`.

**Attributes:** `Protected`.

## References

**See also:** [ParallelTable](../../control-flow/ParallelTable/), [ParallelEvaluate](../../control-flow/ParallelEvaluate/), [Kernels](../../control-flow/Kernels/), [DistributeDefinitions](../../control-flow/DistributeDefinitions/), [$KernelCount](../../expression-information/$KernelCount/), [$KernelID](../../expression-information/$KernelID/), [HoldAll](../../expression-information/HoldAll/), [HoldFirst](../../expression-information/HoldFirst/)

- Source: [`src/parallel.c`](https://github.com/stblake/mathilda/blob/main/src/parallel.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_parallel.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parallel.c)

## Notes & additional examples

### Notes

- Mathilda runs a single kernel. `LaunchKernels[...]` starts nothing: it issues `LaunchKernels::nopar` and returns `{}` for any arguments.
- Programs written for several kernels still run, because `ParallelMap`, `ParallelTable` and the related functions evaluate serially.
- Some numerical functions on packed arrays use several threads on their own. That does not depend on `LaunchKernels`.
- Attributes: `Protected`. See also `Kernels`, `ParallelEvaluate`, `ParallelMap`, `ParallelTable`.
