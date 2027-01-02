# ParallelEvaluate

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

_No description available._

## Examples (5)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (5)

One result per subkernel, and there are none

```mathematica
In[1]:= ParallelEvaluate[$KernelID]
Out[1]= {}
```

The expression is not evaluated at all

```mathematica
In[2]:= c = 0; ParallelEvaluate[c = 1]; c
Out[2]= 0
```

The kernel-list form

```mathematica
In[3]:= ParallelEvaluate[$KernelID, Kernels[]]
Out[3]= {}
```

At most two arguments

```mathematica
In[4]:= Check[ParallelEvaluate[1, 2, 3], "argt"]
Out[4]= "argt"
```

```mathematica
In[5]:= Attributes[ParallelEvaluate]
Out[5]= {HoldFirst, Protected}
```

## Implementation notes

**Algorithm.** `ParallelEvaluate[expr]` evaluates `expr` on every parallel subkernel and gives the list of their results. Mathilda has none, so `builtin_parallelevaluate` returns the empty list `{}` for one or two arguments without ever evaluating `expr`: the head is `HoldFirst`, and the builtin never calls the evaluator on it. A second argument (a kernel list) is evaluated normally and ignored.

**Data structures.** None: the result is a fresh empty `List`.

**Complexity / limits.** O(1). Side effects in `expr` never happen, which is the faithful result for zero subkernels but differs from running `expr` once locally. More than two arguments is `ParallelEvaluate::argt` (from the arity table), and the call stays unevaluated. `HoldFirst`, `Protected`.

**Attributes:** `HoldFirst`, `Protected`.

## References

**See also:** [ParallelTable](../../control-flow/ParallelTable/), [Kernels](../../control-flow/Kernels/), [LaunchKernels](../../control-flow/LaunchKernels/), [DistributeDefinitions](../../control-flow/DistributeDefinitions/), [$KernelCount](../../expression-information/$KernelCount/), [$KernelID](../../expression-information/$KernelID/), [HoldAll](../../expression-information/HoldAll/), [HoldFirst](../../expression-information/HoldFirst/)

- Source: [`src/parallel.c`](https://github.com/stblake/mathilda/blob/main/src/parallel.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_audit_control_flow.c`](https://github.com/stblake/mathilda/blob/main/tests/test_audit_control_flow.c)
- Tests: [`tests/test_parallel.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parallel.c)

## Notes & additional examples

### Notes

- `ParallelEvaluate[expr]` would evaluate `expr` on every parallel subkernel and list the results. Mathilda has no subkernels, so the result is `{}` and `expr` is never evaluated: any side effects in it do not happen.
- `ParallelEvaluate[expr, kernels]` also gives `{}`. More than two arguments is `ParallelEvaluate::argt`, and the call stays unevaluated.
- Attributes: `HoldFirst`, `Protected`.
- See also: `Kernels`, `ParallelMap`, `ParallelTable`, `DistributeDefinitions`.
