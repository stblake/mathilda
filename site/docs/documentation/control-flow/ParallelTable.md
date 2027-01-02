# ParallelTable

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

_No description available._

## Examples (7)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (7)

The same result as Table

```mathematica
In[1]:= ParallelTable[i^2, {i, 5}]
Out[1]= {1, 4, 9, 16, 25}
```

Several iterators

```mathematica
In[2]:= ParallelTable[i + j, {i, 2}, {j, 3}]
Out[2]= {{2, 3, 4}, {3, 4, 5}}
```

A later iterator may depend on an earlier one

```mathematica
In[3]:= ParallelTable[{i, j}, {i, 2}, {j, i}]
Out[3]= {{{1, 1}}, {{2, 1}, {2, 2}}}
```

Options that steer subkernels are ignored

```mathematica
In[4]:= ParallelTable[Prime[k], {k, 5}, Method -> "FinestGrained"]
Out[4]= {2, 3, 5, 7, 11}
```

The iterator is local, as in Table

```mathematica
In[5]:= i = 7; ParallelTable[i, {i, 3}]
Out[5]= {1, 2, 3}
```

```mathematica
In[6]:= i
Out[6]= 7

In[7]:= Attributes[ParallelTable]
Out[7]= {HoldAll, Protected}
```

## Implementation notes

**Algorithm.** `builtin_paralleltable` (`HoldAll`, like `Table`) rebuilds the held call as `Table[body, iterators...]` with `rebuild_without_options`, dropping trailing option rules (`Method`, `DistributedContexts`, ...). The evaluator then evaluates the `Table`. The body and iterators reach `Table` still unevaluated, so iterator scoping, the auto-compiled and packed fast paths, and every other `Table` behaviour carry over unchanged.

**Data structures.** A new `Table` node holding copies of the held arguments.

**Complexity / limits.** The cost of the equivalent `Table`. Nothing runs in parallel, because Mathilda has no subkernels. A single positional argument is required; with none, the call stays unevaluated. `HoldAll`, `Protected`.

**Attributes:** `HoldAll`, `Protected`.

## References

**See also:** [ParallelEvaluate](../../control-flow/ParallelEvaluate/), [Kernels](../../control-flow/Kernels/), [LaunchKernels](../../control-flow/LaunchKernels/), [DistributeDefinitions](../../control-flow/DistributeDefinitions/), [$KernelCount](../../expression-information/$KernelCount/), [$KernelID](../../expression-information/$KernelID/), [HoldAll](../../expression-information/HoldAll/), [HoldFirst](../../expression-information/HoldFirst/)

- Source: [`src/parallel.c`](https://github.com/stblake/mathilda/blob/main/src/parallel.c)
- Specification: [`docs/spec/builtins/control-flow.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/control-flow.md)
- Tests: [`tests/test_parallel.c`](https://github.com/stblake/mathilda/blob/main/tests/test_parallel.c)

## Notes & additional examples

### Notes

- Mathilda runs a single kernel, so `ParallelTable[body, iterators...]` is evaluated as `Table[body, iterators...]` and gives the same result, iterator scoping and fast paths included. Nothing runs in parallel.
- Trailing options such as `Method` and `DistributedContexts` only control how work would be split among subkernels, and they are dropped.
- Attributes: `HoldAll`, `Protected`.
- See also: `Table`, `ParallelMap`, `ParallelEvaluate`, `Kernels`.
