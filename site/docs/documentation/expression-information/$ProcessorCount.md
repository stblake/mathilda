# $ProcessorCount

!!! success "Status: Stable"
    documented, exercised by the test suite and/or worked examples, with no known limitations recorded.

## Description

**`$ProcessorCount`**

gives the number of processor cores available on the computer system on which Mathilda is being run (logical processors online, as the parallel kernels count them). It is used by Parallelize and other parallel functions.

## Examples (3)

Every input below was run against the current Mathilda build and its output recorded.

### Applications (3)

A positive integer; the actual count depends on the machine

```mathematica
In[1]:= IntegerQ[$ProcessorCount] && $ProcessorCount >= 1
Out[1]= True
```

Fixed for the session

```mathematica
In[2]:= Attributes[$ProcessorCount]
Out[2]= {Protected}
```

Processors are counted even though no subkernels run

```mathematica
In[3]:= $ProcessorCount >= $KernelCount
Out[3]= True
```

## Implementation notes

**Algorithm.** `meminfo_init` calls `meminfo_processor_count` once at startup and stores the result as a `Protected` OwnValue. The count is `sysctlbyname("hw.logicalcpu")` on macOS, `sysconf(_SC_NPROCESSORS_ONLN)` on Linux and `GetSystemInfo` on Windows, clamped to at least 1. These are logical processors (hardware threads), the same count Mathilda's threaded kernels (`src/linalg/mp_parallel.c`, `fi_par.c`) use to size their pools.

**Data structures.** One integer OwnValue.

**Complexity / limits.** O(1) at use. The value is read once, so a change in CPU availability during the session (hot-plug, affinity) is not seen. It is independent of `$KernelCount`, which is always 0.

**Attributes:** `Protected`.

## References

**See also:** [Protected](../../expression-information/Protected/)

- Source: [`src/meminfo.c`](https://github.com/stblake/mathilda/blob/main/src/meminfo.c)
- Specification: [`docs/spec/builtins/expression-information.md`](https://github.com/stblake/mathilda/blob/main/docs/spec/builtins/expression-information.md)

## Notes & additional examples

### Notes

- `$ProcessorCount` is the number of logical processors online, read once at startup by `meminfo_processor_count` and never less than 1. It counts hardware threads, not physical cores, which is how Mathilda's own threaded kernels size their thread pools.
- It is `Protected`. Its value differs between machines, so test it rather than printing it.
- It is unrelated to `$KernelCount`, which is always `0`.
