---
source: src/parallel.c
---
**Algorithm.** `builtin_kernels` returns the list of running parallel subkernels. Mathilda never launches any, so `Kernels[]` is always `{}`. Any argument leaves the call unevaluated.

**Data structures.** None: a fresh empty `List`.

**Complexity / limits.** O(1). Consistent with `$KernelCount` (`0`) and with `LaunchKernels`, which launches nothing, so code that tests `Kernels[] === {}` or `Length[Kernels[]]` takes its serial branch. `Protected`.
