---
source: src/parallel.c
---
**Algorithm.** `builtin_launchkernels` accepts any arguments, emits `LaunchKernels::nopar` ("Parallel subkernels are not available; evaluation remains serial.") through the message funnel `mth_message`, and returns `{}`. No process or thread is started, so `Kernels[]` stays `{}` and `$KernelCount` stays `0` afterwards.

**Data structures.** None: a fresh empty `List`.

**Complexity / limits.** O(1). The message routes through the funnel, so `Quiet` silences it and `Check` sees it. Mathilda's own multithreading (packed-array kernels, linear algebra) does not go through subkernels and is not affected. `Protected`.
