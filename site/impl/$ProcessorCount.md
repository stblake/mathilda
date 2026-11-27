---
source: src/meminfo.c
---
**Algorithm.** `meminfo_init` calls `meminfo_processor_count` once at startup and stores the result as a `Protected` OwnValue. The count is `sysctlbyname("hw.logicalcpu")` on macOS, `sysconf(_SC_NPROCESSORS_ONLN)` on Linux and `GetSystemInfo` on Windows, clamped to at least 1. These are logical processors (hardware threads), the same count Mathilda's threaded kernels (`src/linalg/mp_parallel.c`, `fi_par.c`) use to size their pools.

**Data structures.** One integer OwnValue.

**Complexity / limits.** O(1) at use. The value is read once, so a change in CPU availability during the session (hot-plug, affinity) is not seen. It is independent of `$KernelCount`, which is always 0.
