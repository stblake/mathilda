---
source: src/meminfo.c
---
**Algorithm.** `meminfo_init` calls `meminfo_physical` once. It uses `sysctlbyname("hw.memsize")` on macOS, `sysconf(_SC_PHYS_PAGES) * sysconf(_SC_PAGESIZE)` on Linux and `GlobalMemoryStatusEx` on Windows. On success the byte count becomes an integer OwnValue. The symbol is `Protected` either way.

**Data structures.** One integer OwnValue, or none.

**Complexity / limits.** O(1). On a platform with no way to ask, no OwnValue is stored, so `$SystemMemory` stays an unevaluated symbol rather than claiming `0`. It counts total physical memory, not free memory. For the process's own use see `MemoryInUse` and `MaxMemoryUsed`.
