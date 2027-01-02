---
source: src/meminfo.c
---
**Algorithm.** `builtin_maxmemoryused` returns the peak resident set size of the process, which `meminfo_peak` reads from the field
`ru_maxrss` of `getrusage(RUSAGE_SELF)`. The operating system updates that field itself, so the value is a true maximum and not the
largest value that earlier calls happened to see.

**Platforms.** The unit of `ru_maxrss` is bytes on macOS and kilobytes on Linux; the Linux value is multiplied by 1024. The current value
reported by `MemoryInUse[]` comes from another counter, so the two need not agree to the byte.

**Complexity / limits.** Constant time, one system call. The peak covers the whole life of the process and cannot be reset. If the platform
offers no way to ask, the call stays unevaluated. Arguments are not accepted. Attribute: `Protected`.
