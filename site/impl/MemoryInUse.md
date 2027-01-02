---
source: src/meminfo.c
---
**Algorithm.** `builtin_memoryinuse` asks the operating system for the resident set size of the process through
`meminfo_current`. On macOS this is the field `resident_size` of `mach_task_basic_info`. On Linux it is the number of resident pages in
`/proc/self/statm` times the page size reported by `sysconf`. The result is an integer number of bytes.

The value covers the whole process: the program, shared libraries such as GMP, MPFR and LAPACK, the stacks, and memory that
the allocator holds without using it. It is not a count of the session's data.

**Data structures.** None; one system query per call.

**Complexity / limits.** Constant time. If the platform offers no way to ask, the call stays unevaluated instead of giving 0. Arguments are not accepted. The
value changes from run to run. Attribute: `Protected`.
