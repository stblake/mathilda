---
source: src/datetime.c
---
**Algorithm.** `builtin_time_used` returns `clock()/CLOCKS_PER_SEC` as a machine real. `clock` is the C
library function for the processor time of the process, and it is also the source that `Timing` and
`RepeatedTiming` read before and after an evaluation. The difference of two values of `TimeUsed[]` is
therefore comparable with the result of `Timing`.

**Data structures.** None.

**Complexity / limits.** One system call. On Unix systems the value is the sum over all threads of the
process, so work that runs in parallel, such as operations on large arrays, counts once for each
processor core in use. Child processes are not included. On Windows the C library function measures
time by the clock instead. With any argument the call stays unevaluated. `Protected`.
