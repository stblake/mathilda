---
source: src/datetime.c
---
**Algorithm.** `builtin_timing` reads the C function `clock`, evaluates its argument once with `evaluate`,
and reads `clock` again. The difference divided by `CLOCKS_PER_SEC` is the first element of the list
returned, the value the second. The argument arrives unevaluated because `Timing` has the
attribute `HoldAll`; without it the work would be done before the function is called. The
attribute is set in the table in `src/attr.c`.

`clock` counts the processor time of the process, summed over threads. `AbsoluteTiming`, in the same
file, does the same with a monotonic wall clock.

**Data structures.** The two-element result list.

**Complexity / limits.** The overhead is two clock readings. The resolution is normally a microsecond, and
an evaluation shorter than that can give `0.`. Printing the result is not included. With any number of
arguments other than one the call stays unevaluated. Attributes `HoldAll`, `Protected`, `SequenceHold`.
