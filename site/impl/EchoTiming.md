---
source:
  - src/datetime.c
  - src/print.c
---
**Algorithm.** `builtin_echo_timing` (`src/datetime.c`) holds its first argument (`HoldFirst`). It reads `dt_wall_seconds()`, evaluates the argument, and reads the clock again. It prints the elapsed time as a machine real with `echo_print_line(label, t)` (`src/print.c`), the same `>> label value` printer `Echo` uses. It returns the evaluated result.

**Data structures.** None beyond the result and a temporary `Real`.

**Complexity / limits.** It adds two clock reads and one print to the cost of the argument. The time is wall-clock, the clock `AbsoluteTiming` uses, so it varies with machine load. `SequenceHold` means a `Sequence` result is not spliced.
