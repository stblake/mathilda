---
source: src/datetime.c
---
**Algorithm.** `builtin_repeated_timing` evaluates its held first argument in a loop. Each run is measured
with the C function `clock`, which counts processor time, and the value is stored. The loop ends when
there have been at least four runs and the processor time since the start has reached the target,
one second unless the second argument says otherwise. The value of the first run is kept and the others
are freed.

The times are then sorted, a quarter of them is dropped at each end, and the mean of the rest is the
result. Runs disturbed by other work on the machine therefore have little influence.

**Data structures.** A growing array with one double for each run.

**Complexity / limits.** The total time is the target plus at most one run, or four runs if that is
longer. The resolution is that of `clock`, normally a microsecond, so very short expressions have
a coarse time. Work in several threads is added up. An expression that only waits uses no
processor time; with one that does, the loop can go on far longer than the target. A second argument
that is not a real number leaves the call unevaluated. Attributes `HoldFirst`, `Protected`,
`SequenceHold`.
