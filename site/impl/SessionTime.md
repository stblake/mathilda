---
source: src/datetime.c
---
**Algorithm.** `builtin_session_time` returns `dt_wall_seconds() - g_session_start` as a machine real.
`datetime_init` stores the start value once, while the builtins are registered, so the time the rest
of the startup takes is included.

`dt_wall_seconds` reads the monotonic clock of the operating system through `mth_mono_seconds`
(`src/mtime.c`), the same source that `AbsoluteTiming` uses. This clock is not the time of day.
Setting the system clock, or a correction over the network, does not change it, and the value
never goes down.

**Data structures.** One static double.

**Complexity / limits.** One clock reading and a subtraction. Whether the time the computer spends
asleep is counted depends on the operating system. With any argument the call stays unevaluated.
`Protected`.
