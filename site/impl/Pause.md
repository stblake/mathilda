---
source: src/datetime.c
---
**Algorithm.** `builtin_pause` turns its argument into a machine number with `pause_seconds`. Integers,
reals, rationals and arbitrary-precision numbers are converted directly; other expressions go
through `numericalize`, so `Pi` works. If that gives no number the call stays unevaluated.

`pause_sleep` notes the end time on the monotonic clock and sleeps in slices of at most 50 ms
(`mth_sleep_seconds`) until it is reached. Between slices it looks for an interrupt, so Ctrl-C
takes effect at once.

Inside `TimeConstrained` the time left is found first. When it is shorter than the pause, the
function sleeps only until the deadline and records the timeout, and the evaluator then aborts.
Inside `AbortProtect` the whole pause is carried out.

**Data structures.** None.

**Complexity / limits.** Sleeping takes no processor time. Zero, negative and infinite arguments
return at once. The accuracy is that of the timer of the system. `Protected`.
