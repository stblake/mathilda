#ifndef MATHILDA_MTIME_H
#define MATHILDA_MTIME_H

/*
 * Portable timing shim -- the single seam where Mathilda's clocks and sleep
 * cross the OS boundary.
 *
 * POSIX (Linux/glibc, macOS) uses clock_gettime / nanosleep; native Windows
 * (MinGW UCRT64, with no Cygwin POSIX layer) uses QueryPerformanceCounter,
 * GetSystemTimePreciseAsFileTime and Sleep.  Before this module the
 * clock_gettime(CLOCK_MONOTONIC)-with-clock()-fallback idiom was copy-pasted in
 * five places (core.c's TimeConstrained deadline, datetime.c, simp_util.c,
 * integrate.c, integrate_derivdivides.c), none of which compiled on MinGW --
 * centralising them here gives the Windows port a single file to carry and
 * removes the duplication.  See docs/building.md (§Windows) and SPEC.md §10.
 */

/*
 * Seconds from an unspecified monotonic origin.  Never decreases and never
 * fails (falls back to CPU clock() if the OS monotonic clock is unavailable),
 * so callers need no error path.  For measuring elapsed intervals -- NOT a
 * wall-clock reading.
 */
double mth_mono_seconds(void);

/*
 * Wall-clock seconds since the Unix epoch (1970-01-01 00:00 UTC), with
 * sub-second resolution where the OS provides it.  Backs AbsoluteTime and
 * friends.  Can move backwards across an NTP step -- use mth_mono_seconds for
 * durations.
 */
double mth_wall_seconds(void);

/*
 * CPU seconds consumed by the whole process (user + system, summed over every
 * thread) from an unspecified origin.  Never decreases and never fails.
 *
 * This is the clock of the kernel's INTERNAL budgets -- the bounds an algorithm
 * puts on its own sub-steps (Integrate's cascade stages, FunctionExpand's
 * naming search, Simplify's per-transformation TimeConstraint), which decide
 * WHICH answer comes back.  Such a budget must measure the work done, not the
 * elapsed time: on a busy machine the wall clock runs several times faster than
 * the work, so a wall-clock budget expires at a different step and the same
 * input gets a different answer depending on what else is running.  The CPU
 * time of a computation does not depend on load.
 *
 * Process, not thread, CPU: Mathilda's parallel kernels (FactorInteger's QS /
 * ECM, the NDArray and MPFR-matrix pools) are fork-join -- the main thread
 * parks in pthread_join while the workers do the budgeted computation's work.
 * The calling thread's CPU would charge none of that work (a parallel step
 * would never exhaust its budget); the process total charges all of it, about
 * the same total whatever the pool size.  It is also what ITIMER_PROF counts,
 * so TimeConstrained's SIGPROF wake-up fires exactly at a CPU deadline.
 *
 * User-facing TimeConstrained stays on mth_mono_seconds: its budget is elapsed
 * time by definition.
 */
double mth_cpu_seconds(void);

/*
 * Sleep for approximately `seconds` (values <= 0 return immediately).  On POSIX
 * a signal can cut nanosleep short; the loop retries with the remaining time so
 * the full interval elapses.  On Windows the request is rounded up to whole
 * milliseconds so the sleep never undershoots.
 */
void mth_sleep_seconds(double seconds);

#endif /* MATHILDA_MTIME_H */
