/*
 * tc_unwind_safe.h -- may TimeConstrained's SIGPROF handler unwind the code
 * it interrupted?
 *
 * A siglongjmp out of the C library's allocator (or out of a stdio call)
 * abandons the lock it holds, and the next allocation traps or deadlocks.
 * These two functions let the handler ask, from the interrupted signal
 * context, whether any frame of the interrupted stack lies inside the
 * allocator's or the C library's code, so it can defer the jump instead.
 */
#ifndef MATHILDA_TC_UNWIND_SAFE_H
#define MATHILDA_TC_UNWIND_SAFE_H

#include <stdint.h>

/* Record the code ranges of the allocator and C library images.  Call once,
 * outside any signal handler, before the first SIGPROF can arrive.  Cheap to
 * call again (later calls return at once). */
void tc_unwind_safe_init(void);

/* From a SA_SIGINFO handler: nonzero when the interrupted PC, or a return
 * address on its frame-pointer chain, lies in a recorded range -- the jump
 * must be deferred.  Zero when the stack is clear, and also on a platform
 * where the context cannot be read (the handler then behaves as before).
 * Async-signal-safe: reads registers and stack words only. */
int tc_interrupted_in_libc(const void* ucontext);

/* Nonzero once init has found the library ranges, i.e. when
 * tc_interrupted_in_libc can actually see the C library (zero on a platform
 * where it always answers "clear"). */
int tc_unwind_safe_ready(void);

/* tc_interrupted_in_libc for a stack-overflow fault, whose sp may lie just
 * below the stack's lowest address (in the guard region). */
int tc_overflow_in_libc(const void* ucontext);

/* From a SA_SIGINFO handler: make the interrupted context resume at fn() with
 * stack pointer `sp` (aligned here) once the handler returns.  Nonzero on
 * success; zero where the context cannot be written. */
int tc_redirect_context(void* ucontext, void (*fn)(void), uintptr_t sp);

#endif /* MATHILDA_TC_UNWIND_SAFE_H */
