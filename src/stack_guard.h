/*
 * stack_guard.h -- one shared depth discipline for every recursive walker.
 *
 * Mathilda's structural walkers (the parser, the evaluator, the matcher, the
 * printers, the hundreds of builtins that descend an expression tree) recurse
 * on the C stack, one frame or more per level of the expression.  A deep
 * enough input -- 10^4 nested braces pasted at the prompt, Nest[f, x, 10^5],
 * a million unary minuses -- used to overflow that stack and kill the process
 * with SIGSEGV, after (or without) the $RecursionLimit message, because only
 * the evaluator's call depth was bounded and the other walkers had no bound at
 * all.
 *
 * The discipline here bounds the one thing that actually runs out -- the
 * stack itself -- rather than a per-walker depth counter, which would have to
 * guess each walker's frame size.  At startup mth_stack_guard_init() records
 * the main thread's lowest usable stack address; mth_stack_low() then
 * answers, in two instructions (take the address of a local, one unsigned
 * compare), whether the caller is within the reserved margin of it.  Off the
 * main thread (a worker thread, an embedding host's thread) the compare is
 * always false, so the guard is inert there and the behaviour is exactly the
 * unguarded one.
 *
 * What a walker does when the stack is low depends on whether it has a
 * failure path of its own:
 *
 *   - A walker that can fail cleanly does so: the parser reports a syntax
 *     error, the evaluator holds the expression with $RecursionLimit::reclim
 *     exactly as at the depth limit, the printers print a placeholder.
 *   - Anything else calls MTH_STACK_CHECK(), which abandons the computation:
 *     the innermost recovery frame (the top-level evaluation, a
 *     TimeConstrained body, an Integrate method probe -- the same frames a
 *     timeout or a FLINT exception unwinds to, with the same state
 *     restoration) is resumed, the message General::stack is issued there,
 *     and the evaluation answers $Aborted (TimeConstrained: its failexpr).
 *     The check is placed at the substrate every walker passes through --
 *     expr_new_function (anything that builds), the matcher (anything that
 *     tests a pattern), the comparison and hashing walkers -- so a walker
 *     does not need a check of its own to be safe.  With no recovery frame
 *     live (top-level printing of a result, say) the check returns and the
 *     caller carries on, as it always did.
 *
 * The hottest structural walkers (expr_hash, expr_eq, expr_free) are written
 * iteratively and need no guard.
 */
#ifndef MATHILDA_STACK_GUARD_H
#define MATHILDA_STACK_GUARD_H

#include <stdint.h>
#include <stdbool.h>

/* Lowest usable address of the main thread's stack, and the margin above it
 * that counts as "low".  Both 0 until mth_stack_guard_init() (and on a
 * platform where the stack bounds cannot be found): mth_stack_low() is then
 * always false. */
extern uintptr_t g_mth_stack_lo;
extern uintptr_t g_mth_stack_margin;

/* Record the calling thread's stack bounds.  Call once from the thread that
 * evaluates (core_init does), before any deep recursion.  Idempotent. */
void mth_stack_guard_init(void);

/* True when the caller's frame lies within the reserved margin above the
 * lowest stack address of the thread mth_stack_guard_init() ran on.  An
 * address on any other thread's stack lies outside [lo, lo + margin), so the
 * unsigned difference compares large and the answer is false.  The address
 * of a local is the portable spelling of "the current stack pointer". */
static inline bool mth_stack_low(void) {
#if defined(__GNUC__)
    uintptr_t sp = (uintptr_t)__builtin_frame_address(0);
#else
    char probe;
    uintptr_t sp = (uintptr_t)&probe;
#endif
    return sp - g_mth_stack_lo < g_mth_stack_margin;
}

/* Abandon the computation because the stack is nearly exhausted: unwind to the
 * innermost recovery frame, which issues General::stack and answers $Aborted.
 * Returns only when no recovery frame is live on this thread; the caller then
 * continues (and should degrade if it can). */
void mth_stack_exhausted(void);

/* The guard at a walker that has no failure path of its own. */
#define MTH_STACK_CHECK() \
    do { if (mth_stack_low()) mth_stack_exhausted(); } while (0)

#endif /* MATHILDA_STACK_GUARD_H */
