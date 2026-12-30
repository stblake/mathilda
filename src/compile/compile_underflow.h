/* compile_underflow.h -- detect a machine underflow, overflow, division by
 * zero or invalid operation inside one compiled run.
 *
 * The machine/MPFR boundary policy (docs/design/numeric_tower_review.md): a
 * result that underflows is kept by the interpreter at machine precision in
 * MPFR (1.*^-200 * 1.*^-200 is 1.*10^-400), never flushed to 0. or left
 * subnormal. A compiled run cannot do that, and its final value alone cannot
 * show the underflow (0. may be the right answer), so the IEEE underflow flag
 * is read instead: clear it before the run, test it after, and treat a raised
 * flag -- or a subnormal result -- as a declined run, which falls back to the
 * interpreter.
 *
 * Used only where the compiled value IS the answer the user sees (a
 * CompiledFunction call, Table's elements). Inside NIntegrate / Plot /
 * FindMinimum / NDSolve an underflowed term only feeds a sum or a sample, and
 * a per-sample fallback there would cost speed for no change in the result.
 *
 * <fenv.h> is C99; a platform without FE_UNDERFLOW keeps the old behaviour.
 * The flag is per thread, and these runs execute on the calling thread. */
#ifndef MTH_COMPILE_UNDERFLOW_H
#define MTH_COMPILE_UNDERFLOW_H

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdbool.h>

/* FE_DIVBYZERO and FE_INVALID as well (compile review, 2026-12-31): the
 * compiled paths test only the FINAL value for finiteness, so an infinity or
 * NaN made along the way and then absorbed gave a finite answer the
 * interpreter never would.  Exp[-1/x] at 0. was 0. (1/0. = inf, Exp[-inf] =
 * 0.) where the interpreter's 1/0. is ComplexInfinity and the answer
 * Indeterminate; Im[Log[x]] at -1. was 0. (LOG_R made a NaN, IM of a real is
 * the constant 0) where the interpreter answers Pi.  The machine interpreter
 * never produces an IEEE infinity or NaN, so any run that raised one of these
 * is the interpreter's to answer, exactly as one that overflowed already was.
 *
 * Clear the flags only when one is set: IEEE flags are sticky, so in steady
 * state this is one cheap status read, and the (slow, on x86 a full
 * environment rewrite) feclearexcept runs only after a raise somewhere.
 * Clearing unconditionally per call cost 60 ns, +45% on a compiled call. */
#if defined(FE_UNDERFLOW) && defined(FE_OVERFLOW) && defined(FE_DIVBYZERO) && defined(FE_INVALID)
#define CVM_RANGE_FLAGS (FE_UNDERFLOW | FE_OVERFLOW | FE_DIVBYZERO | FE_INVALID)
#elif defined(FE_UNDERFLOW) && defined(FE_OVERFLOW)
#define CVM_RANGE_FLAGS (FE_UNDERFLOW | FE_OVERFLOW)
#elif defined(FE_UNDERFLOW)
#define CVM_RANGE_FLAGS FE_UNDERFLOW
#endif

static inline void cvm_fpflags_clear(void) {
#ifdef CVM_RANGE_FLAGS
    if (fetestexcept(CVM_RANGE_FLAGS)) feclearexcept(CVM_RANGE_FLAGS);
#endif
}

/* Did this thread raise underflow, overflow, divide-by-zero or invalid since
 * the last cvm_fpflags_clear?  Worker threads of nd_parallel_for hand their
 * flags back to the joining thread (ndarray.c), so a threaded kernel counts. */
static inline bool cvm_fpflags_raised(void) {
#ifdef CVM_RANGE_FLAGS
    return fetestexcept(CVM_RANGE_FLAGS) != 0;
#else
    return false;
#endif
}

/* A nonzero double below DBL_MIN: not a machine number under the policy. */
static inline bool cvm_subnormal(double v) {
    return v != 0.0 && fabs(v) < DBL_MIN;
}

#endif /* MTH_COMPILE_UNDERFLOW_H */
