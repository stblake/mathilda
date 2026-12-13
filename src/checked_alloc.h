/*
 * checked_alloc.h -- allocations whose size a user chose.
 *
 * A builtin that sizes a buffer from its arguments (IdentityMatrix[n],
 * Array[f, n], PadLeft[l, n], CompleteGraph[n], RandomImage[.., {w, h}],
 * Series[f, {x, 0, n}], ...) must not multiply those sizes unchecked: the
 * product wraps (an undersized buffer, then a heap overrun), or it is honest
 * and enormous (calloc fails and the NULL is dereferenced, or the OS
 * overcommits and the kernel thrashes for minutes).  The 2026-11-14 audit
 * found ~25 crashes of that one shape.
 *
 * The contract here is the reference one: a request that cannot be met
 * reports General::nomem and ends the computation with a system exception
 * (the builtin returns mth_nomem_abort(), the in-flight
 * Throw[SystemException["MemoryAllocationFailure"],
 *       SystemException["MemoryAllocationFailure", {}]]).  It is not an abort:
 * CheckAbort, Check, AbortProtect, TimeConstrained and a one-argument Catch
 * let it pass; Catch[expr, _SystemException] catches it; at the top level it
 * is Throw::sysexc, and the input's value is SystemException[...].  Inside a
 * MemoryConstrained the frame is tripped instead (no message), and its abort
 * ends the body.  "Cannot be met" means any of:
 *   - a negative count, or count * size overflowing 64 bits;
 *   - more bytes than the machine's physical memory (meminfo_physical) --
 *     a buffer that large can only be paged, never computed with;
 *   - an active MemoryConstrained frame refusing it (mth_mem_request).
 *
 * Every check is a few integer operations; the physical size is read once.
 */
#ifndef MATHILDA_CHECKED_ALLOC_H
#define MATHILDA_CHECKED_ALLOC_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

struct Expr;

/* a * b for non-negative counts.  False on a negative operand or overflow. */
bool mth_count_mul(int64_t a, int64_t b, int64_t* out);

/* Whether `count` elements of `elsize` bytes can be allocated: no overflow,
 * within physical memory, and allowed by MemoryConstrained.  On success the
 * byte count is stored in *bytes (when non-NULL).  No message. */
bool mth_alloc_ok(int64_t count, size_t elsize, size_t* bytes);

/* mth_alloc_ok for an a x b block (a matrix, a grid): the product a * b is
 * itself overflow-checked first.  No message. */
bool mth_alloc2_ok(int64_t a, int64_t b, size_t elsize);

/* The number of slots a nested list of shape dims[0..n) holds: every level's
 * elements, sum over k of d_0 d_1 ... d_k (a shape {2^62, 0} is 2^62 empty
 * lists, not zero cells).  False on a negative dimension or overflow.  With
 * mth_alloc_ok it decides up front whether an array a user sized can be built
 * at all (ConstantArray[0, 10^12], Table[x, {i, n}, {j, m}], ...). */
bool mth_shape_cells(const int64_t* dims, size_t n, int64_t* cells);

/* malloc / calloc of `count` elements of `elsize` bytes, checked as above.
 * NULL (after General::nomem) when the request cannot be met or the
 * allocator fails.  A zero count allocates one byte, so NULL always means
 * failure.  The memory is released with free(). */
void* mth_malloc_n(int64_t count, size_t elsize);
void* mth_calloc_n(int64_t count, size_t elsize);

/* Whether an exact integer of about `bits` bits can be computed: finite,
 * within GMP's mpz limit (INT_MAX limbs, past which GMP aborts the process),
 * and its limbs within physical memory and any MemoryConstrained.  For a
 * builtin that knows the size of its answer before computing it --
 * Fibonacci[10^12] (~7*10^11 bits), Factorial2[2^63 - 1] -- so a hopeless
 * request is refused at once instead of running until killed. */
bool mth_bigint_bits_ok(double bits);

/* The size cap of the exact combinatorial heads (Factorial, Factorial2,
 * Binomial, Multinomial, Fibonacci, LucasL): an answer past 2^31 bits (256 MB
 * of limbs -- minutes of GMP work) is not computed; the call stays symbolic
 * and N[] answers through the analytic form. */
#define MTH_EXACT_RESULT_MAX_BITS 2147483648.0

/* bits <= MTH_EXACT_RESULT_MAX_BITS and mth_bigint_bits_ok(bits). */
bool mth_exact_result_bits_ok(double bits);

/* Emit General::ovfl and return Overflow[]: an exact result past every
 * representable size (what an over-large integer power gives). */
struct Expr* mth_overflow_result(void);

/* Emit General::nomem (routed through mth_message, so Quiet and Check see
 * it) and return the fresh in-flight system exception for the builtin to
 * return (see above; the Abort[] sentinel when a MemoryConstrained owns the
 * failure, which then has no message). */
struct Expr* mth_nomem_abort(void);

/* The same sentinel without the message: for a caller whose failed
 * mth_malloc_n / mth_calloc_n already reported General::nomem. */
struct Expr* mth_nomem_exception(void);

/* Emit General::nomem only. */
void mth_nomem_message(void);

/* malloc / calloc / realloc for INTERNAL buffers whose size the code chose
 * (work arrays, caches, growth by doubling): they never return NULL.  An
 * allocation that fails reports General::nomem and aborts the process --
 * there is no caller-visible way to continue, and the alternative, an
 * unchecked NULL dereferenced a few lines later, is undefined behaviour.
 * A size a USER chose goes through mth_malloc_n / mth_alloc_ok instead, which
 * fail softly into the system-exception sentinel. */
void* mth_xmalloc(size_t bytes);
void* mth_xcalloc(size_t count, size_t elsize);
void* mth_xrealloc(void* ptr, size_t bytes);

#endif /* MATHILDA_CHECKED_ALLOC_H */
