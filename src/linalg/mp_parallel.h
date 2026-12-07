#ifndef MATHILDA_LINALG_MP_PARALLEL_H
#define MATHILDA_LINALG_MP_PARALLEL_H

#include <stdint.h>

/* Most chunks mp_parallel_for splits a range into. */
#define MP_PAR_MAX 16

/* A chunk of work: the half-open index range [lo, hi), and the chunk's number
 * in [0, MP_PAR_MAX) so it can write a private slot of a per-chunk array. */
typedef void (*MpRangeFn)(void* ctx, int64_t lo, int64_t hi, int chunk);

/* Run fn over [0, n) in up to MP_PAR_MAX contiguous chunks on worker threads
 * when `work` (the job's cost in limb-products: multiply-adds times
 * (bits/64)^2) pays for them -- at least ~2^22 in all and ~2^20 per thread --
 * else serially as one chunk.  Returns the number of chunks used.
 *
 * For arbitrary-precision kernels (MPFR / FLINT arb numbers only: fn must
 * not touch an Expr or the evaluator).  The discipline of
 * src/numbertheory/factorinteger/fi_par.c: workers start with every signal
 * blocked, the region is bracketed by tc_async_defer_push/pop, the calling
 * thread only joins, each worker frees its FLINT caches on exit.  Serial when
 * MPFR is not built thread-safe or MATHILDA_THREADS is off, and serial inside
 * another region (a call from a worker): nested regions never multiply the
 * threads. */
int mp_parallel_for(MpRangeFn fn, void* ctx, int64_t n, double work);

/* Tests: cap the workers at k (> 0; MATHILDA_MP_THREADS is read once), or
 * 0 for the default again.  A cap above the core count is honoured, so a
 * test can run k threads on any machine. */
void mp_parallel_set_cap(long k);

/* The number of workers a large job would get now (1 when serial: threads
 * off, inside a region, or capped at 1 by MATHILDA_MP_THREADS).  For a
 * driver that sizes its batches to the workers it has. */
int mp_parallel_width(void);

/* pthread_create with every signal blocked in the new thread: the worker
 * discipline above, for a pool that is not mp_parallel_for's (src/ndarray.c).
 * SIGPROF and SIGINT belong to the main thread -- a TimeConstrained handler
 * running on a worker would re-arm, record or jump from the wrong stack.
 * `th` is a pthread_t* (kept opaque so this header needs no <pthread.h>);
 * returns pthread_create's result, 0 on success.  MATHILDA_THREADS only. */
int mth_thread_create_masked(void* th, void* (*fn)(void*), void* arg);

#endif
