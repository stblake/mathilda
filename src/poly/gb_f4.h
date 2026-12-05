/* gb_f4.h -- Faugere's F4 over GF(p) (gb_f4.c).
 *
 * The modular Groebner engine behind gb_flint.c: every GF(p) basis the FLINT
 * engine computes -- Modulus -> p, and the per-prime bases of the modular
 * routes over Q -- comes from here.  Inputs and outputs are nmod_mpoly in one
 * context (ORD_LEX, ORD_DEGLEX or ORD_DEGREVLEX, any word-size prime). */
#ifndef GB_F4_H
#define GB_F4_H

#ifdef USE_FLINT
#include <flint/flint.h>
#include <flint/nmod_mpoly.h>

/* A Groebner basis of <F[0..n)> (F read, never taken): *G (allocated, ng
 * initialised nmod_mpoly, caller clears and flint_frees) is the REDUCED basis,
 * monic, ascending by leading monomial ({1} for the unit ideal).  Returns 1, or 0 when the
 * deadline passed (*expired set; nothing is held) -- or when F4 declines
 * (exponents past 2^20: *expired clear), so the caller's own engine runs. */
int gb_f4_nmod(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
               nmod_mpoly_struct** G, slong* ng, int* expired);

/* gb_f4_nmod, also returning *trace: a hash of every element the run added,
 * in order -- the path, not only the (unique) reduced basis.  Tests compare
 * it across thread counts and kernels (MATHILDA_MP_THREADS,
 * MATHILDA_GB_KERNEL), which must not change it. */
int gb_f4_nmod_traced(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                      nmod_mpoly_struct** G, slong* ng, int* expired, ulong* trace);

/* Learn and replay (the multimodular lift over Q, gb_flint.c).
 *
 * gb_f4_nmod_learn is gb_f4_nmod that also records the run as a TRACE: per
 * round, the rows of the matrix (element and column of every term, the
 * multiplier products already done), its column count, which S-rows survive
 * (the rows that reduced to zero are dropped) with the column each must lead
 * in, the support of each new element; then the final minimal basis and the
 * steps of its interreduction.  *T is NULL when nothing was recorded (the
 * unit ideal, or the trace outgrew MATHILDA_GB_TRACE_MB, default 1024 MB).
 *
 * gb_f4_nmod_replay runs a trace at another prime (same context shape, the
 * same n inputs whose supports lie in the learned ones): no pair selection,
 * no symbolic preprocessing, no monomial products, no zero rows -- the same
 * matrices, reduced at the new prime.  Every prediction is checked: each
 * surviving row must lead in its column, each new element and each output
 * element must stay inside its learned support, each input's leading term
 * must survive.  Returns 1 with *G (as gb_f4_nmod: reduced, monic,
 * ascending; the basis F4 computes at that prime whenever that prime has the
 * learning prime's leading monomials), 0 on the deadline (*expired set), -1
 * when a prediction failed at this prime (nothing held: the caller computes
 * the image from scratch).  The trace is read only: replays may run
 * concurrently on worker threads. */
typedef struct GbF4Trace GbF4Trace;
int gb_f4_nmod_learn(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                     nmod_mpoly_struct** G, slong* ng, int* expired, GbF4Trace** T);
int gb_f4_nmod_replay(const GbF4Trace* T, const nmod_mpoly_struct* F, slong n,
                      const nmod_mpoly_ctx_t ctx, nmod_mpoly_struct** G, slong* ng, int* expired);
void gb_f4_trace_free(GbF4Trace* T);
/* The trace's size in bytes (tests, the profile). */
size_t gb_f4_trace_bytes(const GbF4Trace* T);

/* The same for <Gs[0..ns), F[0..n)> when Gs is ALREADY a Groebner basis (of
 * the ideal it generates): no S-pair among the Gs is formed -- they reduce
 * to zero by Buchberger's criterion -- only those with and among the F.  The
 * hybrid driver of gb_f5.c hands F4 the finished indices of a signature run
 * this way.  Gs and F are read, never taken. */
int gb_f4_nmod_seeded(const nmod_mpoly_struct* Gs, slong ns,
                      const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                      nmod_mpoly_struct** G, slong* ng, int* expired);

/* The reduced basis of a Groebner basis F[0..n) (F read, never taken): the
 * minimal elements, each tail-reduced, monic, ascending -- the last step of
 * gb_f4_nmod, for an engine that produces a non-reduced basis (gb_f5.c).
 * F must already BE a Groebner basis.  Returns as gb_f4_nmod (it does not
 * consult the F4 switches). */
int gb_f4_reduce_nmod(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                      nmod_mpoly_struct** G, slong* ng, int* expired);

/* MATHILDA_GB_F4=off, or gb_f4_enable(0), makes gb_f4_nmod decline (A/B
 * tests against the Buchberger engine).  Returns the previous setting. */
int gb_f4_enable(int on);
/* 1 when F4 may run now: not switched off (MATHILDA_GB_F4=off, gb_f4_enable)
 * and no Method -> "Buchberger" call is in progress.  The Automatic hybrid
 * (gb_f5_nmod_hybrid) asks it too: it is an F4 engine as well. */
int gb_f4_active(void);
#endif

/* GroebnerBasis Method support (stubs without FLINT): the F4-off nesting
 * counter (> 0: gb_f4_nmod declines; register it for TimeConstrained unwind)
 * and the count of bases F4 has produced. */
int* gb_f4_off_counter(void);
long gb_f4_hits(void);
/* Rounds whose S-rows ran on worker threads (tests). */
long gb_f4_parallel_rounds(void);

#endif /* GB_F4_H */
