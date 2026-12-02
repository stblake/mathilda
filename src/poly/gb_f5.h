/* gb_f5.h -- signature-based Groebner bases (the F5 family) over GF(p)
 * (gb_f5.c).
 *
 * GroebnerBasis[..., Method -> "F5"] runs it at every prime: directly for
 * Modulus -> p, and as the per-prime engine of the certified multimodular
 * routes over Q (gb_flint.c), whose certificates do not depend on the engine
 * that produced the images.  Inputs and outputs are nmod_mpoly in one context
 * (ORD_LEX, ORD_DEGLEX or ORD_DEGREVLEX, any word-size prime), exactly as
 * gb_f4_nmod. */
#ifndef GB_F5_H
#define GB_F5_H

#ifdef USE_FLINT
#include <flint/flint.h>
#include <flint/nmod_mpoly.h>

/* Counts of one run, for tests and the benchmark notes: distinct S-pair
 * signatures considered, discarded by the syzygy criterion, discarded by the
 * rewrite criterion, singular results (kept: see f5_reduce), regular reductions
 * to zero (the work F5 exists to avoid: 0 for a regular sequence), and the
 * signature basis elements produced. */
typedef struct {
    slong pairs, syzygy, rewritten, singular, zero, elements;
} GbF5Stats;

/* The REDUCED Groebner basis of <F[0..n)> (F read): *G (allocated, ng
 * initialised nmod_mpoly; the caller clears and flint_frees), monic, ascending
 * by leading monomial ({1} for the unit ideal).  Returns 1, or 0 when the
 * deadline passed (*expired set; nothing held) or the engine declines
 * (exponents past 2^20: *expired clear).  Thread-safe (the multimodular
 * routes call it on worker threads); *st, when not NULL, gets the counts. */
int gb_f5_nmod_stats(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                     nmod_mpoly_struct** G, slong* ng, int* expired, GbF5Stats* st);
int gb_f5_nmod(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
               nmod_mpoly_struct** G, slong* ng, int* expired);
#endif

/* GroebnerBasis[..., Method -> "F5"]: > 0 while a call runs whose GF(p)
 * bases must come from gb_f5_nmod (register it with the TimeConstrained
 * unwind registry), and the count of bases F5 has produced (Method -> "F5"
 * compares it across a call to report a form F5 does not cover).  Stubs
 * without FLINT. */
int* gb_f5_counter(void);
long gb_f5_hits(void);

#endif /* GB_F5_H */
