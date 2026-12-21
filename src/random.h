#ifndef RANDOM_H
#define RANDOM_H

#include <stdint.h>

#include "expr.h"

/* Deterministic-stream support for callers (e.g. PossibleZeroQ's
 * Schwartz-Zippel sampler) that need a reproducible draw sequence without
 * disturbing the user's RandomInteger/SeedRandom stream. random_push_seed
 * saves the live PRNG state and reseeds from `seed`; random_pop_seed restores
 * the saved state. Calls nest (small fixed depth) and must be paired. */
/* Uniform in [lo, hi] from the GMP stream, for INTERNAL samplers only.
 *
 * Kept separate from RandomInteger on purpose: the zero-test sampler's points
 * are part of a decision procedure (seeded from the expression's hash so a
 * verdict is a pure function of its input), not a user-visible sequence.
 * Speeding up the user-facing generator must not move them -- doing so changed
 * an Integrate result. See the definition in random.c. */
/* A uniform double in [0, 1) from the USER-VISIBLE stream, so anything built on it
 * is reproducible under SeedRandom. Distribution samplers in src/ml use this.
 * Contrast random_internal_int_range below, which must NOT disturb that stream. */
double random_uniform_01(void);

int64_t random_internal_int_range(int64_t lo, int64_t hi);

/* n distinct indices from [0, total), drawn from the USER-VISIBLE stream with
 * exactly the draws RandomSample[list, n] makes for a list of length total, so
 * a caller can sample a huge implicit list without building it (RandomGraph).
 * O(n) memory when n is small next to total. Caller frees; NULL on failure. */
size_t* random_sample_indices(size_t total, size_t n);

void random_push_seed(uint64_t seed);
void random_pop_seed(void);
/* Hits and misses of random_push_seed's seeded-state cache (a repeated seed
 * copies the remembered state instead of re-running GMP's Mersenne Twister
 * seeding; see random.c).  For tests and profiling. */
void random_seeded_cache_stats(uint64_t* hits, uint64_t* misses);

Expr* builtin_randominteger(Expr* res);
Expr* builtin_randomreal(Expr* res);
Expr* builtin_randomcomplex(Expr* res);
Expr* builtin_randomchoice(Expr* res);
Expr* builtin_randomsample(Expr* res);
Expr* builtin_randomprime(Expr* res);
Expr* builtin_seedrandom(Expr* res);

void random_init(void);

#endif // RANDOM_H
