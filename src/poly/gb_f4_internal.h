/* gb_f4_internal.h -- the sparse-row matrix kernel of the GF(p) engines,
 * shared by F4 (gb_f4.c) and the matrix form of F5 (gb_f5.c).
 *
 * A matrix is a set of PIVOT rows, numbered, each monic with its leading
 * entry in a distinct column: prow[c] names the pivot row leading in column c
 * (-1 none).  A row to be reduced is loaded into a dense accumulator (one word
 * per column in [0, p^2) when p < 2^32, else two words of lazy 128-bit sums),
 * reduced column by column from the left by whatever pivots prow names, and
 * extracted as a monic sparse row.  Which rows may reduce which is the
 * caller's business: it decides when a row joins prow (F5 registers a row only
 * after every row of smaller signature has been reduced).
 *
 * The kernel reads, for pivot row r: col[r][0..len[r]) its columns (col[r][0]
 * the leading one; the others right of it, not necessarily ascending: under
 * F4's column split a reducer row lists its pivot-block entries first),
 * cmax[r] the largest of them, and its coefficients cf32[r] (small p) or
 * cf[r] (otherwise).
 *
 * Three kernels (G3.3), chosen by gb_mat_set_mod and giving identical rows:
 *   - p < 2^26: delayed reduction -- acc[c] += (p - x) * pivot with
 *     no compare, the window reduced mod p only every dlim pivot rows (about
 *     2^32 of them at p = 65521, i.e. never);
 *   - p < 2^32 otherwise: the borrow kernel -- acc[c] -= x * pivot, p^2 added
 *     back on a borrow, entries kept in [0, p^2);
 *   - p >= 2^32: two-word lazy sums.
 * For p < 2^31 a pivot row may also carry a dense tail (gb_mat_tail): its
 * right end stored densely and updated by the AVX2 kernels of gb_dense.c. */
#ifndef GB_F4_INTERNAL_H
#define GB_F4_INTERNAL_H

#ifdef USE_FLINT
#include <stdint.h>
#include <flint/flint.h>
#include <flint/nmod.h>
#include <flint/nmod_mpoly.h>
#include "gb_mons.h"

/* The pivot rows of one matrix, by pivot number: columns and coefficients
 * (32-bit coefficients when p < 2^32, else full words), and the pivot of each
 * column (-1: none). */
typedef struct {
    slong* prow;                /* column -> pivot, -1 */
    uint32_t** col; uint32_t** cf32; ulong** cf; slong* len;
    slong* cmax;                /* the largest column of each pivot row: under
                                 * the column split a reducer row's columns are
                                 * not ascending (A entries, then B entries) */
    nmod_t mod; int small; ulong p2;
    /* dense tails (G3.3, p < 2^31): pivot row r's entries dsl[r]..len[r]-1
     * also stored densely as dt[r][c - ds[r]] for the columns ds[r]..cmax[r]
     * (zeros included), updated by the dense kernels of gb_dense.c (AVX2);
     * dt[r] NULL: none.  dt NULL: no tails in this matrix. */
    uint32_t** dt; slong* ds; slong* dsl;
    ulong dlim;                 /* > 0: the delayed-reduction kernel (G3.3) --
                                 * acc[c] += (p - x) * pivot with no reduction
                                 * per update, the window reduced mod p after
                                 * dlim pivot rows; 0: the borrow kernel */
} GbMat;

/* Set X's modulus: mod, small (p < 2^32), p2 and dlim.  dlim is the number of
 * products of two residues that can be added to an entry below p^2 without
 * passing 2^64, (2^64 - p^2) / (p - 1)^2, when that is at least
 * GB_MAT_DELAY_MIN (p < 2^26); else 0.  A normalisation scans the row's
 * whole window, so dlim must dwarf the window over the row length: at
 * p = 268435399 (dlim 255) F5's short rows on noon-7 and reimer-6 were
 * 1.2-1.4x slower than the borrow kernel.  MATHILDA_GB_DELAY=off keeps the
 * borrow kernel (A/B), and gb_mat_delay_cap lowers dlim (tests; with a cap
 * the delayed kernel runs at any p < 2^31). */
void gb_mat_set_mod(GbMat* X, nmod_t mod, int small);
#define GB_MAT_DELAY_MIN 4095

/* Dense tails: room for pivots [0, cap) (only when p < 2^31; else nothing),
 * the tail of pivot r built when it pays (gb_mat_tail), and every tail of
 * pivots [0, n) freed with the arrays (gb_mat_tails_free).  A pivot's col,
 * cf32 and cmax must be set before gb_mat_tail and stay unchanged while the
 * tail lives. */
void gb_mat_tails_alloc(GbMat* X, slong cap);
void gb_mat_tail(GbMat* X, slong r);
void gb_mat_tails_free(GbMat* X, slong n);

/* Tests: cap dlim at cap (0: no cap), so a row crosses the delayed
 * reduction's threshold at a 16-bit prime.  Not thread-safe; set it before
 * the call. */
void gb_mat_delay_cap(ulong cap);

/* Reduce the row loaded in acc (columns first..*last) by the pivot rows:
 * its leading column, or -1 when it reduced to zero (acc is then clean);
 * *nnz its nonzero count; *last extended to its last possibly nonzero column. */
slong gb_mat_reduce(const GbMat* X, ulong* acc, slong first, slong* last, slong* nnz);

/* The reduced row in acc (leading column lead, nnz nonzero entries, columns
 * up to last; every column left of lead is already zero) as a monic sparse
 * row with ascending columns: *cf, *cf32 (small p, else NULL), *col, *len
 * (all allocated); acc is left clean. */
void gb_mat_extract(const GbMat* X, ulong* acc, slong first, slong lead, slong last,
                    slong nnz, ulong** cf, uint32_t** cf32, uint32_t** col, slong* len);

/* Load the sparse row (cf, col, len) into the clean accumulator acc. */
void gb_mat_load(const GbMat* X, ulong* acc, const ulong* cf, const uint32_t* col, slong len);

/* ------------------------------------------------------------------ */
/*  Row reuse (G3.2)                                                   */
/* ------------------------------------------------------------------ */

/* The monomials of every row u g an engine run has built, by (g, u): a later
 * matrix that needs the same row again copies nothing and forms no product
 * -- it reads the ids.  On the F5 families more than half of all monomial
 * products rebuilt a row an earlier batch had already built (katsura-11
 * 61 %, eco-12 68 % of the products: review section 9.3).  The matrices are
 * unchanged, so the run (its rows, pivots, elements, an F4 trace) is the same
 * as without the cache, word for word.
 *
 * key: the engine's name for g (F4: the element; F5: 2 g for an element,
 * 2 i + 1 for input i); u: the multiplier's monomial id; the ids are those of
 * the run's monomial table, which a widening does not change.  A row is kept
 * as 32-bit ids (half the memory: katsura-11 mod p keeps 29,000 rows, 116 MB)
 * and widened back on a hit (gb_rows_get): a sequential copy, against a hash
 * lookup per term.  F5 keeps a row the first time it is built; F4 (defer)
 * the second time, leaving a mark the first: F4 repeats far fewer rows
 * (cyclic-8: 11 % of the products), and copying every row cost more than the
 * repeats saved.  The cache holds at most cap bytes (MATHILDA_GB_REUSE_MB,
 * default GB_ROWS_CAP_MB) and keeps nothing past that.  MATHILDA_GB_REUSE=off
 * turns it off.  One cache per engine run: no shared state (the multimodular
 * routes run engines on worker threads). */
typedef struct {
    slong* key; slong* u; slong* len; uint32_t** mon;   /* the rows */
    slong n, c;
    slong* tab; slong tcap;         /* open addressing: row + 1, 0 empty; tcap a power of 2 */
    size_t bytes, cap;
    int on;
    int defer;                      /* keep a row the second time it is built (F4) */
    long hits;                      /* rows read back */
} GbRowCache;
#define GB_ROWS_CAP_MB 256
#define GB_ROWS_ENTRY 48            /* bytes charged per entry (its arrays and table slots) */

/* 1 unless MATHILDA_GB_REUSE=off (or gb_rows_force). */
int gb_rows_enabled(void);
/* Tests: -1 the environment (default), 0 off, 1 on; and the rows read back
 * by the caches cleared so far (summed when a cache is cleared). */
void gb_rows_force(int on);
long gb_rows_hits(void);
void gb_rows_init(GbRowCache* C);
void gb_rows_clear(GbRowCache* C);
/* Row (key, u) of len terms: when it is kept, its monomials into mon and 1,
 * else 0. */
int gb_rows_get(GbRowCache* C, slong key, slong u, slong* mon, slong len);
/* Keep the monomials mon[0..len) of row (key, u) when there is room (the ids
 * of a table of ntab entries; past 2^32 nothing is kept); with defer, only
 * mark it the first time. */
void gb_rows_put(GbRowCache* C, slong key, slong u, const slong* mon, slong len, slong ntab);

/* ------------------------------------------------------------------ */
/*  The reduced basis from an engine's own table                       */
/* ------------------------------------------------------------------ */

/* The reduced basis of the Groebner basis g_0..g_(n-1) given in the monomial
 * table *M, as gb_f4_reduce_nmod: element k has len[k] terms, descending,
 * monomial ids mon[k] and coefficients cf[k] (made monic here).  M and every
 * mon[k] / cf[k] are TAKEN (M is left zeroed: gbm_clear on it is a no-op);
 * len, mon and cf themselves stay the caller's.  An engine that already
 * holds its basis in a GbMons (F5) hands it over without the round trip
 * through nmod_mpoly and a second table: on katsura-11 mod p that round
 * trip re-interned 2,048 elements' terms.  1; 0 on the deadline (*expired),
 * or, *expired 0, when an exponent passes 2^20 (as gb_f4_reduce_nmod
 * declines such inputs; everything taken is freed either way). */
int gb_f4_reduce_table(GbMons* M, slong n, slong* len, slong** mon, ulong** cf,
                       const nmod_mpoly_ctx_t ctx, nmod_mpoly_struct** G, slong* ng, int* expired);

#endif /* USE_FLINT */
#endif /* GB_F4_INTERNAL_H */
