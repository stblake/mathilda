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

#endif /* USE_FLINT */
#endif /* GB_F4_INTERNAL_H */
