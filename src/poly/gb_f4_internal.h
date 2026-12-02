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
 * cf[r] (otherwise). */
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
} GbMat;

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
