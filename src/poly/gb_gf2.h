/* gb_gf2.h -- the GF(2) Groebner engine (G3.6, gb_gf2.c).
 *
 * Over GF(2) a coefficient is a bit: a matrix row is a bitset, 64 entries per
 * word, a row operation is an XOR, and the elimination is the Method of Four
 * Russians (Gray-code tables of k pivot rows, k <= 8).  Two layers:
 *
 *  1. gb_gf2_matrix -- the F4 round's linear algebra on bit rows.  gb_f4.c
 *     calls it for every round at p = 2 in place of its word kernels, with
 *     the same columns and rows, and gets the same new elements: the reduced
 *     echelon form of the S-rows' remainders is unique.
 *
 *  2. gb_gf2_boolean -- a whole F4 run over the BOOLEAN ring
 *     GF(2)[x]/(x_i^2 + x_i) when the input holds the field equation
 *     x_i^2 + x_i of every variable it uses (boolean MQ, benchmark 272's
 *     mq rows).  A monomial is then square-free, a 64-bit set of variables;
 *     a product is an OR.  The reduced basis of the ideal is the reduced
 *     boolean basis together with x_i^2 + x_i for each variable that is not
 *     itself a leading monomial -- the basis gb_f4_nmod returns, term for
 *     term.
 *
 * MATHILDA_GB_GF2=off switches both off (the word kernels and the general
 * monomials run, as before G3.6); =matrix keeps layer 1 only.  Read per
 * call. */
#ifndef GB_GF2_H
#define GB_GF2_H

#ifdef USE_FLINT
#include <stdint.h>
#include <flint/flint.h>
#include <flint/nmod_mpoly.h>

/* 1 when layer 1 / layer 2 may run (MATHILDA_GB_GF2). */
int gb_gf2_matrix_on(void);
int gb_gf2_boolean_on(void);

/* The linear algebra of one F4 round over GF(2).  Columns [0, ncols); the
 * columns [0, na) are the PIVOT columns: pivot row prow[c] of the rows
 * pcol[r][0..plen[r]) leads in column c (pcol[r][0] == c; its other columns
 * lie right of c, in any order; the pivot block is upper unitriangular).  The
 * S-rows rcol[k][0..rlen[k]) (any order; a column listed twice cancels) are
 * reduced by the pivots to their remainders in the columns [na, ncols).
 *
 * echelon != 0: the nonzero rows of the REDUCED echelon form of those
 * remainders, in ascending leading column, as *nnew rows (*ncol)[i] (ascending
 * columns, (*nlen)[i] entries; all flint_malloc'd, the caller frees them).
 * echelon == 0: the remainder of every S-row, in order (*nnew == nred; an
 * empty row has length 0) -- a normal form.
 *
 * Returns 1, 0 on the TimeConstrained deadline (nothing held), -1 when the
 * dense bit rows would pass MATHILDA_GB_GF2_MB (default 1024 MB: the caller
 * keeps its own kernel). */
int gb_gf2_matrix(slong ncols, slong na, const slong* prow,
                  uint32_t* const* pcol, const slong* plen,
                  slong nred, uint32_t* const* rcol, const slong* rlen, int echelon,
                  slong* nnew, uint32_t*** ncol, slong** nlen);

/* The reduced Groebner basis of <F[0..n)> over GF(2) by the boolean engine,
 * as gb_f4_nmod returns it (monic, ascending, *G allocated; {1} for the unit
 * ideal).  Returns 1; 0 on the deadline (*expired set); -1 when it does not
 * apply (p != 2, more than 64 variables, a used variable without its field
 * equation among the inputs, switched off, or a matrix past the size cap):
 * nothing is held, the caller runs F4. */
int gb_gf2_boolean(const nmod_mpoly_struct* F, slong n, const nmod_mpoly_ctx_t ctx,
                   nmod_mpoly_struct** G, slong* ng, int* expired);

/* Runs of each layer since start (tests: which path ran). */
long gb_gf2_matrix_runs(void);
long gb_gf2_boolean_runs(void);

/* "avx2" or "scalar": the XOR kernel of the bit rows. */
const char* gb_gf2_kernel_name(void);
#endif

#endif /* GB_GF2_H */
