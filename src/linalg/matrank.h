#ifndef MATRANK_H
#define MATRANK_H

#include "expr.h"

/* MatrixRank[m]                                  -- gives the rank of m.
 * MatrixRank[m, Method -> "<name>"]              -- explicit RREF method.
 * MatrixRank[m, Tolerance -> t]                  -- numerical tolerance.
 *
 * The rank of a matrix is the number of linearly independent rows
 * (equivalently, of linearly independent columns).
 *
 * MatrixRank works on both numerical and symbolic matrices and on
 * square or rectangular matrices.
 *
 * Method names accepted (same grammar as NullSpace / RowReduce /
 * LinearSolve / Inverse via matsol_parse_method_option):
 *   "Automatic"                 -- alias for "DivisionFreeRowReduction"
 *   "DivisionFreeRowReduction"  -- Bareiss-like fraction-free RREF
 *   "OneStepRowReduction"       -- classical Gauss-Jordan with division
 *   "CofactorExpansion"         -- identity-if-invertible (falls back to
 *                                  DivisionFreeRowReduction on singular /
 *                                  rectangular m).
 *
 * Tolerance accepted forms:
 *   Tolerance -> Automatic       -- MATRANK_MACHINE_TOL for machine m
 *   Tolerance -> <non-neg num>   -- relative to the largest singular value
 *
 * Exact (integer / rational / symbolic) input routes through FLINT or
 * RowReduce (the Method option) and the rank is the number of non-zero
 * rows; a Tolerance does not apply to it.  Machine input counts the
 * singular values s_i > 0 with s_i >= tol * s_1, as SingularValueList
 * keeps them (matrank_machine_real; see matrank.c for the elimination
 * certificate that settles the full-rank case without an SVD).
 * Arbitrary-precision input eliminates at its own precision.
 */
#include <float.h>

/* The default relative tolerance on machine singular values, shared by
 * MatrixRank and SingularValueList: a singular value below
 * 100 eps * s_1 counts as zero (the reference's cut, measured: 99.9 eps
 * is dropped, 100 eps kept, independent of the dimensions). */
#define MATRANK_MACHINE_TOL (100.0 * DBL_EPSILON)

/* Rank of the r x c real row-major machine matrix A (borrowed): the number
 * of singular values s_i > 0 with s_i >= tol_rel * s_1.  `fb_tol` is the
 * absolute pivot tolerance of the Gaussian-elimination fallback used only
 * without LAPACK or for non-finite entries.  -1 on allocation failure. */
int matrank_machine_real(const double* A, int r, int c, double tol_rel, double fb_tol);

Expr* builtin_matrixrank(Expr* res);
void  matrank_init(void);

#endif /* MATRANK_H */
