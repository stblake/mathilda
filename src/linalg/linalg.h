#ifndef LINALG_H
#define LINALG_H

#include <stddef.h>
#include <stdint.h>
#include "expr.h"

/* Built-in entry points registered by linalg_init().  Per-builtin
 * implementations live in their own translation units inside
 * src/linalg/ (dot.c, det.c, cross.c, ...). */
Expr* builtin_dot(Expr* res);
Expr* builtin_det(Expr* res);
Expr* builtin_permanent(Expr* res);          /* permanent.c */
Expr* builtin_cross(Expr* res);
Expr* builtin_rotationmatrix(Expr* res);
void  rotationmatrix_init(void);   /* RotationMatrix: registration + docstring */
Expr* builtin_norm(Expr* res);
Expr* builtin_normalize(Expr* res);
Expr* builtin_tr(Expr* res);
Expr* builtin_diagonal(Expr* res);
Expr* builtin_identitymatrix(Expr* res);
Expr* builtin_diagonalmatrix(Expr* res);
Expr* builtin_kroneckerproduct(Expr* res);   /* kronecker.c */
Expr* builtin_uppertriangularize(Expr* res); /* triangularize.c */
Expr* builtin_lowertriangularize(Expr* res); /* triangularize.c */
Expr* builtin_hilbertmatrix(Expr* res);
Expr* builtin_hankelmatrix(Expr* res);
Expr* builtin_toeplitzmatrix(Expr* res);
Expr* builtin_vandermondematrix(Expr* res);
/* Inverse and PseudoInverse live in src/matinv.h. */
Expr* builtin_matrixpower(Expr* res);
/* Eigenvalues / Eigenvectors live in src/mateigen.h. */
Expr* builtin_positive_definite_matrix_q(Expr* res);
Expr* builtin_negative_definite_matrix_q(Expr* res);
Expr* builtin_latticereduce(Expr* res);
Expr* builtin_findintegernullvector(Expr* res);
void linalg_init(void);

/* Exported LLL reduction of a REAL lattice given row-major as mpq_t.
 * rows[i*d + c] is entry (i, c); reduced in place.  If min_gso2 is a
 * pre-initialised mpq_t it receives the rigorous lambda_1^2 lower bound
 * min_i |b*_i|^2.  Returns 0 on success, 1 if the rows are dependent.
 * (Implemented in latticereduce.c; used by the number-field unit engine.) */
#include <gmp.h>
int lll_reduce_q(mpq_t* rows, int n, int d, mpq_t* min_gso2);

/* Definiteness of an n x n List matrix whose entries include exact numeric
 * constants (Pi, Sqrt[2], ...), by Sylvester's criterion on the Hermitian part:
 * every leading principal minor (times (-1)^k when `negative`) must be
 * Positive, which the certified sign of an exact constant decides. 1 definite,
 * 0 not, -1 undecided (or n too large for symbolic minors). In
 * definite_minors.c; shared by PositiveDefiniteMatrixQ and
 * NegativeDefiniteMatrixQ. */
int linalg_exact_definite_minors(Expr* m, int n, int negative);

/* True iff e is an exact (no approximate number) numeric quantity in the
 * NumericQ sense that is not a plain number: Pi, Sqrt[2], 1 + GoldenRatio. */
bool linalg_is_exact_constant(const Expr* e);

/* Helpers exposed for use by matsol.c (RowReduce / LinearSolve) and
 * mateigen.c (Eigenvalues / Eigenvectors). */
int   get_tensor_dims(Expr* e, int64_t* dims);
void  flatten_tensor(Expr* e, Expr** flat, size_t* idx);
Expr* laplace_det(Expr** flat, int original_n, int n, int row, int* cols);
/* Expanded Det of a matrix of polynomials over Q in their atoms, in FLINT
 * (permanent.c); NULL to decline.  `flat` is borrowed, row-major. */
Expr* linalg_det_mpoly(Expr** flat, int n);
Expr* exact_div_wrapper(Expr* num, Expr* den);
/* dot2: internal tensor-contraction helper used by Dot, MatrixPower, and the
 * eigenvalue solver.  Returns a freshly-allocated Expr*, or NULL on shape
 * mismatch (in which case *error_printed is set when a diagnostic was
 * already emitted).  Callers own the result. */
#ifndef __cplusplus
#include <stdbool.h>
#endif
Expr* dot2(Expr* a, Expr* b, bool* error_printed);

/* nd_dot_machine: BLAS-aware two-operand Dot for the Compile[] lowering
 * (src/compile/, A_NDFN2 / V_NDFN2).  Both operands must be dense NDArrays;
 * tries BLAS then the in-house kernel and returns NULL SILENTLY on a shape
 * mismatch or overflow -- no diagnostic, the interpreter fallback reports it.
 * A scalar for vector.vector, an NDArray otherwise.  Caller owns the result. */
Expr* nd_dot_machine(const Expr* a, const Expr* b);

/* Projection[u, v, (f)] (projection.c) and TensorProduct[t...]
 * (tensorproduct.c); la_projection_machine is the one machine kernel behind
 * every Projection surface. */
Expr* builtin_projection(Expr* res);
Expr* builtin_tensorproduct(Expr* res);
void la_projection_machine(const double* u, const double* v, int n, bool cplx, double* out);

#endif // LINALG_H
