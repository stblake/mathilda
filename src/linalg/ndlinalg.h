/*
 * src/linalg/ndlinalg.h
 *
 * NDArray fast-path layer for the linear-algebra builtins.
 *
 * `NDArray[...]` (EXPR_NDARRAY) is Mathilda's dense, row-major, machine-
 * precision numeric container. Every linalg builtin routes its NDArray inputs
 * through this module so the routine body never has to know about NDArray:
 * each builtin adds a single guard at the top,
 *
 *     if (linalg_call_has_ndarray(res)) return ndla_<op>(res);
 *
 * and `ndla_<op>` either
 *   - runs a genuine fast path over the flat `double` buffer (loaded via
 *     numarray.c's `na_load_*`, computed with an in-house double kernel or a
 *     `mat_lapack_*` routine, and rebuilt as an NDArray so the numeric linalg
 *     surface stays a closed system), or
 *   - falls back to `linalg_delist_and_reeval(res)` — the universal safety net
 *     that converts every top-level NDArray argument to a nested `List` and
 *     re-evaluates the call, so the routine's ordinary numeric-List path runs.
 *
 * All fast paths honour the builtin ownership contract: they never free `res`
 * (the evaluator does), return a freshly-owned `Expr*` on success, or `NULL`
 * (leaving the call unevaluated) on a genuine error after emitting the routine's
 * diagnostic. Loaded `double` buffers are always freed; the `NULL`/fall-through
 * branches allocate nothing that leaks.
 */
#ifndef MATHILDA_LINALG_NDLINALG_H
#define MATHILDA_LINALG_NDLINALG_H

#include "expr.h"
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* True when the call `res` (an EXPR_FUNCTION) has at least one direct argument
 * that is an EXPR_NDARRAY. This is the cheap predicate each builtin guards on. */
bool linalg_call_has_ndarray(const Expr* res);

/* Pack a plain List of machine REALS into an f64 buffer, so a small matrix --
 * below the packing threshold, hence never "already a buffer" -- still reaches
 * the NDArray fast paths. Declines (NULL) for anything already packed,
 * unpackable, or not sniffing to NDT_FLOAT64, which keeps exact Integer and
 * Rational matrices on the exact paths they are owed. The caller owns the
 * result; the argument is neither mutated nor freed. */
Expr* linalg_pack_machine_operand(const Expr* arg);

/* linalg_pack_machine_operand for a one-argument call: returns a rebuilt
 * `head[packed]` to hand to an ndla_* fast path, or NULL to decline. */
Expr* linalg_pack_machine_call1(const Expr* res);

/* Two-argument form (LinearSolve[m, v], Dot[a, b]). Declines unless BOTH
 * operands are machine-real, so a mixed exact/machine call keeps its exact
 * path rather than being half-converted. */
Expr* linalg_pack_machine_call2(const Expr* res);

/* Universal fallback: rebuild `res` with every top-level NDArray argument
 * replaced by its nested-List form and evaluate the result. Returns a freshly
 * owned Expr* (the evaluated call), or NULL if the rebuilt call cannot be
 * evaluated. Never frees `res`. The rebuilt call has no NDArray arguments, so
 * it cannot re-enter a `linalg_call_has_ndarray` guard -- but a pack-and-try
 * builtin would pack the plain List straight back, so those probe through
 * linalg_try_fast, under which this returns NULL for the probed call. */
Expr* linalg_delist_and_reeval(Expr* res);

/* Run fast path `fast` on `packed_call` (from linalg_pack_machine_call1/2) as
 * a PROBE: where it would decline by delisting and re-evaluating, it returns
 * NULL instead, so the caller falls through to its own generic List path.
 *
 * Det, Inverse and LinearSolve pack a small machine-real List to reach the
 * buffer path. When that path declines -- a non-square Det, a singular
 * Inverse -- it delisted and re-evaluated, which called the same builtin on
 * the same plain List, which packed it again: Det[{{1., 2., 3.}, {4., 5., 6.}}]
 * ran to $RecursionLimit and printed rows of Hold[List][...]. Only the probed
 * call itself is affected; nested evaluations inside the fast path keep the
 * ordinary fallback. */
Expr* linalg_try_fast(Expr* (*fast)(Expr*), Expr* packed_call);

/* Per-routine NDArray fast paths. Each takes the full call `res`, parses the
 * arguments it needs, and returns a fast-path result, a genuine-error NULL, or
 * `linalg_delist_and_reeval(res)` when the buffer path does not apply. */
/* ---- conditioning (::luc / ::sing) -------------------------------------
 *
 * The reference warns Head::luc ("Result for Head of badly conditioned matrix
 * m may contain significant numerical errors.") when the LAPACK ?gecon
 * reciprocal condition estimate of the factored machine matrix is below
 * ND_LUC_RCOND = 10^6 machine epsilons (probed: an rcond of 2.215e-10 warns,
 * 2.23e-10 does not).  Inverse measures it in the 1-norm; Det, LinearSolve and
 * LUDecomposition in the infinity norm.  MatrixPower[m, -k] calls a machine
 * matrix singular (MatrixPower::sing, unevaluated) below ND_SING_RCOND =
 * 100 epsilons, 1-norm. */
#define ND_LUC_RCOND  (1.0e6 * 2.220446049250313e-16)
#define ND_SING_RCOND (1.0e2 * 2.220446049250313e-16)

/* rcond of an n x n column-major ?getrf factorisation LU (interleaved re/im
 * when cplx), given the `norm` ('1' or 'I') of the matrix BEFORE factoring.
 * 0 when the estimate fails or the matrix is singular. */
double nd_lu_rcond(char norm, const double* LU, int n, bool cplx, double anorm);
/* The `norm` of an n x n column-major machine matrix (call before ?getrf). */
double nd_mat_norm(char norm, const double* A, int n, bool cplx);
/* Emit head::luc for matrix m (routed through mth_message). */
void nd_warn_luc(const char* head, const Expr* m);
/* Det of a plain List-of-Lists n x n machine-real matrix, n <= 8, without
 * packing it first: the same in-line LU, ::luc test and pivot product as the
 * packed fast path (so the same bits).  NULL for any other shape. */
Expr* nd_det_small_list(const Expr* m);
/* rcond of a square machine matrix m (a machine List, packed or NDArray), in
 * `norm`; 0 for a singular one.  False when m is not a square machine matrix
 * or LAPACK is unavailable. */
bool nd_machine_rcond(const Expr* m, char norm, double* rcond);

/* True (and cleared) when the last fast path decided its call stays
 * unevaluated and has already emitted the reason: the caller must return NULL
 * rather than run its generic path. */
bool linalg_fast_refused(void);

Expr* ndla_det(Expr* res);          /* Det[m]                         */
Expr* ndla_permanent(Expr* res);    /* Permanent[m] (permanent.c)     */
Expr* ndla_inverse(Expr* res);      /* Inverse[m]                     */
Expr* ndla_linearsolve(Expr* res);  /* LinearSolve[m, b]              */
Expr* ndla_matrixrank(Expr* res);   /* MatrixRank[m]                  */
Expr* ndla_tr(Expr* res);           /* Tr[m] (2-D, default Plus)      */
Expr* ndla_norm(Expr* res);         /* Norm[v] / Norm[v, p] / Norm[m] */
/* Induced matrix norm of an NDArray, straight to LAPACK (dlange/zlange, or
 * gesdd for the spectral 2-norm). `pe` may be NULL for the default 2-norm.
 *
 * Unlike ndla_norm this NEVER defers via linalg_delist_and_reeval -- it returns
 * NULL on anything it does not handle. src/linalg/norm.c calls it to give a
 * plain machine-numeric matrix the same answer a packed one gets, and deferring
 * there would re-enter builtin_norm and recurse without bound. */
Expr* ndla_matrix_norm_direct(Expr* v, Expr* pe);
Expr* ndla_normalize(Expr* res);    /* Normalize[v]                   */
Expr* ndla_cross(Expr* res);        /* Cross[u, v] (3-vectors)        */
Expr* ndla_projection(Expr* res);   /* Projection[u, v]               */
Expr* ndla_tensorproduct(Expr* res);/* TensorProduct[a, b] (two arrays)*/
/* The matrix functions (src/linalg/matfunc.c): the whole call, a float64 or
 * complex64 buffer straight to the machine kernels (an integer buffer is
 * delisted for the exact engine).  Compile[] delegates to the same functions. */
Expr* ndla_matrixexp(Expr* res);       /* MatrixExp[m], MatrixExp[m, v]  */
Expr* ndla_matrixlog(Expr* res);       /* MatrixLog[m]                   */
Expr* ndla_matrixfunction(Expr* res);  /* MatrixFunction[f, m]           */

/* The dense matrix heads added with the SparseArray linear-algebra work.  Each
 * is DEFINED next to its builtin (cholesky.c, hessenberg.c, ...) because it is
 * that builtin's machine kernel, not a separate implementation: the boxed
 * machine path, the packed path, the visible NDArray and Compile[] all call the
 * same raw-double helper, so the four surfaces agree bit for bit.  None of them
 * delists and re-evaluates on a numerical failure (a non-positive-definite
 * Cholesky, say): it reports the message and returns NULL, as the boxed path
 * does for the same matrix. */
Expr* ndla_choleskydecomposition(Expr* res);   /* cholesky.c          */
Expr* ndla_singularvaluelist(Expr* res);       /* singularvaluelist.c */
Expr* ndla_minors(Expr* res);                  /* minors.c            */
Expr* ndla_adjugate(Expr* res);                /* minors.c            */
Expr* ndla_orthogonalize(Expr* res);           /* orthogonalize.c     */
Expr* ndla_hessenbergdecomposition(Expr* res); /* hessenberg.c        */

/* ------------------------------------------------------------------------
 * The SVD pair: PseudoInverse[m] and LeastSquares[m, b].
 *
 * These do NOT take the call and do NOT defer via linalg_delist_and_reeval,
 * for the reason docs/notes/plans/HPC_IMPROVEMENT_PLAN.md item 10.2 records: a fast path
 * that declines by re-evaluating the call re-enters the builtin that dispatched
 * to it. `NULL` means "I decline"; the caller then runs its own path with the
 * arguments it already has, and there is no way back in.
 *
 * Both are restricted to a REAL rank-2 float64 buffer, which is what makes them
 * safe rather than merely fast: the exact pipeline in inv.c is the right answer
 * for an exact matrix, and an integer buffer never arrives here because neither
 * head is on pack.c's INT64_OK list. Complex input declines.
 *
 * `tol_automatic` / `tol_value` carry the call's Tolerance option. Automatic is
 * the LAPACK convention max(m,n) * eps * sigma_max; an explicit value is taken
 * as a fraction of sigma_max, matching Mathematica's documented meaning.
 * ---------------------------------------------------------------------- */
Expr* ndla_pseudoinverse_direct(const Expr* a, bool tol_automatic, double tol_value);
Expr* ndla_leastsquares_direct(const Expr* a, const Expr* b,
                               bool tol_automatic, double tol_value);

#ifdef __cplusplus
}
#endif

/* Raw-buffer cores of Norm / Normalize (shared by the packed path and the
 * LinkedList arms, so the two cannot drift). `buf` is n doubles, or n
 * interleaved (re, im) pairs when cplx; ndla_matrix_norm_buf takes a
 * column-major r x c matrix it frees, and order `pe` (NULL, 1, 2, Infinity,
 * "Frobenius"), NULL when it declines. */
double ndla_vec_norm_buf(const double* buf, int n, bool cplx, double p, bool p_inf);
void   ndla_vec_normalize_buf(double* buf, int n, bool cplx);
Expr*  ndla_matrix_norm_buf(double* A, int r, int c, bool cplx, const Expr* pe);

#endif /* MATHILDA_LINALG_NDLINALG_H */
