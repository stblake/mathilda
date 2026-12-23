/* Mathilda — vectorised method of lines for NDSolve (machine precision).
 *
 * The symbolic front-ends in ndsolve_mol.c build one right-hand-side
 * expression per grid node (the stencil substituted into the solved PDE).
 * This engine keeps the PDE as ONE compiled program per dependent function,
 * evaluated over whole grid arrays, and applies the spatial operators
 * numerically:
 *
 *   dU_k/dt = G_k(t, x, y, U_l, D U_l, ...)       (arrays over the grid)
 *
 *  - the differentiation operators D are sparse (finite differences of any
 *    order, on uniform or user-given "Coordinates") or dense (Chebyshev or
 *    Fourier "Pseudospectral") matrices along each axis, applied to the full
 *    node line whose boundary values come from the boundary conditions,
 *    eliminated numerically at each evaluation;
 *  - the state is node-major (all functions and time levels of a node
 *    together), so the Jacobian of a 1-D problem is banded and of a 2-D one
 *    block-banded;
 *  - the Jacobian is exact in structure: J = sum_s diag(dG/d arg_s) E_s, the
 *    E_s being the (boundary-eliminated) linear spatial operators, recovered
 *    once by structured probing, the pointwise partials by central differences
 *    in argument space.  It is handed to the implicit integrators as a sparse
 *    matrix through the NdProblem's jac_csr_hook; they factor their own
 *    iteration matrix from it (a band LU, else the sparse LU: UMFPACK or the
 *    RCM band factor), reused across Newton iterations and steps.
 *
 * Scope: one or two spatial dimensions, any number of dependent functions of
 * temporal order 1 or 2, spatial derivatives up to order 8 (mixed in 2-D),
 * linear boundary conditions a u + b u_n + r == 0 (Dirichlet, Neumann, Robin;
 * coefficients in t and the tangential coordinate), periodic axes, and free
 * (outflow) ends for first-order axes.  Anything else -- complex-valued PDEs,
 * WorkingPrecision above machine precision, Compiled -> False, an
 * EvaluationMonitor, a right-hand side that does not compile -- is declined and
 * the symbolic front-ends take it. */
#ifndef NDSOLVE_MOLVEC_H
#define NDSOLVE_MOLVEC_H

#include "ndsolve_common.h"

/* Solve the canonical method-of-lines call `res` (NDSolve[eqns, funcs, {t,..},
 * {x,..}[, {y,..}], opts...], ranges in (t, x[, y]) order).  Returns the
 * {{u -> InterpolatingFunction[..], ...}} result.  NULL with *declined = true:
 * outside this engine's scope, nothing was reported (fall back).  NULL with
 * *declined = false: the problem was taken and failed after a message. */
Expr* nd_molvec_solve(Expr* res, const NdOpts* o, const char* forced_method, bool* declined);

/* Counters of the most recent nd_molvec_solve (for tests and benchmarks):
 * the vectorised right-hand-side and Jacobian evaluations, the sparse
 * factorisations, the Newton iterations, the grid size per axis, and whether
 * the last solve ran in this engine at all.  Surfaced to the language as
 * NDSolve`MethodOfLinesStatistics[]. */
typedef struct {
    bool    used;
    int64_t nrhs, njac, nlu, nnewton, nprobe;
    int64_t npts[2];
    int64_t nunknowns;
    int64_t jac_nnz;
    const char* rhs_kind;      /* "array" or "scalar" program evaluation */
} NdMolvecStats;
const NdMolvecStats* nd_molvec_last_stats(void);

/* Register NDSolve`MethodOfLinesStatistics. */
void nd_molvec_init(void);

#endif /* NDSOLVE_MOLVEC_H */
