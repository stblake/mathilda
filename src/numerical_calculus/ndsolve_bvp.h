/* Mathilda — NDSolve two-point boundary-value methods.
 *
 *   "Collocation"  scipy's solve_bvp (Kierzenka-Shampine, the bvp4c family):
 *                  the C1 cubic of 3-stage Lobatto IIIA collocation (4th
 *                  order) on a mesh, the global nonlinear system solved by
 *                  damped Newton with a banded (separated conditions) or
 *                  dense LU, and the mesh refined until the RMS of the
 *                  continuous residual S' - f(x, S), relative to 1 + |f|, is
 *                  below the tolerance on every interval (5-point Lobatto
 *                  quadrature; one node inserted where it is below 100 tol,
 *                  two where above).
 *   "Chasing"      linear problems y' = A(x) y + g(x) with separated
 *                  conditions: the conditions at each end are transferred
 *                  across the interval with orthonormalized rows (Abramov's
 *                  stable method of transfer of conditions,
 *                  U' = -U A + (U A U^T) U, v' = U g + (U A U^T) v), and at
 *                  every node the solution is the square system
 *                  [U_a; U_b] y = [v_a; v_b].  No growing mode is ever
 *                  integrated, so problems that defeat shooting (y'' = 400 y
 *                  over [0, 10]) are solved to the tolerance.
 *
 * Both work on the reduced first-order problem the front end built (P->f,
 * sampled through nd_rhs_real / nd_jacobian_real, compiled when possible) and
 * n condition residuals R_i(ya, yb) given in the symbols A[j] = y_j(a),
 * B[j] = y_j(b). */
#ifndef NDSOLVE_BVP_H
#define NDSOLVE_BVP_H

#include "ndsolve_common.h"

typedef struct {
    size_t  nbc;        /* = P->d                                          */
    Expr**  bc;         /* [nbc] residuals in ya/yb symbols (borrowed)      */
    Expr**  ya;         /* [d] symbols for y(a) (borrowed)                  */
    Expr**  yb;         /* [d] symbols for y(b) (borrowed)                  */
    double  a, b;
} NdBvpConds;

/* Fill sol with the solution's nodes (t, y, y').  Returns 0 on success,
 * 1 when the tolerance was not reached (the best solution is returned,
 * NDSolve::berr), 2 on failure (nothing usable; a message was issued
 * through `head`). */
int nd_bvp_collocation(NdProblem* P, const NdOpts* o, const NdBvpConds* C,
                       NdSolution* sol, const char* head);
int nd_bvp_chasing(NdProblem* P, const NdOpts* o, const NdBvpConds* C,
                   NdSolution* sol, const char* head);

#endif /* NDSOLVE_BVP_H */
