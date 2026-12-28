/* nsolve_system.h — numerical solver for square polynomial systems.
 *
 * Three engines, each returning every isolated complex solution of a
 * zero-dimensional system  f_1 == ... == f_m == 0  in variables x_1 .. x_n:
 *
 *   total-degree homotopy continuation (gamma-trick start system, RK4
 *       predictor / Newton corrector path tracking, Newton refinement), used
 *       for a square system with no solutions at infinity -- where every path
 *       ends at a finite solution and the count prod deg f_i is exact;
 *   the polyhedral (BKK) homotopy (nsolve_polyhedral.h), for a square
 *       system with solutions at infinity: one path per unit of mixed
 *       volume, complete when that many distinct roots are verified;
 *   the eigenvalue / multiplication-matrix method: certified Groebner basis
 *       over Q, quotient-ring monomial basis, eigenvectors of multiplication
 *       by a generic linear form (matrices in floating point), Newton polish.
 *
 * NSYS_AUTOMATIC picks by that structure; NSYS_HOMOTOPY is the same (a
 * homotopy where one applies; the eigenvalue method decides every shortfall);
 * NSYS_ENDOMORPHISM forces the eigenvalue method.
 *
 * Both build their numeric work from exact Expr coefficients, so integer,
 * rational, real, and complex coefficients are all supported, with solutions
 * over the complexes (the Reals domain just discards the non-real ones).
 *
 * Returns a freshly owned List of solution rule-lists
 *   {{x -> r, y -> s, ...}, ...}
 * or NULL when the system is outside the supported envelope (positive-
 * dimensional, not a numeric polynomial system in the given variables, or
 * the engines could not finish), letting the caller fall back or leave
 * NSolve unevaluated.  A positive-dimensional system sets *dim_out (when not
 * NULL) to the dimension of its solution set, else *dim_out is 0.
 */
#ifndef MATHILDA_NSOLVE_SYSTEM_H
#define MATHILDA_NSOLVE_SYSTEM_H

#include "expr.h"
#include <stdbool.h>

typedef enum { NSYS_HOMOTOPY = 0, NSYS_ENDOMORPHISM, NSYS_AUTOMATIC } NSysMethod;

Expr* nsolve_polynomial_system(Expr** polys, int npoly, Expr** vars, int nvar,
                               NSysMethod method, bool reals_only,
                               bool want_machine, long bits, long max_roots,
                               int verify, unsigned long seed, int* dim_out);

/* Elimination / triangular solver (Method -> "Symbolic", and the fallback
 * for nsolve_polynomial_system): a lexicographic Gröbner basis solved by
 * NRoots back-substitution.  Same return contract as above. */
Expr* nsolve_system_eliminate(Expr** polys, int npoly, Expr** vars, int nvar,
                              bool reals_only, bool want_machine, long bits,
                              long max_roots, int verify);

#endif /* MATHILDA_NSOLVE_SYSTEM_H */
