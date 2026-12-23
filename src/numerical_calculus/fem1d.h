/* Mathilda -- the finite element method on an interval.
 *
 * Linear second-order problems in one space variable,
 *
 *     m2 u_tt + m1 u_t + a2(x) u_xx + a1(x) u_x + a0(x) u + r(t, x)
 *         + s NeumannValue[g, pred] == 0,
 *
 * steady (m1 = m2 = 0: Poisson / Helmholtz / reaction-diffusion boundary
 * value problems) or evolving (heat, wave, damped wave), discretised by
 * Lagrange elements of order 1 or 2 ("MeshOrder") on a uniform mesh of
 * element length "MaxCellMeasure" (default: 100 elements).  The weak form is
 *     Int (-a2) u' v' + (a1 - a2') u' v + a0 u v + boundary terms,
 * Dirichlet values (u[a] == g, DirichletCondition) fix end nodes, Neumann
 * (u'[a] == g, NeumannValue) and Robin (alpha u + beta u' + rho == 0) ends
 * enter the boundary term.  Steady problems are one sparse solve; evolving
 * ones go to fem_time.c.  Results are InterpolatingFunctions over the nodes
 * (and the accepted times). */
#ifndef MATHILDA_FEM1D_H
#define MATHILDA_FEM1D_H

#include "../expr.h"
#include <stdbool.h>

/* NDSolve by 1-D finite elements.  `eqs` the equation list, `uspec` the
 * unknown (u, u[x], u[t, x]), `trange` {t, t0, t1} or NULL (steady), xvar and
 * [a, b] the interval, opts the trailing options.  Returns the rule list, or
 * NULL with *declined (outside the supported class, nothing reported) or
 * after a message. */
Expr* fem1d_solve(Expr* eqs, Expr* uspec, Expr* trange, const char* xvar, double a, double b,
                  Expr** opts, size_t nopt, bool* declined);

/* {x} in Line[{{a}, {b}}] or Interval[{a, b}]: the variable and the ends. */
bool fem1d_region(const Expr* spec, const char** xvar, double* a, double* b);

/* NDSolve[eqs, u, {x, a, b}, Method -> "FiniteElement"] and the method of
 * lines with "SpatialDiscretization" -> "FiniteElement": is this a request for
 * the finite element method? */
bool fem1d_requested(Expr** opts, size_t nopt);

#endif /* MATHILDA_FEM1D_H */
