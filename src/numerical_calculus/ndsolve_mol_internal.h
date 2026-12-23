/* Mathilda — helpers shared by the method-of-lines front-ends
 * (ndsolve_mol.c, the symbolic per-node builders, and ndsolve_molvec.c, the
 * vectorised engine).  Private to src/numerical_calculus. */
#ifndef NDSOLVE_MOL_INTERNAL_H
#define NDSOLVE_MOL_INTERNAL_H

#include "ndsolve_common.h"

/* The canonical coordinates c[0..m-1] = (t, x[, y]) of a tabulated point,
 * written in the user's argument order (the active output permutation set by
 * nd_mol_solve). */
void nd_mol_coord_d(const double* c, size_t m, double* out);

/* Initial-data sampler for the automatic grid: writes e(xs[i]) to out[i]. */
typedef bool (*NdMolSampler)(void* ctx, int which, const double* xs, size_t n, double* out);

/* The coarsest nested uniform grid 24*2^k + 1 (from n_default) on which the
 * degree-(order-1) interpolant of every initial function (which = 0..nic-1)
 * matches it at the cell midpoints to rtol * max|u0| + atol, up to
 * max_points; *excess > 0 is the scaled miss of the finest grid allowed. */
long nd_mol_auto_points_sampled(NdMolSampler s, void* ctx, int nic,
                                double xmin, double xmax, int order,
                                double rtol, double atol, long n_default,
                                long max_points, double* excess);

/* Cell means at the nodes next to a jump of the initial data e (NaN where
 * the point value stands), for the uniform n-point grid on [xmin, xmax];
 * NULL when there is no jump.  Caller frees. */
double* nd_mol_jump_values(const Expr* e, const char* xvar, double xmin, double xmax,
                           long n, NumericSpec spec, double atol);

/* The eerr message text (the reference's wording). */
void nd_mol_eerr(double est, const char* tvar, double t, const char* xvar, long npts);

#endif /* NDSOLVE_MOL_INTERNAL_H */
