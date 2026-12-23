/* Mathilda -- time integration of a finite-element semi-discretisation.
 *
 * A linear evolution equation discretised in space by finite elements (1-D in
 * fem1d.c, planar regions in fem.c) is the mass-matrix ODE system
 *
 *     m2 M U'' + m1 M U' + K U = F(t)          (m2 = 0: first order)
 *
 * over the free (non-Dirichlet) nodes, F(t) = Fs(t) - Kc g(t) - m1 Mc g'(t)
 * - m2 Mc g''(t) carrying the source and the Dirichlet values g(t) of the
 * fixed nodes through the free-fixed couplings Kc, Mc.  This module hands it
 * to the shared NDSolve integrators through the NdProblem hooks: the right
 * side applies M^-1 (one sparse Cholesky of M, factored once) for the
 * explicit methods, and the implicit ones (the stiff family,
 * ndsolve_stiff_la.c) get the mass-matrix form B y' = g(t, y) with its
 * constant Jacobian G:
 *     first order:   B = m1 M,             G = -K
 *     second order:  y = (U, V), B = diag(I, m2 M),  G = [[0, I], [-K, -m1 M]]
 * and factor the sparse a B - G themselves (real and complex shifts, so every
 * implicit method applies), never the dense M^-1 K. */
#ifndef MATHILDA_FEM_TIME_H
#define MATHILDA_FEM_TIME_H

#include "ndsolve_common.h"
#include <stdint.h>

typedef struct {
    int64_t n;                  /* free dofs                                */
    /* CSR n x n (borrowed) */
    const int64_t *Krp, *Kci; const double* Kx;
    const int64_t *Mrp, *Mci; const double* Mx;
    /* free-fixed couplings, CSR n x nfix (borrowed; NULL when nfix == 0) */
    int64_t nfix;
    const int64_t *Kcrp, *Kcci; const double* Kcx;
    const int64_t *Mcrp, *Mcci; const double* Mcx;
    const double* xy;           /* free-node coordinates, 2 per node (ordering) */
    bool symmetric;             /* K symmetric: Cholesky iteration matrices      */
    int torder;                 /* 1 or 2                                         */
    double m1, m2;
    /* Fs(t) into F[n] (may be NULL: zero source); the fixed values and their
     * first two time derivatives into g, gd, gdd [nfix] (NULL: none fixed) */
    bool (*source)(void* ctx, double t, double* F);
    bool (*fixed)(void* ctx, double t, double* g, double* gd, double* gdd);
    void* ctx;
    bool source_const;          /* Fs independent of t: evaluated once         */
    bool fixed_const;           /* g independent of t                           */
    const double* U0; const double* V0;   /* initial free values (V0: order 2) */
} FemTimeProblem;

/* Integrate over [tmin, tmax] from t0 with the options in `opts` (the trailing
 * NDSolve options: PrecisionGoal, AccuracyGoal, MaxSteps, MaxStepSize,
 * StartingStepSize, Method -> time integrator; BDF by default at first order,
 * the explicit default at second).  The solution's state rows are U (and V)
 * at the free nodes.  Returns false after a message. */
bool fem_time_solve(FemTimeProblem* T, Expr** opts, size_t nopt, const char* tvar,
                    double t0, double tmin, double tmax, NdSolution* sol);

#endif /* MATHILDA_FEM_TIME_H */
