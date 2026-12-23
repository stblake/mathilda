/* Mathilda — NDSolve one-step explicit methods: the shared driver and the
 * method-object interface (internal to ndsolve_rk*.c and ndsolve_euler.c).
 *
 * Every explicit one-step method of NDSolve (the ExplicitRungeKutta pairs,
 * ExplicitEuler / ExplicitMidpoint / ExplicitModifiedMidpoint, Extrapolation,
 * DoubleStep, Projection, OrthogonalProjection, SymplecticPartitionedRungeKutta,
 * Composition, Splitting, LocallyExact) is an `NdOsm` object: a step function
 * plus optional dense output, post-step hook and own step-size proposal.  One
 * driver, nd_osm_integrate, owns the time loop, the error-controlled step-size
 * selection (a PI controller on the WRMS error), rejection, MaxSteps,
 * StepMonitor, WhenEvent location and the solution nodes.  Methods nest:
 * DoubleStep, Projection, Composition and Splitting wrap sub-method objects
 * built by the same factory (nd_osm_build), so {"Projection", Method ->
 * {"Extrapolation", Method -> "ExplicitEuler"}} composes without special cases.
 *
 * The steppers registered in ndsolve_common.c carry ND_SELF_DRIVEN, and
 * nd_integrate hands them to nd_rk_integrate, which reads Method's sub-options
 * from NdOpts.method_subopts.
 */
#ifndef NDSOLVE_RK_H
#define NDSOLVE_RK_H

#include "ndsolve_common.h"
#include "ndsolve_tableau.h"
#include "../print.h"

typedef struct NdOsm NdOsm;

struct NdOsm {
    const char* name;      /* method name, for messages                         */
    int    order;          /* order of the propagated solution                  */
    /* Error-estimate order q (the controller exponent is 1/(q+1)); 0 = a fixed
     * step method: the driver takes the step it is given, no error estimate. */
    int    q;
    bool   fsal;           /* step() writes f(t+h, Ynew) into fnew              */
    bool   symmetric;      /* a symmetric (time-reversible) one-step map        */
    bool   needs_fixed;    /* geometric integrator: constant step by default    */

    /* Advance (t, Y) by h; f0 = f(t, Y) is always supplied.  Writes Ynew, and
     * fnew when fsal.  For q > 0 writes *err, the scaled error norm (<= 1
     * accepts).  May write *h_next (initialised to 0 by the driver) to propose
     * its own next step (Extrapolation); the driver then skips its controller.
     * Returns false on a failed step (bad sample); the driver halves h. */
    bool (*step)(NdOsm* M, NdProblem* P, double t, const double* Y,
                 const double* f0, double h, double* Ynew, double* fnew,
                 double* err, double* h_next);
    /* Dense output inside the last step() call (theta in [0, 1]); NULL if the
     * method has none.  Valid only for the last step taken. */
    bool (*dense)(NdOsm* M, NdProblem* P, double theta, double* out);
    /* After an accepted step: may modify Y in place (projection); returns true
     * when it did (the driver then re-evaluates f).  NULL = none. */
    bool (*post)(NdOsm* M, NdProblem* P, double t, double* Y);
    void (*free_fn)(NdOsm* M);

    /* step-size controller: fac = safety err^(-k1/(q+1)) err_prev^(k2/(q+1)),
     * clamped to [rmin, rmax] (no growth right after a rejection) */
    double k1, k2, rmin, rmax, safety;
    bool   reject_cap;     /* no growth on the step after a rejection         */
    bool   stop;           /* set by post(): end the integration here         */

    /* statistics (accumulated by step() for the inner evaluations) */
    long   nfev;
};

/* Controller defaults: {k1, k2} = {1, 0}, ratio bounds {1/8, 4}, safety 0.9. */
void nd_osm_defaults(NdOsm* M);
/* Step-doubling wrapper of a fixed-step map (takes ownership of `sub`). */
NdOsm* nd_osm_doublestep_wrap(NdProblem* P, NdOsm* sub, bool local_extrapolation);

/* Build the method object for `spec`: a String/Symbol method name, or a List
 * {"Name", subopt -> v, ...}.  `fallback` is the method name used when spec is
 * NULL.  On failure emits a message and returns NULL. */
NdOsm* nd_osm_build(NdProblem* P, const NdOpts* o, const Expr* spec, const char* fallback);
void   nd_osm_free(NdOsm* M);

/* Count one right-hand-side evaluation (statistics) and evaluate. */
bool nd_osm_rhs(NdOsm* M, NdProblem* P, double t, const double* Y, double* out);

/* The shared driver over [tmin, tmax] from (t0, Y0). */
NdStatus nd_osm_integrate(NdProblem* P, NdOsm* M, const NdOpts* o, NdSolution* sol);

/* ---- method factories (one per family) ---- */
/* ExplicitRungeKutta with an explicit tableau (machine doubles). */
NdOsm* nd_osm_erk_new(NdProblem* P, const NdErkTableau* T, bool local_extrap_off,
                      const double ctrl[2], const double ratio[2], double safety,
                      bool stiff_test);
NdOsm* nd_osm_erk_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts);
/* Fixed-step one-step maps (ndsolve_euler.c). */
NdOsm* nd_osm_euler_new(NdProblem* P);
NdOsm* nd_osm_midpoint_new(NdProblem* P);
NdOsm* nd_osm_modmidpoint_new(NdProblem* P, int nsub);
NdOsm* nd_osm_rk4_new(NdProblem* P);
/* Gragg's modified midpoint rule over H in n (even) substeps, smoothed or
 * not; s0..s2 are d-vector scratch.  ndsolve_euler.c. */
bool nd_gragg(NdOsm* M, NdProblem* P, double t, const double* Y, const double* f0,
              double H, int n, bool smooth, double* out, double* s0, double* s1, double* s2);
/* ndsolve_rk_extrap.c */
NdOsm* nd_osm_extrapolation_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts);
/* ndsolve_rk_geom.c: DoubleStep, Projection, OrthogonalProjection, SPRK,
 * Composition, Splitting, LocallyExact */
NdOsm* nd_osm_doublestep_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts);
NdOsm* nd_osm_projection_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts);
NdOsm* nd_osm_orthoproj_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts);
NdOsm* nd_osm_sprk_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts);
NdOsm* nd_osm_composition_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts);
NdOsm* nd_osm_splitting_from_opts(NdProblem* P, const NdOpts* o, const Expr* subopts);
NdOsm* nd_osm_locallyexact_new(NdProblem* P);

/* ---- sub-option helpers ---- */
/* The value (borrowed) of sub-option `name` (a String or Symbol key) in the
 * method list {"Name", k -> v, ...}, or NULL. */
const Expr* nd_subopt(const Expr* subopts, const char* name);
/* Emit NDSolve::moptx for a key of `subopts` not in `allowed` (NULL-ended);
 * returns false when one was found. */
bool nd_subopts_check(const Expr* subopts, const char* method, const char* const* allowed);
/* Is v the symbol Automatic (or absent)? */
bool nd_is_automatic(const Expr* v);
/* Read an integer / real / pair; false when v is not of that form. */
bool nd_expr_int(const Expr* v, int* out);
bool nd_expr_real(const Expr* v, double* out);
bool nd_expr_pair(const Expr* v, double out[2]);
/* InputForm text of e (caller frees). */
static inline char* nd_rk_str(const Expr* e) { return e ? expr_to_string((Expr*)e) : NULL; }
/* The message head (NDSolve or NDSolveValue). */
const char* nd_rk_head(void);

/* Last driver run's statistics, exposed as NDSolve`ExplicitStatistics[]. */
typedef struct {
    long accepted, rejected, nfev;
    int  rhs;            /* 0 interpreted, 1 compiled programs, 2 linear operator */
    int  order;          /* order of the propagated solution (the pair's p)       */
} NdRkStats;
extern NdRkStats nd_rk_last_stats;

/* Map the dependent-variable forms of `e` (u[t], u'[t], ..., by the problem's
 * function table) to the reduced state symbols; returns a new expression. */
Expr* nd_rk_to_reduced(NdProblem* P, const Expr* e);
/* The reduced component whose derivative is lhs = u^(m)[t] (m >= 1). */
bool nd_rk_deriv_component(NdProblem* P, const Expr* lhs, size_t* comp);

#endif /* NDSOLVE_RK_H */
