/* Mathilda — NDSolve delay-differential equations (method of steps).
 *
 * y'(t) = f(t, y(t), y(t - tau_1), ..., y'(t - tau_k), ...) with constant
 * delays tau_i > 0 and a history y(t) = phi(t) for t <= t0 (the condition
 * y[t /; t <= t0] == phi[t]; a plain y[t0] == c is the constant history c,
 * NDSolve::ihist).  Every delayed term u^(j)[t - tau] of the right-hand side
 * is a symbol z_m of the reduced problem whose value the sampler fills before
 * each evaluation (NdProblem.extra_*): from the history function when
 * t - tau <= t0, else from the solution computed so far, by the cubic
 * Hermite interpolant of its nodes (values and slopes, so a neutral term
 * u'[t - tau] reads the slope).  The one-step driver caps the step at the
 * smallest delay -- so every delayed point lies in the part already computed
 * -- and lands on the breakpoints t0 + n1 tau_1 + ... + nk tau_k, where the
 * solution's derivatives jump. */
#ifndef NDSOLVE_DELAY_H
#define NDSOLVE_DELAY_H

#include "ndsolve_common.h"

typedef struct NdDelay NdDelay;

typedef struct {
    size_t comp;     /* reduced state component (u^(j) with j < order), or  */
    bool   slope;    /* ... the slope of component comp (j == order: neutral) */
    double tau;      /* the constant delay                                   */
    Expr*  hist;     /* history of this term in t (owned): phi^(j)(t)        */
} NdDelayTerm;

/* Build from the terms (consumed: their hist expressions are owned by the
 * result).  t0 = the initial point, tmax the end. */
NdDelay* nd_delay_new(NdDelayTerm* terms, size_t nterms, const char* tvar,
                      double t0, double tmax);
void     nd_delay_free(NdDelay* D);

/* The smallest delay. */
double   nd_delay_min_tau(const NdDelay* D);

/* The solution so far (borrowed; the driver's node table). */
void     nd_delay_set_solution(NdDelay* D, const NdSolution* sol);

/* Fill vals[0..nterms) with the delayed values at time t.  False when a
 * history value does not evaluate to a real number. */
bool     nd_delay_values(NdDelay* D, double t, double* vals);

/* The first breakpoint strictly after t (HUGE_VAL when none is left). */
double   nd_delay_next_breakpoint(const NdDelay* D, double t);

#endif /* NDSOLVE_DELAY_H */
