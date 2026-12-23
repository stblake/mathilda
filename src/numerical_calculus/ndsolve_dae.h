/* Mathilda — NDSolve differential-algebraic solver ("IDA").
 *
 * A system of n residual equations in n unknown states,
 *
 *     F(t, Y, Y') = 0,      Y(t0) = Y0 (the differential part given),
 *
 * covers semi-explicit index-1 DAEs (x' = f(x, z), 0 = g(x, z)), fully
 * implicit ODEs (y' + Sin[y'] == y) and, after index reduction (see
 * NdDaeProblem.G), higher-index mechanical systems such as the pendulum.
 * The integrator is the IDA scheme: variable-order (1-5), variable-step BDF
 * applied to the residual directly -- Y'_{n+1} is the derivative at t_{n+1} of
 * the polynomial through Y_{n+1}, Y_n, ..., Y_{n+1-k} on the actual mesh, and
 * modified Newton solves F(t, Y, alpha0 Y + beta) = 0 with the iteration
 * matrix dF/dY + alpha0 dF/dY'.  The local error is the predictor-corrector
 * difference scaled by the method's error constant, the order is chosen from
 * the scaled backward differences of orders k-1, k, k+1, and the initial
 * conditions are made consistent first (IDACalcIC's YA_YDP_INIT: the
 * algebraic components and the derivatives of the differential ones are
 * computed from F at t0 by damped Newton). */
#ifndef NDSOLVE_DAE_H
#define NDSOLVE_DAE_H

#include "ndsolve_common.h"

typedef struct {
    size_t       n;          /* states                                       */
    Expr**       F;          /* [n] residuals in ysym, ypsym, tvar (owned)   */
    Expr**       ysym;       /* [n] state symbols (owned)                    */
    Expr**       ypsym;      /* [n] derivative symbols (owned)               */
    const char*  tvar;
    double       t0, tmin, tmax;
    double*      Y0;         /* [n] initial values (owned)                   */
    bool*        y0_given;   /* [n] a condition gave Y0[i] (owned)            */
    double*      Yp0;        /* [n] initial derivative guesses (owned)       */
    /* Invariants for projection after index reduction: G(t, Y) = 0 (the
     * original constraints and their hidden derivatives), or ng = 0. */
    Expr**       G;          /* [ng] (owned)                                 */
    size_t       ng;
    /* result: which states are returned, as in NdProblem */
    size_t       nfun;
    const char** fun_names;  /* borrowed */
    size_t*      fun_state0; /* borrowed */
    bool         fun_applied;
} NdDaeProblem;

typedef enum {
    ND_DAE_OK = 0,
    ND_DAE_INIT,        /* no consistent initial values (ivcon)              */
    ND_DAE_SINGULAR,    /* singular iteration matrix: index > 1 (ndsdtc)     */
    ND_DAE_STEPSIZE,    /* step size underflow                               */
    ND_DAE_MAXSTEPS,
    ND_DAE_SAMPLE,      /* a residual did not evaluate to a real number      */
    ND_DAE_UNWIND       /* Throw / Abort from user code                      */
} NdDaeStatus;

/* Solve the DAE over [tmin, tmax] and build the NDSolve result rules (NULL on
 * failure after a message).  `head` names the messages (NDSolve or
 * NDSolveValue).  *adjusted is set when the given initial values were changed
 * to make them consistent (the caller issues NDSolve::ivres). */
Expr* nd_dae_solve(NdDaeProblem* D, const NdOpts* o, const char* head);

void nd_dae_problem_free(NdDaeProblem* D);

#endif /* NDSOLVE_DAE_H */
