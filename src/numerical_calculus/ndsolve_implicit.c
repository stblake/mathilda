/* Mathilda — NDSolve implicit steppers: registry entries for "BDF",
 * "BackwardEuler" and "ImplicitTrapezoid".
 *
 * All three are integrated by the stiff family's own loop
 * (ndsolve_stiff_driver.c): "BDF" by the variable-order quasi-constant-step
 * engine of ndsolve_bdf.c, BackwardEuler as the one-stage RadauIIA method and
 * ImplicitTrapezoid as the two-stage LobattoIIIA method of the implicit
 * Runge-Kutta engine (ndsolve_irk.c) -- adaptive, with the filtered embedded
 * error estimate, reused Jacobians and LU factors. */
#include "ndsolve_stiff.h"

const NdStepper nd_stepper_backward_euler = {
    "BackwardEuler", ND_IMPLICIT | ND_MULTISTEP, 1, 1, 0, NULL,
    "NDSolve`BackwardEuler[eqns, u, {x, xmin, xmax}]\n"
    "\tImplicit (backward) Euler method, order 1, L-stable: the one-stage\n"
    "\tRadauIIA method, with simplified Newton (reused Jacobian and LU) and an\n"
    "\tadaptive step from a filtered error estimate."
};

const NdStepper nd_stepper_implicit_trapezoid = {
    "ImplicitTrapezoid", ND_IMPLICIT | ND_MULTISTEP, 2, 2, 0, NULL,
    "NDSolve`ImplicitTrapezoid[eqns, u, {x, xmin, xmax}]\n"
    "\tImplicit trapezoidal rule (the two-stage LobattoIIIA method), order 2,\n"
    "\tA-stable; simplified Newton, adaptive step."
};

const NdStepper nd_stepper_bdf = {
    "BDF", ND_IMPLICIT | ND_MULTISTEP, 5, 5, 0, NULL,
    "NDSolve`BDF[eqns, u, {x, xmin, xmax}]\n"
    "\tBackward differentiation formulas, variable order 1-5\n"
    "\t(\"MaxDifferenceOrder\" -> q), quasi-constant step size with interpolated\n"
    "\thistory, modified Newton with the Jacobian and LU reused across steps\n"
    "\t(analytic, banded for the method of lines).  \"NDF\" -> True gives the\n"
    "\tnumerical differentiation formulas of scipy's BDF / ode15s."
};

NdStatus nd_multistep_bdf(NdProblem* P, const NdOpts* o, NdSolution* sol) {
    return nd_stiff_integrate(P, &nd_stepper_bdf, o, sol);
}
