/* Mathilda — NDSolve discontinuity processing.
 *
 * A right-hand side that contains a function which switches discontinuously
 * along a surface g(t, Y) = 0 -- Sign, UnitStep, HeavisideTheta, Boole, If,
 * Piecewise, Which and the comparisons in their conditions; Floor, Ceiling,
 * Round, IntegerPart, FractionalPart, Mod and Quotient; and the functions
 * whose derivative switches: Abs, Ramp, Max, Min, Clip -- is not smooth, and
 * an error-controlled integrator that steps across such a surface fights the
 * kink: it either crawls (NDSolve::ndsz, MaxSteps) or, where the field points
 * into the surface from both sides, chatters across it with ever smaller
 * steps.  y' == -Sign[y - 1/2] stopped at t = 0.5 with every method and its
 * solution extrapolated to -9.9e24 at t = 2.
 *
 * Processing (the reference's "DiscontinuityProcessing", on by default):
 *
 *   1. Analysis.  Every switching function in the reduced right-hand side is
 *      replaced by a DISCRETE BRANCH VARIABLE, a new state component with zero
 *      derivative: Sign[g] -> 2 w - 1, UnitStep[g] -> w, Abs[g] -> (2 w - 1) g,
 *      Max[a, b] -> b + w (a - b), If[c, a, b] -> B a + (1 - B) b with B the
 *      0/1 arithmetic of the condition's comparisons, Floor[g] -> s, ....  A
 *      two-valued switch has w = 1 on the side g > 0 and w = 0 on g < 0; an
 *      integer-valued one carries the integer s of its current cell.  Uses of
 *      one surface share one variable (g > 0 and g < 0 are w and 1 - w).
 *      Between switches the right-hand side is therefore smooth, and every
 *      method keeps its full order.
 *
 *   2. Crossing.  Each surface is an internal event of the WhenEvent layer
 *      (ndsolve_events.c), located by its between-node detection to the
 *      integrator's own accuracy -- on the frozen branch, whose analytic
 *      continuation past the surface is what makes the location exact.  The
 *      event resets the branch variable and the step restarts there, which
 *      every integration loop (explicit, stiff, multistep, MPFR) already does
 *      for a WhenEvent state reset; the solution carries the switch as a
 *      repeated abscissa with the two one-sided slopes.  A surface in t alone
 *      (UnitStep[t - 1], Floor[t]) is located to the rounding of t.
 *
 *   3. Sliding.  If after a crossing the field points into the surface from
 *      both sides, the solution slides along it (Filippov): a sliding flag m
 *      (another discrete component) switches the branch value to its
 *      equivalent value sigma(t, Y), the convex combination of the two
 *      one-sided fields that is tangent to the surface,
 *          sigma = G(lo) / (G(lo) - G(hi)),   G(v) = dg/dt with the branch at v,
 *      written guarded, G(lo)(G(lo) - G(hi)) / ((G(lo) - G(hi))^2 + 1 - m), so
 *      it is finite when it is not used.  The field is affine in the branch
 *      variable for every use above but a nonlinear one (Exp[Sign[g]]), which
 *      is first blended affinely between its two branches -- the Filippov
 *      combination itself.  Sliding ends when sigma reaches either branch
 *      value (the field on that side turns away from the surface).
 *
 * Off with Method -> {..., "DiscontinuityProcessing" -> False}.  A problem
 * without a switching function is left exactly as it was. */
#ifndef NDSOLVE_DISCONT_H
#define NDSOLVE_DISCONT_H

#include "ndsolve_common.h"

struct NdDiscont;

/* [discont] Analyse P->f (an ODE initial-value problem, after its events are
 * built): when it has switching functions, extend the reduced state with the
 * branch (and sliding) variables, rewrite P->f, choose the branches at the
 * initial point and register one event per surface.  Does nothing when there
 * is no switching function or `o` turns processing off (the
 * "DiscontinuityProcessing" rule is then removed from o->method_subopts,
 * which the integrators validate).  Never fails: a construct it cannot
 * represent is left as it was. */
void nd_discont_setup(NdProblem* P, NdOpts* o);

void nd_discont_free(struct NdDiscont* D);

/* ---- the event layer's interface (ndsolve_events.c) ---- */

/* Switch k's event fired at (te, Y): Y is updated in place to the branch (or
 * sliding mode) on the far side, for integration direction dir. */
void nd_discont_cross(NdProblem* P, struct NdDiscont* D, size_t k,
                      double te, double* Y, double dir);

/* Bring every switch other than `skip` (or all, for skip < 0) into agreement
 * with the state at (te, Y) after an event -- a WhenEvent state reset can jump
 * across a surface, and a second surface can be met at the same time.  With
 * `only` (indexed by switch) just the switches it marks are examined: the
 * event layer marks those whose (compiled) event function is not clearly
 * positive there.  Returns true when Y changed. */
bool nd_discont_reconcile(NdProblem* P, struct NdDiscont* D, long skip, const bool* only,
                          double te, double* Y, double dir);

/* The number of switches. */
size_t nd_discont_count(const struct NdDiscont* D);

/* Was switch k changed by the last cross/reconcile call (then it sits on its
 * surface, and its event's stored value is zero unless it slides)?  Reading
 * clears the flag. */
bool nd_discont_take_touched(struct NdDiscont* D, size_t k);

/* Is switch k in sliding mode in the state Y? */
bool nd_discont_sliding(const struct NdDiscont* D, size_t k, const double* Y);

/* Statistics of the last setup + integration (NDSolve`DiscontinuityStatistics). */
typedef struct {
    int64_t switches;    /* switching surfaces found                         */
    int64_t crossings;   /* branch changes at an event                       */
    int64_t slides;      /* sliding modes entered                            */
    int64_t reconciles;  /* branch corrections after another event           */
} NdDiscontStats;
extern NdDiscontStats g_nd_discont_stats;

/* Registers NDSolve`DiscontinuityStatistics (from ndsolve_init). */
void nd_discont_init(void);

#endif /* NDSOLVE_DISCONT_H */
