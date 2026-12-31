/* integrate.h
 *
 * Public entry points for the rational-function integrator.  The
 * top-level dispatcher `Integrate[f, x]` lives in the System` context
 * and routes to `Integrate`BronsteinRational[f, x]` (implemented in
 * intrat.c) when its input is a polynomial or a rational function in x.
 *
 * Phase 1 of the BronsteinRational port (see docs/notes/plans/INTEGRATE_PLAN.md).  The
 * non-rational fallback is the identity (returns the call unevaluated)
 * so this file remains a tiny shim — all real work is in intrat.c.
 */

#ifndef MATHILDA_INTEGRATE_H
#define MATHILDA_INTEGRATE_H

#include "expr.h"

/* `Integrate[f, x]` — System` builtin.  Validates that `f` is a
 * polynomial or a rational function in `x`; on success forwards to
 * `Integrate`BronsteinRational[f, x]`.  Returns NULL (leaving the call
 * unevaluated) for any other input. */
Expr* builtin_integrate(Expr* res);

/* Nesting depth of the public Integrate builtin's method cascade.  0 outside
 * any integration; 1 while the outermost (user-facing) Integrate[f, x] runs its
 * cascade; >= 2 inside a sub-integral spawned by an internal substitution
 * (DerivativeDivides' u = Log[x], etc.) that re-enters Integrate via the
 * evaluator.  The deep RischTranscendental decision stage reads this to fire the
 * user-facing Integrate::nonelem diagnostic only for the ORIGINAL integrand
 * (depth <= 1), never for an internal recursion variable. */
extern int g_integrate_depth;

/* True when x is the variable of the user-facing integral: always at depth
 * <= 1, and below it exactly when the sub-integral is still in the top-level
 * variable -- a Linearity piece, a by-parts remainder -- rather than in a
 * variable a substitution stage minted (every change of variable,
 * DerivativeDivides' u = Log[x] included, integrates in a fresh symbol).  The
 * stages that must answer only the user's own integrand, never an artefact of a
 * change of variable (the exponential-tower polylogarithm engines, which would
 * pre-empt the log-tower engines on a u = Log[x] image), gate on this instead
 * of on the raw depth, so a summand of the user's sum is treated like the sum. */
bool integrate_in_user_variable(const Expr* x);

/* Suppression counter for the user-facing Integrate::nonelem diagnostic.  When
 * > 0, the diagnostic is not printed even at the outermost frame.  A caller that
 * integrates *speculatively* — where a non-elementary result means "this method
 * declines", not "warn the user about their input" — brackets its ds_integrate
 * calls with g_integrate_quiet++/-- so those declines stay silent.  The Kovacic
 * solver (recovery weight, second solution, apparent-singularity integrals) is
 * the first such caller: a RootSum-valued log part there is a decline, not a
 * report about the ODE the user actually typed. */
extern int g_integrate_quiet;

/* Suppression counter for the heavy TAIL stages of the Automatic cascade
 * (ParallelMixedTower, GeneralisedGoursat, ParallelMixedSpecial).  When > 0, the
 * cascade runs only its cheap, elementary stages and otherwise declines rather
 * than paying the seconds-long tower / special-function search.  A stage that
 * integrates a SUB-integrand speculatively — where "did not close cheaply" is a
 * decline, not a reason to grind — brackets its recursive Integrate calls with
 * g_integrate_no_special++/--, so a non-closing sub-integral returns promptly and
 * the stage declines fast, letting the OUTER cascade (which the flag does not
 * touch, being back to 0 there) take its own turn at the tail stages.  The
 * LogByParts stage is the first such caller: its V = INT K and W = INT V*(g'/g)
 * reductions close at a cheap stage on the Log*trig class it targets, and a case
 * where they do not must not cost two passes through ParallelMixedSpecial. */
extern int g_integrate_no_special;

/* Raised (++/--) by a caller that will reject any answer still carrying a
 * hypergeometric function: the Formula algorithm's integration probes
 * (src/special_functions/hrep_core.c), which want a NAMED closed form for a
 * lower-order function and treat a pFq answer as "did not close".  While > 0 the
 * cascade skips the Chebychev 2F1 stage, whose whole product is such an answer
 * (and whose FunctionExpand naming step would re-enter the Formula algorithm on
 * the very function the probe belongs to).  Every other stage, the elliptic
 * forms of ParallelMixedSpecial included, runs as usual. */
extern int g_integrate_no_hypergeometric;

/* Emits the user-facing `Integrate::nonelem` diagnostic for the original
 * integrand `f` (in variable `x`), shared by every method that can PROVE the
 * integrand has no elementary antiderivative (RischTranscendental via its field
 * decision; ParallelMixedTower via a {"not elementary", ...} certificate).  The
 * caller must have already established the proof; this routine handles only the
 * gating (silent for internal recursion / speculative integration, and at most
 * once per top-level cascade) and the message.  Borrows `f` and `x`. */
void integrate_announce_nonelementary(Expr* f, Expr* x);
/* The verdict "undecided" in its place, for an f that is zero on part of its
 * domain (integrate_vanishes_on_region): Integrate::incomplete. */
void integrate_announce_zero_region(Expr* f, Expr* x);

/* A definite integral whose limit names its own variable runs with the
 * variable renamed to a fresh t$nnn (issue #225).  A diagnostic that prints
 * part of the problem passes it through here first: the result is a new
 * expression with every active renamed variable mapped back to the name the
 * user wrote (a plain reference to `e` when none is active).  Borrows `e`. */
Expr* integrate_display_form(Expr* e);

/* Registers `Integrate` in the symbol table along with its docstring
 * and attributes.  Also calls `intrat_init()` to register every
 * `Integrate`...` package builtin so they are available before the
 * REPL accepts user input. */
void integrate_init(void);

#endif /* MATHILDA_INTEGRATE_H */
