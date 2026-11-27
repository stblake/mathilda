/* integrate_unknown.h
 *
 * Integration of expressions containing *undefined* (unknown) functions
 * and their derivatives, following Kelly Roach, "Indefinite and Definite
 * Integration" (1992), §1.7 "Undefined Functions".
 *
 * Treats each undefined function value u(g) and its derivative tower
 * u'(g), u''(g), ... as differential-field generators and integrates
 * rational expressions in them.  Examples:
 *
 *     Integrate[f'[x], x]                    -> f[x]
 *     Integrate[x f'[x] + f[x], x]           -> x f[x]
 *     Integrate[f'[x] g[x] + f[x] g'[x], x]  -> f[x] g[x]
 *
 * Partial answers.  When the by-parts reduction leaves an integral it cannot
 * close, the answer keeps it: Integrate[x f'[x], x] -> x f[x] - Integrate[f[x],
 * x].  The residual is strictly lower in the derivative tower and has already
 * been through the whole Integrate cascade (the nested Integrate evaluated),
 * so the partial answer ends the cascade like a closed one.  An answer that
 * contains (a constant multiple of) its own input integral is a DECLINE: the
 * cascade continues, the profiler counts no close, and a pinned
 * Method -> "Undefined" stays unevaluated (Integrate[f'[x] g'[x], x]).
 *
 * Provides the package builtin `Integrate`Undefined[f, x]` and a direct
 * entry point used by the Integrate dispatcher.
 */
#ifndef INTEGRATE_UNKNOWN_H
#define INTEGRATE_UNKNOWN_H

#include "expr.h"

/* Direct entry point for the Integrate dispatcher.  Returns a freshly
 * owned antiderivative of `f` with respect to symbol `x`, or NULL when
 * the integrand contains no undefined-function derivative or the method
 * does not apply.  Does not take ownership of `f` or `x`. */
Expr* integrate_unknown_try(Expr* f, Expr* x);

/* `Integrate`Undefined[f, x]` builtin (strict; returns NULL / unevaluated
 * on failure). */
Expr* builtin_integrate_unknown(Expr* res);

/* Register the package builtin + attributes + docstring. Called from
 * integrate_init(). */
void integrate_unknown_init(void);

#endif /* INTEGRATE_UNKNOWN_H */
