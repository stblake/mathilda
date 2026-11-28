/*
 * integrate_symmetry.h -- Definite integration by symmetry reduction over an
 * interval symmetric about the origin, [-c, c] (c finite or +Infinity), or one
 * period of a periodic integrand.
 *
 * The reductions, each verified symbolically (Simplify-to-0, never
 * PossibleZeroQ), and each claimed only for a convergent integral so a
 * divergent principal value is never mistaken for a value:
 *
 *   odd  f(-x) == -f(x):  Integrate[f, {x, -c, c}] = 0
 *                         (when a convergence certificate -- a local exponent
 *                          < 1 at every singular point, decay faster than
 *                          1/x at an infinite end -- proves |f| integrable, or
 *                          else Integrate[f, {x, 0, c}] closes to a finite value)
 *   even f(-x) ==  f(x):  Integrate[f, {x, -c, c}] = 2 Integrate[f, {x, 0, c}]
 *                         (finite or infinite c; the half must be finite)
 *   period f(x + T) == f(x) with T = b - a (a trigonometric f, T a rational
 *                         multiple of Pi): Integrate[f, {x, a, b}] =
 *                         Integrate[f, {x, -T/2, T/2}], then parity.
 *
 * The definite dispatcher tries it after Piecewise and Residue (which keep the
 * clean closed forms of the families they own) and before the transform
 * tables and Newton-Leibniz: an odd integrand short-circuits to 0 without any
 * antiderivative, and the even reduction maps the problem onto the (usually
 * easier) half-line / half-interval.  On NULL the dispatcher falls through
 * unchanged, so it can only add coverage, never remove it.
 *
 * Reachable three ways:
 *   Integrate[f, {x, -c, c}]                        (automatic dispatch)
 *   Integrate[f, {x, -c, c}, Method -> "Symmetry"]  (strict: no fallback)
 *   Integrate`Symmetry[f, {x, -c, c}]               (explicit entry point)
 */

#ifndef MATHILDA_INTEGRATE_SYMMETRY_H
#define MATHILDA_INTEGRATE_SYMMETRY_H

#include "expr.h"

/*
 * Core entry for the definite dispatcher.  f, x, a, b, assumptions are borrowed
 * (not consumed; assumptions may be NULL).  Returns a freshly-allocated Expr*
 * (the definite value) on success, or NULL to leave the reduction to another
 * mechanism (interval not symmetric, integrand neither odd nor even, or the half
 * integral did not close to a finite value).
 */
Expr* integrate_symmetry_try(Expr* f, Expr* x, Expr* a, Expr* b,
                             Expr* assumptions, bool principal_value);

/* `Integrate`Symmetry[f, {x, a, b}]` builtin.  Strict: NULL on any
 * non-applicable input. */
Expr* builtin_integrate_symmetry(Expr* res);

/* Register the builtin + attributes + docstring. */
void integrate_symmetry_init(void);

#endif /* MATHILDA_INTEGRATE_SYMMETRY_H */
