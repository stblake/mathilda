/*
 * integrate_logsubst.h -- Definite integration by the logarithmic change of
 * variables x = E^(+-t) (issue #257).
 *
 * The class it owns is every improper integral of the shape
 *
 *     Integrate[x^p G(Log[x]), {x, a, b}],   a = 0 or b = Infinity,
 *
 * where x^p is any sum of monomial factors (p free of x, symbolic allowed) and
 * G is an arbitrary function of Log[c x^q] (c > 0, q real).  Under x = E^t the
 * logarithm becomes the variable itself and the monomials become exponentials:
 *
 *     [a, Infinity), a > 0:  x = E^t,     t in [Log a, Infinity)
 *     (0, b],        b > 0:  x = E^(-t),  t in [-Log b, Infinity)
 *     (0, Infinity):         x = E^t,     t in (-Infinity, Infinity)
 *
 * so the integral becomes a Laplace transform of G (a Gaussian, for the
 * log-normal family on the whole line), which the half-line Mellin engine,
 * the Gaussian stage and Newton-Leibniz already close -- with their
 * convergence conditions.  Examples:
 *
 *     Log[x]^k / x^2  on [1, Inf)  ->  Gamma[1 + k]           (Re k > -1)
 *     x^a (-Log[x])^k on (0, 1]    ->  Gamma[1 + k]/(1 + a)^(1 + k)
 *     Sin[Log[x]] / x^2 on [1, Inf) -> 1/2
 *     Log[Log[x]] / x^2 on [1, Inf) -> -EulerGamma
 *
 * The substitution is exact: Log[x] -> +-t is an identity of values (no
 * branch is chosen), x^p -> E^(+-p t) holds for every complex p since E^t is
 * a positive real, and Log[c x^q] = Log[c] + q Log[x] for c > 0, x > 0, q
 * real.  The one branch-dependent step, (-t)^k -> (-1)^k t^k, is taken only
 * when t >= 0 on the whole new range.  An integrand with x in any other
 * position (1 + x, Sin[x], E^x, Log[1 + x]) is declined at once.
 *
 * Reachable as Integrate[f, {x, a, b}] (automatic, after Newton-Leibniz) and
 * Integrate`LogSubstitution[f, {x, a, b}] (explicit entry point).
 */

#ifndef MATHILDA_INTEGRATE_LOGSUBST_H
#define MATHILDA_INTEGRATE_LOGSUBST_H

#include "expr.h"

/* The value of Integrate[f, {x, a, b}] by x = E^(+-t), or NULL when the
 * interval or integrand is outside the class or the transformed integral does
 * not close.  All arguments are borrowed; assumptions may be NULL. */
Expr* integrate_logsubst_try(Expr* f, Expr* x, Expr* a, Expr* b, Expr* assumptions);

/* Registers Integrate`LogSubstitution. */
void integrate_logsubst_init(void);

#endif /* MATHILDA_INTEGRATE_LOGSUBST_H */
