/*
 * reduce_realparam.h
 *
 * Reduce over the Reals for ONE polynomial equation in one variable x whose
 * coefficients are polynomials in symbolic (real) parameters:
 *     Reduce[a x == b, x, Reals]
 *         -> (a < 0 || a > 0) && x == b/a || a == 0 && b == 0
 *     Reduce[a x^2 + b x + c == 0, x, Reals]
 *     Reduce[a x^3 + x + 1 == 0, x, Reals]
 *         -> a < -4/27 && x == Root[1 + #1 + a #1^3 &, 1] || ...
 *
 * Algorithm (exact).  Over the Reals every symbol is real, so the parameters
 * range over R^k.  Write p = c_n x^n + ... + c_0.
 *
 *   One parameter, n >= 3 (a cylindrical decomposition of the (a, x) plane):
 *     the number of real roots of p(x; a) is constant on each open interval
 *     between consecutive real roots of R(a) = c_n(a) Discriminant[p, x](a),
 *     because a root can only appear or vanish where two roots meet (the
 *     discriminant vanishes) or where one escapes to infinity (the leading
 *     coefficient vanishes).  On such an interval with m real roots (counted
 *     at an exact rational sample point), the solution set is
 *     x == Root[p, 1] || ... || x == Root[p, m]: the real roots of a
 *     polynomial with real coefficients come first in Root's order, ascending.
 *     At each real root a == r of R the equation is specialised and reduced
 *     with no parameter.  R identically zero (p has a repeated factor for
 *     every a) declines.
 *
 *   Otherwise (degree <= 2, any number of parameters): the leading-coefficient
 *   case tree.  For k = n, n-1, ...: the branch c_n == ... == c_{k+1} == 0,
 *   c_k != 0 is an equation of degree k --
 *     k = 1: x == -c_0/c_1;
 *     k = 2: discriminant D = c_1^2 - 4 c_2 c_0: two roots where D > 0, the
 *            double root -c_1/(2 c_2) where D == 0, none where D < 0;
 *     k = 0: c_0 == 0, and then every real x;
 *   the chain stops at the first coefficient that is a non-zero number.  The
 *   conditions of a branch are reduced over the parameters by a nested Reduce
 *   over the Reals; when that declines they are kept as they are (an exact
 *   description either way).  A branch whose conditions are False is dropped.
 *
 * A denominator free of x (x/a == 1) adds its non-vanishing to every branch;
 * a denominator in x, a coefficient that is not a polynomial in the
 * parameters, C[k], several equations, or another relation make it decline
 * (NULL), as do degree >= 3 with several parameters.
 */
#ifndef REDUCE_REALPARAM_H
#define REDUCE_REALPARAM_H

#include "expr.h"
#include "reduce_form.h"

/* `F` is the statement's DNF over the single variable `x`.  Returns the
 * answer (owned) or NULL to decline. */
Expr* reduce_real_param_eq(const RForm* F, const Expr* x);

/* Registers the engine's recursion counter with TimeConstrained's unwind. */
void reduce_realparam_init(void);

#endif /* REDUCE_REALPARAM_H */
