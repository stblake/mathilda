/* integrate_chebychev.h
 *
 * Integration of Chebychev binomial differentials -- integrands of the form
 *
 *     x^p (a x^r + b)^q ,   p, q, r rational,  a, b free of x .
 *
 * Chebychev (1853) proved this is elementary if and only if at least one of
 *
 *     q ,   (p + 1)/r ,   q + (p + 1)/r
 *
 * is an integer, each case admitting a substitution that turns the integrand
 * into a *rational function* of a new variable:
 *
 *   Type I   (q in Z):           x = u^N, N = LCM(den p, den r).
 *   Type II  ((p+1)/r in Z):     u^s = a x^r + b, s = den q.
 *   Type III (q+(p+1)/r in Z):   u = x^r, then t^s = (a u + b)/u, s = den q.
 *
 * The reduced rational integral is handled by the BronsteinRational stage and
 * the result is back-substituted.  Recognition is a single structural scan, so
 * the method is cheap enough to run ahead of the Eliminate/Solve search in
 * DerivativeDivides.  Non-elementary integrands (none of the three quantities
 * integral) return NULL, so the Automatic cascade falls through to the
 * remaining methods.
 *
 * Examples:
 *     Integrate[x^(1/3) (a Sqrt[x] + b)^3, x]           (Type I)
 *     Integrate[(a x^2 + b)^(1/3)/x^3 ... ]             (Type II / III)
 *     Integrate[x^(-5/6) Sqrt[x^(1/3) - 1], x]          (Type III, branch-fixed)
 */
#ifndef INTEGRATE_CHEBYCHEV_H
#define INTEGRATE_CHEBYCHEV_H

#include "expr.h"
#include <stdbool.h>

/* Direct entry point for the Integrate dispatcher's Automatic cascade.
 * Recognises x^p (a x^r + b)^q, performs the appropriate Chebychev
 * substitution, recurses into the full integrator on the rationalised
 * integrand, and back-substitutes.  Returns a freshly owned antiderivative of
 * `f` with respect to symbol `x`, or NULL when `f` is not a Chebychev binomial,
 * the integral is non-elementary, or the reduced rational integral does not
 * close.  Does NOT take ownership of `f` or `x`. */
Expr* integrate_chebychev_try(Expr* f, Expr* x);

/* As integrate_chebychev_try, but also accepts a base that is a binomial only
 * after expansion, x^s (a x^r + b) (a monomial shared by both terms, or
 * constants * x^s * binomial), normalised to x^(p + s q) (a x^r + b)^q times the
 * locally constant base^q / (x^(s q) (a x^r + b)^q).  The cascade runs it AFTER
 * DerivativeDivides, which keeps the integrand's own radical on shapes such as
 * Sqrt[x + Sqrt[x]] where both close; the Method option, the package head and
 * DSolve`AutonomousReduction's spin-guarded quadrature use it directly. */
Expr* integrate_chebychev_general_try(Expr* f, Expr* x);

/* True iff f is a strict Chebychev binomial x^p (a x^r + b)^q whose integral
 * Chebychev's theorem proves non-elementary (none of q, (p+1)/r, q + (p+1)/r is
 * an integer).  Its antiderivative is then one 2F1 (Roach`RunIndefinite), so
 * the Automatic cascade sends it there directly instead of through the general
 * search stages, which only grind on it.  Does not take ownership. */
bool integrate_chebychev_nonelementary(Expr* f, Expr* x);

/* The antiderivative of such a binomial (NULL otherwise), exact and valid on
 * every branch:
 *   C x^(p+1)/(p+1) (a x^r + b)^q (1 + a x^r/b)^(-q) 2F1(-q, mu; mu+1; -a x^r/b),
 * mu = (p+1)/r, the middle factor written b^q when b > 0.  Freshly owned; does
 * not take ownership. */
Expr* integrate_chebychev_hypergeometric(Expr* f, Expr* x);

/* The same, with the 2F1 written as a named function (FunctionExpand) only when
 * named_form is true.  The named form is not always the same function on the
 * cut of the 2F1, so a caller verifies it and falls back to named_form = false
 * (try_binomial_special in integrate.c). */
Expr* integrate_chebychev_hypergeometric_form(Expr* f, Expr* x, bool named_form);

/* `Integrate`ChebychevAlgebraic[f, x]` builtin.  Same algorithm as the cascade
 * entry.  Strict: returns NULL (unevaluated) when the integrand is not a
 * Chebychev binomial or the integral is non-elementary. */
Expr* builtin_integrate_chebychev(Expr* res);

/* Register the package builtin + attributes + docstring.  Called from
 * integrate_init(). */
void integrate_chebychev_init(void);

#endif /* INTEGRATE_CHEBYCHEV_H */
