/* integrate_gaussian.h — polynomial-times-Gaussian integrands, indefinite and
 * definite, by completing the square once per exponent.
 *
 * Integrand class: a finite sum of terms  K x^n E^(Q(x))  with K free of x and
 * Q a quadratic in x (any x-free coefficients: Pi, E, Sqrt[2], symbols,
 * complex numbers), after the x-free factors are pulled out, Sin/Cos/Sinh/Cosh
 * of a polynomial argument are rewritten as exponentials, any x-free base
 * c^u is read as E^(u Log[c]), and the exponents of every exponential factor in
 * a term are added.  Terms with the same exponent share one completion of the
 * square, so x-free additive parts of the exponent become one factor E^k with
 * k = Q(h) evaluated on the exponent as written (h the vertex), and never mix
 * into the polynomial coefficients.  Defined in integrate_gaussian.c.
 */

#ifndef MATHILDA_INTEGRATE_GAUSSIAN_H
#define MATHILDA_INTEGRATE_GAUSSIAN_H

#include "expr.h"

/* Cheap structural screen (no evaluation): an exponential whose exponent
 * depends on x, and nothing else x-dependent outside Plus/Times/integer powers
 * of polynomials and Sin/Cos/Sinh/Cosh.  Borrows its arguments. */
int integrate_gaussian_gate(const Expr* f, const Expr* x);

/* Antiderivative of f in x, or NULL (out of class).  Borrows its arguments. */
Expr* integrate_gaussian_indefinite_try(Expr* f, Expr* x);

/* Value of Integrate[f, {x, a, b}] (a, b finite or +-Infinity) under
 * `assumptions` (may be NULL), or NULL.  At an infinite endpoint the value
 * needs Re[A] > 0 for every exponent -A x^2 + ...: proved under the
 * assumptions it is dropped, refuted it is reported as a divergence through
 * integrate_conv_report_divergence (the cascade then emits Integrate::idiv),
 * undecided it is carried as a ConditionalExpression.  Borrows its arguments. */
Expr* integrate_gaussian_definite_try(Expr* f, Expr* x, Expr* a, Expr* b,
                                      Expr* assumptions);

#endif /* MATHILDA_INTEGRATE_GAUSSIAN_H */
