/* poly_dense_q.h -- dense univariate division over Q on FLINT (poly_dense_q.c). */
#ifndef POLY_DENSE_Q_H
#define POLY_DENSE_Q_H

#include "expr.h"

/* Divide p by q in Q[x] when both are expanded polynomials in the single
 * symbol x with rational coefficients and either has degree >= 16.
 * which: 0 -> {quotient, remainder}, 1 -> quotient, 2 -> remainder.
 * Returns a fresh result, or NULL to leave the division to the classical path
 * (any other input, a zero divisor, or a build without FLINT). Borrows all. */
Expr* poly_dense_q_divrem(Expr* p, Expr* q, Expr* x, int which);

#endif
