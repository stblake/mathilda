/*
 * trig_fourier.h -- exact Fourier (multiple-angle) form of a trigonometric
 * or hyperbolic polynomial.
 *
 * A polynomial in Sin[u_i], Cos[u_i] (or Sinh[u_i], Cosh[u_i]) with exact
 * numeric coefficients is a finite sum of exponentials e^(i k.u) (e^(k.u)),
 * k an integer vector over the distinct arguments u_i.  Pairing k with -k
 * gives its form in the Fourier basis
 *     c0 + Sum_k  A_k Cos[k.u] + B_k Sin[k.u]      (Cosh / Sinh likewise),
 * which is what TrigReduce computes by rewriting -- here it is computed
 * directly, with GMP rationals, in time linear in the number of exponential
 * terms of each product.  Used by the trig-rational Simplify stage (trigrat.c)
 * to present its single-angle normal form in multiple angles where that is
 * smaller (Sin[5 y], not 16 Cos[y]^4 Sin[y] - 12 Cos[y]^2 Sin[y] + Sin[y]).
 */
#ifndef TRIG_FOURIER_H
#define TRIG_FOURIER_H

#include <stdbool.h>
#include <stddef.h>
#include "expr.h"

/*
 * The Fourier form of `poly` multiplied by `key`, as a list of evaluated terms
 * (`key` times each basis term, with its coefficient) in *terms[0..*nterms).
 *
 * `poly` is built from exact numbers (Integer, Rational, Complex of those),
 * Sin/Cos or Sinh/Cosh of arbitrary arguments, Plus, Times, and Power with a
 * non-negative integer exponent.  Returns false -- nothing allocated -- for
 * anything else, for a mixture of circular and hyperbolic kernels, or when the
 * expansion would pass an internal size bound (the caller then keeps its
 * form: the Fourier form is a presentation, never needed for correctness).
 * `key` is borrowed; the terms are owned by the caller (free each, then the
 * array).  A poly that is identically 0 gives true with *nterms == 0.
 */
bool trig_fourier_terms(const Expr* poly, const Expr* key,
                        Expr*** terms, size_t* nterms);

#endif /* TRIG_FOURIER_H */
