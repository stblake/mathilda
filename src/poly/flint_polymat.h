/*
 * flint_polymat.h
 * ---------------
 * Polynomial matrices over K[x] for a coefficient field K in {Q, GF(p),
 * Q(theta)}, through FLINT's generic rings (gr / gr_poly / gr_mat), exposed
 * in the FLINT` context:
 *
 *   FLINT`PolynomialHermiteForm[M, x, opts]       Hermite normal form
 *   FLINT`PolynomialDetAdjugate[M, x, opts]       {det, adjugate}
 *   FLINT`PolynomialWeakPopovForm[M, x, s, opts]  shifted weak Popov form
 *   FLINT`PolynomialQuotientRemainder[a, b, x, opts]   {q, r}
 *   FLINT`PolynomialExtendedGCD[a, b, x, opts]    {g, {s, t}}
 *   FLINT`PolynomialFieldGCD[a, b, x, opts]       monic gcd (modular over Q(theta))
 *   FLINT`PolynomialStructureConstants[R, Wi, g, L, x, opts]  structure constants
 *       of the integral basis R/L of a curve (Trager's general record)
 *   FLINT`PolynomialReducedCoordinates[R, s, V, x, opts]  coordinates on a
 *       basis reduced at infinity (division at infinity)
 *   FLINT`PolynomialCharacteristicPolynomial[M, x, opts]  coefficients of
 *       det(T Id - M) (Berkowitz, division-free over K[x])
 *   FLINT`PolynomialLinearSolve[A, B, x, opts]  {X, d} with A.X = d B
 *       (Q and GF(p), fraction-free)
 *
 * opts: Modulus -> p (GF(p), p a word-size prime) or Extension -> {t, mu}
 * (Q(theta) = Q[t]/(mu), mu irreducible over Q, elements written as
 * polynomials in t), and for the Hermite form "DeterminantMultiple" -> D.
 * Every routine leaves the call unevaluated when its input is out of scope.
 * The Trager integration package (src/internal/trager/) is the main client:
 * these are the kernels of its divisor-class arithmetic.
 */
#ifndef FLINT_POLYMAT_H
#define FLINT_POLYMAT_H

void flint_polymat_init(void);

/* FLINT`FiniteFieldReduce (flint_ffreduce.c); called by flint_polymat_init. */
void flint_ffreduce_init(void);

#endif /* FLINT_POLYMAT_H */
