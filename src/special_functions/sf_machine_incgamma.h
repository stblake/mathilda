/* Machine-precision regularized incomplete gamma functions and their inverses.
 *
 *   P(a, x) = gamma(a, x)/Gamma(a)     (the lower, GammaRegularized[a, 0, x])
 *   Q(a, x) = Gamma(a, x)/Gamma(a)     (the upper, GammaRegularized[a, x])
 *
 * for real a > 0 and 0 <= x <= +Infinity.  These raw-double helpers are the ONE
 * implementation behind every machine surface of GammaRegularized and
 * InverseGammaRegularized with real arguments: the scalar builtins, the packed /
 * NDArray element kernels, and Compile[] (which reaches the same registered
 * kernels), so scalar == List == packed == NDArray == Compile bit for bit.
 *
 * Contract: false when no trusted finite machine answer exists (an argument
 * outside the domain, an answer outside the normal double range); the caller
 * then falls through to its arbitrary-precision path.  A kernel never invents a
 * value.
 */
#ifndef MATHILDA_SF_MACHINE_INCGAMMA_H
#define MATHILDA_SF_MACHINE_INCGAMMA_H

#include <stdbool.h>

/* P(a, x) and Q(a, x) together, each with small RELATIVE error (the smaller one
 * is computed directly, the larger as its complement).  a > 0 finite,
 * x >= 0 (x = +inf allowed).  Either output pointer may be NULL. */
bool sf_igamma_pq(double a, double x, double* P, double* Q);

/* x^a e^-x / Gamma(a) for a > 0, x > 0 (0 when it underflows), the shared
 * prefactor; x times the density of P in x. */
double sf_igamma_fac(double a, double x);

/* The inverse in x: the x >= 0 with P(a, x) = p and Q(a, x) = q, given BOTH
 * p and q = 1 - p (each accurate on its own, so a target near 1 loses nothing:
 * the solver works on the smaller).  p = 0 gives 0, q = 0 gives +inf. */
bool sf_igamma_inv(double a, double p, double q, double* x);

/* GammaRegularized[a, z0, z1] = Q(a, z0) - Q(a, z1) for real a > 0 and
 * 0 <= z0, z1 <= +inf, without the cancellation of the plain difference where
 * the two are on the same side. */
bool sf_igamma_diff(double a, double z0, double z1, double* out);

/* InverseGammaRegularized[a, z0, s]: the z with Q(a, z0) - Q(a, z) = s, i.e.
 * Q(a, z) = Q(a, z0) - s (z0 = +inf: Q(a, z) = -s).  False when the target is
 * outside [0, 1]. */
bool sf_igamma_inv3(double a, double z0, double s, double* z);

/* Q(a, z) for complex a and z (principal branch): Legendre's fraction for |z|
 * large against |a|, else the series of P and its complement; false where a
 * route is not trusted (the caller takes arb at 53 bits). */
bool sf_igamma_q_complex(double ar, double ai, double zr, double zi, double* rr, double* ri);

#endif /* MATHILDA_SF_MACHINE_INCGAMMA_H */
