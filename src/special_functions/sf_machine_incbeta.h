/* Machine-precision regularized incomplete beta I_x(a, b) for real a, b > 0,
 * 0 <= x <= 1, with its complement and its inverse in x.
 *
 * These raw-double helpers are the ONE implementation behind every machine
 * surface of BetaRegularized (real arguments in [0, 1], through
 * sf_machine_betareg in betaregularized.c) and InverseBetaRegularized: the
 * scalar builtins, the packed / NDArray element kernels and Compile[], so
 * scalar == List == packed == NDArray == Compile bit for bit.
 *
 * Contract: false when no trusted finite machine answer exists; the caller
 * then falls through to its arbitrary-precision path.
 */
#ifndef MATHILDA_SF_MACHINE_INCBETA_H
#define MATHILDA_SF_MACHINE_INCBETA_H

#include <stdbool.h>

/* I = I_x(a, b) and J = 1 - I = I_{1-x}(b, a), each with small RELATIVE error
 * (the one on the side of the mean is computed directly).  a, b > 0 finite,
 * 0 <= x <= 1.  Either output may be NULL. */
bool sf_ibeta_pq(double x, double a, double b, double* I, double* J);

/* BetaRegularized[z0, z1, a, b] = I_z1 - I_z0 for 0 <= z0, z1 <= 1, without the
 * cancellation of the plain difference where both are on the same side. */
bool sf_ibeta_diff(double z0, double z1, double a, double b, double* out);

/* The inverse in x: the x in [0, 1] with I_x(a, b) = p and 1 - I_x(a, b) = q,
 * given BOTH (each accurate on its own; the solver works in whichever of x and
 * 1 - x is small, from the side of the smaller target).  p = 0 gives 0, q = 0
 * gives 1. */
bool sf_ibeta_inv(double a, double b, double p, double q, double* x);

/* InverseBetaRegularized[z0, s, a, b]: the z with I_z - I_z0 = s, i.e.
 * I_z = I_z0 + s.  False when that target is outside [0, 1]. */
bool sf_ibeta_inv4(double z0, double s, double a, double b, double* z);

/* I_z(a, b) for complex z, a, b (|z| <= 0.8; the analytic continuation
 * z^a/(a B(a, b)) 2F1(a, 1 - b; a + 1; z)); false outside its range or where the
 * series cancels (the caller takes arb at 53 bits). */
bool sf_ibeta_complex(double zr, double zi, double ar, double ai, double br, double bi,
                      double* rr, double* ri);

#endif /* MATHILDA_SF_MACHINE_INCBETA_H */
