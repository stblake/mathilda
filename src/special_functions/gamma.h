#ifndef GAMMA_H
#define GAMMA_H

#include "expr.h"
#include <stdbool.h>

/* Gamma[z]          -- Euler gamma function  Gamma(z)
 * Gamma[a, z]       -- upper incomplete gamma Gamma(a, z) = Int_z^Inf t^(a-1) e^-t dt
 * Gamma[a, z0, z1]  -- generalized incomplete = Gamma(a, z0) - Gamma(a, z1)
 *
 * Attributes: Listable, NumericFunction, Protected.
 *
 * Evaluation strategy (see gamma.c for detail):
 *   - Exact integer / half-integer arguments reduce to (z-1)! via the
 *     existing Factorial machinery (exact / BigInt / rational*Sqrt[Pi]).
 *   - Machine-precision real -> libm tgamma; complex -> Lanczos.
 *   - Arbitrary-precision real -> MPFR mpfr_gamma (and mpfr_gamma_inc for
 *     the incomplete form).
 *   - Everything else stays symbolic. */
Expr* builtin_gamma(Expr* res);

/* Machine-complex Gamma, in the shared kernel ABI (returns false to decline, at
 * the poles and wherever the Lanczos series does not produce a finite value).
 *
 * Exposed so the Compile[] engine and the NDArray element-wise path call THE
 * SAME Lanczos series the interpreter does, rather than carrying a second copy:
 * a second copy is how one gets a branch-cut fix and the other does not. */
bool gamma_machine_complex(double are, double aim, double* ore, double* oim);

/* Upper incomplete Gamma(a, z) at machine a = ar + i ai, z = zr + i zi: the ONE
 * helper behind the scalar builtin, the NDArray / packed binary kernel and the
 * Compile[] VM.  Real a with x > 0: Legendre's continued fraction or the lower
 * series in double (prefactor x^a e^-x in double-double); everything else, and
 * what those decline, arb at 53 bits (flint_gamma_upper_d).  False at a pole,
 * on overflow, and below DBL_MIN (the caller's MPFR route keeps the exponent). */
bool gamma_upper_machine(double ar, double ai, double zr, double zi, double* rr, double* ri);

/* Regularized difference Q(a, z0) - Q(a, z1) = P(a, z1) - P(a, z0) for real a > 0 and
 * 0 <= z0, z1 <= Infinity, without the cancellation of subtracting two near-1 (or two
 * huge) incomplete gammas: the lower series / Legendre fraction, whichever is the
 * accurate tail.  False when out of range or a route declines (caller falls back). */
bool gamma_reg_diff_machine(double a, double z0, double z1, double* out);

void gamma_init(void);

#endif /* GAMMA_H */
