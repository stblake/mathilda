/* Machine-precision kernels of the Anger-Weber family beyond the real
 * two-argument entry points declared in sf_machine.h (sf_machine_anger_weber,
 * sf_machine_kelvin). All live in sf_machine_angerkelvin.c and are shared bit
 * for bit by the scalar builtin (angerweber.c), the NDArray / packed kernels
 * (ndkernels.c) and the Compile[] VM. Complex values are raw (re, im) pairs; a
 * kernel returns false when it cannot answer to machine accuracy (the arb
 * bridge then does). */
#ifndef MATHILDA_SF_MACHINE_ANGERKELVIN_H
#define MATHILDA_SF_MACHINE_ANGERKELVIN_H

#include <stdbool.h>

/* AngerJ (which 0) / WeberE (which 1) at a complex z; the order must be real
 * (nim == 0). A real z gives sf_machine_anger_weber's answer with a zero
 * imaginary part. */
bool sf_machine_anger_weber_c(int which, double nre, double nim, double zre, double zim,
                              double* rr, double* ri);

/* The associated functions AngerJ[nu, mu, z] / WeberE[nu, mu, z],
 *   (2^mu/pi) Int_0^pi sin^mu t cos(nu t - z sin t) dt, resp. sin(...),
 * (their continuation in mu by the power series), real nu and mu: a real z,
 * and a complex z. mu = 0 is the two-argument function exactly. Declines at a
 * negative-integer mu (a pole) and at |z| > 40. */
bool sf_machine_anger_weber3(int which, double nu, double mu, double z, double* out);
bool sf_machine_anger_weber3_c(int which, double nre, double nim, double mre, double mim,
                               double zre, double zim, double* rr, double* ri);

#endif /* MATHILDA_SF_MACHINE_ANGERKELVIN_H */
