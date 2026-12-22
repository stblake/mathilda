/* Mathilda -- GammaRegularized[a, z] and [a, z0, z1]. See gammaregularized.c. */
#ifndef MATHILDA_GAMMAREGULARIZED_H
#define MATHILDA_GAMMAREGULARIZED_H

#include <stdbool.h>

/* The machine helpers behind every machine surface (scalar, packed / NDArray,
 * Compile[]): Q(a, z) and Q(a, z0) - Q(a, z1) for (re, im) arguments; false
 * where no trusted normal double exists. */
bool sf_machine_gammareg(double ar, double ai, double zr, double zi, double* rr, double* ri);
bool sf_machine_gammareg3(double ar, double ai, double z0r, double z0i, double z1r, double z1i,
                          double* rr, double* ri);

void gammaregularized_init(void);

#endif
