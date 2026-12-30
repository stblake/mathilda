/* Mathilda -- InverseGammaRegularized[a, s] and [a, z0, s]. See invgammareg.c. */
#ifndef MATHILDA_INVGAMMAREG_H
#define MATHILDA_INVGAMMAREG_H

#include <stdbool.h>

/* The machine helpers behind every machine surface: the x with Q(a, x) = s,
 * and the x with Q(a, z0) - Q(a, x) = s (+inf where the target is 0). */
bool sf_machine_invgammareg(double a, double s, double* x);
bool sf_machine_invgammareg3(double a, double z0, double s, double* x);
/* complex arguments: the continuation of the real inverse (sf_igamma_inv_complex) */
bool sf_machine_invgammareg_c(double ar, double ai, double sr, double si, double* xr, double* xi);
bool sf_machine_invgammareg3_c(double ar, double ai, double z0r, double z0i,
                               double sr, double si, double* xr, double* xi);

void invgammareg_init(void);

#endif
