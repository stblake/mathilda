/* Mathilda -- InverseBetaRegularized[s, a, b] and [z0, s, a, b]. See invbetareg.c. */
#ifndef MATHILDA_INVBETAREG_H
#define MATHILDA_INVBETAREG_H

#include <stdbool.h>

/* The machine helpers behind every machine surface: the x with I_x(a, b) = s,
 * and the x with I_x(a, b) - I_z0(a, b) = s; false outside the domain or the
 * normal double range. */
bool sf_machine_invbetareg(double s, double a, double b, double* x);
bool sf_machine_invbetareg4(double z0, double s, double a, double b, double* x);

void invbetareg_init(void);

#endif
