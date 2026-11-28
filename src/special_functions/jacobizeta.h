#ifndef MATHILDA_JACOBIZETA_H
#define MATHILDA_JACOBIZETA_H

#include <stdbool.h>
#include "expr.h"

/* JacobiZeta[phi, m]: Jacobi's zeta function, parameter convention m = k^2.
 * Attributes: Listable, NumericFunction, Protected. */
Expr* builtin_jacobizeta(Expr* res);

/* The machine helper behind every numeric surface (scalar, packed / NDArray
 * binary kernel, Compile[]): real phi and m <= 1.  False to decline. */
bool sf_machine_jacobi_zeta(double phi, double m, double* out);

void jacobizeta_init(void);

#endif /* MATHILDA_JACOBIZETA_H */
