#ifndef MATHILDA_CARLSONRF_H
#define MATHILDA_CARLSONRF_H

#include <stdbool.h>
#include "expr.h"

/* CarlsonRF[x, y, z]: Carlson's symmetric elliptic integral of the first kind.
 * Attributes: Listable, NumericFunction, Orderless, Protected. */
Expr* builtin_carlsonrf(Expr* res);

/* The machine helper behind every numeric surface (scalar, packed / NDArray
 * n-ary kernel, Compile[]): the real duplication algorithm for x, y, z >= 0,
 * arb at 53 bits otherwise.  False to decline. */
bool sf_machine_carlson_rf(double xr, double xi, double yr, double yi, double zr, double zi,
                           double* rr, double* ri);

void carlsonrf_init(void);

#endif /* MATHILDA_CARLSONRF_H */
