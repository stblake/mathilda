/* Mathilda -- the PolyGamma function family.
 *
 *   PolyGamma[z]      digamma psi(z)            (canonicalises to PolyGamma[0, z])
 *   PolyGamma[n, z]   n-th polygamma psi^(n)(z) = d^n/dz^n psi(z)
 *
 * See polygamma.c for the layered evaluation strategy.
 */
#ifndef POLYGAMMA_H
#define POLYGAMMA_H

#include "expr.h"

/* Builtin entry point. Takes ownership of `res` per the standard contract:
 * returns a new Expr* on success, or NULL to leave the call symbolic. */
Expr* builtin_polygamma(Expr* res);

/* Gauss digamma theorem: the elementary closed form of PolyGamma[0, num/den]
 * for a non-integer rational of either sign (owned; the integer part through
 * psi(x+1) = psi(x) + 1/x), or NULL past the argument cap.  FunctionExpand's;
 * PolyGamma itself leaves rational digamma symbolic. */
#include <stdint.h>
Expr* polygamma_gauss_digamma(int64_t num, int64_t den);

/* Replace every PolyGamma[0, r] / PolyGamma[r] in e, r a non-integer
 * rational, by its Gauss closed form when that form closes in radicals and
 * logarithms (every trig value it carries reduces: denominators 2, 3, 4, 6,
 * 5, 8, 10, 12, ...); a digamma whose form keeps Cos[2 Pi/7]-type values is
 * left as it is.  The result is re-evaluated when anything changed.  Consumes
 * e.  For producers whose answers are digamma differences at rational points
 * (Sum of a rational function), which the reference reduces. */
Expr* polygamma_reduce_rational_digamma(Expr* e);

/* Registers PolyGamma (and the inert LogGamma symbol) in the symbol table. */
void polygamma_init(void);

#endif /* POLYGAMMA_H */
