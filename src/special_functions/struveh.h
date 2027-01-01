#ifndef STRUVEH_H
#define STRUVEH_H

#include "expr.h"
#include <stdbool.h>

/* StruveH[nu, z] -- the Struve function H_nu(z), the particular solution of
 *   z^2 y'' + z y' + (z^2 - nu^2) y = (4 (z/2)^(nu+1)) / (Sqrt[Pi] Gamma[nu+1/2]).
 * Series (entire in z^2):
 *   H_nu(z) = (z/2)^(nu+1) (2/(Sqrt[Pi] Gamma[nu+3/2])) 1F2(1; 3/2, nu+3/2; -z^2/4). */
Expr* builtin_struveh(Expr* res);

/* H_{-n}(z) (modified false) or L_{-n}(z) (modified true) for an exact Integer
 * nu = -n <= -1, reflected to order +n plus an exact Laurent polynomial in z:
 *   H_{-n} = (-1)^n H_n + Sum_{k<n} (-1)^k (z/2)^(2k-n+1)/(Gamma(k+3/2) Gamma(k-n+3/2))
 *   L_{-n} =        L_n + Sum_{k<n}        (z/2)^(2k-n+1)/(Gamma(k+3/2) Gamma(k-n+3/2))
 * Evaluated result, or NULL when nu is not such an integer. Borrows nu, z. */
Expr* struve_negative_integer_order(const Expr* nu, const Expr* z, bool modified);

/* H_nu(0) / L_nu(0) (the same limit) for a real numeric nu and a zero z (exact
 * 0, or an inexact 0.): 0 for nu > -1 and nu = -3/2, -5/2, ... (an exact 0
 * when z is exact -- and, at a half-odd order, nu too -- else 0.),
 * ComplexInfinity for the other nu < -1; NULL otherwise
 * (nu = -1, whose 2/Pi the order reduction or the kernel gives, or z != 0).
 * Borrows nu, z. */
Expr* struve_at_zero_value(const Expr* nu, const Expr* z);

/* The machine-precision value of H_nu(z) (which = 0) or L_nu(z) (which = 1):
 * NULL unless the target precision is machine (some argument inexact, none
 * above 53 bits, both numeric) and the shared double kernels answer -- the
 * real kernel for a real z, the complex one (sf_struve_nd) for a complex z or
 * a real z < 0 with a complex value. The caller then uses the arb bridge.
 * Borrows nu, z. */
Expr* struve_machine_value(const Expr* nu, const Expr* z, int which);
void  struveh_init(void);

#endif /* STRUVEH_H */
