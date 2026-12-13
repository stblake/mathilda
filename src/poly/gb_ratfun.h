/* gb_ratfun.h -- Gröbner bases over Q(params) (gb_ratfun.c).
 *
 * CoefficientDomain -> RationalFunctions: the parameters are units of the
 * coefficient field Q(params) and the basis is the reduced Lex basis over
 * Q(params)[main variables].  Every routine here takes GBPolys whose first
 * `n_main` exponent slots are the main variables and whose trailing slots
 * are the parameters (the RationalFunctions block order of groebnerbasis.c),
 * and hands back the normal form the RationalFunctions path reports: each
 * element of the reduced basis over Q(params), multiplied through by the
 * least common multiple of its denominators, primitive over Z[params], with
 * a positive leading coefficient, ascending by leading monomial. */
#ifndef GB_RATFUN_H
#define GB_RATFUN_H

#include <stddef.h>
#include <stdint.h>
#include "groebner.h"

/* Autoreduce the ring basis G[0..*nG) (a Gröbner basis over
 * Q[params][main]) into the reduced basis over Q(params)[main], in place,
 * with every coefficient a reduced fraction throughout (FLINT).  1 when it
 * ran -- or when the deadline passed inside it: G is then left as it was
 * (and the timeout recorded), for the tripped TimeConstrained to discard;
 * 0 without FLINT. */
int gb_ratfun_autoreduce(GBPoly** G, size_t* nG, int n_main);

/* The reduced Lex basis over Q(params)[main] of <F[0..n)> (read, never
 * taken) by evaluation and interpolation, CERTIFIED exactly (gb_ratfun.c has
 * the construction and the proof).  1 with *out / *out_n (fresh GBPolys
 * shaped like F's, in the normal form above); 0 to decline -- the ideal is
 * positive-dimensional over Q(params), a certificate cannot be had, the
 * budgets ran out, or USE_FLINT=0 -- in which case the caller computes the
 * ring basis and autoreduces it.  *timed_out is set when the deadline passed
 * (nothing is held; the caller must not try another engine). */
int gb_ratfun_modular(GBPoly* const* F, size_t n, int n_main,
                      GBPoly*** out, size_t* out_n, int* timed_out);

/* The modular route on (1, the default) or off (0), for A/B tests; the
 * environment variable MATHILDA_GB_RATFUN_MODULAR=off does the same.
 * Returns the number of bases the route has produced in this process. */
long gb_ratfun_modular_route(int on);

/* Tests: after the next `skip` parameter points, the `count` points after
 * them that the route evaluates at are `point[0..np)` instead of random ones
 * (every coordinate reduced mod the prime in use) -- a way to force unlucky
 * specialisations.  count = 0 clears it.  Not reachable from the language. */
void gb_ratfun_force_points(const int64_t* point, int np, int skip, int count);

#endif /* GB_RATFUN_H */
