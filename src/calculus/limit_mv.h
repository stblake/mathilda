/*
 * limit_mv.h -- certification layer for multivariate joint limits.
 *
 * Limit[f, {x1, ..., xn} -> {0, ..., 0}] is decided here only by a PROOF
 * that f tends to L over a whole punctured neighbourhood of the origin
 * (intersected with f's domain), never by sampling directions or by the
 * polar radial limit at a fixed angle.  The proofs used:
 *
 *   - continuity: f is built from pieces whose joint limits are known and
 *     a head continuous at those values (Sin, Exp, Log off 0, ...);
 *   - squeeze: a product of a factor tending to 0 and globally bounded
 *     factors (|Sin|, |Cos| <= 1, |ArcTan| <= Pi/2, ...) tends to 0;
 *   - a norm majorant: |f| <= B(rho), rho = |(x1, ..., xn)|, built from
 *     |xi| <= rho, |Sin u| <= |u|, lower bounds of denominators
 *     (x^2 + y^2 >= rho^2, ...), with B(rho) -> 0 as rho -> 0+ -- the
 *     theta-uniform bound a polar argument needs;
 *   - radial functions: f a function of x1^2 + ... + xn^2 alone;
 *   - a removable reduction: f = g(u) with u polynomial and linear in one
 *     variable (x y, x + y, x^2 + y), g's one-variable limit at u(0);
 *   - two-variable rational functions whose lowest homogeneous part of the
 *     denominator has no real zero direction;
 *   - first-order replacements in a product: Sin[u] -> u, E^u - 1 -> u,
 *     1 - Cos[u] -> u^2/2, Csc[u] -> 1/u, ... for an argument u -> 0;
 *   - divergence: a radial f with an infinite radial limit, or a
 *     sign-definite f with a minorant of |f| tending to Infinity.
 *
 * The caller shifts the point to the origin (and an infinite coordinate to
 * x -> 1/x^2).  Univariate sub-limits are requested through a callback so
 * limit.c keeps its own context.  Refutation (two paths with different
 * limits) is NOT done here: a NULL return means "not certified".
 */
#ifndef MATHILDA_LIMIT_MV_H
#define MATHILDA_LIMIT_MV_H

#include <stdbool.h>
#include <stddef.h>
#include "expr.h"

/* Limit[g, var -> point], from above when `from_above`, else two-sided.
 * g, var, point are borrowed; returns an owned Expr* or NULL. */
typedef Expr* (*LimitMvUniFn)(Expr* g, Expr* var, Expr* point, bool from_above, void* ctx);

/* The certified joint limit of f as vars -> 0 (an owned finite value, or
 * Infinity / -Infinity for a radial f or a sign-definite f whose minorant
 * diverges), or NULL when no proof was found.  f and vars are borrowed. */
Expr* limit_mv_certify(Expr* f, Expr** vars, size_t n, LimitMvUniFn uni, void* uctx);

#endif /* MATHILDA_LIMIT_MV_H */
