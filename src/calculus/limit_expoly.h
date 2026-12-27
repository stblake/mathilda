/*
 * limit_expoly.h -- Limit of an exponential polynomial with constant bases.
 *
 * Decides Limit[f, x -> point] when f is a rational function of
 * "exponential atoms" b_j^(c_j + k_j G(x)): bases b_j free of x (numeric or
 * symbolic, of any sign or phase), one common real scale G(x) -> +/-Infinity,
 * and coefficients that are arbitrary expressions in x without such atoms.
 * The geometric partial sum (1 - r^n)/(1 - r) under -1 < r < 1 is the
 * motivating case (issue #291); (a^n + (-2)^n)/(3^n + n) and
 * n p (1 - p)^(n - 1) under 0 < p < 2 are the same problem.
 *
 * The method never needs the phase of an atom, only its modulus
 * |b^(k G)| = |b|^(k G), which the assumptions decide by comparing |b| with 1.
 * See limit_expoly.c for the algorithm and its proof obligations.
 *
 * Like limit_osc.h, the module is decoupled from limit.c's private LimitCtx:
 * sub-limits are requested through a caller-supplied callback, so the caller
 * keeps its recursion depth, Direction and assumption bookkeeping.
 */

#ifndef MATHILDA_LIMIT_EXPOLY_H
#define MATHILDA_LIMIT_EXPOLY_H

#include <stdbool.h>
#include "expr.h"

/* Limit[g, x -> point] in the caller's context. `g` is borrowed; the result
 * is owned by the callback's caller, or NULL when undetermined. */
typedef Expr* (*LimitExpolySubFn)(Expr* g, void* ctx);

/* An expression that dominates |g| near the point (Sin -> 1, ...), owned by
 * the caller, or NULL. Used only to bound a coefficient with no limit. */
typedef Expr* (*LimitExpolyBoundFn)(Expr* g, void* ctx);

/* Decide Limit[f, x -> point].
 *
 * `side` is the real side the variable approaches from: +1 (x > point, or
 * point = -Infinity's mirror is handled by the caller passing -1), -1, or 0
 * for point = +/-Infinity (the side is then implied). `assumed` says whether
 * any informative assumption is in scope: with none, an atom with a symbolic
 * base cannot be classified and the layer abstains without asking Refine.
 * `f`, `x` and `point` are borrowed. Returns the limit (a fresh Expr*) or NULL
 * to abstain. The verdicts are theorems for generic parameter values (a base
 * that the assumptions allow to vanish is treated as nonzero, as Limit treats
 * parameters elsewhere). */
Expr* limit_expoly(Expr* f, Expr* x, Expr* point, int side, bool assumed,
                   LimitExpolySubFn sub, LimitExpolyBoundFn bound, void* subctx);

#endif /* MATHILDA_LIMIT_EXPOLY_H */
