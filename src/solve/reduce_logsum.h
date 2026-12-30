/*
 * reduce_logsum.h
 *
 * Reduce over the Complexes for an equation that is a sum of logarithms of
 * rational functions of the variable, with symbolic parameters:
 *     Reduce[Log[2 t] - Log[x + t] == C[1], t]
 *       -> (t != 0 && x == 0 && C[1] == Log[2])
 *          || (-2 + E^C[1] != 0 && x != 0 && 0 == <residual at the root>
 *              && t == -(E^C[1] x)/(-2 + E^C[1]))
 *
 * Solve inverts such an equation by fusing the logs (Log[a] - Log[b] ->
 * Log[a/b]), which is not an identity: the principal branches add up only on
 * part of the parameter space, and the root formula is undefined where its
 * denominator vanishes, where other solutions can live (x == 0 above, where
 * every t != 0 solves the equation when C[1] == Log[2]).  Reduce's answer must
 * be the exact set, so it is built here from first principles.
 *
 * Algorithm (exact).  Write the residual as sum_i k_i Log[u_i] + R, with k_i
 * non-zero integers, u_i rational in t and R free of t.
 *   1. Exponentiating is a necessary condition: prod u_i^k_i == E^-R, that is
 *      A == E^-R B with A, B the products over k_i > 0 and k_i < 0.  Its
 *      numerator P (a polynomial in t whose coefficients involve the
 *      parameters and E^-R) must vanish, and every u_i be finite and
 *      non-zero (Log[0] is not finite).
 *   2. P == 0 is reduced by Reduce over the Complexes, which keeps every
 *      parameter case (the leading-coefficient case tree).
 *   3. On each branch the original equation is imposed:
 *        - t == v: the residual at v vanishes (an equation on the parameters,
 *          left unsolved when it does not simplify -- the reference does the
 *          same), and each u_i(v) is finite and non-zero;
 *        - t free (P vanishes identically on the branch): the residual with
 *          the branch's parameter values substituted must simplify to an
 *          expression free of t (Log[2 t] - Log[t] is Log[2]); it must vanish,
 *          solved for a parameter when it can be, and each u_i != 0.
 *      A factor that never vanishes (a non-zero number, a power of E) is
 *      dropped from every condition: E^C[1] x == 0 is x == 0.
 * Declines (NULL) on any other shape, when no parameter is present (the
 * ordinary route verifies each root numerically), or when a step declines.
 */
#ifndef REDUCE_LOGSUM_H
#define REDUCE_LOGSUM_H

#include "expr.h"

/* `poly` is the residual lhs - rhs, `var` the variable.  Returns the answer
 * (owned) or NULL to decline. */
Expr* reduce_log_sum(const Expr* poly, const Expr* var);

#endif /* REDUCE_LOGSUM_H */
