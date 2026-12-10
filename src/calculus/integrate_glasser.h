/*
 * integrate_glasser.h -- Glasser's Master Theorem as a definite-integration
 * stage over the whole real line.
 *
 * Theorem (Glasser 1983, extended to meromorphic shifts).  Let
 *
 *     u(x) = k x - a + Sum_j r_j/(x - beta_j)
 *                    + Sum_m c_m Tan[w_m x + d_m] + Sum_n e_n Cot[v_n x + g_n]
 *
 * with finitely many terms, all of k, a, r_j, beta_j, c_m, w_m, d_m, e_n, v_n,
 * g_n real, k != 0, w_m != 0, v_n != 0, at least one pole term, and every POLE
 * RESIDUE of u opposite in sign to k:
 *
 *     k r_j < 0,     k c_m w_m > 0   (Tan[w x + d] has residue -1/w),
 *                    k e_n v_n < 0   (Cot[v x + g] has residue +1/v).
 *
 * Then for every F absolutely integrable on the real line
 *
 *     Integrate[F[u(x)], {x, -Infinity, Infinity}]
 *         = (1/|k|) Integrate[F[y], {y, -Infinity, Infinity}].
 *
 * Proof sketch (why exactly these signs).  Mittag-Leffler: Tan[t] =
 * -Sum_k 1/(t - (k + 1/2) Pi) and Cot[t] = Sum_k 1/(t - k Pi) (symmetric
 * summation, no entire part), so u is k x - a minus a sum of C/(x - p) with
 * every C of the sign of k.  Then Im u(z) has the sign of k Im z off the real
 * axis (Tan maps the upper half-plane into itself, Cot into the lower one,
 * -C/(z - p) adds C Im z/|z - p|^2), so for real y every root of u(z) = y is
 * real, and simple, since u' = k + (terms of the sign of k).  On circles
 * |z| = R_n that keep away from the (real) poles, the Tan / Cot terms stay
 * bounded and u(z) = k z + O(1), so the residue sum of 1/(u(z) - y) over the
 * roots -- Sum_i 1/u'(x_i(y)) -- is 1/k; all its terms have the sign of k, so
 * Sum_i 1/|u'(x_i(y))| = 1/|k|.  The change of variables y = u(x) on each
 * monotone branch then gives the identity for F >= 0 and, by linearity, for
 * every absolutely integrable F.  With the opposite sign of any residue
 * (x - Tan[x], x + 1/x) the roots leave the real axis and the identity fails.
 *
 * The stage recognises an integrand that depends on x only through ONE
 * subexpression u of that form (every occurrence of u replaced by a fresh
 * symbol leaves nothing of x behind), proves F absolutely integrable (the
 * shared convergence certificate for local integrability plus
 * Limit[(1 + y^2)^(3/4) F[y], y -> +-Infinity] == 0 for the tails, so a merely
 * conditionally convergent F -- Sin[y]/y -- is declined), integrates F over the
 * real line with the full definite machinery, and returns the value only when
 * it is a definite closed form.  Every parameter must be provably real, and
 * every sign provable (numerically exact or under the Assumptions); otherwise
 * the stage declines silently.  The structural gate (a Plus/Times of x holding
 * a pole term, Tan or Cot of x) runs before any algebra, so the stage costs
 * nothing on other integrands.
 *
 * Reachable as
 *   Integrate[f, {x, -Infinity, Infinity}]                       (automatic)
 *   Integrate[f, {x, -Infinity, Infinity}, Method -> "Glasser"]  (strict)
 *   Integrate`Glasser[f, {x, -Infinity, Infinity}]               (entry point)
 */
#ifndef MATHILDA_INTEGRATE_GLASSER_H
#define MATHILDA_INTEGRATE_GLASSER_H

#include "expr.h"
#include <stdbool.h>

/* Core entry for the definite dispatcher.  All arguments borrowed
 * (assumptions may be NULL).  A fresh value, or NULL to decline. */
Expr* integrate_glasser_try(Expr* f, Expr* x, Expr* a, Expr* b, Expr* assumptions);

/* Integrate`Glasser[f, {x, -Infinity, Infinity}, opts] */
Expr* builtin_integrate_glasser(Expr* res);

void integrate_glasser_init(void);

#endif /* MATHILDA_INTEGRATE_GLASSER_H */
