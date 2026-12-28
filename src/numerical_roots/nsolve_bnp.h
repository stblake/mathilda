#ifndef MATHILDA_NSOLVE_BNP_H
#define MATHILDA_NSOLVE_BNP_H

/*
 * nsolve_bnp.c -- every real solution of a system of elementary-function
 * equations, by interval branch-and-prune with the Krawczyk operator
 * (issue #277).
 *
 * The residuals f_1..f_m in the variables x_1..x_n are compiled into a tape
 * that evaluates, over a box of machine intervals, an enclosure of each f_i
 * and of its gradient (outward-rounded interval arithmetic with forward-mode
 * automatic differentiation).  A box is
 *   - discarded when the enclosure of some f_i excludes 0;
 *   - proven to hold exactly one root when the Krawczyk image
 *         K(X) = m - Y F(m) + (I - Y J(X)) (X - m),   Y ~ mid(J(X))^-1
 *     lies in the interior of X (the root is then polished by Newton);
 *   - discarded when K(X) misses X, or else replaced by K(X) /\ X;
 *   - bisected otherwise, at the midpoint of its widest side in asinh scale,
 *     so a side spanning 1 .. 1e15 splits geometrically.
 * Boxes that reach the minimal width undecided (a multiple root, a tangency)
 * are merged into clusters, and a cluster counts as a root when Newton from
 * its centre reaches a residual at roundoff level.
 *
 * The search region is [-B, B]^n with B = 1e15.  Growth is no obstacle:
 * an overflowing bound is clamped to +-DBL_MAX rather than becoming infinite,
 * so E^(x^2) on [30, 1e15] is [DBL_MAX, Inf] and excludes the root.  Real
 * domains are respected: an argument is clipped to the domain of Log, Sqrt,
 * ArcSin, ... (the function has no real value outside), and a box wholly
 * outside a domain holds no solution.
 *
 * Over-determined systems (m > n) prune with every equation and certify with
 * a square subset chosen per box by row pivoting on mid(J); the root must then
 * satisfy every equation.  Under-determined systems are declined.
 */

#include <stdbool.h>
#include <stddef.h>
#include "expr.h"

typedef enum {
    BNP_OK = 0,      /* *sols_out: the complete list of solutions in the region */
    BNP_DECLINE,     /* not an elementary real system this solver reads        */
    BNP_BUDGET,      /* too many boxes or roots: likely infinitely many roots  */
    BNP_TIMEOUT      /* a TimeConstrained deadline passed (recorded)            */
} BnpStatus;

/*
 * Real solutions of residuals[i] == 0 (i < m) in vars[0..n).  Every argument
 * is borrowed.  On BNP_OK, *sols_out is an owned List of rule lists
 * {var -> value, ...} with machine-real values, sorted lexicographically
 * (possibly the empty List); otherwise *sols_out is NULL.  `max_roots` < 0
 * means no limit beyond the internal one.  Calls the evaluator only to read
 * constants, before the evaluator-free search.
 */
BnpStatus nsolve_bnp_reals(Expr* const* residuals, size_t m,
                           Expr* const* vars, size_t n,
                           long max_roots, Expr** sols_out);

#endif /* MATHILDA_NSOLVE_BNP_H */
