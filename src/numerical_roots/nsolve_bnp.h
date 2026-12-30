#ifndef MATHILDA_NSOLVE_BNP_H
#define MATHILDA_NSOLVE_BNP_H

/*
 * nsolve_bnp.c -- every real solution of a system of elementary-function
 * equations, by interval branch-and-prune with the Krawczyk operator
 * (issue #277).
 *
 * The residuals f_1..f_m in the variables x_1..x_n (and the inequality
 * constraints g_k > 0 / g_k >= 0) are compiled into a tape that evaluates,
 * over a box of machine intervals, an enclosure of each f_i and of its
 * gradient (outward-rounded interval arithmetic with forward-mode automatic
 * differentiation).  A box is
 *   - discarded when the enclosure of some f_i excludes 0, or some
 *     constraint is certainly violated on it;
 *   - proven to hold exactly one root when the Krawczyk image
 *         K(X) = m - Y F(m) + (I - Y J(X)) (X - m),   Y ~ mid(J(X))^-1
 *     lies in the interior of X (the root is then polished by Newton);
 *   - discarded when K(X) misses X, or else replaced by K(X) /\ X;
 *   - bisected otherwise, at the midpoint of its widest side in the compact
 *     coordinate t = asinh(x).
 *
 * The search region.  There is no fixed box: the region is the whole machine
 * line in every variable, cut down by the constraints' bounds.  Bisection in
 * t = asinh(x) is uniform in a compactification of the real line, so a side
 * spanning 1 .. 1e300 splits geometrically, and growth never overflows into a
 * wrong answer: an enclosure that leaves the double range keeps an enclosure
 * of log|value| (log-magnitude arithmetic), so E^x against x^3 is decided at
 * x = 1e200 as well as at x = 10.
 *
 * Finiteness (Khovanskii).  A system of exp, log, powers, arctan, ... and of
 * sin / cos / tan of BOUNDED arguments is Pfaffian on a bounded region and has
 * finitely many non-degenerate real roots there.  Infinitely many isolated
 * real roots therefore need an oscillating function of an argument that is
 * unbounded on the solution region: at infinity (Tan[x] == x) or at a pole of
 * the argument (Sin[1/x] == 0 at 0).  The search first surveys the region for
 * such boxes -- not excluded, with a trig argument whose enclosure reaches
 * infinity -- and subdivides them; one that cannot be subdivided any further
 * (the compactification boundary itself, or a pole pinned to the last ulp) is
 * proof that the oscillation reaches the boundary of what the region allows,
 * and the search reports BNP_INFINITE instead of a partial list.  Otherwise
 * the remaining region is free of unbounded oscillation and the search runs to
 * completion: no box or root budget, only TimeConstrained / MemoryConstrained
 * polling.
 *
 * Singular roots.  Boxes the Krawczyk test cannot decide (a multiple root, a
 * tangency) are merged into clusters.  A cluster counts as a root only with a
 * certificate: in one variable, Rolle's bound -- the k-th derivative has no
 * zero on the cluster, so f has at most k roots there -- and a Krawczyk-proven
 * simple root of f^(k-1) at which f, ..., f^(k-2) vanish within their
 * enclosures; in several, the same on a deflated system
 *   G(x, l) = [F(x); J(x) B l; h.l - 1]
 * (Leykin, Verschelde and Zhao), repeated while the root stays singular.  A
 * cluster that cannot be certified makes the whole answer BNP_UNRESOLVED: it
 * is never silently kept or dropped.
 *
 * Real domains.  An argument is clipped to the domain of Log, Sqrt, ArcSin,
 * ... for the exclusion test (the function has no real value outside); a box
 * whose evaluation was clipped is never certified by Krawczyk (the theorem
 * needs F defined on the whole box), so a root at a domain edge must be
 * isolated from the edge first.  A power b^g with a variable exponent and a
 * base that may be negative is real only where g is an integer (the principal
 * value (-1)^g is real only there); it is solved as three branches -- b > 0,
 * b < 0 with g even, b < 0 with g odd -- the last two with the integrality as
 * an extra equation (Sin[Pi g/2] == 0, Cos[Pi g/2] == 0) and |b|^g in place of
 * b^g.
 *
 * Over-determined systems (m > n) prune with every equation and certify with
 * a square subset chosen per box by row pivoting on mid(J); every other
 * equation's enclosure over the certified box must contain 0.  Under-determined
 * systems are declined.
 */

#include <stdbool.h>
#include <stddef.h>
#include "expr.h"

typedef enum {
    BNP_OK = 0,      /* *sols_out: the complete list of solutions in the region  */
    BNP_DECLINE,     /* not an elementary real system this solver reads         */
    BNP_INFINITE,    /* an oscillation reaches the region's boundary (infinitely
                        many roots, or roots beyond what doubles can isolate)   */
    BNP_UNRESOLVED,  /* a cluster of undecided boxes could not be certified (a
                        non-isolated solution set, or a singular root beyond
                        machine arithmetic)                                     */
    BNP_TIMEOUT,     /* a TimeConstrained / MemoryConstrained limit was hit     */
    BNP_BUDGET       /* BnpOpts.max_boxes boxes were visited first (only when the
                        caller set it: a probe with a fallback of its own)      */
} BnpStatus;

typedef struct {
    Expr* const* ineqs;   /* g_k: the constraint g_k > 0 (strict[k]) or g_k >= 0 */
    const bool*  strict;
    size_t       nineq;
    long         max_roots;   /* < 0: every root.  >= 0: stop at that many, and an
                                 unbounded oscillation is skipped, not reported  */
    const double* box;        /* NULL: the whole machine line in every variable.
                                 Else 2n bounds lo_0, hi_0, lo_1, hi_1, ...: the
                                 search region (the answer is complete in it).
                                 Certifies a candidate root of a realified
                                 complex system (nsolve_trans.c) on a small box */
    long          max_boxes;  /* > 0: stop with BNP_BUDGET after visiting this many
                                 boxes.  The search is otherwise unbounded, and
                                 Reals callers leave it 0; NSolve over the
                                 complexes bounds it, because there the search is
                                 an improvement over a path that already answers
                                 (Solve), and a few systems drive it into an
                                 endless descent towards a point at infinity
                                 that interval arithmetic cannot exclude
                                 ({x y z == 1, x == y, E^z == x} near
                                 {0, 0, -Infinity}: x y over a box with x >= 0 >= y
                                 times a huge z encloses 1). */
} BnpOpts;

/*
 * Real solutions of residuals[i] == 0 (i < m) in vars[0..n), subject to the
 * constraints in `opts` (NULL: none).  Every argument is borrowed.
 *
 * On BNP_OK, *sols_out is an owned List of rule lists {var -> value, ...} with
 * machine-real values, sorted lexicographically (possibly the empty List).  A
 * root on the boundary of a constraint is kept unless the constraint is
 * certainly violated: the caller filters with its own tolerance semantics.
 * When `polish_out` is non-NULL it receives, parallel to the solutions, an
 * owned List of {eqs, vars, start}: a SQUARE system (residual expressions,
 * possibly in extra deflation variables after the original ones) with a
 * simple root at `start`, for polishing at a higher working precision.
 *
 * On BNP_INFINITE / BNP_UNRESOLVED, *where_out (when non-NULL) receives an
 * owned rule list locating the offending region, for the message.
 *
 * Calls the evaluator to read constants and to differentiate (cluster
 * certification), never inside the box search itself.
 */
BnpStatus nsolve_bnp_reals(Expr* const* residuals, size_t m,
                           Expr* const* vars, size_t n,
                           const BnpOpts* opts,
                           Expr** sols_out, Expr** polish_out, Expr** where_out);

#endif /* MATHILDA_NSOLVE_BNP_H */
