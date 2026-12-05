/*
 * nrule.h — interpolatory panel rules of any order with an embedded rule for
 *           the error estimate: Gauss–Kronrod, Lobatto–Kronrod,
 *           Clenshaw–Curtis and closed Newton–Cotes, at machine precision and
 *           at any MPFR precision.
 *
 * A rule is identified by its kind and its "Points" n:
 *
 *   NR_GAUSS_KRONROD    the n-point Gauss rule and its Kronrod extension: the
 *                       n Gauss nodes plus the n + 1 zeros of the Stieltjes
 *                       polynomial E_{n+1}, 2n + 1 nodes, exact for polynomials
 *                       of degree 3n + 1 (3n + 2 for odd n); the embedded Gauss
 *                       rule is exact to degree 2n - 1.
 *   NR_LOBATTO_KRONROD  the n-point Gauss–Lobatto rule (both ends and the zeros
 *                       of P'_{n-1}) and its Kronrod extension by the n - 1
 *                       zeros of a polynomial orthogonal against the Lobatto
 *                       node polynomial: 2n - 1 nodes, exact to degree 3n - 3
 *                       (3n - 2 for odd n); the embedded Lobatto rule to
 *                       degree 2n - 3.
 *   NR_CLENSHAW_CURTIS  n Chebyshev extreme points cos(k pi/(n - 1)) (n odd: an
 *                       even n is raised to n + 1 so that the (n+1)/2-point rule
 *                       on every other node nests in it), exact to degree n - 1.
 *   NR_NEWTON_COTES     n equally spaced nodes including both ends (n odd, as
 *                       for Clenshaw–Curtis), with the rule on every other node
 *                       embedded.
 *
 * Construction.  Everything is derived from the Legendre polynomials, with no
 * tabulated constants.  The Gauss and Lobatto nodes are zeros of P_n and
 * P'_{n-1}.  The Kronrod polynomial is expanded in Legendre polynomials,
 * E = sum_j c_j P_j; its orthogonality conditions are linear in the c_j with
 * coefficients integral(P_a P_b P_c) over [-1, 1], which have the closed form
 * 2 A(s-a) A(s-b) A(s-c) / ((2s+1) A(s)), 2s = a + b + c, A(m) = binom(2m, m)/4^m
 * (zero when a + b + c is odd or the triangle inequality fails), and the
 * conditions are triangular, so the c_j follow by back substitution.  Every
 * new node lies alone in a gap between consecutive old nodes (the interlacing
 * of Kronrod nodes), so each is bracketed, bisected in double and polished by
 * Newton's method at the working precision.  The weights of every rule are the
 * interpolatory ones: the solution of sum_i w_i P_k(x_i) = 2 delta_k0,
 * k < m, by Gaussian elimination at the working precision plus 32 bits
 * (Clenshaw–Curtis uses its closed-form weights).  Nodes and weights are
 * symmetrised about 0.
 *
 * Tables are built once per (kind, n, precision) and cached for the life of
 * the process (guarded by a mutex in a threaded build); nr_rule_get returns a
 * borrowed pointer that stays valid until exit.
 */
#ifndef MATHILDA_NRULE_H
#define MATHILDA_NRULE_H

#include <stdbool.h>

#ifdef USE_MPFR
#  include <mpfr.h>
#endif

typedef enum {
    NR_GAUSS_KRONROD = 0,
    NR_LOBATTO_KRONROD,
    NR_CLENSHAW_CURTIS,
    NR_NEWTON_COTES
} NrKind;

/* The "Points" a rule takes by default, and the accepted range per kind
 * (beyond the upper limits the construction costs more than the rule saves:
 * the weight solve is cubic in the node count, and closed Newton–Cotes rules
 * of high order have large alternating weights). */
#define NR_POINTS_DEFAULT  5
#define NR_GK_MAX_POINTS   50
#define NR_LK_MAX_POINTS   50
#define NR_CC_MAX_POINTS   257
#define NR_NC_MAX_POINTS   21

typedef struct NrRule {
    NrKind kind;
    int    points;      /* n after normalisation (CC / NC: odd)              */
    long   bits;        /* MPFR precision of mx/mw/mwe; 0: machine only      */
    int    m;           /* node count                                        */
    double* x;          /* nodes on [-1, 1], ascending                       */
    double* w;          /* weights of the full rule                          */
    double* we;         /* weights of the embedded rule (0 off its nodes)    */
#ifdef USE_MPFR
    mpfr_t* mx;         /* the same at `bits` (NULL when bits == 0)          */
    mpfr_t* mw;
    mpfr_t* mwe;
#endif
    struct NrRule* next;
} NrRule;

/* Smallest and largest accepted "Points" of a kind. */
int nr_points_min(NrKind kind);
int nr_points_max(NrKind kind);

/* `points` as the rule is built: an even Clenshaw–Curtis / Newton–Cotes
 * count is raised by one (the embedded rule needs every other node). */
int nr_points_normalise(NrKind kind, int points);

/* The rule of `kind` with `points` (normalised), with MPFR tables at `bits`
 * (0: machine tables only).  NULL when `points` is out of range or the
 * construction failed.  The result is cached and borrowed. */
const NrRule* nr_rule_get(NrKind kind, int points, long bits);

#endif /* MATHILDA_NRULE_H */
