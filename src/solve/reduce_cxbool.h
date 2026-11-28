/*
 * reduce_cxbool.h
 *
 * Reduce over the Complexes for a Boolean combination of polynomial equations
 * and inequations in ONE variable:
 *     Reduce[x != 0 && x != 1, x]          -> (-1 + x) x != 0
 *     Reduce[x != 0 || x == 0, x]          -> True
 *     Reduce[x^2 == 1 && x != 1, x]        -> x == -1
 *     Reduce[Xor[x == 1, x^2 == 1], x]     -> x == -1
 *
 * Algorithm (complete for this class, exact):
 *   1. Every atom is p_i(x) == 0 or p_i(x) != 0 with p_i = lhs - rhs a
 *      polynomial in x with exact numeric coefficients.
 *   2. The squarefree parts of the p_i are refined into a gcd-free basis
 *      b_1, ..., b_m: pairwise coprime squarefree polynomials, each dividing
 *      or coprime to every p_i.  All roots of one b_j therefore give every
 *      atom the same truth value: p_i(r) == 0 iff b_j | p_i.  (The roots of
 *      the atoms are partitioned into the root sets of the b_j.)
 *   3. The formula is evaluated once per b_j and once at a generic point
 *      (every nonconstant p_i nonzero).
 *   4. A generically false formula holds exactly on the roots of the b_j
 *      where it is true: a disjunction of x == r, canonically ordered.  A
 *      generically true one fails exactly on the roots of the exceptional
 *      b_j: the generic set minus them, spelled  b_j1 b_j2 ... != 0.
 * Coefficients that are not all algebraic (E, Pi, Log[2]) are treated as
 * indeterminates by the gcd, so each "coprime" verdict is then certified by a
 * nonzero resultant; an undecided one declines.
 *
 * Conjuncts (or disjuncts) of a top-level And (Or) that are free of x are
 * carried through as a parameter condition:
 *     Reduce[x != 0 && y == 2, x]  ->  y == 2 && x != 0.
 */
#ifndef REDUCE_CXBOOL_H
#define REDUCE_CXBOOL_H

#include "expr.h"

/* `expr` is the evaluated statement, `vars` the variable argument (x or
 * {x}).  Returns the reduced statement (owned) or NULL when the statement is
 * not in the class (or a certificate fails).  A single equation is left to
 * the polynomial-equation engine (NULL). */
Expr* reduce_cx_boolean(const Expr* expr, const Expr* vars);

#endif /* REDUCE_CXBOOL_H */
