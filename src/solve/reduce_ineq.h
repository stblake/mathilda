/*
 * reduce_ineq.h
 *
 * Equations conjoined with inequations (lhs != rhs) for `Reduce`, over the
 * Complexes or the Reals, with parameters and positive-dimensional solution
 * sets (issue #319).
 *
 * Algorithm (exact).  The statement is in DNF (reduce_form.h); every atom is an
 * equation or an inequation.  For each conjunction:
 *
 *   1. The equations are reduced ALONE, by a nested Reduce over the same
 *      variables and domain: its answer is the complete solution set of the
 *      equations, parameter cases included ((a != 0 && x == b/a) ||
 *      (a == 0 && b == 0)).  When that Reduce declines, so does this engine.
 *   2. That answer is expanded into branches (a DNF of its atoms).  In each
 *      branch the equalities s == v with s a symbol are a substitution; each
 *      inequation p != 0 is substituted to V, and V != 0 is equivalent, on the
 *      branch, to Numerator[Together[V]] != 0 (the branch's values are defined
 *      there, so their denominators do not vanish).  The numerator N:
 *        - identically zero (zero_test_decide): the branch is empty, dropped;
 *        - a non-zero constant: the inequation holds on the whole branch;
 *        - otherwise the condition N != 0 is conjoined to the branch -- spelled
 *          as the product of N's distinct irreducible factors, grouped with the
 *          other conditions that share a symbol, and, when a group has a single
 *          symbol, in the form a nested Reduce gives it (-1 + x != 0).
 *      A condition on the integer parameter C[k] of a periodic family is
 *      decided over the Integers when it can be (1 + 2 C[1] != 0 holds).
 *   3. The answer is the disjunction of the surviving branches.
 *
 * Over the Reals an ordering inequality may stand beside the equations as well,
 * and an inequation whose substituted value holds a radical or a Log of a
 * symbol is not read through its numerator (the value must be real): on each
 * branch these relations are substituted and reduced, together with the
 * branch's other conditions, by a nested Reduce over the Reals in their
 * symbols, parameters first.
 * An inequation with a variable denominator, p/q != 0, contributes p != 0 and
 * q != 0; an equation p/q == 0 contributes p == 0 and q != 0.  A conjunction
 * with no equation is its conditions alone (x != y != z is
 * (x - y) (x - z) (y - z) != 0).
 */
#ifndef REDUCE_INEQ_H
#define REDUCE_INEQ_H

#include "expr.h"
#include "reduce_form.h"

/* `F` the DNF statement, `vars`/`nv` the variables, `dom` NULL (the Complexes)
 * or the domain symbol (Reals, Complexes) handed to the nested Reduce calls.
 * Returns the reduced statement (freshly owned), or NULL to decline: an atom
 * that is neither an equation nor an inequation, no inequation at all, or a
 * nested Reduce of the equations that declines. */
Expr* reduce_inequations(const RForm* F, Expr** vars, int nv, const Expr* dom);

/* Registers the engine's nesting counter with TimeConstrained's unwinding.
 * Called from reduce_init. */
void reduce_ineq_init(void);

#endif /* REDUCE_INEQ_H */
