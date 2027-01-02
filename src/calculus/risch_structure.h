/* risch_structure.h — the Risch structure theorems (Bronstein §9.3).
 *
 * The structure theorems (Bronstein, *Symbolic Integration I*, 2nd ed., §9.3,
 * Corollaries 9.3.1 (complex) / 9.3.2 (real)) reduce the decision problems that
 * gate every tower extension to a Q-LINEAR SYSTEM over the constants:
 *
 *   - Is a proposed new logarithm log(a) algebraically independent of the tower,
 *     or reducible?  Reducible iff Da/a is a Q-linear combination of the
 *     monomials' generators (Cor. 9.3.1(i), eq. 9.8).
 *   - Is a proposed new exponential exp(b) independent, or reducible?  Reducible
 *     iff Db is a Q-linear combination of the generators (Cor. 9.3.1(ii),
 *     eq. 9.9) — equivalently, Db is the logarithmic derivative of a K-radical.
 *
 * The "generator" of a monomial t_i is Dt_i for a logarithm and Dt_i/t_i for an
 * exponential (both elements of the field below t_i); the target is Da/a
 * (log test) or Db (exp test).  This module implements the underlying rational
 * Q-span decision and the two structure-theorem front-ends.
 *
 * Builtins (Q-span decision core + structure-theorem tests):
 *   Risch`RationalSpan[theta, {g1,...,gm}, {vars}]
 *        -> {r1,...,rm} (rational coefficients with theta = Sum r_i g_i) or False.
 *   Risch`LogReducible[a, x, {{t_i, "Exp"|"Log", Dt_i}, ...}]
 *        -> the Q-coefficients if log(a) is reducible over the tower, else False.
 *   Risch`ExpReducible[b, x, {{t_i, "Exp"|"Log", Dt_i}, ...}]
 *        -> the Q-coefficients if exp(b) is reducible over the tower, else False.
 *
 * Memory contract: the standard Mathilda BuiltinFunc rule.
 */

#ifndef MATHILDA_RISCH_STRUCTURE_H
#define MATHILDA_RISCH_STRUCTURE_H

#include <stdbool.h>
#include <stddef.h>
#include "expr.h"

/* Decide whether theta = Sum_i r_i gens[i] for rational r_i, matching
 * coefficients over the variables `vars` (a List Expr).  Returns an owned
 * List[r_0,...,r_{m-1}] of rational numbers on success, or NULL.  A NULL is a
 * PROOF that theta is not in the rational span only when *failed is left false;
 * *failed = true means the decision could not be made (the linear solve gave
 * up, or its particular solution was not rational -- possible only over a
 * non-rational coefficient field), and a caller must not read it as "False". */
Expr* risch_rational_span(const Expr* theta, Expr* const* gens, size_t m,
                          const Expr* vars, bool* failed);

/* The transcendental constants of e (issue #288).  True when every constant
 * of e that is not an explicit algebraic number is one of Pi, E, E^a, Log[a]
 * (a algebraic) or E^(q Pi Sqrt[d]), and the set of them is ALGEBRAICALLY
 * INDEPENDENT over Qbar by Lindemann-Weierstrass or Nesterenko (see the
 * block comment in risch_structure.c); *atoms (owned array of owned atoms,
 * compound atoms before Pi and E, possibly empty) then lists them.  False when
 * a constant is unclassified or no theorem covers the set: an open question
 * (Pi beside E), never a "no".  Such a set may be replaced by fresh symbolic
 * parameters: an identity, or a generic-parameter verdict, over Qbar(T) holds
 * at an algebraically independent point. */
bool risch_constant_transcendence_basis(const Expr* e, Expr*** atoms, size_t* natoms);
/* Under Schanuel's conjecture: Pi, Log[p] (distinct primes), E^a (algebraic a,
 * Q-independent) -- Lemma T25.1.  The logarithms of constants must already be
 * normalised to primes. */
bool risch_constant_transcendence_basis_schanuel(const Expr* e, Expr*** atoms, size_t* natoms);

/* Register the Risch` structure-theorem builtins.  Called from integrate_init(). */
void integrate_risch_structure_init(void);

#endif /* MATHILDA_RISCH_STRUCTURE_H */
