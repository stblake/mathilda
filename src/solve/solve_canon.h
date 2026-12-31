/*
 * solve_canon.h
 *
 * The canonical form Solve and Reduce dispatch on, so that equivalent
 * spellings of an equation (or a system of them) reach the same solver path.
 * Definition, well-definedness, soundness and cost: see
 * docs/design/solve_canonical_form.md.
 *
 * In short, an equation lhs == rhs in the variables V is replaced by
 *
 *     T == F,    T = sum_i c_i t_i,   F var-free,
 *
 * where the t_i are the distinct variable-dependent "monomials" of the
 * residual lhs - rhs once every variable-free coefficient has been
 * distributed over every sum it multiplies (at any depth), the monomials are
 * expanded over their kernel when the residual is a polynomial in a single
 * non-variable kernel (E^x, Sin[x], Erf[s], ...), and the coefficients are
 * normalised by the variable-free scale of the equation (a primitive integer
 * vector, a unit pivot, or the common factors divided out; one variable term
 * is isolated as t == -c0/c1).
 */

#ifndef SOLVE_CANON_H
#define SOLVE_CANON_H

#include <stdbool.h>
#include <stddef.h>

#include "expr.h"

/* Canonical spelling of the equation lhs == rhs (borrowed) in the variables
 * vs[0..nv): an owned `T == F`.  NULL when the equation does not mention a
 * variable, or is not an Equal.  `generic` allows division by a symbolic
 * (parameter-dependent) coefficient -- Solve's generic-solution semantics;
 * without it only nonzero numeric scales are divided out (Reduce). */
Expr* solve_canon_equation(const Expr* eq, Expr* const* vs, size_t nv, bool generic);

/* The affine flattening alone (step 1 of the canonical form): `r`
 * (borrowed) with every variable-free coefficient distributed over every sum
 * it multiplies, at any depth, and equal monomials merged.  Owned. */
Expr* solve_canon_flatten(const Expr* r, Expr* const* vs, size_t nv);

/* The statement `stmt` (an Equal, or a List/And of relations) with every
 * equation replaced by its canonical spelling; other conjuncts are kept.
 * `vars` is a symbol or a List of symbols.  Returns an owned copy; *changed
 * reports whether some equation was rewritten. */
Expr* solve_canon_statement(const Expr* stmt, const Expr* vars, bool generic, bool* changed);

/* Element conjuncts as a domain.  When the conjunction `stmt` contains
 * Element[v, D] (v a variable, a List or an Alternatives of variables)
 * covering every variable with one domain D in {Reals, Integers, Complexes},
 * and the domain given (`dom`, possibly NULL) is absent, Complexes or D,
 * returns true with *stmt_out the remaining statement (owned) and:
 *   - *dom_out the domain symbol D (owned) when the domain argument means
 *     exactly the Element conditions -- always for Integers and Complexes;
 *     over the Reals when every value of the statement is real at real
 *     arguments (the Reals domain also makes function values and parameters
 *     real);
 *   - otherwise (Reals, a statement with possibly non-real values such as
 *     Log[x] or Sqrt[x - 1]) *dom_out NULL and *real_filter true: the
 *     statement is to be solved over the Complexes and only the solutions
 *     whose values are real kept. */
bool solve_canon_element_domain(const Expr* stmt, const Expr* vars, const Expr* dom,
                                Expr** stmt_out, Expr** dom_out, bool* real_filter);

/* The bases b (a List, owned) that must not vanish for `e` to have a value:
 * every Power[b, r] with a negative rational r, and every Log[b], whose b
 * mentions a variable of `vars`. */
Expr* solve_canon_singular_bases(const Expr* e, const Expr* vars);

/* lhs - rhs forgets a pole that both sides share: x + 1/(x - 1) == 1 + 1/(x - 1)
 * is not solved by x == 1.  `stmt` (an Equal, or a flat List/And) with each
 * such equation replaced by residual == 0 && b != 0 for every singular base b
 * the subtraction cancelled, as an And (owned); NULL when no equation loses
 * one.  `keep_zero` also rewrites an equation whose residual is 0. */
Expr* solve_canon_keep_poles(const Expr* stmt, const Expr* vars, bool keep_zero);

#endif /* SOLVE_CANON_H */
