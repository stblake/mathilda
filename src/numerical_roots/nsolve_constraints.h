/* nsolve_constraints.h — inequations, inequalities and domain conditions in
 * NSolve (issue #226).
 *
 * NSolve's numeric engines (NRoots, the eigenvalue / elimination system
 * solvers, the transcendental seeder) solve EQUATIONS.  A system may also carry
 * side conditions -- x != y, x > 0, 0 < x <= 1, Element[x, Reals], ... -- which
 * cut the finite solution set of the equations down.  This module
 *
 *   1. splits a conjunction (And / List, nested) into its equations and its
 *      constraints (nsolve_split_system);
 *   2. compiles the constraints ONCE into a numeric predicate
 *      (nsolve_cons_compile): each side of each comparison is numericalised and
 *      lowered to a small postfix program over complex doubles, so deciding a
 *      solution is a few dozen flops with no evaluator round trip.  A side the
 *      program cannot express (an unusual head) falls back to substitution plus
 *      N[] for that side only; at WorkingPrecision > MachinePrecision every side
 *      is decided by the evaluator at that precision;
 *   3. filters a solution list by the predicate (nsolve_cons_filter).
 *
 * Semantics (the documented ones of the language):
 *   - a variable that occurs algebraically in an inequality (not only inside
 *     Re, Im, Abs, Arg, Conjugate) is real, and both sides of the inequality
 *     must be real;
 *   - tolerance.  With p the working precision in bits, tol = 2^(-p/2)
 *     (machine: ~1.5e-8 -- the tolerance the system engine already uses to
 *     call a root real; a double root is accurate to about that), and S the
 *     largest |value| in the solution being decided (a computed solution's
 *     error is relative to its own size, not to 1): with
 *     s = max(|a|, |b|, S), two values a, b are EQUAL when |a - b| <= tol s; a
 *     value v is REAL when |Im v| <= tol max(|v|, S), and INTEGER when it is
 *     real and |v - Round[v]| <= tol s.  Hence a < b needs b - a > tol s,
 *     a <= b needs a - b <= tol s (a root on the boundary, computed a rounding
 *     error outside it, is kept), and a != b needs |a - b| > tol s
 *     (numerically coincident values are equal).
 *   - a variable shown real by a constraint is reported with its real part.
 *
 * A constraint that mentions a symbol other than the solve variables (a
 * parameter), an Element domain other than Reals / Integers / Complexes, or a
 * surviving Not / Or, is not compiled: nsolve_cons_compile returns NULL and
 * NSolve leaves the whole system to Solve, never dropping the constraint.
 */
#ifndef MATHILDA_NSOLVE_CONSTRAINTS_H
#define MATHILDA_NSOLVE_CONSTRAINTS_H

#include "expr.h"
#include <stdbool.h>
#include <stddef.h>

typedef struct NsCons NsCons;

/* True when `e` holds logical structure NSolve must put in disjunctive normal
 * form before it can split equations from constraints: an Or below a
 * conjunction, or an Implies / Xor / Equivalent / Nand / Nor / Not of a
 * compound.  A top-level Or is not reported (NSolve splits it itself). */
bool nsolve_needs_logical_expand(const Expr* e);

/* Split the conjunction `e` (And / List, flattened) into equations and
 * constraints.  Returns
 *    0  no constraint: nothing is written (the pure-equation path is untouched);
 *    1  constraints found: *eqs is the owned conjunction of the equations
 *       (a single equation unwrapped; NULL when there is none), *cons an owned
 *       malloc'd array of the *ncons owned constraints;
 *   -1  a conjunct is False: the solution set is empty.
 * A True conjunct is dropped; anything that is neither a relation nor a
 * logical connective is an equation (a bare expression means expr == 0). */
int nsolve_split_system(const Expr* e, Expr** eqs, Expr*** cons, size_t* ncons);

/* Compile the constraints for the variable list `varlist` (a List of symbols)
 * at the given working precision.  Borrowed arguments.  Returns NULL when some
 * constraint cannot be decided at a numeric point (see the header comment). */
NsCons* nsolve_cons_compile(Expr* const* cons, size_t ncons, const Expr* varlist,
                            bool want_machine, long bits);
void nsolve_cons_free(NsCons* c);

/* Decide every constraint at the solution `sol` (a List of var -> value
 * rules).  1 = all hold, 0 = some fails, -1 = undecidable (a variable the
 * constraints use has no numeric value, or a side does not evaluate to a
 * number).  `S` is the magnitude scale of the tolerance rule; S < 0 takes it
 * from `sol` (the largest |value| bound in it). */
int nsolve_cons_check(const NsCons* c, const Expr* sol, double S);

/* Keep the solutions of the List `lst` (consumed) that satisfy `c`, in order,
 * each variable the constraints show real replaced by its real part.  An
 * undecidable solution: in `strict` mode the whole filter fails -- NULL is
 * returned and *undecidable set -- (the constraints were never seen by the
 * solver that produced `lst`); otherwise it is kept (the solver saw them). */
Expr* nsolve_cons_filter(const NsCons* c, Expr* lst, bool strict, bool* undecidable);

/* The constraints as inequalities for the real branch-and-prune search: each
 * comparison a < b, a <= b, a > b, a >= b (also in chains and Inequality) as a
 * residual g with g > 0 (*strict) or g >= 0.  Unequal and Element[_, Reals]
 * add nothing (the first is decided on the roots, the second is what the
 * search assumes).  False (nothing written) when some constraint is of
 * another kind -- an Element of another domain, a logical connective.  The
 * owned arrays are freed by the caller (each g, then both arrays). */
bool nsolve_cons_inequalities(Expr* const* cons, size_t ncons,
                              Expr*** g_out, bool** strict_out, size_t* n_out);

#endif /* MATHILDA_NSOLVE_CONSTRAINTS_H */
