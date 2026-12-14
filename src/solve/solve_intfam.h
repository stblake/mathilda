/*
 * solve_intfam.h -- the integer members of an inverse-function solution family.
 *
 * Over the Integers, Solve answers a transcendental equation by solving it over
 * the Complexes (Sin[x] == 0 -> x == 2 Pi C[1], x == Pi + 2 Pi C[1]) and then
 * intersecting every family  x == a + p C[k], C[k] in Integers  with Z.  This
 * module is that intersection; see solve_intfam.c for the decision procedure.
 */
#ifndef SOLVE_INTFAM_H
#define SOLVE_INTFAM_H

#include "expr.h"

/* Restrict the solution list `sols` (consumed) of a single-variable Solve to
 * the integers.  Rows that are families `{x -> ConditionalExpression[a + p C,
 * Element[C, Integers]]}` are replaced by their integer members: a finite list
 * of values, or integer families x0 + N C (merged into the fewest residue
 * classes).  Rows without a family parameter are kept unchanged (the caller's
 * integer filter decides them).  Returns NULL when the integer members of some
 * family cannot be decided -- the caller then leaves Solve unevaluated rather
 * than returning an unproven answer. */
Expr* solve_intfam_restrict(Expr* sols);

#endif
