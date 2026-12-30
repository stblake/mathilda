/*
 * solve.h
 *
 * `Solve` -- the public equation-solving builtin.  Acts as a router
 * that parses options, normalises arguments, and dispatches to a
 * specialist (currently Solve`SolvePolynomialEquality in solvepoly.c).
 *
 * Architecture: docs/notes/plans/SOLVE_PLAN.md.
 */

#ifndef SOLVE_H
#define SOLVE_H

#include "expr.h"

Expr* builtin_solve(Expr* res);

/* Register Solve, the option-name docstrings, and the polynomial-
 * equality specialist.  Idempotent. */
void solve_init(void);
void roots_init(void);   /* Roots[] (src/solve/roots.c), registered by solve_init */

/* Solve#6: true when this Solve call may report Solve::ifun (once per
 * top-level Solve); marks it reported. */
bool solve_ifun_claim(void);

/* A principal branch was taken: the answer of the running Solve may be
 * incomplete (Solve::ifun is due, printed or suppressed).  The count of such
 * events since startup; a caller compares it before and after a Solve. */
void solve_ifun_note_incomplete(void);
unsigned long solve_ifun_incomplete_count(void);

/* True while a Solve call is being evaluated (any depth): the scope of the
 * generated-parameter registry (solveinv_params_*). */
bool solve_in_progress(void);

#endif /* SOLVE_H */
