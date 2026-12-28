/*
 * solve_surd.h
 *
 * Solve and Reduce over statements that mention the real n-th root
 * Surd[g, n] of a variable-dependent g.
 *
 * Surd[g, n] is the REAL n-th root: for odd n the unique real u with
 * u^n == g (so Surd[-8, 3] == -2), for even n the non-negative one, defined
 * for g >= 0 only.  It is not the principal power g^(1/n), which for g < 0
 * and odd n is complex ((-8)^(1/3) == 1 + Sqrt[3] I).  The two readings give
 * different solution sets -- x^(1/3) == -1 has no solution in any domain,
 * Surd[x, 3] == -1 has x == -1 -- so a Surd cannot be rewritten to a power.
 *
 * Each distinct Surd[g_i, n_i] is replaced by a fresh unknown u_i (1/u_i for
 * n_i < 0) together with the polynomial constraint u_i^|n_i| == g_i, and the
 * enlarged system is solved for the variables and the u_i.  A solution of it
 * is one of the original statement exactly when every u_i is the real root,
 * i.e. u_i is real, u_i >= 0 for even n_i, and u_i != 0 for n_i < 0 -- and,
 * as in the reference, the variables a Surd argument mentions are real.  The
 * u_i are then projected out.  Reduce takes the same constraints under an
 * Exists over the Reals.
 */

#ifndef SOLVE_SURD_H
#define SOLVE_SURD_H

#include <stddef.h>

#include "expr.h"

/* Solve[stmt, vars, dom, opts...] where stmt mentions a Surd of a
 * variable-dependent argument.  `res` is the whole Solve call (borrowed);
 * `pos_end` is the index of its first option argument; `vars` the symbol (or
 * List of symbols) unknowns and `dom` the domain (NULL for none), both
 * borrowed.  Returns the owned solution List, or NULL when the statement has
 * no such Surd or the answer cannot be decided (the caller carries on). */
Expr* solve_surd(const Expr* res, size_t pos_end, const Expr* vars, const Expr* dom);

/* Reduce[stmt, vars (, dom), opts...] likewise: an owned rewritten Reduce
 * call, re-evaluated by the evaluator, whose statement is
 * Exists[{u_1, ...}, stmt' && constraints] over the Reals; NULL when not
 * applicable.  Over the Complexes (or no domain) it applies only when every
 * variable and parameter of the statement occurs inside a Surd argument, so
 * that the reference's reading makes all of them real. */
Expr* reduce_surd(const Expr* res);

#endif /* SOLVE_SURD_H */
