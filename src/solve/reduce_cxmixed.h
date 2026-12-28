/*
 * reduce_cxmixed.h
 *
 * Reduce over the default domain (or Complexes) of a statement in which a
 * complex variable is constrained through quantities that are not holomorphic
 * in it: Re, Im, Abs, Arg, Conjugate, or a non-algebraic term of an ordering
 * inequality (which asserts that term real).  Such a variable is NOT real --
 * Reduce[x^2 == -1 && Im[x] > 0, x] is x == I, not False -- and the
 * real-variable engines must never see it.  See reduce_cxmixed.c for the
 * three strategies (equations first, realification, a single real quantity).
 */
#ifndef REDUCE_CXMIXED_H
#define REDUCE_CXMIXED_H

#include "expr.h"
#include <stdbool.h>

/* Reduce `stmt` (borrowed) in `vars` (a symbol or a List of symbols, borrowed)
 * when it belongs to the class above.  `dom_complexes` is set for an explicit
 * Complexes domain.  Sets *handled when the statement is of the class; the
 * result is then the answer, or NULL to leave Reduce unevaluated (never the
 * real reading of a complex variable).  *handled false: not this class. */
Expr* reduce_cx_mixed(const Expr* stmt, const Expr* vars, bool dom_complexes, bool* handled);

#endif
