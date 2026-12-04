/* eval_fused.h -- Mod of an integer polynomial expression in one pass.
 * See eval_fused.c. */
#ifndef EVAL_FUSED_H
#define EVAL_FUSED_H

#include "expr.h"

/* e = Mod[x, m] before its arguments are evaluated.  The integer value when x
 * is a tree of Plus / Times / Power (non-negative integer exponent) over
 * integer leaves and integer-valued symbols and m is a nonzero integer leaf;
 * NULL (nothing done) otherwise.  e is borrowed. */
Expr* eval_fused_mod(const Expr* e);

#endif /* EVAL_FUSED_H */
