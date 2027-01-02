/* nd_gate.h -- a visible NDArray handed to a head with no buffer path. */
#ifndef MATHILDA_ND_GATE_H
#define MATHILDA_ND_GATE_H

#include <stdbool.h>
#include "expr.h"

enum {
    NDG_TOP    = 1,   /* an NDArray argument is read as its List                */
    NDG_NESTED = 2,   /* so are NDArrays inside a List argument ({a1, a2})      */
    NDG_FIRST  = 4,   /* NDG_TOP for the first argument only                    */
    NDG_UNCHANGED = 8 /* asked again with the List when the first argument comes
                       * back as it was (a replacement that matched nothing)   */
};

/* Is there a visible NDArray in the arguments `mode` covers? */
bool nd_gate_applies(const Expr* call, int mode);

/* `call` with those NDArrays as Lists: a new call, not evaluated. */
Expr* nd_gate_rewrite(const Expr* call, int mode);

/* The builtin declined `call`: the answer for the Lists, or NULL if that call
 * is declined too. */
Expr* nd_gate_retry(const Expr* call);

/* NDG_UNCHANGED: `call` gave back its first argument, `same` (consumed). The
 * answer for the List if that differs from the List, else `same`. */
Expr* nd_gate_elements(const Expr* call, Expr* same);

/* The retry's nesting depth, for tc_register_unwind_counter. */
int* nd_gate_depth_counter(void);

void nd_gate_init(void);

#endif /* MATHILDA_ND_GATE_H */
