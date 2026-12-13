/* logic.h -- Nand / Nor / Xnor, BooleanTable, TautologyQ, SatisfiableQ and
 * BooleanMinimize (src/logic.c). */
#ifndef LOGIC_H
#define LOGIC_H

#include "expr.h"

Expr* builtin_nand(Expr* res);
Expr* builtin_nor(Expr* res);
Expr* builtin_xnor(Expr* res);
Expr* builtin_tautologyq(Expr* res);
Expr* builtin_satisfiableq(Expr* res);
Expr* builtin_booleantable(Expr* res);
Expr* builtin_booleanminimize(Expr* res);

/* Registration, attributes and docstrings; called from core_init(). */
void logic_init(void);

#endif /* LOGIC_H */
