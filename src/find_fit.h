/* find_fit.h — FindFit: least-squares (and general-norm) fitting of a model
 * that may depend nonlinearly on its parameters.  See find_fit.c. */
#ifndef MATHILDA_FIND_FIT_H
#define MATHILDA_FIND_FIT_H

#include "expr.h"

Expr* builtin_findfit(Expr* res);
void  find_fit_init(void);

#endif /* MATHILDA_FIND_FIT_H */
