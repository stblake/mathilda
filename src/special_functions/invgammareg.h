/* Mathilda -- InverseGammaRegularized[a, s]. See invgammareg.c. */
#ifndef MATHILDA_INVGAMMAREG_H
#define MATHILDA_INVGAMMAREG_H

#include "expr.h"

Expr* builtin_inversegammaregularized(Expr* res);   /* InverseGammaRegularized[a, s] */
void  invgammareg_init(void);

#endif
