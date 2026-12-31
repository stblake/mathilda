/* Mathilda — saved settings: InitializationValue and Kernel/settings.m.
 *
 * InitializationValue[$x] = v saves v as the value $x has at the start of every
 * later session, in <$UserBaseDirectory>/Kernel/settings.m. Only the variables
 * in the table of settings.c can be saved, each with the values it accepts.
 */
#ifndef SETTINGS_H
#define SETTINGS_H

#include "expr.h"
#include <stdbool.h>

/* InitializationValue[...] = rhs, for the Set primitive: save rhs. `lhs` is the
 * whole left side. False when nothing was saved (the reason was reported). */
bool settings_assign(const Expr* lhs, const Expr* rhs);

/* InitializationValue[...] =. : Null, or $Failed (reported). */
Expr* settings_unset(const Expr* lhs);

/* Assign the values in settings.m to their variables. Called once per start,
 * by the Mathilda program only. The file is parsed and never evaluated: an
 * entry that is not a known setting with a valid value is reported and skipped. */
void settings_load(void);

void settings_init(void);

#endif /* SETTINGS_H */
