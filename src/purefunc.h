#ifndef PUREFUNC_H
#define PUREFUNC_H

#include "expr.h"
#include <stdint.h>

// Returns attributes for a pure function
uint32_t pure_function_attributes(Expr* func);

// Applies a pure function to arguments
Expr* apply_pure_function(Expr* func, Expr** args, size_t arg_count);
/* The body Function[...][args] reduces to, substituted and not evaluated
 * (owned by the caller), or NULL for a form not taken apart. */
Expr* pure_function_beta(Expr* head, Expr** args, size_t arg_count);

void purefunc_init(void);

Expr* builtin_slot(Expr* res);
Expr* builtin_slotsequence(Expr* res);

#endif // PUREFUNC_H
