
#ifndef TIMES_H
#define TIMES_H

#include "expr.h"

Expr* builtin_times(Expr* res);
Expr* make_times(Expr* a, Expr* b);
/* Nesting counters, for tc_register_unwind_counter (core.c). */
int* times_radical_fusion_probe_counter(void);
int* times_fast_off_counter(void);

#endif
