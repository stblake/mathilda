/* linkedlist_gate.h -- heads that took a LinkedList argument for an atom. */
#ifndef MATHILDA_LINKEDLIST_GATE_H
#define MATHILDA_LINKEDLIST_GATE_H

#include <stdbool.h>
#include "expr.h"

enum { LLG_MAP = 1 };                     /* argument 1: thread, as over a List */
#define LLG_REST(i) (1 << ((i) + 1))      /* argument i (0-based, < 7): no form */

/* The answer of a call the table covers; or NULL, with *rest true when the
 * call stays as written. `call` is borrowed. */
Expr* ll_gate(const Expr* call, int mode, bool* rest);

void ll_gate_init(void);

#endif /* MATHILDA_LINKEDLIST_GATE_H */
