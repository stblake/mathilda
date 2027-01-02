/* assoc_gate.h -- what a head does with an Association argument when the head
 * itself has no Association code (assoc_gate.c). */
#ifndef ASSOC_GATE_H
#define ASSOC_GATE_H
#include <stdbool.h>
#include "expr.h"

enum {
    AG_NONE = 0,
    AG_VALUES,      /* H[a, ...] is H[Values[a], ...]                            */
    AG_KEYED,       /* as AG_VALUES, an array answer re-keyed by the last keys   */
    AG_INERT,       /* the call stays as written                                 */
    AG_NEAREST,     /* the values searched, the answers given as their keys      */
    AG_MODE_MASK = 0x0f,
    AG_IN_LIST = 0x10,  /* AG_INERT: also for a List holding an Association        */
    AG_ROWS    = 0x20   /* a List of associations with equal keys: by key          */
};
/* Argument positions a mode applies to: bit i for argument i (i < 6). */
#define AG_POS(i)  (1 << (i))
#define AG_LAST    0x40             /* the last argument, if it is not the first */
#define AG_ANY     0x80

/* Apply the head's mode. Returns the answer (a new expression); or NULL, with
 * *rest true when the call is settled as it stands. `res` is borrowed. */
Expr* assoc_gate(Expr* res, int mode, int pos, bool* rest);
void  assoc_gate_init(void);
#endif
