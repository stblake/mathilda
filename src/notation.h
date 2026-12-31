#ifndef MATHILDA_NOTATION_H
#define MATHILDA_NOTATION_H
#include "expr.h"

typedef enum { NOTATION_ANGLE, NOTATION_PAREN, NOTATION_PREFIX, NOTATION_INFIX,
               NOTATION_GRID, NOTATION_NEIGHBOUR, NOTATION_SUPERSCRIPT, NOTATION_COORDINATE } NotationKind;
typedef struct NotationRule {
    NotationKind kind;
    const char* token;
    const char* head;
    const char* operator_head;
    int precedence;
    bool read, write;
    Expr* variables;
    Expr* visual; /* borrowed from declaration */
    Expr* declaration;
    struct NotationRule* next;
} NotationRule;

extern NotationRule* notation_rules;
/* Reading switch (see notation.c): only user-facing readers turn it on,
 * around the parse alone. Returns the previous state for restoring. */
int notation_set_reading(int on);
int notation_is_reading(void);
/* The declarations the parser may honour now: notation_rules while a
 * user-facing reader is parsing, else NULL. Readers use this, never
 * notation_rules directly; printing uses notation_rules / notation_writer. */
const NotationRule* notation_read_rules(void);
Expr* notation_ranges(Expr* call, const char* head, bool display);
bool notation_grid_output(void);
const char* notation_binary(const char* token);
const char* notation_script(const Expr* exponent);
void notation_init(void);
void notation_clear(void);
NotationRule* notation_save(void);
void notation_restore(NotationRule* saved);
const NotationRule* notation_reader(const char* token);
const NotationRule* notation_writer(const Expr* e);
const char* notation_operator(const char* token, int* precedence);
const char* notation_infix(const char* operator_head);
Expr* notation_coordinate(const NotationRule* rule);
Expr* notation_prefix(const NotationRule* rule, Expr* arg);
#endif
