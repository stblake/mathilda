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
