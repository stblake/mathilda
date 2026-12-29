#ifndef MATHILDA_BOXES_H
#define MATHILDA_BOXES_H

#include "expr.h"

#define FORMAT_DEPTH_LIMIT 256

const char* box_unary_head(const char* token, bool prefix);
bool box_named_flat(const char* head);
bool box_has_infix(const char* head);
bool box_extend_row(Expr** left, const char* head, Expr* right);
const char* box_template_head(const char* tag, size_t n, bool* sequence);
const char* box_accent_head(const char* box, const char* mark);
const char* box_traditional_head(const char* spelling);
const char* box_operator(const char* token, int* prec, bool* right);
Expr* box_grid_expression(Expr* grid, Expr* data, bool column);
const char* lb_box_symbol(Expr* box);
bool lb_is_box(const Expr* box);
Expr* lb_read_boxes(Expr* box, const char* form, bool strip_style);
Expr* builtin_toboxes(Expr* call);
Expr* builtin_makeexpression(Expr* call);
/* Shared with the ordinary printer, including its precedence and sign rules. */
char* print_box_atom(Expr* e);
int print_expr_precedence(Expr* e);
Expr* print_negate_integer(Expr* e);
bool print_extract_negative(Expr* e, Expr** positive);
Expr* print_box_rule(Expr* call);
Expr* boxes_make(Expr* call);
#endif
