#ifndef PRINT_H
#define PRINT_H

#include <stdio.h>
#include "expr.h"

/* Print-subsystem output sink.  Printing code (print.c and numberform.c) writes
 * to mth_out() rather than to stdout directly, so the string-capture helpers
 * (expr_to_string & friends) can divert all printed output into an in-memory
 * stream.  They used to do that by reassigning `stdout`, but on musl libc
 * `stdout` is a `FILE *const` and cannot be assigned — it builds on glibc and
 * macOS yet breaks the aarch64-musl package build.  Routing through a sink the
 * subsystem owns is portable.  mth_out() returns the real stdout when no
 * capture is active.  mth_out_push() installs `f` and returns the previous
 * sink; mth_out_pop() restores it. */
FILE* mth_out(void);
FILE* mth_out_push(FILE* f);
void  mth_out_pop(FILE* prev);

/* The printer's dynamic state -- the output sink, the open string captures and
 * the formatting flags the capture helpers set and restore around a render --
 * recorded by mth_print_mark and put back by mth_print_unwind.  For a
 * non-local exit (TimeConstrained's timeout siglongjmp, a FLINT exception)
 * that skips the restore code of an expr_to_string in flight; see
 * mth_print_unwind in print.c.  The fields are private to print.c. */
struct NumberFormCtx;
typedef struct {
    FILE* sink;
    int   ncap;
    int   inputform_depth;
    int   format_depth;
    const struct NumberFormCtx* numberform_ctx;
    bool  output_form;
    bool  apply_formats;
    int   fullform_depth;
    int   held_pattern_depth;
} MthPrintMark;
void mth_print_mark(MthPrintMark* m);
void mth_print_unwind(const MthPrintMark* m);

void expr_print(Expr* e);
void expr_print_fullform(Expr* e);
char* expr_to_string(Expr* e);
/* expr_to_string with Format display rules applied (a front end's Out[]). */
char* expr_to_string_display(Expr* e);
char* expr_to_string_fullform(Expr* e);
/* expr_to_string_fullform with the user-facing spellings (DirectedInfinity):
 * ToString[e, FullForm]. */
char* expr_to_string_fullform_display(Expr* e);
char* expr_to_string_inputform_display(Expr* e);
char* expr_to_string_outputform(Expr* e);   /* strings unquoted, as Print */
/* A number atom (integer, real, bigint, MPFR) spelled as TeXForm prints it:
 * the display digits, an exponent as \times 10^{e}. malloc'd; NULL on
 * allocation failure. The notebook's typeset forms (print_latex.c) use it for
 * an arbitrary-precision real, whose digit count follows its precision. */
char* expr_number_to_tex(Expr* e);
/* What Definition[name] displays, as a malloc'd string; omit_own_values
 * leaves out the OwnValues (UP_VALUES builds only). */
char* definition_to_string(const char* name, bool omit_own_values);

/* Builds the pretty Plus/Times/Power/O equivalent of a 6-argument
 * SeriesData[...] node, or NULL if it is not in a renderable shape. Shared by
 * the plain and LaTeX printers. Caller owns and must free the result. */
Expr* series_data_to_display_expr(Expr* e);

/* Format[f[...], form] := rhs rewrite of e for the named form, evaluated; NULL
 * when no rule for that form applies.  Caller frees. */
Expr* print_form_format_rewrite(Expr* e, const char* form);

Expr* builtin_print(Expr* res);
Expr* builtin_echo(Expr* res);
void echo_print_line(Expr* label, Expr* value);
Expr* builtin_fullform(Expr* res);
Expr* builtin_inputform(Expr* res);
Expr* builtin_texform(Expr* res);
/* MakeBoxes[e, form] from a user's box rule in e's FormatValues. */
Expr* builtin_makeboxes(Expr* res);
Expr* builtin_display_form(Expr* res);


#endif // PRINT_H
