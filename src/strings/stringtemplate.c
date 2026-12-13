/* stringtemplate.c -- StringTemplate, TemplateApply, TextString and
 * PrintableASCIIQ.
 *
 * A StringTemplate["text"] is inert; applying it fills its slots:
 *   `name`   the value at key "name" of an Association argument
 *   `n`      the n-th argument (or n-th element of a List / n-th value of an
 *            Association argument)
 *   ``       the next positional argument (sequential slots)
 * Each value is inserted as its TextString (a String goes in verbatim).  A
 * missing value inserts nothing.  `<* expr *>` template expressions are not
 * supported and are copied literally.  Application is either
 * StringTemplate[s][args...] (the evaluator's composite-head chain calls
 * stringtemplate_apply) or TemplateApply[StringTemplate[s], args]. */

#include "stringtemplate.h"
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "print.h"
#include "message.h"
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

static bool st_is_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == h;
}

/* A growable byte buffer. */
typedef struct { char* s; size_t n, cap; } StBuf;
static void sb_put(StBuf* b, const char* p, size_t len) {
    if (b->n + len + 1 > b->cap) {
        b->cap = (b->n + len + 1) * 2;
        b->s = realloc(b->s, b->cap);
    }
    memcpy(b->s + b->n, p, len);
    b->n += len;
    b->s[b->n] = '\0';
}

/* TextString of e as a heap string: a String verbatim, anything else its
 * printed (OutputForm) text. */
static char* st_text(Expr* e) {
    if (e->type == EXPR_STRING) {
        size_t len = strlen(e->data.string);
        char* r = malloc(len + 1);
        memcpy(r, e->data.string, len + 1);
        return r;
    }
    return expr_to_string(e);
}

/* The value for a named slot: key "name" (or the symbol name) of an
 * Association argument. */
static Expr* st_named(Expr** args, size_t nargs, const char* name) {
    if (nargs < 1 || !st_is_head(args[0], SYM_Association)) return NULL;
    Expr* a = args[0];
    for (size_t i = 0; i < a->data.function.arg_count; i++) {
        Expr* r = a->data.function.args[i];
        if (!(st_is_head(r, SYM_Rule) || st_is_head(r, SYM_RuleDelayed)) ||
            r->data.function.arg_count != 2) continue;
        Expr* k = r->data.function.args[0];
        if ((k->type == EXPR_STRING && strcmp(k->data.string, name) == 0) ||
            (k->type == EXPR_SYMBOL && strcmp(k->data.symbol.name, name) == 0))
            return r->data.function.args[1];
    }
    return NULL;
}

/* The value for positional slot n (1-based). */
static Expr* st_positional(Expr** args, size_t nargs, size_t n) {
    if (nargs == 1 && (st_is_head(args[0], SYM_List) || st_is_head(args[0], SYM_Association))) {
        Expr* a = args[0];
        if (n < 1 || n > a->data.function.arg_count) return NULL;
        Expr* v = a->data.function.args[n - 1];
        if (st_is_head(a, SYM_Association) && v->type == EXPR_FUNCTION &&
            v->data.function.arg_count == 2) return v->data.function.args[1];
        return v;
    }
    if (n < 1 || n > nargs) return NULL;
    return args[n - 1];
}

/* Fill template text `t` from args; returns a String expression. */
static Expr* st_fill(const char* t, Expr** args, size_t nargs) {
    StBuf b = { NULL, 0, 0 };
    sb_put(&b, "", 0);
    size_t seq = 0;
    for (const char* p = t; *p; ) {
        if (*p != '`') { sb_put(&b, p, 1); p++; continue; }
        const char* q = strchr(p + 1, '`');
        if (!q) { sb_put(&b, p, strlen(p)); break; }      /* unmatched: literal */
        size_t len = (size_t)(q - p - 1);
        char* name = malloc(len + 1);
        memcpy(name, p + 1, len);
        name[len] = '\0';
        Expr* v = NULL;
        bool digits = len > 0;
        for (size_t i = 0; i < len; i++) if (!isdigit((unsigned char)name[i])) digits = false;
        if (len == 0) v = st_positional(args, nargs, ++seq);
        else if (digits) v = st_positional(args, nargs, (size_t)strtoul(name, NULL, 10));
        else v = st_named(args, nargs, name);
        if (v) {
            char* s = st_text(v);
            sb_put(&b, s, strlen(s));
            free(s);
        }
        free(name);
        p = q + 1;
    }
    Expr* r = expr_new_string(b.s);
    free(b.s);
    return r;
}

/* StringTemplate[s][args...]: called by the evaluator for a composite head
 * StringTemplate[s].  NULL leaves the application unevaluated. */
Expr* stringtemplate_apply(const Expr* head, Expr** args, size_t nargs) {
    if (head->data.function.arg_count < 1 || head->data.function.args[0]->type != EXPR_STRING)
        return NULL;
    return st_fill(head->data.function.args[0]->data.string, args, nargs);
}

/* StringTemplate["text"] stays inert (it is applied, not evaluated). */
Expr* builtin_stringtemplate(Expr* res) { (void)res; return NULL; }

/* TemplateApply[StringTemplate[s], args] (or a plain string template s):
 * args is an Association, a List of positional values, or a single value. */
Expr* builtin_templateapply(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* t = res->data.function.args[0];
    const char* text = NULL;
    if (t->type == EXPR_STRING) text = t->data.string;
    else if (st_is_head(t, SYM_StringTemplate) && t->data.function.arg_count >= 1 &&
             t->data.function.args[0]->type == EXPR_STRING)
        text = t->data.function.args[0]->data.string;
    if (!text) return NULL;
    Expr** args = argc == 2 ? &res->data.function.args[1] : NULL;
    return st_fill(text, args, argc == 2 ? 1 : 0);
}

/* TextString[expr]: the plain-text form of expr as a String -- a String is
 * itself, anything else its printed form (TextString[1/2] is "1/2"). */
Expr* builtin_textstring(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    char* s = st_text(res->data.function.args[0]);
    Expr* r = expr_new_string(s);
    free(s);
    return r;
}

/* PrintableASCIIQ[s]: True if every character of the string s is a printable
 * ASCII character (codes 32 through 126); False otherwise and for a
 * non-string. */
Expr* builtin_printableasciiq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1)
        return expr_new_symbol(SYM_False);
    Expr* s = res->data.function.args[0];
    if (s->type != EXPR_STRING) return expr_new_symbol(SYM_False);
    for (const unsigned char* p = (const unsigned char*)s->data.string; *p; p++)
        if (*p < 32 || *p > 126) return expr_new_symbol(SYM_False);
    return expr_new_symbol(SYM_True);
}

void stringtemplate_init(void) {
    symtab_add_builtin("StringTemplate", builtin_stringtemplate);
    symtab_add_builtin("TemplateApply", builtin_templateapply);
    symtab_add_builtin("TextString", builtin_textstring);
    symtab_add_builtin("PrintableASCIIQ", builtin_printableasciiq);
    symtab_get_def("StringTemplate")->attributes |= ATTR_PROTECTED;
    symtab_get_def("TemplateApply")->attributes |= ATTR_PROTECTED;
    symtab_get_def("TextString")->attributes |= ATTR_PROTECTED;
    symtab_get_def("PrintableASCIIQ")->attributes |= ATTR_LISTABLE | ATTR_PROTECTED;
    /* BaseForm[expr, b] is an inert wrapper rendered by the printer
     * (src/print.c, baseform_render). */
    symtab_get_def("BaseForm")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("BaseForm",
        "BaseForm[expr, b]\n\tprints expr with every integer and machine real in base b (2 to 36),\n"
        "\twritten b^^digits so that it reads back: BaseForm[10, 2] prints 2^^1010.");
    symtab_set_docstring("StringTemplate",
        "StringTemplate[\"text\"]\n\tis a template whose slots are filled when it is applied:\n"
        "\tStringTemplate[s][args...] or TemplateApply[StringTemplate[s], args].\n"
        "\t`name` is the value at key \"name\" of an Association argument, `n` the n-th\n"
        "\targument, `` the next argument. Values are inserted as TextString. Template\n"
        "\texpressions <* ... *> are not supported.");
    symtab_set_docstring("TemplateApply",
        "TemplateApply[template, args]\n\tfills the slots of a StringTemplate (or a template string) from args:\n"
        "\tan Association, a List of positional values, or a single value.");
    symtab_set_docstring("TextString",
        "TextString[expr]\n\tgives the plain-text form of expr as a string; a String is returned as is.");
    symtab_set_docstring("PrintableASCIIQ",
        "PrintableASCIIQ[s]\n\tgives True if every character of the string s is a printable ASCII\n"
        "\tcharacter (codes 32 to 126), and False otherwise. Listable.");
}
