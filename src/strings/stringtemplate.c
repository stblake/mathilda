/* stringtemplate.c -- StringTemplate, TemplateObject, TemplateApply,
 * TextString and PrintableASCIIQ.
 *
 * StringTemplate["text", opts] evaluates to a TemplateObject, the parsed form
 * of the template:
 *
 *   TemplateObject[{part, ...}, CombinerFunction -> StringJoin,
 *                  InsertionFunction -> TextString, MetaInformation -> <||>]
 *
 * whose parts are literal strings, TemplateSlot[n] / TemplateSlot["name"]
 * (from `n`, ``, `name`) and TemplateExpression[expr] (from <* expr *>, with
 * every #, #n and #name of expr outside a pure function rewritten to the
 * matching TemplateSlot; TemplateExpression is HoldAll so expr stays
 * unevaluated until the template is applied).
 *
 * Applying it, TemplateObject[...][args...] (the evaluator's composite-head
 * chain calls stringtemplate_apply) or TemplateApply[t, args]:
 *   TemplateSlot[n]       the n-th argument (an Association argument is one
 *                         argument: `1` of <|...|> is the whole association)
 *   TemplateSlot["name"]  the value at the string key "name" of the first
 *                         argument, an Association
 *   TemplateExpression[e] e with its slots replaced by those values, evaluated
 * Each value goes through the InsertionFunction (TextString by default; a
 * String is inserted verbatim) and the list of parts through the
 * CombinerFunction (StringJoin by default).  A slot with no value inserts "".
 * A TemplateObject without options returns the list of filled parts.
 * TemplateApply[t, {a, b, ...}] spreads the list over the positional slots;
 * a template string is first made a StringTemplate.  An unmatched ` or <*
 * is literal text. */

#include "stringtemplate.h"
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "sym_intern.h"
#include "print.h"
#include "parse.h"
#include "assoc.h"
#include "linkedlist.h"
#include "message.h"
#include <stdlib.h>
#include <string.h>
#include <ctype.h>

static const char* S_TemplateSlot;
static const char* S_TemplateExpression;
static const char* S_CombinerFunction;
static const char* S_InsertionFunction;
static const char* S_MetaInformation;
static const char* S_TextString;

static bool st_is_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == h;
}

static Expr* st_fn1(const char* h, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(expr_new_symbol(h), args, 1);
}
static Expr* st_fn2(const char* h, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(expr_new_symbol(h), args, 2);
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

/* A growing C string. */
typedef struct { char* s; size_t n, cap; } TsBuf;
static void ts_add(TsBuf* b, const char* t) {
    size_t k = strlen(t);
    if (b->n + k + 1 > b->cap) {
        b->cap = 2 * (b->n + k + 1);
        b->s = realloc(b->s, b->cap);
    }
    memcpy(b->s + b->n, t, k + 1);
    b->n += k;
}

/* A container, whose text is not what the printer writes for it. */
static bool ts_special(const Expr* e) {
    return e->type == EXPR_LINKEDLIST || is_association(e) || st_is_head(e, SYM_List);
}

/* The text of a List, LinkedList or Association: strings without quotes, a
 * LinkedList as the List of its elements. */
static void ts_write(TsBuf* b, const Expr* e) {
    if (e->type == EXPR_LINKEDLIST) {
        LLReader r;
        ll_rd_open(e, &r);
        ts_add(b, "{");
        for (size_t i = 0; i < r.n; i++) {
            if (i) ts_add(b, ", ");
            ts_write(b, ll_rd_at(&r, i));
        }
        ll_rd_close(&r);
        ts_add(b, "}");
    } else if (is_association(e)) {
        ts_add(b, "<|");
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            const Expr* rule = e->data.function.args[i];
            if (i) ts_add(b, ", ");
            ts_write(b, rule->data.function.args[0]);
            ts_add(b, st_is_head(rule, SYM_RuleDelayed) ? " :> " : " -> ");
            ts_write(b, rule->data.function.args[1]);
        }
        ts_add(b, "|>");
    } else if (st_is_head(e, SYM_List)) {
        ts_add(b, "{");
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (i) ts_add(b, ", ");
            ts_write(b, e->data.function.args[i]);
        }
        ts_add(b, "}");
    } else {
        char* t = st_text((Expr*)e);
        ts_add(b, t);
        free(t);
    }
}

/* ---- parsing a template string ------------------------------------------- */

/* A list of parts under construction. */
typedef struct { Expr** v; size_t n, cap; } StParts;
static void sp_push(StParts* p, Expr* e) {
    if (p->n == p->cap) {
        p->cap = p->cap ? 2 * p->cap : 8;
        p->v = realloc(p->v, sizeof(Expr*) * p->cap);
    }
    p->v[p->n++] = e;
}

/* Flush the pending literal text in b (if any) as a String part. */
static void sp_flush(StParts* p, StBuf* b) {
    if (b->n == 0) return;
    sp_push(p, expr_new_string_n(b->s, b->n));
    b->n = 0;
    b->s[0] = '\0';
}

/* Copy of e with each Slot[k] (outside a nested Function) replaced by
 * TemplateSlot[k]: # / #n / #name inside <* *> refer to the template's
 * arguments. */
static Expr* st_slots_to_template(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (st_is_head(e, SYM_Function)) return expr_copy((Expr*)e);
    if (st_is_head(e, SYM_Slot) && e->data.function.arg_count <= 1) {
        Expr* k = e->data.function.arg_count == 1 ? expr_copy(e->data.function.args[0])
                                                  : expr_new_integer(1);
        return st_fn1(S_TemplateSlot, k);
    }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = st_slots_to_template(e->data.function.args[i]);
    Expr* r = expr_new_function(st_slots_to_template(e->data.function.head), a, n);
    free(a);
    return r;
}

/* The parts list of template text t. */
static Expr* st_parse(const char* t) {
    StParts parts = { NULL, 0, 0 };
    StBuf b = { NULL, 0, 0 };
    sb_put(&b, "", 0);
    int64_t seq = 0;
    for (const char* p = t; *p; ) {
        if (*p == '`') {
            const char* q = strchr(p + 1, '`');
            if (!q) { sb_put(&b, p, strlen(p)); break; }    /* unmatched: literal */
            size_t len = (size_t)(q - p - 1);
            bool digits = len > 0;
            for (size_t i = 0; i < len; i++) if (!isdigit((unsigned char)p[1 + i])) digits = false;
            Expr* key;
            if (len == 0) key = expr_new_integer(++seq);
            else if (digits && len < 18) key = expr_new_integer(strtoll(p + 1, NULL, 10));
            else key = expr_new_string_n(p + 1, len);
            sp_flush(&parts, &b);
            sp_push(&parts, st_fn1(S_TemplateSlot, key));
            p = q + 1;
            continue;
        }
        if (p[0] == '<' && p[1] == '*') {
            const char* q = strstr(p + 2, "*>");
            Expr* ex = NULL;
            if (q) {
                size_t len = (size_t)(q - p - 2);
                char* src = malloc(len + 1);
                memcpy(src, p + 2, len);
                src[len] = '\0';
                ex = parse_expression(src);
                free(src);
            }
            if (!ex) { sb_put(&b, p, 2); p += 2; continue; }   /* literal "<*" */
            Expr* conv = st_slots_to_template(ex);
            expr_free(ex);
            sp_flush(&parts, &b);
            sp_push(&parts, st_fn1(S_TemplateExpression, conv));
            p = q + 2;
            continue;
        }
        sb_put(&b, p, 1);
        p++;
    }
    sp_flush(&parts, &b);
    free(b.s);
    Expr* r = expr_new_function(expr_new_symbol(SYM_List), parts.v, parts.n);
    free(parts.v);
    return r;
}

/* The option rule `name -> v` in opts[0..n), or NULL. */
static Expr* st_option(Expr** opts, size_t n, const char* name) {
    for (size_t i = 0; i < n; i++) {
        Expr* r = opts[i];
        if ((st_is_head(r, SYM_Rule) || st_is_head(r, SYM_RuleDelayed)) &&
            r->data.function.arg_count == 2 && r->data.function.args[0]->type == EXPR_SYMBOL &&
            r->data.function.args[0]->data.symbol.name == name)
            return r->data.function.args[1];
    }
    return NULL;
}

/* StringTemplate["text", opts] -> TemplateObject[parts, CombinerFunction -> ..,
 * InsertionFunction -> .., MetaInformation -> ..]; text and opts borrowed. */
static Expr* st_make(const char* text, Expr** opts, size_t nopts) {
    Expr* parts = st_parse(text);
    Expr* cf = st_option(opts, nopts, S_CombinerFunction);
    Expr* inf = st_option(opts, nopts, S_InsertionFunction);
    Expr* mi = st_option(opts, nopts, S_MetaInformation);
    Expr* a[4];
    a[0] = parts;
    a[1] = st_fn2(SYM_Rule, expr_new_symbol(S_CombinerFunction),
                  cf ? expr_copy(cf) : expr_new_symbol(SYM_StringJoin));
    a[2] = st_fn2(SYM_Rule, expr_new_symbol(S_InsertionFunction),
                  inf ? expr_copy(inf) : expr_new_symbol(S_TextString));
    a[3] = st_fn2(SYM_Rule, expr_new_symbol(S_MetaInformation),
                  mi ? expr_copy(mi) : assoc_from_rules(NULL, 0));
    return expr_new_function(expr_new_symbol(SYM_TemplateObject), a, 4);
}

/* ---- applying a template --------------------------------------------------- */

/* The value of slot key k (borrowed), or NULL when absent. */
static Expr* st_slot_value(const Expr* k, Expr** args, size_t nargs) {
    if (k->type == EXPR_INTEGER) {
        int64_t n = k->data.integer;
        return (n >= 1 && (uint64_t)n <= (uint64_t)nargs) ? args[n - 1] : NULL;
    }
    if (k->type == EXPR_STRING) {
        if (nargs < 1 || !is_association(args[0])) return NULL;
        return assoc_lookup_value(args[0], k);
    }
    return NULL;
}

/* Copy of e with every TemplateSlot[k] replaced by its value (an absent value
 * by Missing["TemplateSlotAbsent", k]). */
static Expr* st_subst(const Expr* e, Expr** args, size_t nargs) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (st_is_head(e, S_TemplateSlot) && e->data.function.arg_count == 1) {
        Expr* v = st_slot_value(e->data.function.args[0], args, nargs);
        if (v) return expr_copy(v);
        return st_fn2(SYM_Missing, expr_new_string("TemplateSlotAbsent"),
                      expr_copy(e->data.function.args[0]));
    }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = st_subst(e->data.function.args[i], args, nargs);
    Expr* r = expr_new_function(st_subst(e->data.function.head, args, nargs), a, n);
    free(a);
    return r;
}

/* The inserted form of value v (owned) under insertion function f (borrowed,
 * NULL = none). */
static Expr* st_insert(Expr* v, const Expr* f) {
    if (!f) return v;
    if (f->type == EXPR_SYMBOL && f->data.symbol.name == S_TextString) {
        if (v->type == EXPR_STRING) return v;
        char* s = st_text(v);
        expr_free(v);
        return expr_new_string_adopt(s);
    }
    Expr* a[1] = { v };
    Expr* call = expr_new_function(expr_copy((Expr*)f), a, 1);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* Fill TemplateObject t (borrowed) from args. */
static Expr* st_fill(const Expr* t, Expr** args, size_t nargs) {
    if (t->data.function.arg_count < 1 || !st_is_head(t->data.function.args[0], SYM_List))
        return NULL;
    const Expr* parts = t->data.function.args[0];
    Expr** opts = t->data.function.args + 1;
    size_t nopts = t->data.function.arg_count - 1;
    Expr* comb = st_option(opts, nopts, S_CombinerFunction);
    Expr* ins = st_option(opts, nopts, S_InsertionFunction);
    size_t n = parts->data.function.arg_count;
    Expr** out = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* p = parts->data.function.args[i];
        if (st_is_head(p, S_TemplateSlot) && p->data.function.arg_count == 1) {
            Expr* v = st_slot_value(p->data.function.args[0], args, nargs);
            out[i] = v ? st_insert(expr_copy(v), ins) : expr_new_string("");
        } else if (st_is_head(p, S_TemplateExpression) && p->data.function.arg_count == 1) {
            Expr* e = st_subst(p->data.function.args[0], args, nargs);
            Expr* v = evaluate(e);
            expr_free(e);
            if (st_is_head(v, SYM_Missing)) {      /* an absent value inserts "" */
                expr_free(v);
                out[i] = expr_new_string("");
            } else {
                out[i] = st_insert(v, ins);
            }
        } else {
            out[i] = expr_copy(p);
        }
    }
    bool all_str = true;
    for (size_t i = 0; i < n; i++) if (out[i]->type != EXPR_STRING) all_str = false;
    if (comb && comb->type == EXPR_SYMBOL && comb->data.symbol.name == SYM_StringJoin && all_str) {
        StBuf b = { NULL, 0, 0 };
        sb_put(&b, "", 0);
        for (size_t i = 0; i < n; i++) sb_put(&b, out[i]->data.string, strlen(out[i]->data.string));
        for (size_t i = 0; i < n; i++) expr_free(out[i]);
        free(out);
        return expr_new_string_adopt(b.s);
    }
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), out, n);
    free(out);
    if (!comb) return list;
    Expr* call = st_fn1(SYM_StringJoin, list);       /* head replaced below */
    expr_free(call->data.function.head);
    call->data.function.head = expr_copy(comb);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* TemplateObject[parts, opts][args...]: called by the evaluator for a
 * composite head TemplateObject[...].  NULL leaves the application
 * unevaluated. */
Expr* stringtemplate_apply(const Expr* head, Expr** args, size_t nargs) {
    return st_fill(head, args, nargs);
}

/* StringTemplate["text", opts...] -> TemplateObject[...]; anything else stays. */
Expr* builtin_stringtemplate(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    Expr* s = res->data.function.args[0];
    if (s->type != EXPR_STRING) return NULL;
    return st_make(s->data.string, res->data.function.args + 1, res->data.function.arg_count - 1);
}

/* TemplateApply[t] / TemplateApply[t, args]: t a TemplateObject (or a template
 * string, made a StringTemplate first); args a List of positional values,
 * or a single value (an Association included). */
Expr* builtin_templateapply(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1) return NULL;
    Expr* t = res->data.function.args[0];
    Expr* owned = NULL;
    if (t->type == EXPR_STRING) t = owned = st_make(t->data.string, NULL, 0);
    else if (!st_is_head(t, SYM_TemplateObject)) return NULL;
    Expr** args = NULL;
    size_t nargs = 0;
    if (argc >= 2) {
        Expr* a = res->data.function.args[1];
        /* Options after the arguments are accepted and ignored, as the
         * reference does. */
        if (st_is_head(a, SYM_List)) { args = a->data.function.args; nargs = a->data.function.arg_count; }
        else { args = &res->data.function.args[1]; nargs = 1; }
    }
    Expr* r = st_fill(t, args, nargs);
    expr_free(owned);
    return r;
}

/* TextString[expr]: the plain-text form of expr as a String -- a String is
 * itself, anything else its printed form (TextString[1/2] is "1/2"). */
Expr* builtin_textstring(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* e = res->data.function.args[0];
    if (ts_special(e)) {
        TsBuf b = { NULL, 0, 0 };
        ts_write(&b, e);
        return expr_new_string_adopt(b.s);
    }
    return expr_new_string_adopt(st_text(e));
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
    S_TemplateSlot = intern_symbol("TemplateSlot");
    S_TemplateExpression = intern_symbol("TemplateExpression");
    S_CombinerFunction = intern_symbol("CombinerFunction");
    S_InsertionFunction = intern_symbol("InsertionFunction");
    S_MetaInformation = intern_symbol("MetaInformation");
    S_TextString = intern_symbol("TextString");
    symtab_add_builtin("StringTemplate", builtin_stringtemplate);
    symtab_add_builtin("TemplateApply", builtin_templateapply);
    symtab_add_builtin("TextString", builtin_textstring);
    symtab_add_builtin("PrintableASCIIQ", builtin_printableasciiq);
    symtab_get_def("StringTemplate")->attributes |= ATTR_PROTECTED;
    symtab_get_def("TemplateApply")->attributes |= ATTR_PROTECTED;
    symtab_get_def("TemplateObject")->attributes |= ATTR_PROTECTED;
    symtab_get_def("TemplateSlot")->attributes |= ATTR_PROTECTED;
    symtab_get_def("TemplateExpression")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_get_def("CombinerFunction")->attributes |= ATTR_PROTECTED;
    symtab_get_def("InsertionFunction")->attributes |= ATTR_PROTECTED;
    symtab_get_def("TextString")->attributes |= ATTR_PROTECTED;
    symtab_get_def("PrintableASCIIQ")->attributes |= ATTR_LISTABLE | ATTR_PROTECTED;
    /* BaseForm[expr, b] is an inert wrapper rendered by the printer
     * (src/print.c, baseform_render). */
    symtab_get_def("BaseForm")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("BaseForm",
        "BaseForm[expr, b]\n\tprints expr with every integer and machine real in base b (2 to 36),\n"
        "\twritten b^^digits so that it reads back: BaseForm[10, 2] prints 2^^1010.");
    symtab_set_docstring("StringTemplate",
        "StringTemplate[\"text\"]\n\tgives a TemplateObject whose slots are filled when it is applied,\n"
        "\tStringTemplate[s][args...] or TemplateApply[StringTemplate[s], args]: `name` is the value\n"
        "\tat key \"name\" of an Association argument, `n` the n-th argument, `` the next one, and\n"
        "\t<* expr *> the value of expr with #, #n and #name standing for those arguments.\n"
        "\tOptions: InsertionFunction (TextString), CombinerFunction (StringJoin).");
    symtab_set_docstring("TemplateObject",
        "TemplateObject[{part, ...}, opts]\n\ta template: literal strings, TemplateSlot[...] and\n"
        "\tTemplateExpression[...] parts, filled by TemplateObject[...][args...] or TemplateApply.");
    symtab_set_docstring("TemplateSlot",
        "TemplateSlot[n] or TemplateSlot[\"name\"]\n\tin a template, the n-th argument or the value at key \"name\".");
    symtab_set_docstring("TemplateExpression",
        "TemplateExpression[expr]\n\tin a template, the held expr evaluated with its TemplateSlot\n"
        "\tparts replaced by the template's arguments.");
    symtab_set_docstring("CombinerFunction",
        "CombinerFunction\n\tis a template option: the function applied to the list of filled parts.");
    symtab_set_docstring("InsertionFunction",
        "InsertionFunction\n\tis a template option: the function applied to each value inserted.");
    symtab_set_docstring("TemplateApply",
        "TemplateApply[template, args]\n\tfills the slots of a template (a TemplateObject or a template string)\n"
        "\tfrom args: a List of positional values, or a single value such as an Association.");
    symtab_set_docstring("TextString",
        "TextString[expr]\n\tgives the plain-text form of expr as a string; a String is returned as is.");
    symtab_set_docstring("PrintableASCIIQ",
        "PrintableASCIIQ[s]\n\tgives True if every character of the string s is a printable ASCII\n"
        "\tcharacter (codes 32 to 126), and False otherwise. Listable.");
}
