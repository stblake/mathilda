/* mx_defs.c -- DumpSave, and installing what it saved.
 *
 * A definitions file is an ordinary MX stream of one expression
 *
 *     List[List["ctx`", ...], record, record, ...]
 *     record = List[symbol, attributes, options, docstring, numericq,
 *                   own, down, sub, up, format, n, messages, defaults]
 *     each of the last eight = List[List[pattern, replacement, flags], ...]
 *
 * with the contexts the user asked for by name, and the rules as the symbol
 * table holds them rather than as DownValues lists them: whether a rule was
 * made by := and which of its conditions stood on the right are kept in
 * `flags` (1 delayed, 2 * the number of such conditions).
 *
 * Loading adds to what is there, as reading the definitions in from source
 * would: a rule replaces one with the same left-hand side and leaves others,
 * attributes are added, options and messages are replaced. Protection does not
 * stop it; Locked does. The whole file is checked before the first change.
 *
 * Rules the kernel's own .m files installed (Rule.library) are never saved:
 * the kernel that loads the file has its own.
 */

#include "mx_format.h"
#include "sciio_internal.h"

#include <stdlib.h>
#include <string.h>

#include "arity.h"
#include "attr.h"
#include "context.h"
#include "message.h"
#include "print.h"
#include "sym_intern.h"
#include "sym_names.h"
#include "symtab.h"

enum { R_SYM, R_ATTRS, R_OPTIONS, R_DOC, R_NUMERICQ,
       R_OWN, R_DOWN, R_SUB, R_UP, R_FORMAT, R_N, R_MESSAGES, R_DEFAULTS, R_LEN };

static bool is_list(const Expr* e)
{
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_List;
}

/* ---- a growing list of expressions ---------------------------------------- */

typedef struct { Expr** v; size_t n, cap; bool oom; } Items;

static void items_add(Items* a, Expr* e)
{
    if (a->n == a->cap) {
        size_t c = a->cap ? 2 * a->cap : 16;
        Expr** q = (Expr**)realloc(a->v, c * sizeof(Expr*));
        if (!q) { a->oom = true; expr_free(e); return; }
        a->v = q;
        a->cap = c;
    }
    a->v[a->n++] = e;
}

static Expr* items_list(Items* a)
{
    Expr* l = sio_list(a->v, a->n);
    free(a->v);
    memset(a, 0, sizeof *a);
    return l;
}

/* ---- saving --------------------------------------------------------------- */

/* Is `r`, a rule of MessageName, a message of the symbol named `name`? */
static bool message_rule(const Rule* r, const char* name)
{
    const Expr* p = r->pattern;
    while (p && p->type == EXPR_FUNCTION && p->data.function.head->type == EXPR_SYMBOL &&
           p->data.function.head->data.symbol.name == SYM_HoldPattern && p->data.function.arg_count == 1)
        p = p->data.function.args[0];
    return p && p->type == EXPR_FUNCTION && p->data.function.arg_count >= 1 &&
           p->data.function.args[0]->type == EXPR_SYMBOL &&
           p->data.function.args[0]->data.symbol.name == name;
}

/* The user's rules of a list, those `keep` accepts when it is given. */
static Expr* rules_expr(const Rule* r, bool (*keep)(const Rule*, const char*), const char* name)
{
    Items a = { NULL, 0, 0, false };
    for (; r; r = r->next) {
        Expr* t[3];
        if (r->library || (keep && !keep(r, name))) continue;
        t[0] = expr_copy(r->pattern);
        t[1] = expr_copy(r->replacement);
        t[2] = expr_new_integer((r->delayed ? 1 : 0) + 2 * (int64_t)r->rhs_conds);
        items_add(&a, sio_list(t, 3));
    }
    return items_list(&a);
}

static bool kernel_symbol(const char* name, const SymbolDef* def)
{
    return def->builtin_func != NULL ||
           (!strchr(name, '`') && strcmp(context_home(name, def), "Global`") != 0);
}

/* The record of one symbol. With `only_if_any`, NULL for a symbol the user has
 * given nothing. */
static Expr* make_record(const char* name, SymbolDef* def, bool only_if_any)
{
    const Rule* messages = symtab_get_down_values(SYM_MessageName);
    const Rule* defaults = symtab_get_down_values(SYM_Default);
    const bool kernel = kernel_symbol(name, def);
    Expr* a[R_LEN];
    bool any = false;
    int i;
    a[R_SYM] = expr_new_symbol(name);
    a[R_ATTRS] = kernel ? sio_list(NULL, 0) : attr_list_of(name);
    a[R_OPTIONS] = !kernel && def->default_options ? expr_copy(def->default_options)
                                                   : expr_new_symbol(SYM_Null);
    a[R_DOC] = !kernel && def->docstring ? expr_new_string(def->docstring) : expr_new_symbol(SYM_Null);
    a[R_NUMERICQ] = expr_new_integer(!kernel && def->numeric_q ? 1 : 0);
    a[R_OWN] = rules_expr(def->own_values, NULL, NULL);
    a[R_DOWN] = rules_expr(def->down_values, NULL, NULL);
    a[R_SUB] = rules_expr(def->sub_values, NULL, NULL);
#if UP_VALUES
    a[R_UP] = rules_expr(def->up_values, NULL, NULL);
#else
    a[R_UP] = sio_list(NULL, 0);
#endif
    a[R_FORMAT] = rules_expr(def->format_values, NULL, NULL);
    a[R_N] = rules_expr(def->n_values, NULL, NULL);
    a[R_MESSAGES] = rules_expr(messages, message_rule, name);
    a[R_DEFAULTS] = rules_expr(defaults, symtab_default_value_rule, name);
    if (only_if_any) {
        for (i = R_OWN; i < R_LEN; i++) any = any || a[i]->data.function.arg_count > 0;
        any = any || a[R_ATTRS]->data.function.arg_count > 0 || a[R_OPTIONS]->type == EXPR_FUNCTION ||
              def->numeric_q;
        if (!any) {
            for (i = 0; i < R_LEN; i++) expr_free(a[i]);
            return NULL;
        }
    }
    return sio_list(a, R_LEN);
}

/* Does the kernel's own .m code define this symbol? */
static bool library_symbol(const SymbolDef* d)
{
    const Rule* lists[3];
    const Rule* r;
    int i;
    lists[0] = d->own_values;
    lists[1] = d->down_values;
    lists[2] = d->sub_values;
    for (i = 0; i < 3; i++)
        for (r = lists[i]; r; r = r->next) if (r->library) return true;
    return false;
}

typedef struct {
    const char* ctx;     /* the context wanted, or NULL for every user symbol */
    const char** lib;    /* contexts of the kernel's own packages (ctx NULL) */
    size_t nlib, clib;
    Items* recs;
} Walk;

/* The context part of a stored name, as pointer and length. */
static const char* context_of(const char* name, const SymbolDef* def, size_t* len)
{
    const char* q = strrchr(name, '`');
    if (q) { *len = (size_t)(q - name) + 1; return name; }
    name = context_home(name, def);
    *len = strlen(name);
    return name;
}

static bool lib_context(const Walk* w, const char* name, size_t len)
{
    size_t i;
    for (i = 0; i < w->nlib; i++)
        if (strncmp(w->lib[i], name, len) == 0 && strrchr(w->lib[i], '`') + 1 == w->lib[i] + len) return true;
    return false;
}

static void note_library(const char* name, SymbolDef* def, void* user)
{
    Walk* w = (Walk*)user;
    size_t len;
    if (!strchr(name, '`') || !library_symbol(def)) return;
    context_of(name, def, &len);
    if (lib_context(w, name, len)) return;
    if (w->nlib == w->clib) {
        size_t c = w->clib ? 2 * w->clib : 32;
        const char** q = (const char**)realloc((void*)w->lib, c * sizeof *q);
        if (!q) { w->recs->oom = true; return; }
        w->lib = q;
        w->clib = c;
    }
    w->lib[w->nlib++] = name;
}

static void visit(const char* name, SymbolDef* def, void* user)
{
    Walk* w = (Walk*)user;
    size_t len;
    const char* c = context_of(name, def, &len);
    Expr* r;
    if (w->ctx) {
        if (strlen(w->ctx) != len || strncmp(w->ctx, c, len) != 0) return;
    } else if ((c != name && strcmp(c, "Global`") != 0) || strncmp(c, "System`", 7) == 0 ||
               (c == name && lib_context(w, name, len))) {
        return;
    }
    r = make_record(name, def, true);
    if (r) items_add(w->recs, r);
}

static void save_context(const char* ctx, Items* recs)
{
    Walk w;
    memset(&w, 0, sizeof w);
    w.ctx = ctx;
    w.recs = recs;
    if (!ctx) symtab_for_each(note_library, &w);
    symtab_for_each(visit, &w);
    free((void*)w.lib);
}

/* One thing to save: a symbol, "ctx`" or "name". False after a message. */
static bool save_one(const Expr* e, Items* recs, Items* ctxs)
{
    if (e->type == EXPR_SYMBOL) {
        const char* n = e->data.symbol.name;
        items_add(recs, make_record(n, symtab_get_def(n), false));
        return true;
    }
    if (e->type == EXPR_STRING && e->data.string[0]) {
        const char* s = e->data.string;
        char* full;
        SymbolDef* d;
        if (s[strlen(s) - 1] == '`') {
            save_context(s, recs);
            items_add(ctxs, sio_str(s));
            return true;
        }
        full = context_resolve_name(s);
        d = full ? symtab_lookup(full) : NULL;
        if (d) items_add(recs, make_record(d->symbol_name, d, false));
        free(full);
        if (d) return true;
    }
    {
        char* t = expr_to_string((Expr*)e);
        mth_message("DumpSave", "bsnosym", "%s is not defined as a symbol or a context.", t ? t : "");
        free(t);
    }
    return false;
}

static bool is_opt(const Expr* e)
{
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           (e->data.function.head->data.symbol.name == SYM_Rule ||
            e->data.function.head->data.symbol.name == SYM_RuleDelayed);
}

/* DumpSave["file", what, opts]; what: symbol, "ctx`", "name" or a List. */
static Expr* builtin_dump_save(Expr* res)
{
    size_t argc, npos, i;
    const Expr* f;
    const char* path = NULL;
    const Expr* what = NULL;
    Items recs = { NULL, 0, 0, false }, ctxs = { NULL, 0, 0, false }, all = { NULL, 0, 0, false };
    int codec, level;
    bool ok = true;
    Expr* file;
    if (res->type != EXPR_FUNCTION || (argc = res->data.function.arg_count) < 1) return NULL;
    npos = argc;
    while (npos > 1 && is_opt(res->data.function.args[npos - 1])) npos--;
    if (npos > 2) return NULL;
    f = res->data.function.args[0];
    if (f->type == EXPR_STRING) path = f->data.string;
    else if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
             f->data.function.head->data.symbol.name == SYM_File && f->data.function.arg_count == 1 &&
             f->data.function.args[0]->type == EXPR_STRING)
        path = f->data.function.args[0]->data.string;
    if (!path) {
        mth_message("DumpSave", "string", "A file name is expected at position 1.");
        return NULL;
    }
    if (!mx_codec_opts(res, npos, "DumpSave", &codec, &level)) return NULL;
    if (npos == 2) {
        what = res->data.function.args[1];
        if (is_list(what)) {
            for (i = 0; ok && i < what->data.function.arg_count; i++)
                ok = save_one(what->data.function.args[i], &recs, &ctxs);
        } else {
            ok = save_one(what, &recs, &ctxs);
        }
    } else {
        save_context(NULL, &recs);
    }
    if (recs.oom || ctxs.oom) ok = false;
    items_add(&all, items_list(&ctxs));
    for (i = 0; i < recs.n; i++) items_add(&all, recs.v[i]);
    free(recs.v);
    file = items_list(&all);
    if (!ok) {
        expr_free(file);
        return NULL;
    }
    ok = mx_write_file(file, MX_KIND_DEFS, codec, level, path, "DumpSave");
    expr_free(file);
    if (!ok) return sio_failed();
    if (!what) return expr_new_symbol(SYM_True);
    if (is_list(what)) return expr_copy((Expr*)what);
    {
        Expr* one = expr_copy((Expr*)what);
        return sio_list(&one, 1);
    }
}

/* ---- loading -------------------------------------------------------------- */

static bool rules_ok(const Expr* l, bool own)
{
    size_t i;
    if (!is_list(l)) return false;
    for (i = 0; i < l->data.function.arg_count; i++) {
        const Expr* t = l->data.function.args[i];
        Expr* const* a;
        if (!is_list(t) || t->data.function.arg_count != 3) return false;
        a = t->data.function.args;
        if (a[2]->type != EXPR_INTEGER || a[2]->data.integer < 0 || a[2]->data.integer > 2 * 255 + 1) return false;
        if (a[0]->type != EXPR_FUNCTION && !(own && a[0]->type == EXPR_SYMBOL)) return false;
    }
    return true;
}

static bool record_ok(const Expr* r)
{
    Expr* const* a;
    size_t i;
    if (!is_list(r) || r->data.function.arg_count != R_LEN) return false;
    a = r->data.function.args;
    if (a[R_SYM]->type != EXPR_SYMBOL || !is_list(a[R_ATTRS]) || a[R_NUMERICQ]->type != EXPR_INTEGER) return false;
    for (i = 0; i < a[R_ATTRS]->data.function.arg_count; i++) {
        const Expr* s = a[R_ATTRS]->data.function.args[i];
        if (s->type != EXPR_SYMBOL || !attr_from_name(s->data.symbol.name)) return false;
    }
    if (!is_list(a[R_OPTIONS]) && !(a[R_OPTIONS]->type == EXPR_SYMBOL)) return false;
    if (a[R_DOC]->type != EXPR_STRING && a[R_DOC]->type != EXPR_SYMBOL) return false;
    for (i = R_OWN; i < R_LEN; i++) if (!rules_ok(a[i], i == R_OWN)) return false;
    return true;
}

typedef void (*AddRule)(const char*, Expr*, Expr*, bool);

static void add_rules(const Expr* l, const char* name, AddRule add)
{
    size_t i;
    /* Messages and defaults join a list that other symbols share. */
    if (name != SYM_MessageName && name != SYM_Default) symtab_restore_list_begin();
    for (i = 0; i < l->data.function.arg_count; i++) {
        Expr* const* a = l->data.function.args[i]->data.function.args;
        int64_t fl = a[2]->data.integer;
        symtab_mark_next_rule_rhs_conditions((size_t)(fl >> 1));
        add(name, a[0], a[1], (fl & 1) != 0);
    }
    symtab_restore_list_end();
}

static void install(const Expr* r, const char* head)
{
    Expr* const* a = r->data.function.args;
    const char* s = a[R_SYM]->data.symbol.name;
    uint32_t attrs = 0;
    size_t i;
    if (get_attributes(s) & ATTR_LOCKED) {
        mth_message(head, "locked", "Symbol %s is locked.", context_display_name(s));
        return;
    }
    if (!context_is_state_var(s)) add_rules(a[R_OWN], s, symtab_add_own_value_as);
    add_rules(a[R_DOWN], s, symtab_add_down_value_as);
    add_rules(a[R_SUB], s, symtab_add_sub_value);
#if UP_VALUES
    add_rules(a[R_UP], s, symtab_add_up_value_as);
#endif
    add_rules(a[R_FORMAT], s, symtab_add_format_value);
    add_rules(a[R_N], s, symtab_add_n_value);
    add_rules(a[R_MESSAGES], SYM_MessageName, symtab_add_down_value_as);
    add_rules(a[R_DEFAULTS], SYM_Default, symtab_add_down_value_as);
    if (is_list(a[R_OPTIONS])) symtab_set_options(s, expr_copy(a[R_OPTIONS]));
    if (a[R_DOC]->type == EXPR_STRING) symtab_set_docstring(s, a[R_DOC]->data.string);
    if (a[R_NUMERICQ]->data.integer) symtab_get_def(s)->numeric_q = 1;
    for (i = 0; i < a[R_ATTRS]->data.function.arg_count; i++)
        attrs |= attr_from_name(a[R_ATTRS]->data.function.args[i]->data.symbol.name);
    if (attrs) set_attributes(s, get_attributes(s) | attrs);
}

bool mx_defs_install(const Expr* recs, const char* head)
{
    const Expr* ctxs;
    size_t i, n;
    if (!is_list(recs) || (n = recs->data.function.arg_count) < 1) return false;
    ctxs = recs->data.function.args[0];
    if (!is_list(ctxs)) return false;
    for (i = 0; i < ctxs->data.function.arg_count; i++) {
        const Expr* c = ctxs->data.function.args[i];
        size_t len;
        if (c->type != EXPR_STRING || (len = strlen(c->data.string)) < 2 || c->data.string[len - 1] != '`')
            return false;
    }
    for (i = 1; i < n; i++) if (!record_ok(recs->data.function.args[i])) return false;

    for (i = 1; i < n; i++) install(recs->data.function.args[i], head);
    for (i = ctxs->data.function.arg_count; i-- > 0;) {
        const char* c = ctxs->data.function.args[i]->data.string;
        if (strcmp(c, "Global`") != 0 && strcmp(c, "System`") != 0) context_add_package(c);
    }
    return true;
}

void mx_defs_init(void)
{
    symtab_add_builtin("DumpSave", builtin_dump_save);
    symtab_get_def("DumpSave")->attributes |= ATTR_HOLDREST | ATTR_PROTECTED;
    symtab_set_arity_opts("DumpSave", 1, 2, 1);
    symtab_set_docstring("DumpSave",
        "DumpSave[\"file.mx\", symbol]\n"
        "\tsaves the definitions of symbol -- values, attributes, options, messages --\n"
        "\tin the binary MX format; Get[\"file.mx\"] restores them.\n"
        "DumpSave[\"file.mx\", \"context`\"]\n"
        "\tsaves those of every symbol in a context.\n"
        "DumpSave[\"file.mx\", {spec1, spec2, ...}]\n"
        "\tsaves those of several symbols and contexts.\n"
        "DumpSave[\"file.mx\"]\n"
        "\tsaves those of every symbol defined in the session.\n"
        "\tOptions: CompressionMethod -> None | \"ZLIB\" | \"ZSTD\", CompressionLevel.");
}
