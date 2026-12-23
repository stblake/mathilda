/* options.c — see options.h. */

#include "options.h"
#include "symtab.h"
#include "sym_names.h"
#include "message.h"
#include "print.h"
#include "eval.h"
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

const Expr* extract_extension_option_full(const Expr* res, size_t* new_argc,
                                          bool* automatic_out) {
    if (automatic_out) *automatic_out = false;
    if (!res || res->type != EXPR_FUNCTION) {
        if (new_argc) *new_argc = 0;
        return NULL;
    }
    size_t n = res->data.function.arg_count;
    if (new_argc) *new_argc = n;
    if (n == 0) return NULL;

    const Expr* alpha = NULL;
    /* `seen_*` flags track whether we've already encountered an
     * Extension rule of that flavour to the *right* of the current
     * scan position.  Mathematica semantics: rightmost wins.  We're
     * walking right-to-left so the FIRST rule we see (most rightmost)
     * is authoritative; everything to its left of the same kind is
     * still consumed but doesn't override the rightmost value. */
    bool seen_rule = false;        /* any Extension rule yet? */
    /* Walk right-to-left.  Stop at the first non-option argument so we
     * never reorder `Foo[Rule[a,b], poly, Extension -> α]` (the middle
     * `poly` is not an option even though the leftmost arg looks like
     * one).  Multiple trailing Extension rules are all consumed; the
     * rightmost wins. */
    while (n > 0) {
        const Expr* opt = res->data.function.args[n - 1];
        if (opt && opt->type == EXPR_FUNCTION
            && opt->data.function.head
            && opt->data.function.head->type == EXPR_SYMBOL
            && (opt->data.function.head->data.symbol.name == SYM_Rule
                || opt->data.function.head->data.symbol.name == SYM_RuleDelayed)
            && opt->data.function.arg_count == 2) {
            const Expr* lhs = opt->data.function.args[0];
            const Expr* rhs = opt->data.function.args[1];
            if (lhs && lhs->type == EXPR_SYMBOL
                && lhs->data.symbol.name == SYM_Extension) {
                bool is_none      = (rhs && rhs->type == EXPR_SYMBOL
                                     && rhs->data.symbol.name
                                     && rhs->data.symbol.name == SYM_None);
                bool is_automatic = (rhs && rhs->type == EXPR_SYMBOL
                                     && rhs->data.symbol.name
                                     && rhs->data.symbol.name == SYM_Automatic);
                if (!seen_rule) {
                    /* Rightmost setting wins. */
                    if (is_automatic) {
                        if (automatic_out) *automatic_out = true;
                        alpha = NULL;
                    } else if (is_none) {
                        alpha = NULL;
                    } else {
                        alpha = rhs;
                    }
                    seen_rule = true;
                }
                /* Either way, this option arg is consumed. */
                n--;
                continue;
            }
        }
        break;
    }
    if (new_argc) *new_argc = n;
    return alpha;
}

const Expr* extract_extension_option(const Expr* res, size_t* new_argc) {
    return extract_extension_option_full(res, new_argc, NULL);
}

/* ---- generic named options (see options.h) --------------------------------- */

static bool opt_rule_parts(const Expr* e, const char** name, const Expr** value) {
    if (!e || e->type != EXPR_FUNCTION || !e->data.function.head) return false;
    const Expr* hd = e->data.function.head;
    if (hd->type != EXPR_SYMBOL) return false;
    const char* hn = hd->data.symbol.name;
    if (!hn || (hn != SYM_Rule && hn != SYM_RuleDelayed)) return false;
    if (e->data.function.arg_count != 2) return false;
    const Expr* lhs = e->data.function.args[0];
    if (!lhs || lhs->type != EXPR_SYMBOL) return false;
    *name = lhs->data.symbol.name;
    *value = e->data.function.args[1];
    return true;
}

bool options_extract(const Expr* res, const char* head_name,
                     const OptEntry* entries, size_t n_entries, size_t* new_argc) {
    if (!res || res->type != EXPR_FUNCTION) return false;
    size_t argc = res->data.function.arg_count;

    /* Find where the trailing options begin: the first argument that is a Rule with a symbol on the
     * left. Scanning from the END rather than the front, so a positional argument that happens to be
     * a rule -- ReplaceAll's second argument, say -- cannot be mistaken for an option. */
    size_t first_opt = argc;
    while (first_opt > 0) {
        const char* nm = NULL; const Expr* vv = NULL;
        if (!opt_rule_parts(res->data.function.args[first_opt - 1], &nm, &vv)) break;
        first_opt--;
    }
    if (new_argc) *new_argc = first_opt;

    /* Apply the call's own options left to right, so the LAST setting wins. */
    for (size_t i = first_opt; i < argc; i++) {
        const char* nm = NULL; const Expr* vv = NULL;
        if (!opt_rule_parts(res->data.function.args[i], &nm, &vv)) return false;
        bool known = false;
        for (size_t j = 0; j < n_entries; j++) {
            if (strcmp(nm, entries[j].name) == 0) {
                if (entries[j].out) *entries[j].out = vv;
                if (entries[j].given) *entries[j].given = true;
                known = true;
                break;
            }
        }
        if (!known) return false;            /* refuse rather than silently ignore */
    }

    /* Anything the call did not set comes from Options[head], which keeps the registered defaults as
     * the single source of truth and makes SetOptions work with no further code here. */
    Expr* defs = head_name ? symtab_get_options(head_name) : NULL;
    if (defs && defs->type == EXPR_FUNCTION) {
        for (size_t j = 0; j < n_entries; j++) {
            if (!entries[j].out || *entries[j].out) continue;
            for (size_t i = 0; i < defs->data.function.arg_count; i++) {
                const char* nm = NULL; const Expr* vv = NULL;
                if (!opt_rule_parts(defs->data.function.args[i], &nm, &vv)) continue;
                if (strcmp(nm, entries[j].name) == 0) { *entries[j].out = vv; break; }
            }
        }
    }
    return true;
}

/* ---- validated Boolean options (see options.h) ----------------------------- */

/* Split a Rule/RuleDelayed argument into its key and value; false when `e` is
 * not a two-argument rule. */
static bool opt_bool_rule(const Expr* e, const Expr** key, const Expr** val) {
    if (!e || e->type != EXPR_FUNCTION || !e->data.function.head) return false;
    const Expr* hd = e->data.function.head;
    if (hd->type != EXPR_SYMBOL) return false;
    if (hd->data.symbol.name != SYM_Rule && hd->data.symbol.name != SYM_RuleDelayed)
        return false;
    if (e->data.function.arg_count != 2) return false;
    *key = e->data.function.args[0];
    *val = e->data.function.args[1];
    return true;
}

/* Index of `key` in names[], or -1. */
static int opt_bool_index(const Expr* key, const char* const* names, size_t n) {
    for (size_t j = 0; j < n; j++) {
        if (key->type == EXPR_SYMBOL && key->data.symbol.name == names[j]) return (int)j;
        if (key->type == EXPR_STRING && strcmp(key->data.string, names[j]) == 0) return (int)j;
    }
    return -1;
}

bool options_parse_bools(Expr* res, const char* head, size_t max_pos,
                         const char* const* names, bool* vals, size_t n_names,
                         size_t* npos) {
    size_t argc = res->data.function.arg_count;
    Expr** args = res->data.function.args;
    const Expr *key = NULL, *val = NULL;

    size_t first = argc;
    while (first > 0 && opt_bool_rule(args[first - 1], &key, &val)) first--;
    *npos = first;
    if (first > max_pos) {
        char* bad = expr_to_string(args[first - 1]);
        char* call = expr_to_string(res);
        mth_message(head, "nonopt",
                    "Options expected (instead of %s) beyond position %zu in %s. "
                    "An option must be a rule or a list of rules.",
                    bad ? bad : "?", max_pos, call ? call : "?");
        free(bad); free(call);
        return false;
    }

    /* Defaults from Options[head], so SetOptions takes effect. */
    Expr* defs = symtab_get_options(head);
    if (defs && defs->type == EXPR_FUNCTION) {
        for (size_t i = 0; i < defs->data.function.arg_count; i++) {
            if (!opt_bool_rule(defs->data.function.args[i], &key, &val)) continue;
            int j = opt_bool_index(key, names, n_names);
            if (j >= 0 && val->type == EXPR_SYMBOL)
                vals[j] = (val->data.symbol.name == SYM_True);
        }
    }

    bool seen[8] = { false };             /* n_names <= 8 */
    for (size_t i = first; i < argc; i++) {
        opt_bool_rule(args[i], &key, &val);
        int j = opt_bool_index(key, names, n_names);
        if (j < 0) {
            char* kname = key->type == EXPR_STRING ? NULL : expr_to_string((Expr*)key);
            char* call = expr_to_string(res);
            mth_message(head, "optx", "Unknown option %s in %s.",
                        key->type == EXPR_STRING ? key->data.string : (kname ? kname : "?"),
                        call ? call : "?");
            free(kname); free(call);
            return false;
        }
        const char* v = val->type == EXPR_SYMBOL ? val->data.symbol.name : NULL;
        if (v != SYM_True && v != SYM_False) {
            char* bad = expr_to_string(args[i]);
            mth_message(head, "opttf", "Value of option %s should be True or False.",
                        bad ? bad : "?");
            free(bad);
            return false;
        }
        if ((size_t)j < 8 && !seen[j]) { vals[j] = (v == SYM_True); seen[j] = true; }
    }
    return true;
}

/* ---- option arguments (see options.h) ---------------------------------- */

static bool opt_is_rule(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 2) return false;
    const Expr* h = e->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return false;
    if (h->data.symbol.name != SYM_Rule && h->data.symbol.name != SYM_RuleDelayed) return false;
    const Expr* lhs = e->data.function.args[0];
    return lhs && (lhs->type == EXPR_SYMBOL || lhs->type == EXPR_STRING);
}

static bool opt_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

bool options_is_option_arg(const Expr* e) {
    if (opt_is_rule(e)) return true;
    if (!opt_is_list(e)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!options_is_option_arg(e->data.function.args[i])) return false;
    return true;
}

/* First setting of `name` in one option argument `e`, depth first. */
static const Expr* opt_find_in(const Expr* e, const char* name) {
    if (opt_is_rule(e)) {
        const Expr* k = e->data.function.args[0];
        bool hit = (k->type == EXPR_SYMBOL && k->data.symbol.name == name)
                || (k->type == EXPR_STRING && strcmp(k->data.string, name) == 0);
        return hit ? e->data.function.args[1] : NULL;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        const Expr* v = opt_find_in(e->data.function.args[i], name);
        if (v) return v;
    }
    return NULL;
}

const Expr* options_find(Expr* const* args, size_t n, const char* name) {
    for (size_t i = 0; i < n; i++) {
        if (!options_is_option_arg(args[i])) continue;
        const Expr* v = opt_find_in(args[i], name);
        if (v) return v;
    }
    return NULL;
}

/* ---- registered defaults and delayed options (see options.h) --------------- */

/* The option name of a trailing rule, context stripped, or NULL. */
static const char* optdef_rule_name(const Expr* e) {
    if (!opt_is_rule(e)) return NULL;
    const Expr* k = e->data.function.args[0];
    const char* s = k->type == EXPR_SYMBOL ? k->data.symbol.name : k->data.string;
    const char* tick = strrchr(s, '`');
    return tick ? tick + 1 : s;
}

static const OptDefault* optdef_lookup(const char* name, const OptDefault* opts, size_t n) {
    for (size_t i = 0; i < n; i++)
        if (strcmp(opts[i].name, name) == 0) return &opts[i];
    return NULL;
}

/* Is `v` the default written as `text` (a symbol name or a decimal integer)? */
static bool optdef_value_is(const Expr* v, const char* text) {
    if (!text || !v) return false;
    if (v->type == EXPR_SYMBOL) return strcmp(v->data.symbol.name, text) == 0;
    if (v->type == EXPR_INTEGER) {
        char* end = NULL;
        long long k = strtoll(text, &end, 10);
        return end && *end == '\0' && end != text && (long long)v->data.integer == k;
    }
    return false;
}

Expr* options_normalize_call(const Expr* res, const OptDefault* opts, size_t n) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    /* The trailing option run; the first argument is always positional
     * (Together[Modulus -> 1/x + 1/y] threads over the rule). */
    size_t first = argc;
    while (first > 1) {
        const char* nm = optdef_rule_name(res->data.function.args[first - 1]);
        if (!nm || !optdef_lookup(nm, opts, n)) break;
        first--;
    }
    if (first == argc) return NULL;

    /* Anything to do?  A delayed option, or one at its default. */
    bool change = false;
    for (size_t i = first; i < argc && !change; i++) {
        const Expr* r = res->data.function.args[i];
        const OptDefault* d = optdef_lookup(optdef_rule_name(r), opts, n);
        change = r->data.function.head->data.symbol.name == SYM_RuleDelayed
              || optdef_value_is(r->data.function.args[1], d->value);
    }
    if (!change) return NULL;

    Expr** args = malloc(sizeof(Expr*) * (argc ? argc : 1));
    size_t k = 0;
    for (size_t i = 0; i < first; i++) args[k++] = expr_copy(res->data.function.args[i]);
    for (size_t i = first; i < argc; i++) {
        const Expr* r = res->data.function.args[i];
        const OptDefault* d = optdef_lookup(optdef_rule_name(r), opts, n);
        Expr* v = r->data.function.head->data.symbol.name == SYM_RuleDelayed
                ? evaluate(r->data.function.args[1])
                : expr_copy(r->data.function.args[1]);
        if (optdef_value_is(v, d->value)) { expr_free(v); continue; }
        Expr** rv = malloc(sizeof(Expr*) * 2);
        rv[0] = expr_copy(r->data.function.args[0]);
        rv[1] = v;
        args[k++] = expr_new_function(expr_new_symbol(SYM_Rule), rv, 2);
        free(rv);
    }
    Expr* out = expr_new_function(expr_copy(res->data.function.head), args, k);
    free(args);
    return out;
}

Expr* options_call_normalized(Expr* res, Expr* (*self)(Expr*),
                              const OptDefault* opts, size_t n, bool* handled) {
    Expr* call = options_normalize_call(res, opts, n);
    *handled = call != NULL;
    if (!call) return NULL;
    Expr* out = self(call);
    expr_free(call);       /* a builtin owns its call either way; this one is ours */
    return out;
}
