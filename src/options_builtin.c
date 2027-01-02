/* options_builtin.c — Options, SetOptions, OptionValue and the registry of
 * default option settings for option-accepting builtins.
 *
 * Mathilda stores a symbol's default options as a List[Rule[name, val], ...]
 * on SymbolDef.default_options (the DefaultValues-equivalent), reached through
 * symtab_set_options / symtab_get_options. This file implements:
 *
 *   Options[...]      query a symbol's defaults or an expression's explicit
 *                     options, optionally selected by name.
 *   SetOptions[...]   redefine individual default options of a symbol.
 *   OptionValue[...]  resolve a single option value from explicit options plus
 *                     defaults; the bare/2-arg forms are resolved inside a rule
 *                     by optionvalue_inject_context (see apply_down_values).
 *   OptionQ[e]        is e an option rule, or a (nested) list of them?
 *   FilterRules[...]  select the rules whose names match a name/pattern spec.
 *   options_register_defaults  the comprehensive table wired from core_init.
 *
 * Memory: every result is freshly built. Sub-expressions taken from `res` or
 * from the stored options are duplicated with expr_copy (a refcount bump), so
 * nothing aliased is mutated in place and the evaluator remains free to release
 * `res` after a builtin returns.
 */
#include "assoc.h"
#include "options.h"
#include "boxes.h"
#include "expr.h"
#include "symtab.h"
#include "sym_names.h"
#include "attr.h"
#include "eval.h"
#include "match.h"
#include "common.h"   /* builtin_arg_error */
#include "print.h"
#include "context.h"   /* context_display_name */
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "opform.h"    /* opform_max_ops: no options on an operator form */

/* ---------- small option helpers ---------- */

/* Textual name of an option key (symbol or string), or NULL. */
static const char* opt_name_text(const Expr* e) {
    if (!e) return NULL;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name;
    if (e->type == EXPR_STRING) return e->data.string;
    return NULL;
}

/* Context-insensitive comparison: drop any `Context`` prefix so a symbol s and
 * the string "SymbolName[s]" compare equal, matching OptionValue semantics. */
static const char* strip_context(const char* s) {
    const char* bt = strrchr(s, '`');
    return bt ? bt + 1 : s;
}
/* The option name an aliased key stands for: a symbol with an OwnValue that
 * evaluates to a symbol (FDS = FeynAmpDenominatorSimplify) names that symbol.
 * A key is stored as written, and Options[f] = {FDS -> True} may run before
 * the alias is assigned; the key is resolved at lookup, so
 * OptionValue[FDS] -- which arrives evaluated -- still finds it. NULL when
 * the key is no such alias. */
static const char* opt_alias_text(const Expr* e) {
    if (!e || e->type != EXPR_SYMBOL || !symtab_get_own_values(e->data.symbol.name)) return NULL;
    Expr* v = evaluate((Expr*)e);
    const char* r = (v && v->type == EXPR_SYMBOL) ? v->data.symbol.name : NULL;
    expr_free(v);
    return r;      /* interned: outlives v */
}

static bool opt_name_eq(const Expr* a, const Expr* b) {
    const char* sa = opt_name_text(a);
    const char* sb = opt_name_text(b);
    if (!sa || !sb) return false;
    if (strcmp(strip_context(sa), strip_context(sb)) == 0) return true;
    const char* ra = opt_alias_text(a);
    const char* rb = opt_alias_text(b);
    if (ra && strcmp(strip_context(ra), strip_context(sb)) == 0) return true;
    if (rb && strcmp(strip_context(sa), strip_context(rb)) == 0) return true;
    return ra && rb && strcmp(strip_context(ra), strip_context(rb)) == 0;
}

/* True for Rule[name, val] / RuleDelayed[name, val] with a symbol/string name. */
static bool is_option_rule(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return false;
    if (h->data.symbol.name != SYM_Rule && h->data.symbol.name != SYM_RuleDelayed) return false;
    if (e->data.function.arg_count != 2) return false;
    const Expr* lhs = e->data.function.args[0];
    return lhs && (lhs->type == EXPR_SYMBOL || lhs->type == EXPR_STRING);
}

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

static Expr* empty_list(void) {
    return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
}

/* Build List[items...]; adopts the element pointers, copies the array. */
static Expr* list_from(Expr** items, size_t n) {
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), items, n);
    return l;
}

/* First matching rule's RHS (copied), else NULL. */
/* First matching rule's value (copied), else NULL. Nested lists of rules are
 * searched in order, as the reference reads them: OptionValue[f, {{a -> 1}},
 * a] is 1. (A named OptionsPattern binds the arguments as written, so a rule
 * guard re-reading its own options sees {{FCI -> False, ...}}.) */
static Expr* lookup_value(const Expr* list, const Expr* name) {
    if (!is_list(list)) return NULL;
    for (size_t i = 0; i < list->data.function.arg_count; i++) {
        Expr* r = list->data.function.args[i];
        if (is_option_rule(r) && opt_name_eq(r->data.function.args[0], name))
            return expr_copy(r->data.function.args[1]);
        if (is_list(r)) {
            Expr* v = lookup_value(r, name);
            if (v) return v;
        }
    }
    return NULL;
}

/* First matching whole rule (copied), else NULL; nested lists as above. */
static Expr* lookup_rule(const Expr* list, const Expr* name) {
    if (!is_list(list)) return NULL;
    for (size_t i = 0; i < list->data.function.arg_count; i++) {
        Expr* r = list->data.function.args[i];
        if (is_option_rule(r) && opt_name_eq(r->data.function.args[0], name))
            return expr_copy(r);
        if (is_list(r)) {
            Expr* v = lookup_rule(r, name);
            if (v) return v;
        }
    }
    return NULL;
}

/* The option list for an object as a NEW List (never NULL):
 *   symbol   -> a copy of its registered defaults (or {});
 *   compound -> the option rules explicitly present in its arguments;
 *   other    -> {}. */
static Expr* options_of_object(const Expr* obj) {
    if (!obj) return empty_list();
    if (obj->type == EXPR_SYMBOL) {
        Expr* stored = symtab_get_options(obj->data.symbol.name);
        return is_list(stored) ? expr_copy(stored) : empty_list();
    }
    if (obj->type == EXPR_FUNCTION) {
        size_t n = obj->data.function.arg_count;
        Expr** items = malloc(sizeof(Expr*) * (n ? n : 1));
        size_t k = 0;
        for (size_t i = 0; i < n; i++) {
            Expr* a = obj->data.function.args[i];
            if (is_option_rule(a)) items[k++] = expr_copy(a);
        }
        Expr* l = list_from(items, k);
        free(items);
        return l;
    }
    return empty_list();
}

/* ---------- Options ---------- */

Expr* builtin_options(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    if (n < 1 || n > 2) return NULL;

    Expr* obj = res->data.function.args[0];
    /* an Association's rules are its entries, not options */
    Expr* full = is_association(obj) ? list_from(NULL, 0) : options_of_object(obj);
    if (n == 1) return full;

    /* Options[obj, name] / Options[obj, {names}] -> list of selected rules. */
    Expr* sel = res->data.function.args[1];
    Expr** items;
    size_t k = 0;
    if (is_list(sel)) {
        size_t m = sel->data.function.arg_count;
        items = malloc(sizeof(Expr*) * (m ? m : 1));
        for (size_t i = 0; i < m; i++) {
            Expr* r = lookup_rule(full, sel->data.function.args[i]);
            if (r) items[k++] = r;
        }
    } else {
        items = malloc(sizeof(Expr*) * 1);
        Expr* r = lookup_rule(full, sel);
        if (r) items[k++] = r;
    }
    expr_free(full);
    Expr* out = list_from(items, k);
    free(items);
    return out;
}

/* ---------- SetOptions ---------- */

/* Append the option rules of one SetOptions argument to *rv: a rule, or a
 * (nested) list of rules -- SetOptions[s, {a -> 1, b -> 2}].  False on
 * anything else. */
static bool so_collect_rules(const Expr* a, const Expr*** rv, size_t* rn, size_t* rcap) {
    if (is_option_rule(a)) {
        if (*rn == *rcap) { *rcap = *rcap ? 2 * *rcap : 8; *rv = realloc(*rv, sizeof(Expr*) * *rcap); }
        (*rv)[(*rn)++] = a;
        return true;
    }
    if (is_list(a)) {
        for (size_t i = 0; i < a->data.function.arg_count; i++)
            if (!so_collect_rules(a->data.function.args[i], rv, rn, rcap)) return false;
        return true;
    }
    return false;
}

/* Set the rules r[0..rn) on symbol sym and return its new Options[sym], or
 * NULL (and leave it unchanged) when a rule names an option it lacks. */
static Expr* so_set_one(const char* sym, const Expr** r, size_t rn) {
    options_track_before_set(sym);   /* a builtin keeps its defaults (below) */
    /* Working copy of the current options as a flat vector of rule copies. */
    Expr* cur = symtab_get_options(sym);
    size_t cn = is_list(cur) ? cur->data.function.arg_count : 0;
    Expr** work = malloc(sizeof(Expr*) * (cn ? cn : 1));
    size_t wn = 0;
    for (size_t i = 0; i < cn; i++) work[wn++] = expr_copy(cur->data.function.args[i]);

    for (size_t i = 0; i < rn; i++) {
        Expr* nm = r[i]->data.function.args[0];
        size_t idx = (size_t)-1;
        for (size_t j = 0; j < wn; j++) {
            if (opt_name_eq(work[j]->data.function.args[0], nm)) { idx = j; break; }
        }
        if (idx == (size_t)-1) {                  /* SetOptions can't add options */
            const char* nms = opt_name_text(nm);
            mth_message("SetOptions", "optnf", "%s is not a known option for %s.", nms ? nms : "?", sym);
            for (size_t j = 0; j < wn; j++) expr_free(work[j]);
            free(work);
            return NULL;
        }
        expr_free(work[idx]);
        work[idx] = expr_copy((Expr*)r[i]);       /* preserve position, take new value */
    }

    Expr* newlist = list_from(work, wn);
    free(work);
    symtab_set_options(sym, newlist);             /* store (ownership transferred) */
    eval_clock_bump();                            /* options changed: drop eval cache */
    return expr_copy(symtab_get_options(sym));    /* the new Options[s] */
}

/* SetOptions[s, r1, r2, ...], SetOptions[s, {r1, r2, ...}], and
 * SetOptions[{s1, s2, ...}, rules] -- the last sets the rules on every
 * symbol and returns the list of their new Options, as the reference does
 * (FeynCalc: SetOptions[{B1, B00, B11}, BReduce -> False]). */
Expr* builtin_setoptions(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    if (n < 1) return NULL;

    Expr* sobj = res->data.function.args[0];
    if (sobj->type != EXPR_SYMBOL && !is_list(sobj)) return NULL;
    if (is_list(sobj)) {
        for (size_t i = 0; i < sobj->data.function.arg_count; i++)
            if (sobj->data.function.args[i]->type != EXPR_SYMBOL) return NULL;
    }

    const Expr** r = NULL;
    size_t rn = 0, rcap = 0;
    for (size_t i = 1; i < n; i++) {
        if (!so_collect_rules(res->data.function.args[i], &r, &rn, &rcap)) {   /* malformed argument */
            free(r);
            return NULL;
        }
    }

    Expr* out;
    if (sobj->type == EXPR_SYMBOL) {
        out = so_set_one(sobj->data.symbol.name, r, rn);
    } else {
        size_t m = sobj->data.function.arg_count;
        Expr** items = malloc(sizeof(Expr*) * (m ? m : 1));
        /* All or nothing: when one symbol refuses an option the call stays
         * unevaluated, so the symbols set before it are put back -- g kept
         * a -> 99 while SetOptions[{g, h}, a -> 99] came back unevaluated
         * (audit SetOptions#1). */
        Expr** saved = malloc(sizeof(Expr*) * (m ? m : 1));
        size_t k = 0;                    /* symbols visited, the failing one included */
        bool ok = true;
        for (; k < m && ok; k++) {
            const char* si = sobj->data.function.args[k]->data.symbol.name;
            Expr* cur = symtab_get_options(si);
            saved[k] = cur ? expr_copy(cur) : NULL;
            items[k] = so_set_one(si, r, rn);
            if (!items[k]) ok = false;
        }
        if (ok) {
            out = list_from(items, m);
            for (size_t i = 0; i < m; i++) if (saved[i]) expr_free(saved[i]);
        } else {
            for (size_t i = 0; i < k; i++) {
                if (items[i]) {          /* set before the failure: restore */
                    symtab_set_options(sobj->data.function.args[i]->data.symbol.name, saved[i]);
                    expr_free(items[i]);
                } else if (saved[i]) {
                    expr_free(saved[i]);
                }
            }
            eval_clock_bump();
            out = NULL;
        }
        free(saved);
        free(items);
    }
    free(r);
    return out;
}

/* ---------- SetOptions on a builtin ----------
 *
 * A builtin written in C parses the options present in its call and falls
 * back to defaults compiled into its parser; it never reads Options[head].
 * So SetOptions[FindMinimum, MaxIterations -> 3] changed Options[FindMinimum]
 * and nothing else.  Rather than teach ~150 parsers to consult the stored
 * list, the evaluator supplies it: while a builtin head has a stored option
 * that differs from its registered default, a call of the head that does not
 * name that option is handed to the builtin with the option appended
 * (eval.c, step 5; options_inject_call / options_inject_finish below).
 *
 *   Snapshot.  The first SetOptions on a builtin head (or Options[h] = ...
 *   on an unprotected one) keeps a copy of its options as they stood -- the
 *   registered defaults, since nothing else writes them -- and marks the
 *   SymbolDef SYMTAB_OPT_TRACKED.  Lazily, so every registration site (there
 *   are ~40 besides options_register_defaults) is covered without a hook.
 *
 *   Flag.  Every later store (symtab_set_options) recomputes the list of
 *   stored rules that differ from the snapshot (expr_eq on the whole rule, so
 *   a :> for a -> also counts) and sets SYMTAB_OPT_MODIFIED while it is
 *   non-empty.  SetOptions back to the defaults clears it, and the head is on
 *   the plain path again.
 *
 *   Dispatch.  Only a MODIFIED head pays anything: one byte test, in the line
 *   the builtin path already reads.  The call is copied (refcount bumps) with
 *   the modified options the call does not name appended after its
 *   arguments; explicit options therefore win.  The copy is the builtin's;
 *   the original call is what an unevaluated result, a message or a trace
 *   shows -- an injected option never appears in output.
 *
 * User-level calls only.  A call made by a builtin's C code (g_builtin_depth)
 * or by a library rule's right-hand side -- a src/internal .m definition, read
 * at startup (Rule.library, g_eval_library in eval.h) -- keeps the defaults the
 * library was written for: after SetOptions[Map, Heads -> True], the Map calls
 * inside FullSimplify, RSolve and LaplaceTransform mapped over heads, and
 * Simplify[3] was 0 after SetOptions[Factor, Modulus -> 3].
 *
 * Not injected:
 *   - heads that read Options[head] themselves (OPT_SELF_READERS): they
 *     honour SetOptions already, and for some an explicit option outranks a
 *     positional argument (CornerFilter[img, r, "Harris"] with a stored
 *     Method), so injecting would change the answer.  They are snapshotted
 *     all the same, and read through options_effective, which gives a
 *     library-internal call the snapshot: SetOptions[ReplaceRepeated,
 *     MaxIterations -> 1] reached the //. inside Simplify, Integrate and
 *     DSolve;
 *   - a call with no more arguments than an operator form of the head takes
 *     (Map[f], Cases[patt]): appending an option would turn the
 *     operator into a data argument;
 *   - a call with no arguments (RandomReal[]).
 *
 * A builtin's internal C-to-C call (NMaximize driving NMinimize's engine,
 * FindFit driving FindMinimum's) does not go through the evaluator and sees
 * only what its caller passes. */

/* Heads whose C code reads Options[head] for an option the call omits (the
 * symtab_get_options / options_extract sites), so SetOptions already works. */
static const char* const OPT_SELF_READERS[] = {
    "ReplaceRepeated",                                   /* replace.c */
    "StringMatchQ", "StringContainsQ", "StringFreeQ",    /* strings/regex */
    "StringStartsQ", "StringEndsQ", "StringCases", "StringCount",
    "StringPosition", "StringReplace", "StringDelete", "StringReplaceList",
    "StringSplit", "StringTrim",                         /* strings */
    "FileNameJoin", "FileNameSplit", "FileNames",        /* files.c */
    "Dialog", "RootReduce", "Refine", "NumberForm",
    "Compile",                                           /* compiled_function.c */
    "CornerFilter", "ImageCorners", "RandomImage",       /* options_extract */
    "Read", "ReadList", "ArrayPad", "ListGradient", "FunctionInterpolation",
};

/* Heads with a one-argument operator form that is not in the opform table
 * (their builtin curries the call itself): Cases[patt] is an operator. */
static const char* const OPT_OWN_OPFORMS[] = {
    "Cases", "Count", "DeleteCases", "MemberQ", "FirstPosition", "MapAll",
};

typedef struct {
    SymbolDef* def;
    Expr* snapshot;     /* the options before the first SetOptions (owned) */
    Expr* injected;     /* List of the stored rules that differ, or NULL */
    size_t min_args;    /* fewest call arguments that get options appended */
    int self_reader;    /* reads Options[head] itself: never injected */
} OptTrack;

static OptTrack* g_opt_track = NULL;
static size_t g_opt_track_n = 0, g_opt_track_cap = 0;
static unsigned long g_opt_inject_calls = 0;     /* calls given stored options */
static unsigned long g_opt_inject_retries = 0;   /* ... that declined silently */

static OptTrack* opt_track_find(const SymbolDef* d) {
    for (size_t i = 0; i < g_opt_track_n; i++)
        if (g_opt_track[i].def == d) return &g_opt_track[i];
    return NULL;
}

static bool name_in(const char* nm, const char* const* tab, size_t n) {
    for (size_t i = 0; i < n; i++)
        if (strcmp(nm, tab[i]) == 0) return true;
    return false;
}

/* The bare option name of a rule's left side (context stripped), or NULL. */
static const char* rule_key(const Expr* r) {
    if (!is_option_rule(r)) return NULL;
    const char* s = opt_name_text(r->data.function.args[0]);
    return s ? strip_context(s) : NULL;
}

void options_track_before_set(const char* sym) {
    SymbolDef* d = symtab_lookup(sym);
    if (!d || !d->builtin_func || (d->options_state & SYMTAB_OPT_TRACKED)) return;
    if (!is_list(d->default_options) || d->default_options->data.function.arg_count == 0) return;
    if (g_opt_track_n == g_opt_track_cap) {
        g_opt_track_cap = g_opt_track_cap ? 2 * g_opt_track_cap : 16;
        g_opt_track = realloc(g_opt_track, g_opt_track_cap * sizeof *g_opt_track);
    }
    OptTrack* t = &g_opt_track[g_opt_track_n++];
    t->def = d;
    t->snapshot = expr_copy(d->default_options);
    t->injected = NULL;
    t->self_reader = name_in(sym, OPT_SELF_READERS, sizeof OPT_SELF_READERS / sizeof *OPT_SELF_READERS);
    size_t ops = opform_max_ops(d->symbol_name);
    if (name_in(sym, OPT_OWN_OPFORMS, sizeof OPT_OWN_OPFORMS / sizeof *OPT_OWN_OPFORMS) && ops < 1)
        ops = 1;
    t->min_args = ops + 1;
    d->options_state |= SYMTAB_OPT_TRACKED;
}

void options_tracked_refresh(SymbolDef* d) {
    OptTrack* t = opt_track_find(d);
    if (!t) { d->options_state = 0; return; }
    if (t->injected) { expr_free(t->injected); t->injected = NULL; }
    d->options_state &= (uint8_t)~(SYMTAB_OPT_MODIFIED | SYMTAB_OPT_SELFREAD);
    Expr* cur = d->default_options;
    if (!is_list(cur)) return;
    size_t cn = cur->data.function.arg_count, k = 0;
    Expr** diff = malloc(sizeof(Expr*) * (cn ? cn : 1));
    for (size_t i = 0; i < cn; i++) {
        Expr* c = cur->data.function.args[i];
        const char* key = rule_key(c);
        if (!key) continue;
        const Expr* s = NULL;
        for (size_t j = 0; j < t->snapshot->data.function.arg_count && !s; j++) {
            const char* sk = rule_key(t->snapshot->data.function.args[j]);
            if (sk && strcmp(sk, key) == 0) s = t->snapshot->data.function.args[j];
        }
        if (!s || !expr_eq(c, s)) diff[k++] = expr_copy(c);
    }
    if (k) {
        t->injected = list_from(diff, k);
        d->options_state |= t->self_reader ? SYMTAB_OPT_SELFREAD : SYMTAB_OPT_MODIFIED;
    }
    free(diff);
}

void options_tracked_forget(SymbolDef* d) {
    d->options_state = 0;
    for (size_t i = 0; i < g_opt_track_n; i++) {
        if (g_opt_track[i].def != d) continue;
        expr_free(g_opt_track[i].snapshot);
        if (g_opt_track[i].injected) expr_free(g_opt_track[i].injected);
        g_opt_track[i] = g_opt_track[--g_opt_track_n];
        return;
    }
}

/* Does `call` name option `key` (a top-level rule, or one in a list of
 * rules among its arguments)? */
static bool call_names_option(const Expr* call, const char* key) {
    for (size_t i = 0; i < call->data.function.arg_count; i++) {
        const Expr* a = call->data.function.args[i];
        const char* k = rule_key(a);
        if (k && strcmp(k, key) == 0) return true;
        if (is_list(a)) {
            for (size_t j = 0; j < a->data.function.arg_count; j++) {
                k = rule_key(a->data.function.args[j]);
                if (k && strcmp(k, key) == 0) return true;
            }
        }
    }
    return false;
}

Expr* options_inject_call(SymbolDef* d, const Expr* call, size_t* ninj) {
    *ninj = 0;
    OptTrack* t = opt_track_find(d);
    if (!t || !t->injected || call->type != EXPR_FUNCTION) return NULL;
    size_t n = call->data.function.arg_count;
    if (n < t->min_args) return NULL;
    size_t m = t->injected->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * (n + m));
    for (size_t i = 0; i < n; i++) args[i] = expr_copy(call->data.function.args[i]);
    size_t k = n;
    for (size_t i = 0; i < m; i++) {
        Expr* r = t->injected->data.function.args[i];
        if (!call_names_option(call, rule_key(r))) args[k++] = expr_copy(r);
    }
    if (k == n) {                                  /* the call names them all */
        for (size_t i = 0; i < n; i++) expr_free(args[i]);
        free(args);
        return NULL;
    }
    Expr* out = expr_new_function(expr_copy(call->data.function.head), args, k);
    free(args);
    *ninj = k - n;
    g_opt_inject_calls++;
    return out;
}

/* Is `ret` the call `call` given back with the `ninj` injected options
 * appended -- a builtin that answers its own call unevaluated? */
static bool inject_echo(const OptTrack* t, const Expr* call, size_t ninj, const Expr* ret) {
    if (ret->type != EXPR_FUNCTION || !expr_eq(ret->data.function.head, call->data.function.head))
        return false;
    size_t n = call->data.function.arg_count;
    if (ret->data.function.arg_count != n + ninj) return false;
    for (size_t i = 0; i < n; i++)
        if (!expr_eq(ret->data.function.args[i], call->data.function.args[i])) return false;
    for (size_t i = n; i < n + ninj; i++) {
        bool found = false;
        for (size_t j = 0; j < t->injected->data.function.arg_count && !found; j++)
            found = expr_eq(ret->data.function.args[i], t->injected->data.function.args[j]);
        if (!found) return false;
    }
    return true;
}

Expr* options_inject_finish(SymbolDef* d, Expr* call, size_t ninj, Expr* ret,
                            unsigned long msg_before) {
    OptTrack* t = opt_track_find(d);
    if (ret && t && inject_echo(t, call, ninj, ret)) {
        expr_free(ret);
        ret = NULL;
    }
    /* Declined without a word: the call may be one the builtin reads
     * differently with a trailing option (a form this layer cannot tell from
     * a full call).  Answer the call as written, as before SetOptions.  A
     * decline that printed a message rejected the call, and an abort is
     * not a decline; neither is retried. */
    if (!ret && mth_msg_fired_count() == msg_before && !eval_abort_raised()) {
        g_opt_inject_retries++;
        ret = d->builtin_func(call);
    }
    return ret;
}

Expr* options_effective(const char* head) {
    Expr* cur = symtab_get_options(head);           /* records the read */
    SymbolDef* d = symtab_lookup(head);
    if (!d || !(d->options_state & (SYMTAB_OPT_SELFREAD | SYMTAB_OPT_MODIFIED))) return cur;
    /* A head on the injection path (MODIFIED) is handed its stored options by
     * the evaluator at user level, so what it reads itself is the defaults. */
    if ((d->options_state & SYMTAB_OPT_SELFREAD) && eval_call_is_user_level(d)) return cur;
    OptTrack* t = opt_track_find(d);
    return t ? t->snapshot : cur;
}

unsigned long options_inject_count(void) { return g_opt_inject_calls; }
unsigned long options_inject_retry_count(void) { return g_opt_inject_retries; }

/* ---------- OptionValue ---------- */

/* Look up `name` in the defaults derived from `f`, where f may be Automatic
 * (no defaults), a symbol (-> its Options), a single rule, or a list of
 * symbols/rules. First specification wins. Returns a copied RHS, or NULL. */
static Expr* defaults_lookup(const Expr* f, const Expr* name) {
    if (!f) return NULL;
    if (f->type == EXPR_SYMBOL) {
        if (f->data.symbol.name == SYM_Automatic) return NULL;
        return lookup_value(symtab_get_options(f->data.symbol.name), name);
    }
    if (is_option_rule(f)) {
        if (opt_name_eq(f->data.function.args[0], name))
            return expr_copy(f->data.function.args[1]);
        return NULL;
    }
    if (is_list(f)) {
        for (size_t i = 0; i < f->data.function.arg_count; i++) {
            Expr* v = defaults_lookup(f->data.function.args[i], name);
            if (v) return v;
        }
    }
    return NULL;
}

/* Resolve `name`: explicit options first, then defaults derived from f. */
static Expr* ov_resolve(const Expr* f, const Expr* opts, const Expr* name) {
    if (opts) {
        if (is_list(opts)) {
            Expr* v = lookup_value(opts, name);
            if (v) return v;
        } else if (is_option_rule(opts)) {
            if (opt_name_eq(opts->data.function.args[0], name))
                return expr_copy(opts->data.function.args[1]);
        }
    }
    return defaults_lookup(f, name);
}

Expr* builtin_optionvalue(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t n = res->data.function.arg_count;
    Expr** a = res->data.function.args;

    const Expr* f = NULL;
    const Expr* opts = NULL;
    const Expr* name = NULL;
    bool hold = false;

    if (n == 1) {
        /* OptionValue[name] only resolves inside a rule (handled by the
         * inject pass). At top level there is no context -> leave it alone. */
        return NULL;
    } else if (n == 2) {
        f = a[0]; name = a[1];
    } else if (n == 3) {
        f = a[0]; opts = a[1]; name = a[2];
    } else if (n == 4) {
        f = a[0]; opts = a[1]; name = a[2];
        if (!(a[3]->type == EXPR_SYMBOL && a[3]->data.symbol.name == SYM_Hold)) return NULL;
        hold = true;
    } else {
        return NULL;
    }

    /* OptionValue[f, ..., {n1, n2, ...}] gives the list of the values; one
     * unknown name leaves the whole call unevaluated (audit OptionValue#1). */
    if (is_list(name)) {
        size_t m = name->data.function.arg_count;
        Expr** vals = malloc(sizeof(Expr*) * (m ? m : 1));
        for (size_t i = 0; i < m; i++) {
            const Expr* ni = name->data.function.args[i];
            vals[i] = (ni->type == EXPR_SYMBOL || ni->type == EXPR_STRING)
                          ? ov_resolve(f, opts, ni) : NULL;
            if (!vals[i]) {
                for (size_t j = 0; j < i; j++) expr_free(vals[j]);
                free(vals);
                return NULL;
            }
            if (hold) vals[i] = expr_new_function(expr_new_symbol(SYM_Hold), &vals[i], 1);
        }
        Expr* out = list_from(vals, m);
        free(vals);
        return out;
    }

    if (!(name->type == EXPR_SYMBOL || name->type == EXPR_STRING)) return NULL;

    Expr* val = ov_resolve(f, opts, name);
    if (!val && n == 2 && f->type == EXPR_SYMBOL) {
        /* OptionValue[f, name] with no such default: ::optnf and the name
         * itself (audit OptionValue#2). */
        char* ns = expr_to_string_outputform((Expr*)name);
        mth_message("OptionValue", "optnf", "Option name %s not found in defaults for %s.",
                    ns ? ns : "", context_display_name(f->data.symbol.name));
        free(ns);
        return name->type == EXPR_STRING ? expr_new_symbol(name->data.string)
                                         : expr_copy((Expr*)name);
    }
    if (!val) return NULL;                         /* unknown option: leave unevaluated */

    if (hold) {
        Expr** h = malloc(sizeof(Expr*));
        h[0] = val;
        Expr* r = expr_new_function(expr_new_symbol(SYM_Hold), h, 1);
        free(h);
        return r;
    }
    return val;
}

/* Functional rewrite of OptionValue nodes inside a fired rule's RHS. Returns a
 * NEW tree; the input is never mutated (replace_bindings output may share
 * refcounted nodes with the stored rule template).
 *
 * Only the path down to each OptionValue is rebuilt; every other subtree is
 * shared by reference.  Rebuilding all of it copied the arguments bound into
 * the body too -- a 50,000-term sum passed to f[x_, OptionsPattern[]] was
 * re-created node by node on every call, and the fresh nodes, carrying no
 * fixed-point stamps, were all evaluated again (FeynCalc's FCTraceExpand:
 * 0.17 s per call on such a sum). */
static Expr* ov_inject_rec(const Expr* e, const char* head_sym, const Expr* opts) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;          /* unchanged */

    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;

    if (h && h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_OptionValue
        && (n == 1 || n == 2)) {
        Expr** na = malloc(sizeof(Expr*) * 3);
        if (n == 1) {                              /* [name] -> [head, opts, name] */
            na[0] = expr_new_symbol(head_sym);
            na[1] = expr_copy((Expr*)opts);
            na[2] = expr_copy(e->data.function.args[0]);
        } else {                                   /* [f, name] -> [f, opts, name] */
            na[0] = expr_copy(e->data.function.args[0]);
            na[1] = expr_copy((Expr*)opts);
            na[2] = expr_copy(e->data.function.args[1]);
        }
        Expr* r = expr_new_function(expr_new_symbol(SYM_OptionValue), na, 3);
        free(na);
        return r;
    }

    Expr* new_head = ov_inject_rec(h, head_sym, opts);
    Expr** na = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* ai = ov_inject_rec(e->data.function.args[i], head_sym, opts);
        if (!ai) continue;
        if (!na) {
            na = malloc(sizeof(Expr*) * n);
            for (size_t j = 0; j < n; j++) na[j] = NULL;
        }
        na[i] = ai;
    }
    if (!new_head && !na) return NULL;
    if (!na && n > 0) {
        na = malloc(sizeof(Expr*) * n);
        for (size_t j = 0; j < n; j++) na[j] = NULL;
    }
    for (size_t i = 0; i < n; i++)
        if (!na[i]) na[i] = expr_copy(e->data.function.args[i]);
    Expr* r = expr_new_function(new_head ? new_head : expr_copy((Expr*)h), na, n);
    if (na) free(na);
    return r;
}

Expr* optionvalue_inject_context(const Expr* e, const char* head_sym,
                                 const Expr* opts) {
    if (!e) return NULL;
    Expr* r = ov_inject_rec(e, head_sym, opts);
    return r ? r : expr_copy((Expr*)e);
}

/* ====================================================================
 * Default-options registry (comprehensive sweep).
 *
 * One readable table mirroring the hardcoded C defaults of every
 * option-accepting builtin. Values are written in their Wolfram surface
 * form (sentinels like -1 become Automatic, machine precision becomes
 * MachinePrecision, ...). Keep in sync with each builtin's parser.
 * ==================================================================== */

typedef struct { Expr** items; size_t n, cap; } OptBuf;
static void ob_init(OptBuf* b) { b->cap = 8; b->n = 0; b->items = malloc(b->cap * sizeof(Expr*)); }
static void ob_add(OptBuf* b, Expr* rule) {
    if (b->n == b->cap) { b->cap *= 2; b->items = realloc(b->items, b->cap * sizeof(Expr*)); }
    b->items[b->n++] = rule;
}
static void ob_commit(OptBuf* b, const char* fname) {
    Expr* l = list_from(b->items, b->n);
    free(b->items);
    symtab_set_options(fname, l);
}

static Expr* rule2(Expr* name, Expr* val) {
    Expr** ra = malloc(2 * sizeof(Expr*));
    ra[0] = name; ra[1] = val;
    Expr* r = expr_new_function(expr_new_symbol(SYM_Rule), ra, 2);
    free(ra);
    return r;
}
static Expr* r_sym(const char* nm, const char* val) { return rule2(expr_new_symbol(nm), expr_new_symbol(val)); }
static Expr* r_int(const char* nm, long v)          { return rule2(expr_new_symbol(nm), expr_new_integer(v)); }
static Expr* r_real(const char* nm, double v)       { return rule2(expr_new_symbol(nm), expr_new_real(v)); }
static Expr* r_str(const char* nm, const char* val) { return rule2(expr_new_symbol(nm), expr_new_string(val)); }
/* name -> {} (e.g. D's NonConstants default). */
static Expr* r_list0(const char* nm) { return rule2(expr_new_symbol(nm), empty_list()); }
/* {x} — for an option whose value is itself a list of sub-option rules
 * (Compile's RuntimeOptions). */
static Expr* list1(Expr* x) {
    Expr** a = malloc(sizeof(Expr*));
    a[0] = x;
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), a, 1);
    free(a);
    return l;
}
/* name -> {"s1", "s2"} (e.g. NumberForm's NumberSigns / NumberPadding). */
static Expr* r_list2_str(const char* nm, const char* s1, const char* s2) {
    Expr** a = malloc(2 * sizeof(Expr*));
    a[0] = expr_new_string(s1); a[1] = expr_new_string(s2);
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), a, 2);
    free(a);
    return rule2(expr_new_symbol(nm), l);
}
/* name -> {i1, i2} (e.g. NumberForm's ScientificNotationThreshold). */
static Expr* r_list2_int(const char* nm, long i1, long i2) {
    Expr** a = malloc(2 * sizeof(Expr*));
    a[0] = expr_new_integer(i1); a[1] = expr_new_integer(i2);
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), a, 2);
    free(a);
    return rule2(expr_new_symbol(nm), l);
}

static void parametric3d_defaults(OptBuf* b) {
    ob_init(b);
    ob_add(b, r_sym("Axes", "True"));
    ob_add(b, r_sym("ColorFunction", "Automatic"));
    ob_add(b, r_sym("ColorFunctionScaling", "True"));
    ob_add(b, r_sym("Lighting", "Automatic"));
    ob_add(b, r_sym("MaxPlotPoints", "Infinity"));
    ob_add(b, r_int("MaxRecursion", 6));
    ob_add(b, r_sym("Mesh", "Automatic"));
    ob_add(b, r_sym("MeshStyle", "Automatic"));
    ob_add(b, r_sym("PlotLegends", "None"));
    ob_add(b, r_int("PlotPoints", 25));
    ob_add(b, r_sym("PlotRange", "Automatic"));
    ob_add(b, r_sym("PlotStyle", "Automatic"));
    ob_add(b, r_sym("RegionFunction", "None"));
}

void options_register_defaults(void) {
    OptBuf b;

    /* ---- Numerical calculus ---- */
    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_sym("AccuracyGoal", "MachinePrecision"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_add(&b, r_sym("MaxRecursion", "Automatic"));
    ob_add(&b, r_int("MinRecursion", 0));
    ob_add(&b, r_sym("MaxPoints", "Automatic"));
    ob_add(&b, r_sym("Exclusions", "None"));
    ob_add(&b, r_sym("Compiled", "Automatic"));
    ob_add(&b, r_sym("EvaluationMonitor", "None"));
    ob_commit(&b, "NIntegrate");

    /* ---- Fourier transforms ---- FourierParameters -> {a, b}, default {0, 1}.
     * No r_* helper builds an int-list value, so construct {0,1} by hand. */
    {
        Expr** fp = malloc(2 * sizeof(Expr*));
        fp[0] = expr_new_integer(0);
        fp[1] = expr_new_integer(1);
        Expr* fplist = expr_new_function(expr_new_symbol(SYM_List), fp, 2);
        free(fp);
        ob_init(&b);
        ob_add(&b, rule2(expr_new_symbol(SYM_FourierParameters), fplist));
        ob_commit(&b, "Fourier");
    }
    {
        Expr** fp = malloc(2 * sizeof(Expr*));
        fp[0] = expr_new_integer(0);
        fp[1] = expr_new_integer(1);
        Expr* fplist = expr_new_function(expr_new_symbol(SYM_List), fp, 2);
        free(fp);
        ob_init(&b);
        ob_add(&b, rule2(expr_new_symbol(SYM_FourierParameters), fplist));
        ob_commit(&b, "InverseFourier");
    }

    /* ---- ListGradient (finite-difference numerical gradient) ---- */
    ob_init(&b);
    ob_add(&b, r_str("Method", "Centered"));
    ob_add(&b, r_int("DifferenceOrder", 2));
    ob_add(&b, r_sym("WindowLength", "Automatic"));
    ob_add(&b, r_sym("Axis", "All"));
    ob_commit(&b, "ListGradient");

    /* ---- Number theory ---- */
    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    {   /* ProgressReporting :> $ProgressReporting (accepted,
         * no progress is reported) */
        Expr** ra = malloc(2 * sizeof(Expr*));
        ra[0] = expr_new_symbol(SYM_ProgressReporting);
        ra[1] = expr_new_symbol("$ProgressReporting");
        ob_add(&b, expr_new_function(expr_new_symbol(SYM_RuleDelayed), ra, 2));
        free(ra);
    }
    ob_commit(&b, "PrimePi");

    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_int("NSumTerms", 15));
    ob_add(&b, r_sym("NSumExtraTerms", "Automatic"));
    ob_add(&b, r_int("WynnDegree", 1));
    ob_add(&b, r_sym("VerifyConvergence", "True"));
    ob_add(&b, r_sym("AccuracyGoal", "MachinePrecision"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_add(&b, r_sym("Compiled", "Automatic"));        /* accepted, ignored */
    ob_add(&b, r_sym("EvaluationMonitor", "None"));
    ob_commit(&b, "NSum");

    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_int("NProductFactors", 15));
    ob_add(&b, r_sym("NProductExtraFactors", "Automatic"));
    ob_add(&b, r_int("WynnDegree", 1));
    ob_add(&b, r_sym("VerifyConvergence", "True"));
    ob_add(&b, r_sym("AccuracyGoal", "MachinePrecision"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_commit(&b, "NProduct");

    ob_init(&b);
    ob_add(&b, r_real("Radius", 0.01));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_sym("AccuracyGoal", "MachinePrecision"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_add(&b, r_int("MaxRecursion", 10));
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_commit(&b, "NResidue");

    /* NLimit: Method -> Automatic (the best-of-extrapolations default that
     * runs when no Method is given; an explicit EulerSum is Richardson alone)
     * and Scale -> Automatic (the unit ladder with retries off a singular
     * sample point, which an explicit Scale disables) are what a call without
     * options does, so they are the defaults; the reference's EulerSum, 1 and
     * Terms -> 7 are accepted values with their own meaning here. */
    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("Direction", "Automatic"));
    ob_add(&b, r_sym("Scale", "Automatic"));
    ob_add(&b, r_int("Terms", 13));
    ob_add(&b, r_int("WynnDegree", 1));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_sym("AccuracyGoal", "MachinePrecision"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_commit(&b, "NLimit");

    /* ND: Scale -> 1, as in the reference (Automatic is still read as 1). */
    ob_init(&b);
    ob_add(&b, r_sym("Method", "EulerSum"));
    ob_add(&b, r_int("Scale", 1));
    ob_add(&b, r_int("Terms", 7));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_sym("AccuracyGoal", "MachinePrecision"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_commit(&b, "ND");

    ob_init(&b);
    ob_add(&b, r_real("Radius", 1.0));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_sym("AccuracyGoal", "MachinePrecision"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_commit(&b, "NSeries");

    /* ---- Numerical root-finding / solving ---- */
    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_int("MaxIterations", 100));
    /* the reference's spellings; both goals resolve to WorkingPrecision / 2 */
    ob_add(&b, r_sym("AccuracyGoal", "Automatic"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_add(&b, r_int("DampingFactor", 1));
    ob_add(&b, r_sym("Jacobian", "Automatic"));
    ob_add(&b, r_sym("EvaluationMonitor", "None"));
    ob_add(&b, r_sym("StepMonitor", "None"));
    ob_add(&b, r_sym("Compiled", "Automatic"));
    ob_commit(&b, "FindRoot");

    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_sym("MaxIterations", "Automatic"));
    ob_add(&b, r_sym("AccuracyGoal", "Automatic"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_add(&b, r_sym("Gradient", "Automatic"));
    ob_add(&b, r_sym("EvaluationMonitor", "None"));
    ob_add(&b, r_sym("StepMonitor", "None"));
    ob_add(&b, r_sym("Compiled", "Automatic"));
    {   /* PerformanceGoal :> $PerformanceGoal (accepted; one search) */
        Expr** ra = malloc(2 * sizeof(Expr*));
        ra[0] = expr_new_symbol(SYM_PerformanceGoal);
        ra[1] = expr_new_symbol("$PerformanceGoal");
        ob_add(&b, expr_new_function(expr_new_symbol(SYM_RuleDelayed), ra, 2));
        free(ra);
    }
    ob_commit(&b, "FindMinimum");

    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_sym("MaxIterations", "Automatic"));
    ob_add(&b, r_sym("AccuracyGoal", "Automatic"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_add(&b, r_sym("Gradient", "Automatic"));
    ob_add(&b, r_sym("EvaluationMonitor", "None"));
    ob_add(&b, r_sym("StepMonitor", "None"));
    ob_add(&b, r_sym("Compiled", "Automatic"));
    {   /* PerformanceGoal :> $PerformanceGoal (accepted; one search) */
        Expr** ra = malloc(2 * sizeof(Expr*));
        ra[0] = expr_new_symbol(SYM_PerformanceGoal);
        ra[1] = expr_new_symbol("$PerformanceGoal");
        ob_add(&b, expr_new_function(expr_new_symbol(SYM_RuleDelayed), ra, 2));
        free(ra);
    }
    ob_commit(&b, "FindMaximum");

    /* ---- Numerical global optimization ---- */
    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_sym("MaxIterations", "Automatic"));
    ob_add(&b, r_sym("AccuracyGoal", "Automatic"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_add(&b, r_sym("EvaluationMonitor", "None"));
    ob_add(&b, r_sym("StepMonitor", "None"));
    ob_commit(&b, "NMinimize");

    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_sym("MaxIterations", "Automatic"));
    ob_add(&b, r_sym("AccuracyGoal", "Automatic"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_add(&b, r_sym("EvaluationMonitor", "None"));
    ob_add(&b, r_sym("StepMonitor", "None"));
    ob_commit(&b, "NMaximize");

    /* ---- Exact (symbolic) global optimization ---- */
    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_int("TimeConstraint", 30));   /* seconds per internal probe */
    ob_commit(&b, "Minimize");

    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_int("TimeConstraint", 30));   /* seconds per internal probe */
    ob_commit(&b, "Maximize");

    /* NRoots has no WorkingPrecision (nor has the reference's): the table
     * listed one the parser never knew, so NRoots[p, x, WorkingPrecision ->
     * MachinePrecision] stayed unevaluated.  StepMonitor is the reference's. */
    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("MaxIterations", "Automatic"));
    ob_add(&b, r_sym("AccuracyGoal", "MachinePrecision"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_add(&b, r_sym("StepMonitor", "None"));
    ob_commit(&b, "NRoots");

    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("MaxRoots", "Automatic"));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_add(&b, r_sym("VerifySolutions", "Automatic"));
    ob_add(&b, r_sym("AccuracyGoal", "MachinePrecision"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_commit(&b, "NSolve");

    /* ---- Symbolic solving ---- */
    ob_init(&b);
    ob_add(&b, r_sym("Cubics", "False"));
    ob_add(&b, r_sym("Quartics", "False"));
    ob_add(&b, r_sym("GeneratedParameters", "C"));
    ob_add(&b, r_sym("InverseFunctions", "Automatic"));
    ob_add(&b, r_sym("VerifySolutions", "Automatic"));
    ob_add(&b, r_sym("Assumptions", "Automatic"));
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_int("Modulus", 0));
    ob_commit(&b, "Solve");

    /* Reduce -- alphabetical order matches Mathematica's Options[Reduce].
     * Keep in sync with the C-side default struct in reduce.c's option
     * parser (reduce_opts_default). */
    ob_init(&b);
    ob_add(&b, r_sym("Backsubstitution", "False"));
    ob_add(&b, r_sym("Cubics", "False"));
    ob_add(&b, r_sym("GeneratedParameters", "C"));
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_int("Modulus", 0));
    ob_add(&b, r_sym("Quartics", "False"));
    ob_add(&b, r_sym("WorkingPrecision", "Infinity"));
    ob_commit(&b, "Reduce");

    /* ---- Polynomial / rational ---- */
    const char* poly_fns[] = {
        "PolynomialGCD", "PolynomialLCM", "PolynomialQuotient",
        "PolynomialRemainder", "PolynomialQuotientRemainder"
    };
    for (size_t i = 0; i < sizeof(poly_fns) / sizeof(poly_fns[0]); i++) {
        ob_init(&b);
        ob_add(&b, r_sym("Extension", "None"));
        ob_add(&b, r_int("Modulus", 0));
        ob_commit(&b, poly_fns[i]);
    }
    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_int("Modulus", 0));
    ob_commit(&b, "Resultant");
    const char* rat_fns[] = { "Together", "Cancel", "Apart" };
    for (size_t i = 0; i < sizeof(rat_fns) / sizeof(rat_fns[0]); i++) {
        ob_init(&b);
        ob_add(&b, r_sym("Extension", "None"));
        ob_add(&b, r_int("Modulus", 0));
        ob_add(&b, r_sym("Trig", "False"));
        ob_commit(&b, rat_fns[i]);
    }

    /* Expand and ExpandAll: Modulus and Trig (audit Expand#4). */
    const char* exp_fns[] = { "Expand", "ExpandAll" };
    for (size_t i = 0; i < sizeof(exp_fns) / sizeof(exp_fns[0]); i++) {
        ob_init(&b);
        ob_add(&b, r_int("Modulus", 0));
        ob_add(&b, r_sym("Trig", "False"));
        ob_commit(&b, exp_fns[i]);
    }

    /* Factor family: Factor and FactorList take all four options, the
     * square-free pair no GaussianIntegers, FactorTerms(List) no field. */
    const char* fac_fns[] = { "Factor", "FactorList" };
    for (size_t i = 0; i < sizeof(fac_fns) / sizeof(fac_fns[0]); i++) {
        ob_init(&b);
        ob_add(&b, r_sym("Extension", "None"));
        ob_add(&b, r_sym("GaussianIntegers", "False"));
        ob_add(&b, r_int("Modulus", 0));
        ob_add(&b, r_sym("Trig", "False"));
        ob_commit(&b, fac_fns[i]);
    }
    const char* sqf_fns[] = { "FactorSquareFree", "FactorSquareFreeList" };
    for (size_t i = 0; i < sizeof(sqf_fns) / sizeof(sqf_fns[0]); i++) {
        ob_init(&b);
        ob_add(&b, r_sym("Extension", "None"));
        ob_add(&b, r_int("Modulus", 0));
        ob_add(&b, r_sym("Trig", "False"));
        ob_commit(&b, sqf_fns[i]);
    }

    /* ---- Fitting / linear algebra ---- */
    ob_init(&b);
    ob_add(&b, r_sym("WorkingPrecision", "Automatic"));
    ob_add(&b, r_sym("FitRegularization", "None"));
    ob_add(&b, r_sym("NormFunction", "Automatic"));
    ob_commit(&b, "Fit");

    ob_init(&b);
    ob_add(&b, r_sym("AccuracyGoal", "Automatic"));
    ob_add(&b, r_sym("EvaluationMonitor", "None"));
    ob_add(&b, r_sym("FitRegularization", "None"));
    ob_add(&b, r_sym("Gradient", "Automatic"));
    ob_add(&b, r_sym("MaxIterations", "Automatic"));
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("NormFunction", "Norm"));
    ob_add(&b, r_sym("PrecisionGoal", "Automatic"));
    ob_add(&b, r_sym("StepMonitor", "None"));
    ob_add(&b, r_sym("WorkingPrecision", "Automatic"));
    ob_commit(&b, "FindFit");

    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_int("Modulus", 0));
    ob_add(&b, r_sym("ZeroTest", "Automatic"));
    ob_commit(&b, "LinearSolve");

    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("Tolerance", "Automatic"));
    ob_commit(&b, "LeastSquares");

    /* ---- Graphics ---- */
    ob_init(&b);
    ob_add(&b, r_int("PlotPoints", 50));
    ob_add(&b, r_int("MaxRecursion", 6));
    ob_add(&b, r_sym("MaxPlotPoints", "Infinity"));
    ob_add(&b, r_sym("Mesh", "None"));
    /* AspectRatio -> 1/GoldenRatio and Exclusions -> Automatic, the values
     * plot.c's split_options uses (audit Plot#7). */
    {
        Expr* gr[2] = { expr_new_symbol(SYM_GoldenRatio), expr_new_integer(-1) };
        Expr* inv = expr_new_function(expr_new_symbol(SYM_Power), gr, 2);
        ob_add(&b, rule2(expr_new_symbol(SYM_AspectRatio), inv));
    }
    ob_add(&b, r_sym("Axes", "True"));
    ob_add(&b, r_sym("Exclusions", "Automatic"));
    ob_add(&b, r_sym("Frame", "False"));
    ob_add(&b, r_sym("PlotRange", "Automatic"));
    /* The other options plot.c reads, at the values it uses when they are
     * not given (audit: Options[Plot] listed fewer than Plot honours). */
    ob_add(&b, r_sym("ColorFunction", "Automatic"));
    ob_add(&b, r_sym("ColorFunctionScaling", "True"));
    ob_add(&b, r_sym("Filling", "None"));
    ob_add(&b, r_sym("FillingStyle", "Automatic"));
    ob_add(&b, r_sym("MeshStyle", "Automatic"));
    ob_add(&b, r_sym("PlotLegends", "None"));
    ob_add(&b, r_sym("PlotStyle", "Automatic"));
    ob_add(&b, r_sym("RegionFunction", "None"));
    ob_add(&b, r_sym("ScalingFunctions", "None"));
    ob_commit(&b, "Plot");

    /* ParametricPlot (parametricplot.c split_options_param): PlotPoints is
     * Automatic because the default depends on the form (50 for a curve, 75
     * for a region). */
    ob_init(&b);
    ob_add(&b, r_sym("AspectRatio", "Automatic"));
    ob_add(&b, r_sym("Axes", "True"));
    ob_add(&b, r_sym("ColorFunction", "Automatic"));
    ob_add(&b, r_sym("ColorFunctionScaling", "True"));
    ob_add(&b, r_sym("MaxPlotPoints", "Infinity"));
    ob_add(&b, r_int("MaxRecursion", 6));
    ob_add(&b, r_sym("Mesh", "None"));
    ob_add(&b, r_sym("MeshStyle", "Automatic"));
    ob_add(&b, r_sym("PlotLegends", "None"));
    ob_add(&b, r_sym("PlotPoints", "Automatic"));
    ob_add(&b, r_sym("PlotRange", "Automatic"));
    ob_add(&b, r_sym("PlotStyle", "Automatic"));
    ob_add(&b, r_sym("RegionFunction", "None"));
    ob_commit(&b, "ParametricPlot");

    /* ContourPlot / DensityPlot (contourplot.c, densityplot.c): framed, no
     * axes, square by default. */
    ob_init(&b);
    ob_add(&b, r_int("AspectRatio", 1));
    ob_add(&b, r_sym("Axes", "False"));
    ob_add(&b, r_sym("ColorFunction", "Automatic"));
    ob_add(&b, r_sym("ColorFunctionScaling", "True"));
    ob_add(&b, r_sym("ContourLabels", "None"));
    ob_add(&b, r_int("Contours", 10));
    ob_add(&b, r_sym("ContourShading", "Automatic"));
    ob_add(&b, r_sym("ContourStyle", "Automatic"));
    ob_add(&b, r_sym("Frame", "True"));
    ob_add(&b, r_sym("PlotLegends", "None"));
    ob_add(&b, r_int("PlotPoints", 75));
    ob_add(&b, r_sym("PlotRange", "Automatic"));
    ob_add(&b, r_sym("RegionFunction", "None"));
    ob_add(&b, r_sym("ScalingFunctions", "None"));
    ob_commit(&b, "ContourPlot");

    ob_init(&b);
    ob_add(&b, r_int("AspectRatio", 1));
    ob_add(&b, r_sym("Axes", "False"));
    ob_add(&b, r_sym("BoundaryStyle", "Automatic"));
    ob_add(&b, r_sym("Frame", "True"));
    ob_add(&b, r_int("MaxRecursion", 4));
    ob_add(&b, r_sym("Mesh", "None"));
    ob_add(&b, r_sym("MeshStyle", "Automatic"));
    ob_add(&b, r_sym("PlotLegends", "None"));
    ob_add(&b, r_int("PlotPoints", 75));
    ob_add(&b, r_sym("PlotRange", "Automatic"));
    ob_add(&b, r_sym("PlotStyle", "Automatic"));
    ob_add(&b, r_sym("RegionFunction", "None"));
    ob_add(&b, r_sym("ScalingFunctions", "None"));
    ob_commit(&b, "RegionPlot");

    ob_init(&b);
    ob_add(&b, r_int("AspectRatio", 1));
    ob_add(&b, r_sym("Axes", "False"));
    ob_add(&b, r_sym("ColorFunction", "Automatic"));
    ob_add(&b, r_sym("ColorFunctionScaling", "True"));
    ob_add(&b, r_sym("Frame", "True"));
    ob_add(&b, r_sym("PlotLegends", "None"));
    ob_add(&b, r_int("PlotPoints", 50));
    ob_add(&b, r_sym("PlotRange", "Automatic"));
    ob_add(&b, r_sym("RegionFunction", "None"));
    ob_add(&b, r_sym("ScalingFunctions", "None"));
    ob_commit(&b, "DensityPlot");

    for (int discrete = 0; discrete <= 1; discrete++) {
        ob_init(&b);
        ob_add(&b, r_sym("Joined", discrete ? "Automatic" : "False"));
        if (!discrete) ob_add(&b, r_sym("DataRange", "Automatic"));
        ob_add(&b, r_sym("Filling", discrete ? "Automatic" : "None"));
        ob_add(&b, r_sym("FillingStyle", "Automatic"));
        ob_add(&b, r_sym("PlotMarkers", "None"));
        ob_add(&b, r_sym("PlotStyle", "Automatic"));
        ob_add(&b, r_sym("PlotLegends", "None"));
        ob_add(&b, r_sym("Axes", "True"));
        /* AspectRatio -> 1/GoldenRatio (its Wolfram surface default). */
        {
            Expr* gr[2] = { expr_new_symbol(SYM_GoldenRatio), expr_new_integer(-1) };
            Expr* inv = expr_new_function(expr_new_symbol(SYM_Power), gr, 2);
            ob_add(&b, rule2(expr_new_symbol(SYM_AspectRatio), inv));
        }
        ob_add(&b, r_sym("Frame", "False"));
        ob_add(&b, r_sym("PlotRange", "Automatic"));
        ob_commit(&b, discrete ? "DiscretePlot" : "ListPlot");
    }

    /* Graphics[] honours these via render.c's gfx_options_parse(); the set
     * mirrors that parser exactly. Alphabetical, in their Wolfram surface
     * defaults. Prolog/Epilog/LabelStyle default to {} (nothing extra to
     * draw / no overriding style). */
    ob_init(&b);
    ob_add(&b, r_sym("AspectRatio", "Automatic"));
    ob_add(&b, r_sym("Axes", "False"));
    ob_add(&b, r_sym("AxesLabel", "None"));
    ob_add(&b, r_sym("AxesOrigin", "Automatic"));
    ob_add(&b, r_list0("AxesStyle"));
    ob_add(&b, r_sym("Background", "None"));
    ob_add(&b, r_list0("Epilog"));
    ob_add(&b, r_sym("Frame", "False"));
    ob_add(&b, r_sym("FrameLabel", "None"));
    ob_add(&b, r_list0("FrameStyle"));
    ob_add(&b, r_sym("FrameTicks", "Automatic"));
    ob_add(&b, r_sym("GridLines", "None"));
    ob_add(&b, r_list0("GridLinesStyle"));
    ob_add(&b, r_sym("ImageSize", "Automatic"));
    ob_add(&b, r_list0("LabelStyle"));
    ob_add(&b, r_sym("PlotLabel", "None"));
    ob_add(&b, r_sym("PlotRange", "All"));
    ob_add(&b, r_sym("PlotRangePadding", "Automatic"));
    ob_add(&b, r_sym("PlotStyle", "Automatic"));
    ob_add(&b, r_list0("Prolog"));
    ob_add(&b, r_sym("RotateLabel", "True"));
    ob_add(&b, r_list0("TicksStyle"));
    ob_commit(&b, "Graphics");

    /* Graphics3D: render3d.c's gfx3d_options_parse() reads these from the
     * object; the list is their surface defaults (audit Graphics3D#1). */
    ob_init(&b);
    ob_add(&b, r_sym("AspectRatio", "Automatic"));
    ob_add(&b, r_sym("Axes", "False"));
    ob_add(&b, r_sym("AxesLabel", "None"));
    ob_add(&b, r_sym("Background", "None"));
    ob_add(&b, r_sym("Boxed", "True"));
    ob_add(&b, r_sym("BoxRatios", "Automatic"));
    ob_add(&b, r_sym("ImageSize", "Automatic"));
    ob_add(&b, r_sym("Lighting", "Automatic"));
    ob_add(&b, r_sym("PlotLabel", "None"));
    ob_add(&b, r_sym("PlotRange", "All"));
    ob_add(&b, r_sym("Ticks", "Automatic"));
    {
        Expr* vp[3] = { expr_new_real(1.3), expr_new_real(-2.4), expr_new_real(2.0) };
        Expr* vl = expr_new_function(expr_new_symbol(SYM_List), vp, 3);
        ob_add(&b, rule2(expr_new_symbol("ViewPoint"), vl));
    }
    ob_commit(&b, "Graphics3D");

    /* Plot3D honours these via plot3d.c's split_options3() (sampler + surface
     * options) and render3d.c's gfx3d_options_parse() (render options on the
     * resulting Graphics3D). Alphabetical; values are the actual defaults the
     * C code uses. BoxRatios -> {1, 1, 0.4} mirrors Mathematica's Plot3D so a
     * shallow z-range still reads as a surface rather than a flat sheet. */
    for (int volume = 0; volume <= 2; volume++) {
        ob_init(&b);
        ob_add(&b, r_sym("Axes", "True"));
        ob_add(&b, r_sym("Background", "Automatic"));
        {
            Expr* r[3] = { expr_new_real(1.0), expr_new_real(1.0), expr_new_real(volume ? 1.0 : 0.4) };
            Expr* rl = expr_new_function(expr_new_symbol(SYM_List), r, 3);
            ob_add(&b, rule2(expr_new_symbol(SYM_BoxRatios), rl));
        }
        ob_add(&b, r_sym("ColorFunction", "Automatic"));
        ob_add(&b, r_sym("ColorFunctionScaling", "True"));
        ob_add(&b, r_sym("ExclusionStyle", "None"));
        ob_add(&b, r_sym("ImageSize", "Automatic"));
        ob_add(&b, r_sym("Lighting", "Automatic"));
        ob_add(&b, r_int("MaxRecursion", 2));
        ob_add(&b, r_sym("Mesh", "Automatic"));
        ob_add(&b, r_sym("MeshStyle", "Automatic"));
        ob_add(&b, r_sym("PlotLabel", "None"));
        ob_add(&b, r_int("PlotPoints", 25));
        ob_add(&b, r_sym("PlotRange", "Automatic"));
        ob_add(&b, r_sym("PlotStyle", "Automatic"));
        ob_add(&b, r_sym("RegionFunction", "None"));
        ob_add(&b, r_sym("Ticks", "Automatic"));
        if (volume) ob_add(&b, r_sym("BoundaryStyle", "Automatic"));
        if (volume == 1) {
            ob_add(&b, r_sym("Contours", "Automatic"));
            ob_add(&b, r_sym("ContourStyle", "Automatic"));
        }
        if (volume) ob_add(&b, r_sym("PlotLegends", "None"));
        ob_commit(&b, volume == 2 ? "RegionPlot3D" : volume == 1 ? "ContourPlot3D" : "Plot3D");
    }

    /* ParametricPlot3D (parametricplot3d.c split_options_param3d) and
     * PolarPlot (polarplot.c, which forwards to ParametricPlot with
     * PlotPoints -> 75 and AspectRatio -> Automatic): the defaults those parsers use
     * (audit ParametricPlot3D#4, PolarPlot#3). */
    parametric3d_defaults(&b);
    ob_commit(&b, "ParametricPlot3D");

    parametric3d_defaults(&b);
    Expr* axis[3] = { expr_new_integer(0), expr_new_integer(0), expr_new_integer(1) };
    ob_add(&b, rule2(expr_new_symbol("RevolutionAxis"), list_from(axis, 3)));
    ob_commit(&b, "RevolutionPlot3D");

    parametric3d_defaults(&b);
    ob_commit(&b, "SphericalPlot3D");

    ob_init(&b);
    ob_add(&b, r_sym("AspectRatio", "Automatic"));
    ob_add(&b, r_sym("Axes", "True"));
    ob_add(&b, r_sym("ColorFunction", "Automatic"));
    ob_add(&b, r_sym("ColorFunctionScaling", "True"));
    ob_add(&b, r_sym("MaxPlotPoints", "Infinity"));
    ob_add(&b, r_int("MaxRecursion", 6));
    ob_add(&b, r_sym("Mesh", "None"));
    ob_add(&b, r_sym("MeshStyle", "Automatic"));
    ob_add(&b, r_sym("PlotLegends", "None"));
    ob_add(&b, r_int("PlotPoints", 75));
    ob_add(&b, r_sym("PlotRange", "Automatic"));
    ob_add(&b, r_sym("PlotStyle", "Automatic"));
    ob_add(&b, r_sym("PolarAxes", "False"));
    ob_add(&b, r_sym("RegionFunction", "None"));
    ob_commit(&b, "PolarPlot");

    /* ComplexPlot / ComplexPlot3D honour these via complexplot.c's
     * split_cplot_options(). The default phase colouring is the cyclic "Cyclic"
     * ramp (cp_default_color), so ColorFunction -> "Cyclic" is the documented
     * default. 2D ComplexPlot samples a raster (PlotPoints -> 400); the 3D form
     * samples a polygon mesh (PlotPoints -> 200). */
    ob_init(&b);
    ob_add(&b, r_str("ColorFunction", "Cyclic"));
    ob_add(&b, r_sym("ColorFunctionScaling", "True"));
    ob_add(&b, r_sym("PlotLegends", "None"));
    ob_add(&b, r_int("PlotPoints", 400));
    ob_add(&b, r_sym("PlotRange", "Automatic"));
    ob_add(&b, r_sym("RegionFunction", "None"));
    ob_commit(&b, "ComplexPlot");

    ob_init(&b);
    ob_add(&b, r_str("ColorFunction", "Cyclic"));
    ob_add(&b, r_sym("ColorFunctionScaling", "True"));
    ob_add(&b, r_sym("Lighting", "Automatic"));
    ob_add(&b, r_sym("PlotLegends", "None"));
    ob_add(&b, r_int("PlotPoints", 200));
    ob_add(&b, r_sym("PlotRange", "Automatic"));
    ob_add(&b, r_sym("RegionFunction", "None"));
    ob_commit(&b, "ComplexPlot3D");

    /* ---- Symbolic calculus ---- */
    /* Integrate: the reference's four options (Assumptions :> $Assumptions,
     * GenerateConditions, GeneratedParameters, PrincipalValue), then the two
     * of Mathilda's own (Method, TimeConstraint). */
    ob_init(&b);
    {   /* Assumptions :> $Assumptions */
        Expr** ra = malloc(2 * sizeof(Expr*));
        ra[0] = expr_new_symbol(SYM_Assumptions);
        ra[1] = expr_new_symbol("$Assumptions");
        ob_add(&b, expr_new_function(expr_new_symbol(SYM_RuleDelayed), ra, 2));
        free(ra);
    }
    /* The reference's default; Integrate reads an explicit Automatic as no
     * option, so SetOptions[Integrate, GenerateConditions -> False] works. */
    ob_add(&b, r_sym("GenerateConditions", "Automatic"));
    ob_add(&b, r_sym("GeneratedParameters", "None"));
    ob_add(&b, r_sym("PrincipalValue", "False"));
    ob_add(&b, r_sym("Method", "Automatic"));     /* "Automatic" | "BronsteinRational" | ... */
    /* Seconds given to the cascade's kernel search before it gives up; Infinity
     * restores the unbounded behaviour.  3 is measured, not chosen: see
     * INTEGRATE_DEFAULT_TIME_CONSTRAINT in src/calculus/integrate.c. */
    ob_add(&b, r_int("TimeConstraint", 3));
    ob_commit(&b, "Integrate");

    ob_init(&b);
    ob_add(&b, r_sym("Direction", "Automatic"));
    ob_add(&b, r_sym("Assumptions", "Automatic"));
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_commit(&b, "Limit");

    ob_init(&b);
    ob_add(&b, r_sym("Assumptions", "Automatic"));
    ob_commit(&b, "Series");

    ob_init(&b);
    ob_add(&b, r_list0("NonConstants"));
    ob_commit(&b, "D");

    /* Dt's option is Constants, as in the reference (NonConstants is D's):
     * the table said NonConstants, which Dt reads as one more variable. */
    ob_init(&b);
    ob_add(&b, r_list0("Constants"));
    ob_commit(&b, "Dt");

    /* Sum and Product: the full option list, as the reference has it, so an
     * unknown option is Sum::optx / Product::optx (arity_table.c validates
     * names from index 2).  Assumptions, GenerateConditions, Method and
     * VerifyConvergence are read by the builtins; GeneratedParameters and
     * Regularization are accepted and have no effect. */
    const char* sp_fns[] = { "Sum", "Product" };
    for (size_t i = 0; i < sizeof(sp_fns) / sizeof(sp_fns[0]); i++) {
        ob_init(&b);
        {   /* Assumptions :> $Assumptions */
            Expr** ra = malloc(2 * sizeof(Expr*));
            ra[0] = expr_new_symbol(SYM_Assumptions);
            ra[1] = expr_new_symbol("$Assumptions");
            ob_add(&b, expr_new_function(expr_new_symbol(SYM_RuleDelayed), ra, 2));
            free(ra);
        }
        ob_add(&b, r_sym("GenerateConditions", "False"));
        ob_add(&b, r_sym("GeneratedParameters", "None"));
        ob_add(&b, r_sym("Method", "Automatic"));
        ob_add(&b, r_sym("Regularization", "None"));
        ob_add(&b, r_sym("VerifyConvergence", "True"));
        ob_commit(&b, sp_fns[i]);
    }

    /* ---- Simplification ---- */
    const char* simp_fns[] = { "Simplify", "FullSimplify" };
    for (size_t i = 0; i < sizeof(simp_fns) / sizeof(simp_fns[0]); i++) {
        ob_init(&b);
        ob_add(&b, r_sym("Assumptions", "Automatic"));
        ob_add(&b, r_sym("ComplexityFunction", "Automatic"));
        ob_add(&b, r_sym("TransformationFunctions", "Automatic"));
        ob_add(&b, r_sym("TimeConstraint", "Infinity"));
        ob_commit(&b, simp_fns[i]);
    }

    ob_init(&b);
    ob_add(&b, r_sym("Assumptions", "Automatic"));
    ob_commit(&b, "PowerExpand");

    ob_init(&b);
    ob_add(&b, r_sym("Assumptions", "Automatic"));
    ob_commit(&b, "PossibleZeroQ");

    /* ---- Polynomial algebra ---- */
    ob_init(&b);
    ob_add(&b, r_sym("MonomialOrder", "Lexicographic"));
    ob_add(&b, r_sym("CoefficientDomain", "Rationals"));
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("Sort", "False"));
    ob_add(&b, r_int("Modulus", 0));
    ob_add(&b, r_list0("ParameterVariables"));
    ob_commit(&b, "GroebnerBasis");

    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_commit(&b, "Eliminate");

    ob_init(&b);
    ob_add(&b, r_sym("CoefficientDomain", "RationalFunctions"));
    ob_add(&b, r_int("Modulus", 0));
    ob_add(&b, r_sym("MonomialOrder", "Lexicographic"));
    ob_add(&b, r_list0("ParameterVariables"));
    ob_add(&b, r_int("Tolerance", 0));
    ob_commit(&b, "PolynomialReduce");

    ob_init(&b);
    ob_add(&b, r_sym("Extension", "None"));
    ob_commit(&b, "MinimalPolynomial");

    ob_init(&b);
    ob_add(&b, r_sym("Extension", "None"));
    ob_commit(&b, "AlgebraicNumberNorm");

    ob_init(&b);
    ob_add(&b, r_sym("Extension", "None"));
    ob_commit(&b, "AlgebraicNumberTrace");

    ob_init(&b);
    ob_add(&b, r_sym("Extension", "None"));
    ob_add(&b, r_sym("GaussianIntegers", "Automatic"));
    ob_add(&b, r_int("Modulus", 0));
    ob_commit(&b, "IrreduciblePolynomialQ");

    ob_init(&b);
    ob_add(&b, r_sym("GaussianIntegers", "Automatic"));
    ob_add(&b, r_int("Modulus", 0));
    ob_commit(&b, "SquareFreeQ");

    ob_init(&b);
    ob_add(&b, r_int("Modulus", 0));
    ob_commit(&b, "PolynomialExtendedGCD");

    /* ---- Linear algebra ---- */
    /* the options eigen_parse_options reads */
    const char* eig_fns[] = { "Eigenvalues", "Eigenvectors", "Eigensystem" };
    for (size_t i = 0; i < sizeof(eig_fns) / sizeof(eig_fns[0]); i++) {
        ob_init(&b);
        ob_add(&b, r_sym("Cubics", "False"));
        ob_add(&b, r_sym("Method", "Automatic"));
        ob_add(&b, r_sym("Quartics", "False"));
        ob_add(&b, r_sym("ZeroTest", "Automatic"));
        ob_commit(&b, eig_fns[i]);
    }

    ob_init(&b);
    ob_add(&b, r_sym("Pivoting", "False"));
    ob_add(&b, r_sym("TargetStructure", "Automatic"));
    ob_commit(&b, "QRDecomposition");

    ob_init(&b);
    ob_add(&b, r_sym("Pivoting", "False"));
    ob_add(&b, r_sym("RealBlockDiagonalForm", "True"));
    ob_add(&b, r_sym("TargetStructure", "Automatic"));
    ob_commit(&b, "SchurDecomposition");

    ob_init(&b);
    ob_add(&b, r_sym("MaxRecursion", "Automatic"));
    ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
    ob_commit(&b, "WaveletPhi");

    ob_init(&b);
    ob_add(&b, r_sym("DataType", "Automatic"));
    ob_commit(&b, "ToNDArray");

    ob_init(&b);
    ob_add(&b, r_sym("ColorSpace", "Automatic"));
    ob_commit(&b, "RandomImage");

    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_commit(&b, "NullSpace");

    ob_init(&b);
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_add(&b, r_sym("Tolerance", "Automatic"));
    ob_commit(&b, "MatrixRank");

    ob_init(&b);
    ob_add(&b, r_sym("Tolerance", "Automatic"));
    ob_commit(&b, "PseudoInverse");

    ob_init(&b);
    ob_add(&b, r_sym("Tolerance", "Automatic"));
    ob_add(&b, r_str("TargetStructure", "Dense"));
    ob_commit(&b, "SingularValueDecomposition");

    /* ---- Number theory ---- */
    ob_init(&b);
    ob_add(&b, r_sym("GaussianIntegers", "False"));
    ob_commit(&b, "PrimeQ");

    ob_init(&b);
    ob_add(&b, r_sym("GaussianIntegers", "Automatic"));
    ob_commit(&b, "PrimePowerQ");

    /* CoprimeQ has NO options in the reference -- a GaussianIntegers rule is
     * just a non-integer argument, so CoprimeQ[2, 5, GaussianIntegers -> True]
     * is False -- and none are registered here. */

    ob_init(&b);
    ob_add(&b, r_sym("GaussianIntegers", "False"));
    ob_commit(&b, "DivisorSigma");

    ob_init(&b);
    ob_add(&b, r_sym("GaussianIntegers", "False"));
    ob_commit(&b, "PrimeNu");

    ob_init(&b);
    ob_add(&b, r_sym("GaussianIntegers", "False"));
    ob_commit(&b, "PrimeOmega");

    ob_init(&b);
    ob_add(&b, r_sym("GaussianIntegers", "False"));
    ob_add(&b, r_sym("Method", "Automatic"));
    ob_commit(&b, "FactorInteger");

    ob_init(&b);
    ob_add(&b, r_sym("GaussianIntegers", "False"));
    ob_commit(&b, "Divisors");

    /* ---- Random number generation ---- */
    /* RandomInteger reads no option (an integer has no precision). */
    const char* rand_fns[] = { "RandomReal", "RandomComplex" };
    for (size_t i = 0; i < sizeof(rand_fns) / sizeof(rand_fns[0]); i++) {
        ob_init(&b);
        ob_add(&b, r_sym("WorkingPrecision", "MachinePrecision"));
        ob_commit(&b, rand_fns[i]);
    }

    /* ---- Structural functions reading Heads -> True|False ---- */
    struct { const char* fn; const char* dflt; } heads_fns[] = {
        { "Cases", "False" }, { "Count", "False" }, { "DeleteCases", "False" },
        { "MemberQ", "False" }, { "Position", "True" }, { "FirstPosition", "True" }, { "FreeQ", "True" },
        { "Level", "False" }, { "Depth", "False" }, { "LeafCount", "True" },   /* LeafCount counts heads (audit LeafCount#1) */
        { "Map", "False" }, { "Apply", "False" }, { "MapAll", "False" },
        { "Scan", "False" }, { "Replace", "False" },
        { "MapIndexed", "False" },
    };
    for (size_t i = 0; i < sizeof(heads_fns) / sizeof(heads_fns[0]); i++) {
        ob_init(&b);
        ob_add(&b, r_sym("Heads", heads_fns[i].dflt));
        ob_commit(&b, heads_fns[i].fn);
    }

    /* ---- Matrix constructors and tests reading one option ---- */
    const char* wp_fns[] = { "HilbertMatrix", "UnitVector" };
    for (size_t i = 0; i < sizeof(wp_fns) / sizeof(wp_fns[0]); i++) {
        ob_init(&b);
        ob_add(&b, r_sym("WorkingPrecision", "Infinity"));
        ob_commit(&b, wp_fns[i]);
    }
    const char* tol_fns[] = { "DiagonalMatrixQ", "UpperTriangularMatrixQ",
                              "LowerTriangularMatrixQ" };
    for (size_t i = 0; i < sizeof(tol_fns) / sizeof(tol_fns[0]); i++) {
        ob_init(&b);
        ob_add(&b, r_int("Tolerance", 0));
        ob_commit(&b, tol_fns[i]);
    }

    /* ---- Fixed-point iteration ---- */
    const char* fp_fns[] = { "FixedPoint", "FixedPointList" };
    for (size_t i = 0; i < sizeof(fp_fns) / sizeof(fp_fns[0]); i++) {
        ob_init(&b);
        ob_add(&b, r_sym("SameTest", "Automatic"));
        ob_commit(&b, fp_fns[i]);
    }

    /* ---- Set operations ---- */
    ob_init(&b);
    ob_add(&b, r_sym("SameTest", "Automatic"));
    ob_commit(&b, "Complement");

    /* ---- Compilation ---- RuntimeAttributes -> {} (no threading); the only
     * other setting is Listable, which makes the CompiledFunction thread over
     * List arguments.  RuntimeOptions -> {"CatchMachineIntegerOverflow" -> True}:
     * with True (the default) a machine-integer overflow abandons the compiled
     * call so the interpreter re-runs it and promotes to a bigint; with False the
     * wrapped int64 is kept, which is faster and answers differently from the
     * interpreter once a result leaves the machine-integer range. */
    ob_init(&b);
    ob_add(&b, r_list0("RuntimeAttributes"));
    ob_add(&b, rule2(expr_new_symbol(SYM_RuntimeOptions),
                     list1(rule2(expr_new_string("CatchMachineIntegerOverflow"),
                                 expr_new_symbol(SYM_True)))));
    ob_commit(&b, "Compile");

    /* ---- File name construction ---- */
    ob_init(&b);
    ob_add(&b, r_str("OperatingSystem", "Unix"));
    ob_commit(&b, "FileNameJoin");

    ob_init(&b);
    ob_add(&b, r_str("OperatingSystem", "Unix"));
    ob_commit(&b, "FileNameSplit");

    ob_init(&b);
    ob_add(&b, r_sym(BOX_KEEP_OPTION, "False"));
    ob_commit(&b, "MakeBoxes");
    ob_init(&b);
    ob_add(&b, r_sym(BOX_KEEP_OPTION, "False"));
    ob_commit(&b, "ToBoxes");

    /* ---- NumberForm (numeric-display formatting) ---- The behavioural
     * default for NumberPadding is {"", ""} (no padding), matching the worked
     * examples in the reference. */
    ob_init(&b);
    ob_add(&b, r_sym("DefaultPrintPrecision", "Automatic"));
    ob_add(&b, r_sym("DigitBlock", "Infinity"));
    ob_add(&b, r_sym("ExponentFunction", "Automatic"));
    ob_add(&b, r_int("ExponentStep", 1));
    ob_add(&b, r_sym("NumberFormat", "Automatic"));
    ob_add(&b, r_str("NumberMultiplier", "*"));
    ob_add(&b, r_list2_str("NumberPadding", "", ""));
    ob_add(&b, r_str("NumberPoint", "."));
    ob_add(&b, r_list2_str("NumberSeparator", ",", " "));
    ob_add(&b, r_list2_str("NumberSigns", "-", ""));
    ob_add(&b, r_list2_int("ScientificNotationThreshold", -5, 6));
    ob_add(&b, r_sym("SignPadding", "False"));
    ob_commit(&b, "NumberForm");
}

/* ---------- OptionQ ---------- */

/* OptionQ[e] -- True when e is a Rule/RuleDelayed with a symbol or string
 * name, or a possibly nested list of such rules ({} included); else False.
 * Used as the test in opts___?OptionQ. */
Expr* builtin_optionq(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc != 1) return builtin_arg_error("OptionQ", argc, 1, 1);
    return expr_new_symbol(options_is_option_arg(res->data.function.args[0]) ? SYM_True : SYM_False);
}

/* ---------- FilterRules ---------- */

/* Append every rule of `e` (a rule, or nested lists of rules) to items[].
 * On the first element that is not a Rule/RuleDelayed, emits FilterRules::rep
 * naming it and returns false. */
static bool fr_collect(Expr* e, Expr*** items, size_t* n, size_t* cap) {
    if (is_list(e)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!fr_collect(e->data.function.args[i], items, n, cap)) return false;
        return true;
    }
    bool rule = e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && (e->data.function.head->data.symbol.name == SYM_Rule
            || e->data.function.head->data.symbol.name == SYM_RuleDelayed)
        && e->data.function.arg_count == 2;
    if (!rule) {
        char* txt = expr_to_string_outputform(e);
        mth_message("FilterRules", "rep", "%s is not a valid replacement rule.", txt ? txt : "");
        free(txt);
        return false;
    }
    if (*n == *cap) {
        *cap = *cap ? 2 * *cap : 8;
        *items = realloc(*items, *cap * sizeof(Expr*));
    }
    (*items)[(*n)++] = e;
    return true;
}

static bool head_argc_is(const Expr* e, const char* sym, size_t argc) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym
        && e->data.function.arg_count == argc;
}

/* Does the option name `lhs` satisfy the FilterRules spec?
 *   name (symbol/string)  same name, context-insensitive; "b" selects b
 *   {s1, s2, ...}         any si
 *   lhs -> v              the rule's name (so a list of rules -- Options[f] --
 *                         selects by those rules' names)
 *   Except[c] / Except[c, p]  not c (and p)
 *   anything else         a pattern, matched against lhs */
static bool fr_spec_match(Expr* spec, Expr* lhs) {
    if (spec->type == EXPR_SYMBOL || spec->type == EXPR_STRING)
        return opt_name_eq(spec, lhs);
    if (is_list(spec)) {
        for (size_t i = 0; i < spec->data.function.arg_count; i++)
            if (fr_spec_match(spec->data.function.args[i], lhs)) return true;
        return false;
    }
    if (head_argc_is(spec, SYM_Rule, 2) || head_argc_is(spec, SYM_RuleDelayed, 2))
        return fr_spec_match(spec->data.function.args[0], lhs);
    if (head_argc_is(spec, SYM_Except, 1))
        return !fr_spec_match(spec->data.function.args[0], lhs);
    if (head_argc_is(spec, SYM_Except, 2))
        return !fr_spec_match(spec->data.function.args[0], lhs)
            && fr_spec_match(spec->data.function.args[1], lhs);
    MatchEnv* env = env_new();
    bool ok = match(lhs, spec, env);
    env_free(env);
    return ok;
}

/* FilterRules[rules, spec] -- the rules (in order, duplicates kept) whose
 * left-hand sides match spec.  rules may be one rule or nested lists of them;
 * any other element gives FilterRules::rep and leaves the call unevaluated. */
Expr* builtin_filterrules(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc != 2) return builtin_arg_error("FilterRules", argc, 2, 2);
    Expr** rules = NULL;
    size_t n = 0, cap = 0;
    if (!fr_collect(res->data.function.args[0], &rules, &n, &cap)) {
        free(rules);
        return NULL;
    }
    Expr* spec = res->data.function.args[1];
    Expr** kept = malloc((n ? n : 1) * sizeof(Expr*));
    size_t k = 0;
    for (size_t i = 0; i < n; i++)
        if (fr_spec_match(spec, rules[i]->data.function.args[0]))
            kept[k++] = expr_copy(rules[i]);
    free(rules);
    Expr* out = list_from(kept, k);
    free(kept);
    return out;
}

void options_builtin_init(void) {
    symtab_add_builtin("Options", builtin_options);
    symtab_get_def("Options")->attributes |= ATTR_PROTECTED;

    symtab_add_builtin("SetOptions", builtin_setoptions);
    symtab_get_def("SetOptions")->attributes |= ATTR_PROTECTED;

    symtab_add_builtin("OptionValue", builtin_optionvalue);
    symtab_get_def("OptionValue")->attributes |= ATTR_PROTECTED;

    symtab_add_builtin("OptionQ", builtin_optionq);
    symtab_get_def("OptionQ")->attributes |= ATTR_PROTECTED;

    symtab_add_builtin("FilterRules", builtin_filterrules);
    symtab_get_def("FilterRules")->attributes |= ATTR_PROTECTED;

    options_register_defaults();
}
