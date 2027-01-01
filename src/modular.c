#include "notation.h"
#include "modular.h"
#include "symtab.h"
#include "eval.h"
#include "attr.h"
#include "sym_names.h"
#include "message.h"
#include "print.h"
#include "iter.h"
#include "symsum.h"
#include "core.h"      /* symbol_name_is_valid */
#include "common.h"    /* head_is */
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

/* ---- $ModuleNumber -------------------------------------------------------
 * The C counter `module_number` is authoritative.  The user-visible symbol
 * holds a DELAYED OwnValue, $ModuleNumber :> Internal`ModuleNumber[], whose
 * builtin reads the counter, so Module and Unique can advance it without
 * rewriting an OwnValue.  That rewrite used to run add_rule_in (pattern
 * canonicalisation, duplicate detection) and bump the evaluation clock on
 * every Module call, invalidating every exact-clock fixed point in the
 * session and failing every open dependency frame.  Internal`ModuleNumber is
 * NOT eval_pure, so a dependency frame that reads $ModuleNumber is tainted
 * instead of certified against a value that moves without a clock bump.
 *
 * A user Set/SetDelayed/Clear of $ModuleNumber replaces the sentinel rule;
 * module_number_sync() notices (the stored replacement is no longer our
 * node), adopts an integer value, and reinstalls the sentinel.  Module and
 * Unique both call it, and nothing else reads or writes the counter -- the
 * first prototype of this change left Unique reading the OwnValue and moved
 * the counter backwards, re-minting existing x$n names.
 *
 * MATHILDA_MODULE_CLOCK_BUMP=1 restores the two per-call clock bumps (this
 * counter's and a fresh local's first binding), for A/B measurement. */
static int64_t module_number = 1;
/* Past the int64 range the counter keeps counting, in GMP: integers are
 * arbitrary precision, so $ModuleNumber = 2^63 - 1; Unique[x] twice gives
 * x$9223372036854775807 and then x$9223372036854775808, not a negative
 * suffix. g_mn_big_on selects g_mn_big over module_number. */
static mpz_t g_mn_big;
static bool g_mn_big_on = false;
static Expr* g_mn_sentinel = NULL;       /* Internal`ModuleNumber[]: our own reference */
static SymbolDef* g_mn_def = NULL;       /* $ModuleNumber */
static int g_module_clock_bump = 0;      /* MATHILDA_MODULE_CLOCK_BUMP=1 */

static Expr* builtin_internal_module_number(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 0) return NULL;
    if (g_mn_big_on) return expr_bigint_normalize(expr_new_bigint_from_mpz(g_mn_big));
    return expr_new_integer(module_number);
}

/* Advance the counter by `k` >= 0, moving to the GMP tier on overflow. */
static void module_number_add(int64_t k) {
    if (!g_mn_big_on) {
        if (module_number <= INT64_MAX - k) { module_number += k; return; }
        mpz_set_si(g_mn_big, module_number);
        g_mn_big_on = true;
    }
    mpz_add_ui(g_mn_big, g_mn_big, (unsigned long)k);
}

/* The decimal text of the counter plus `off` (>= 0); caller frees. */
static char* module_number_text(int64_t off) {
    char* out;
    if (!g_mn_big_on && module_number <= INT64_MAX - off) {
        out = malloc(24);
        if (out) snprintf(out, 24, "%lld", (long long)(module_number + off));
        return out;
    }
    mpz_t t;
    if (g_mn_big_on) mpz_init_set(t, g_mn_big);
    else mpz_init_set_si(t, module_number);
    mpz_add_ui(t, t, (unsigned long)off);
    out = mpz_get_str(NULL, 10, t);
    mpz_clear(t);
    return out;
}

static void module_number_install_sentinel(void) {
    Expr* lhs = expr_new_symbol(SYM_DollarModuleNumber);
    symtab_add_own_value_as(SYM_DollarModuleNumber, lhs, g_mn_sentinel, true);
    expr_free(lhs);
}

/* Bring the counter up to date with a user assignment of $ModuleNumber, if
 * there was one since the last call.  O(1) when there was not. */
static void module_number_sync(void) {
    Rule* r = g_mn_def->own_values;
    if (r && !r->next && r->delayed && r->replacement == g_mn_sentinel) return;
    if (r) {
        Expr* sym = expr_new_symbol(SYM_DollarModuleNumber);
        Expr* v = evaluate(sym);
        if (v->type == EXPR_INTEGER) {
            module_number = v->data.integer;
            g_mn_big_on = false;
        } else if (v->type == EXPR_BIGINT) {
            mpz_set(g_mn_big, v->data.bigint);
            g_mn_big_on = true;
        }
        expr_free(v);
        expr_free(sym);
    }
    module_number_install_sentinel();
}

/* Bring the counter up to date (see module_number_sync) without taking a
 * number. */
static void module_number_peek(void) {
    module_number_sync();
}

void module_number_reserve(int64_t n) {
    module_number_sync();
    if (!g_mn_big_on && n < INT64_MAX && module_number <= n) module_number = n + 1;
}

static int blk_unwinding;   /* defined with the Block graveyard below */
static Expr* builtin_inherited_block(Expr* res);

void modular_init(void) {
    /* nesting counters a TimeConstrained unwind must restore */
    tc_register_unwind_counter(&blk_unwinding);
    symsum_init();   /* the scoping walkers' binder summaries (symsum.h) */
    symtab_add_builtin("Module", builtin_module);
    symtab_add_builtin("Block", builtin_block);
    symtab_add_builtin("Internal`InheritedBlock", builtin_inherited_block);
    symtab_get_def("Internal`InheritedBlock")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    symtab_set_docstring("Internal`InheritedBlock",
        "Internal`InheritedBlock[{x, y, ...}, expr] evaluates expr like Block, but with x, y, ...\n"
        "keeping their current values, definitions and attributes; changes are undone on exit.");
    symtab_add_builtin("With", builtin_with);
    symtab_add_builtin("Unique", builtin_unique);
    symtab_add_builtin("Internal`ModuleNumber", builtin_internal_module_number);
    symtab_get_def("Internal`ModuleNumber")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`ModuleNumber",
        "Internal`ModuleNumber[] gives the current value of the Module/Unique counter; $ModuleNumber reads it.");

    const char* e = getenv("MATHILDA_MODULE_CLOCK_BUMP");
    g_module_clock_bump = (e && *e == '1');

    mpz_init(g_mn_big);
    g_mn_def = symtab_get_def(SYM_DollarModuleNumber);
    g_mn_sentinel = expr_new_function(expr_new_symbol("Internal`ModuleNumber"), NULL, 0);
    module_number_install_sentinel();
}

typedef struct ScopingEnv {
    const char* old_name;
    Expr* replacement;
    struct ScopingEnv* next;
} ScopingEnv;

/* Table, Do, Sum and Product are NOT scoping constructs here.  They localise
 * their iterator dynamically, as Block does, so a rule substitutes into their
 * body and iterator specs like into any other expression, and an inner With or
 * Module neither renames nor shadows the iterator:
 *   g[f_] := Sum[f, {k, 1, 3}];  g[1/k]            -> 11/6
 *   With[{k = 2}, Table[k, {k, 3}]]                -> Table[2, {2, 3}]
 * which is what the reference gives.  They used to be listed (v0.238,
 * docs/notes/MATHILDA_DIVERGENCES.md A18), on the belief that the reference
 * renames them; it does not, and the listing turned g[1/k] into 3/k. */

static bool is_scoping_construct(Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    return h == SYM_Module || h == SYM_Block || h == SYM_With ||
           h == SYM_Function;
}

// Does this construct carry its bound names in argument 0?
//
//   Module/Block/With[{vars}, body]  yes -- arg 0 is the binding list.
//   Function[params, body, attrs]    yes -- arg 0 is the parameter spec,
//                                    either a bare symbol or a List of them.
//   Function[body]                   NO -- the single argument is the *body*
//                                    of a Slot form (`(# + 1) &`). Nothing is
//                                    bound: `#` is not a symbol, so there is
//                                    no name to shadow. Treating arg 0 as a
//                                    binding list here copies the body
//                                    verbatim and leaves every enclosing local
//                                    free inside it -- so `Module[{c = 0},
//                                    Scan[(c = c + 1) &, ...]]` incremented the
//                                    *global* c (self-referentially, hence
//                                    $RecursionLimit) and left the local at 0.
static bool scoping_binds_in_arg0(Expr* e) {
    if (!is_scoping_construct(e)) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Function) return e->data.function.arg_count >= 2;
    return e->data.function.arg_count >= 1;
}

/* The per-walk summary context of substitute_scoping (symsum.h): the binder
 * bits of every name the walk may substitute, and whether summaries may be
 * consulted at all.  The mask is the OUTER env's: an inner scope's filtered
 * env is a subset, so the mask stays a superset there -- conservative. */
typedef struct {
    uint64_t mask; bool fast;
    /* With: the env's replacements are VALUES, whose free symbols an inner
     * scope binding the same name would capture -- such a scope's locals are
     * renamed first (scoping_avoid_values).  Off for Module's fresh locals. */
    bool capture;
    int* renames;                 /* renames made (MATHILDA_SYMSUM_DIFF) */
} SsCtx;

/* Rule, RuleDelayed, Set, SetDelayed: constructs that scope the pattern
 * variables named on their left-hand side. */
static bool ss_is_rule_scope(const Expr* e) {
    if (e->data.function.arg_count != 2 || e->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    return h == SYM_Rule || h == SYM_RuleDelayed || h == SYM_Set || h == SYM_SetDelayed;
}

/* The distinct names of the Pattern[sym, _] nodes in `e` (bounded by cap). */
static void ss_collect_pattern_names(const Expr* e, const char** out, size_t* n, size_t cap) {
    if (e->type != EXPR_FUNCTION) return;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Pattern
        && e->data.function.arg_count == 2
        && e->data.function.args[0]->type == EXPR_SYMBOL) {
        const char* nm = e->data.function.args[0]->data.symbol.name;
        bool dup = false;
        for (size_t k = 0; k < *n && !dup; k++) dup = out[k] == nm;
        if (!dup && *n < cap) out[(*n)++] = nm;
    }
    ss_collect_pattern_names(h, out, n, cap);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        ss_collect_pattern_names(e->data.function.args[i], out, n, cap);
}

static Expr* ss_rec(Expr* e, ScopingEnv* env, const SsCtx* c, bool frozen) {
    if (!e) return NULL;
    SCOPE_STAT(ss_nodes);
    if (e->type == EXPR_SYMBOL) {
        /* A symbol without one of the env's bits names none of its locals:
         * skip the env scan (it averaged 9 entries in the Trager case). */
        if (c->fast && !(symsum_sym_bit(e) & c->mask)) return expr_copy(e);
        ScopingEnv* curr = env;
        while (curr) {
            if (e->data.symbol.name == curr->old_name) {   /* interned */
                return expr_copy(curr->replacement);
            }
            curr = curr->next;
        }
        return expr_copy(e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    if (c->fast) {
        uint64_t b;
        if (symsum_get(e, &b) && !(b & c->mask)) { SCOPE_STAT(ss_skip); return expr_copy(e); }
    }
    /* Everything below a shared node is immutable (copy-on-write), so the
     * summaries this walk fills there stay true. */
    bool cfrozen = frozen || e->refcount >= 2;

    /* Capture avoidance (With): an inner Module / With / Function whose
     * local occurs in a value being substituted is alpha-renamed first, so
     * With[{y = x}, Function[x, x + y][10]] is 10 + x, not 20 (audit
     * With#1).  Every value in the environment is checked, including one
     * the scope itself shadows: that over-renames (harmlessly -- a renamed
     * local is still a fresh local) rather than tracking shadowing here.
     * The environment is short in practice; a long one spills to the heap,
     * so no binding escapes the check. */
    if (c->capture && expr_is_binding_scope(e)) {
        Expr* vals_buf[64];
        Expr** vals = vals_buf;
        size_t nv = 0, cap = 64;
        for (ScopingEnv* cur = env; cur; cur = cur->next) {
            if (nv == cap) {
                Expr** grown = malloc(sizeof(Expr*) * cap * 2);
                if (!grown) break;   /* OOM: check what we have */
                memcpy(grown, vals, sizeof(Expr*) * nv);
                if (vals != vals_buf) free(vals);
                vals = grown;
                cap *= 2;
            }
            vals[nv++] = cur->replacement;
        }
        Expr* safe = nv ? scoping_avoid_values(e, vals, nv, NULL, 0) : NULL;
        if (vals != vals_buf) free(vals);
        if (safe) {
            if (c->renames) (*c->renames)++;
            Expr* r = ss_rec(safe, env, c, false);
            expr_free(safe);
            return r;
        }
    }

    // Handle shadowing in scoping constructs
    ScopingEnv* filtered_env = env;

    if (scoping_binds_in_arg0(e)) {
        // Collect the names this construct binds, so they are removed from the
        // env we push into the body (lexical shadowing).
        const char* shadow_buf[64];
        size_t nshadow = 0;
        Expr* vars = e->data.function.args[0];
        if (vars->type == EXPR_SYMBOL) {
            // Function[x, body] -- a single bare parameter still binds `x`,
            // so it must shadow an enclosing local of the same name.
            shadow_buf[nshadow++] = vars->data.symbol.name;
        } else if (vars->type == EXPR_FUNCTION
                   && vars->data.function.head->type == EXPR_SYMBOL
                   && vars->data.function.head->data.symbol.name == SYM_List) {
            for (size_t i = 0; i < vars->data.function.arg_count && nshadow < 64; i++) {
                Expr* v = vars->data.function.args[i];
                const char* nm = NULL;
                if (v->type == EXPR_SYMBOL) nm = v->data.symbol.name;
                else if (v->type == EXPR_FUNCTION && v->data.function.head->data.symbol.name == SYM_Set && v->data.function.arg_count == 2) {
                    if (v->data.function.args[0]->type == EXPR_SYMBOL) nm = v->data.function.args[0]->data.symbol.name;
                }
                if (nm) shadow_buf[nshadow++] = nm;
            }
        }

        if (nshadow > 0) {
            // Rebuild the env list skipping every shadowed name.
            ScopingEnv* new_env = NULL;
            for (ScopingEnv* curr = env; curr; curr = curr->next) {
                bool shadowed = false;
                for (size_t s = 0; s < nshadow; s++)
                    if (curr->old_name == shadow_buf[s]) { shadowed = true; break; }
                if (!shadowed) {
                    ScopingEnv* node = malloc(sizeof(ScopingEnv));
                    node->old_name = curr->old_name;
                    node->replacement = curr->replacement;
                    node->next = new_env;
                    new_env = node;
                }
            }
            filtered_env = new_env;
        }
    }

    /* A rule or definition scopes its own pattern variables. One named like
     * a local being substituted is renamed to x$ throughout the rule (the
     * reference's form) instead of having the value substituted into the
     * pattern name: With[{x = 5}, x_ -> x] made Pattern[5, _] -> 5, and
     * With[{x = 5}, f[x_] := x]; f[2] gave 5 (audit With#2).  The rename
     * node maps x to x$ and the walk below substitutes it like any other;
     * the summary skip stays sound, since a subtree holding the pattern
     * name x carries x's bit and is visited. */
    Expr* rename_syms[64];
    size_t nrename = 0;
    if (ss_is_rule_scope(e)) {
        const char* pnames[64];
        size_t np = 0;
        ss_collect_pattern_names(e->data.function.args[0], pnames, &np, 64);
        for (size_t k = 0; k < np; k++) {
            bool in_env = false;
            for (ScopingEnv* cur = filtered_env; cur && !in_env; cur = cur->next)
                in_env = cur->old_name == pnames[k];
            if (!in_env) continue;
            char buf[256];
            snprintf(buf, sizeof(buf), "%s$", pnames[k]);
            Expr* fresh = expr_new_symbol(buf);
            ScopingEnv* node = malloc(sizeof(ScopingEnv));
            node->old_name = pnames[k];
            node->replacement = fresh;
            if (filtered_env == env) {
                /* Copy the outer env so the rename node can be prepended
                 * without touching the caller's list (freed below with it). */
                ScopingEnv* copy = NULL;
                ScopingEnv** tail = &copy;
                for (ScopingEnv* cur = env; cur; cur = cur->next) {
                    ScopingEnv* nn = malloc(sizeof(ScopingEnv));
                    *nn = *cur;
                    nn->next = NULL;
                    *tail = nn;
                    tail = &nn->next;
                }
                filtered_env = copy;
            }
            node->next = filtered_env;   /* found first: shadows the env's x */
            filtered_env = node;
            rename_syms[nrename++] = fresh;
        }
    }

    Expr* args_stack[8];                 /* small arities: no heap buffer */
    Expr** new_args = e->data.function.arg_count <= 8 ? args_stack
                    : malloc(sizeof(Expr*) * e->data.function.arg_count);
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        // First argument of scoping constructs is the variable list:
        // substitute into each binding's RHS (which sees the outer
        // scope, i.e. the original env -- the rebound names propagate
        // back into bindings under simultaneous-binding semantics) but
        // NOT into the LHS name (which is a binding occurrence).
        // Without this, `With[{q = 12}, With[{k = q}, k]]` would leave
        // the inner `q` in `k = q` as a free symbol, and the CRC table
        // pattern `With[{q = 4 a c - b^2, k = (4 c)/q}, ...]` (which
        // relies on the outer-substituted k getting the value of q)
        // would fall apart on every q-dependent recursion.
        if (i == 0 && scoping_binds_in_arg0(e)) {
            Expr* vars_list = e->data.function.args[i];
            if (vars_list->type == EXPR_FUNCTION
                && vars_list->data.function.head
                && vars_list->data.function.head->type == EXPR_SYMBOL
                && vars_list->data.function.head->data.symbol.name == SYM_List) {
                size_t nb = vars_list->data.function.arg_count;
                Expr** new_b = malloc(sizeof(Expr*) * (nb > 0 ? nb : 1));
                for (size_t bi = 0; bi < nb; bi++) {
                    Expr* b = vars_list->data.function.args[bi];
                    if (b->type == EXPR_FUNCTION && b->data.function.head
                        && b->data.function.head->type == EXPR_SYMBOL
                        && (b->data.function.head->data.symbol.name == SYM_Set
                            || b->data.function.head->data.symbol.name == SYM_SetDelayed)
                        && b->data.function.arg_count == 2) {
                        Expr* rhs = ss_rec(b->data.function.args[1], env, c, cfrozen);
                        if (rhs == b->data.function.args[1]) {
                            expr_free(rhs);
                            new_b[bi] = expr_copy(b);
                        } else {
                            Expr* lhs = expr_copy(b->data.function.args[0]);
                            Expr* head_copy = expr_copy(b->data.function.head);
                            Expr* bargs[2] = { lhs, rhs };
                            new_b[bi] = expr_new_function(head_copy, bargs, 2);
                        }
                    } else {
                        new_b[bi] = expr_copy(b);
                    }
                }
                bool same = true;
                for (size_t bi = 0; bi < nb && same; bi++)
                    same = new_b[bi] == vars_list->data.function.args[bi];
                if (same) {
                    for (size_t bi = 0; bi < nb; bi++) expr_free(new_b[bi]);
                    new_args[i] = expr_copy(vars_list);
                } else {
                    Expr* lhead_copy = expr_copy(vars_list->data.function.head);
                    new_args[i] = expr_new_function(lhead_copy, new_b, nb);
                }
                free(new_b);
            } else {
                new_args[i] = expr_copy(vars_list);
            }
        } else {
            new_args[i] = ss_rec(e->data.function.args[i], filtered_env, c, cfrozen);
        }
    }
    Expr* new_head = ss_rec(e->data.function.head, filtered_env, c, cfrozen);
    /* Share a subtree no local occurs in: the node comes back as itself, as in
     * replace_bindings, so applying f[x_] := Module[...] copies only the paths
     * that change -- once by the rule's substitution, once by the renaming --
     * instead of the whole body twice (and keeps the shared nodes' evaluation
     * stamps and hashes). */
    bool unchanged = new_head == e->data.function.head;
    for (size_t i = 0; i < e->data.function.arg_count && unchanged; i++)
        unchanged = new_args[i] == e->data.function.args[i];
    Expr* res;
    if (unchanged) {
        for (size_t i = 0; i < e->data.function.arg_count; i++) expr_free(new_args[i]);
        expr_free(new_head);
        if (c->fast && cfrozen) { symsum_fill(e); SCOPE_STAT(ss_fill); }
        res = expr_copy(e);
    } else {
        res = expr_new_function(new_head, new_args, e->data.function.arg_count);
    }
    if (new_args != args_stack) free(new_args);

    if (filtered_env != env) {
        ScopingEnv* tmp = filtered_env;
        while (tmp) {
            ScopingEnv* next = tmp->next;
            free(tmp);
            tmp = next;
        }
    }
    for (size_t k = 0; k < nrename; k++) expr_free(rename_syms[k]);

    return res;
}


/* Rename (Module, scoping_apply_rename) or substitute values (With) for the
 * env's names throughout `e`, lexically: inner scopes shadow, binding lists
 * see the outer env, held code is renamed too.  Unchanged subtrees come back
 * shared.  A subtree whose binder summary holds none of the env's bits is
 * returned at once without being visited (docs/design/scoping_substitution.md):
 * the env's names are registered as binders first, so their bits exist and a
 * summary that predates a registration is invalid by its epoch. */
static Expr* substitute_scoping_in(Expr* e, ScopingEnv* env, bool frozen, bool capture) {
    if (!e) return NULL;
    SCOPE_STAT(ss_top);
    int renames = 0;
    SsCtx c = { 0, false, capture, &renames };
#ifndef MTH_NO_SYMSUM
    if (g_symsum_on) {
        for (ScopingEnv* n = env; n; n = n->next) {
            SymbolDef* d = intern_symbol_node(n->old_name);
            symsum_register_binder(d);
            c.mask |= symsum_def_bit(d);
        }
        c.fast = g_symsum_on != 0;   /* a registration can exhaust the epoch */
    }
#endif
    Expr* r = ss_rec(e, env, &c, frozen || e->refcount >= 2);
#ifndef MTH_NO_SYMSUM
    if (c.fast && g_symsum_diff) {
        int renames2 = 0;
        SsCtx slow = { 0, false, capture, &renames2 };
        Expr* r2 = ss_rec(e, env, &slow, false);
        /* renames mint fresh names: compare the counts, and the trees when
         * neither walk renamed */
        if (renames2 != renames || (renames == 0 && !expr_eq(r, r2))) {
            char* a = expr_to_string(r); char* b = expr_to_string(r2);
            fprintf(stderr, "MATHILDA_SYMSUM_DIFF: substitute_scoping differs\n  fast: %s\n  slow: %s\n",
                    a ? a : "?", b ? b : "?");
            abort();
        }
        expr_free(r2);
    }
#endif
    return r;
}

static Expr* substitute_scoping(Expr* e, ScopingEnv* env) {
    return substitute_scoping_in(e, env, false, false);
}

/* Counter for the "$"-less names of Unique["x"] / Unique[] (x12, $13). It is
 * deliberately separate from $ModuleNumber, which numbers only the x$nnn names
 * that Module and Unique[x] produce. */
static int64_t unique_string_number = 1;

/* One Unique source: the name prefix plus which counter numbers it. */
typedef struct {
    const char* prefix;
    bool dollar;   /* Symbol source: name x$nnn from $ModuleNumber; else xnnn */
} UniqueSrc;

/* Classify a Unique source. A Symbol contributes its name and the x$nnn form;
 * a String its characters and the xnnn form. Anything else -> false. */
static bool unique_source_of(Expr* e, UniqueSrc* out) {
    if (e->type == EXPR_SYMBOL) { out->prefix = e->data.symbol.name; out->dollar = true; return true; }
    /* A string must itself name a symbol: Unique["1abc"] made the unparseable
     * symbol 1abc1 (audit Unique#1). */
    if (e->type == EXPR_STRING && symbol_name_is_valid(e->data.string)) {
        out->prefix = e->data.string; out->dollar = false; return true;
    }
    return false;
}

/* The node of a fresh Temporary symbol `name` (not yet interned), made
 * reclaimable exactly like a Module local: the SymbolDef is flagged before any
 * node names it, so every node is counted, and it is queued at once, so a
 * sweep removes it as soon as nothing outside its own definitions refers to it
 * (the reference's Temporary semantics).  Unique used to intern a permanent
 * symbol per call, so every scratch symbol an internal .m method made with
 * Unique["s"] -- and every capture-avoiding rename of a nested Function /
 * Module / With local (scoping_capture_avoid), which draws its names from
 * here -- stayed in the symbol table for the whole session: the table grew on
 * every Integrate call through the Trager or ParallelMixed methods. */
static Expr* unique_new_temp(const char* name) {
    bool fresh = false;
    SymbolDef* d = symtab_intern_def(name, &fresh);
    d->attributes |= ATTR_TEMPORARY;
    bool temp = fresh && symtab_temp_begin(d);
    Expr* node = expr_new_symbol_def(d);
    /* The caller's node is live, so this only queues the symbol for a sweep. */
    if (temp) symtab_temp_release(d);
    return node;
}

/* Build a batch of fresh symbols, one per source. Every source of one kind
 * starts from that kind's current counter value n; a name that already exists
 * (including one made earlier in this batch) advances that element's suffix
 * until it is fresh. So Unique[{a, b}] is {a$n, b$n} but Unique[{a, a}] is
 * {a$n, a$(n+1)}, and the counter then moves past the largest suffix used.
 * Each symbol is registered Temporary. out[] must have room for `count`. */
static void unique_make_batch(const UniqueSrc* srcs, size_t count, Expr** out) {
    char buf[512];
    int64_t base_str = unique_string_number;
    int64_t next_str = base_str;
    /* The $ModuleNumber names are numbered by OFFSET from the counter, which
     * may be past the int64 range (module_number_text); the counter then
     * moves past the largest offset used. */
    int64_t next_mod_off = 0;
    bool any_mod = false;
    for (size_t i = 0; i < count; i++) {
        if (srcs[i].dollar) {
            int64_t off = 0;
            for (;; off++) {
                char* num = module_number_text(off);
                size_t blen = strlen(srcs[i].prefix) + (num ? strlen(num) : 0) + 2;
                char* name = malloc(blen);
                snprintf(name, blen, "%s$%s", srcs[i].prefix, num ? num : "");
                free(num);
                if (symtab_lookup(name) == NULL) {
                    out[i] = unique_new_temp(name);
                    free(name);
                    break;
                }
                free(name);
            }
            any_mod = true;
            if (off + 1 > next_mod_off) next_mod_off = off + 1;
            continue;
        }
        int64_t n = base_str;
        for (;; n++) {
            snprintf(buf, sizeof(buf), "%s%lld", srcs[i].prefix, (long long)n);
            if (symtab_lookup(buf) == NULL) break;
        }
        out[i] = unique_new_temp(buf);
        if (n + 1 > next_str) next_str = n + 1;
    }
    unique_string_number = next_str;
    if (any_mod) module_number_add(next_mod_off);
}

/* Unique::usym -- the argument is neither a symbol nor a name string. */
Expr* mth_scratch_symbol(const char* prefix) {
    UniqueSrc src = { prefix, true };
    Expr* out[1];
    unique_make_batch(&src, 1, out);
    return out[0];
}

static void unique_usym(Expr* bad) {
    char* str = bad->type == EXPR_STRING ? mathilda_strdup(bad->data.string)
                                         : expr_to_string(bad);
    mth_message("Unique", "usym", "%s is not a symbol or a valid symbol name.", str ? str : "?");
    free(str);
}

/* Unique[] / Unique["x"] / Unique[x] / Unique[{a, b, ...}] -- generate one or
 * more fresh, never-before-used symbols with the Temporary attribute.
 * Unique[x] gives x$nnn numbered by $ModuleNumber (the Module convention);
 * Unique["x"] gives xnnn and Unique[] gives $nnn, numbered by their own
 * counter. A list gives one fresh symbol per element (see unique_make_batch). */
Expr* builtin_unique(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;

    /* Unique[] -> a single "$"<n> symbol. */
    if (argc == 0) {
        UniqueSrc src = { "$", false };
        Expr* out[1];
        unique_make_batch(&src, 1, out);
        return out[0];
    }
    /* Unique[x, attrs] / Unique[{x, ...}, attrs]: the fresh symbols, each
     * also given the attributes attrs (a name or a list of names), as
     * SetAttributes would (audit Unique#2). */
    if (argc == 2) {
        Expr* one = expr_new_function(expr_new_symbol("Unique"),
                                      (Expr*[]){ expr_copy(res->data.function.args[0]) }, 1);
        Expr* made = builtin_unique(one);
        expr_free(one);
        if (!made) return NULL;
        Expr* sa = expr_new_function(expr_new_symbol("SetAttributes"),
                                     (Expr*[]){ expr_copy(made),
                                                expr_copy(res->data.function.args[1]) }, 2);
        Expr* r = evaluate(sa);
        expr_free(sa);
        expr_free(r);
        return made;
    }
    if (argc != 1) return NULL;
    Expr* arg = res->data.function.args[0];

    /* $ModuleNumber may have been reassigned by the user; honour it, as
     * Module does. */
    (void)module_number_peek();

    /* Unique[{a, b, ...}] -> list of fresh symbols, one per element. */
    if (arg->type == EXPR_FUNCTION && arg->data.function.head->type == EXPR_SYMBOL
        && arg->data.function.head->data.symbol.name == SYM_List) {
        size_t n = arg->data.function.arg_count;
        UniqueSrc* srcs = malloc((n ? n : 1) * sizeof(UniqueSrc));
        for (size_t i = 0; i < n; i++) {
            if (!unique_source_of(arg->data.function.args[i], &srcs[i])) {
                unique_usym(arg->data.function.args[i]);
                free(srcs);
                return NULL;
            }
        }
        Expr* list = expr_new_function(expr_new_symbol(SYM_List), NULL, n);
        unique_make_batch(srcs, n, list->data.function.args);
        free(srcs);
        return list;
    }

    /* Unique["x"] / Unique[x] -> one fresh symbol. */
    UniqueSrc src;
    if (!unique_source_of(arg, &src)) {
        unique_usym(arg);
        return NULL;
    }
    Expr* out[1];
    unique_make_batch(&src, 1, out);
    return out[0];
}

/* ------------------------------------------------------------------------
 * Capture-avoiding pattern substitution support (used by replace_bindings).
 *
 * A rule's RHS may hold a scoping construct (Module/Block/With/Function/Table).
 * When a pattern binding carries a free symbol whose name equals one of that
 * construct's bound locals, the naive substitution injects the symbol into the
 * body, where the construct's later localization captures it:
 *   g[v_] := Module[{e = 1}, v + e];  g[e + 1]   gave 3, must give 2 + e.
 * The fix renames every colliding local to a fresh symbol *before* the binding
 * is substituted, so the injected symbol and the (renamed) local stay distinct.
 * See docs/notes/MATHILDA_DIVERGENCES.md A11.
 * ------------------------------------------------------------------------ */

/* True when `e` is a scoping construct that actually binds names.
 *
 * Block is deliberately EXCLUDED: its scope is DYNAMIC, not lexical, so a
 * symbol arriving from a caller's value is precisely what it means to rebind,
 * and renaming the local to avoid "capturing" it destroys the construct's whole
 * purpose. Mathematica agrees -- with the A11 example read over Block,
 *
 *     g[v_] := Block[{e = 1}, v + e];   g[e + 1]
 *
 * Mathematica gives 3 (the injected e sees the Block's value), where the same
 * shape over Module gives 2 + e. Renaming here broke the standard idiom of
 * Block-ing a function symbol to install a temporary rewrite hook and then
 * evaluating a held body that calls it: the hook was installed on a renamed
 * symbol and the body kept reaching the original. */
bool expr_is_binding_scope(Expr* e) {
    if (!is_scoping_construct(e)) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Block) return false;                          /* dynamic scope */
    return scoping_binds_in_arg0(e);
}

/* Collect the names `e` binds into out[0..*n) (bounded by cap). Mirrors the
 * shadow-name collection in substitute_scoping. */
static void scoping_collect_locals(Expr* e, const char** out, size_t* n, size_t cap) {
    Expr* vars = e->data.function.args[0];
    if (vars->type == EXPR_SYMBOL) {                    /* Function[x, body] */
        if (*n < cap) out[(*n)++] = vars->data.symbol.name;
    } else if (vars->type == EXPR_FUNCTION
               && vars->data.function.head->type == EXPR_SYMBOL
               && vars->data.function.head->data.symbol.name == SYM_List) {
        for (size_t i = 0; i < vars->data.function.arg_count && *n < cap; i++) {
            Expr* v = vars->data.function.args[i];
            if (v->type == EXPR_SYMBOL) out[(*n)++] = v->data.symbol.name;
            else if (v->type == EXPR_FUNCTION
                     && v->data.function.head->data.symbol.name == SYM_Set
                     && v->data.function.arg_count == 2
                     && v->data.function.args[0]->type == EXPR_SYMBOL)
                out[(*n)++] = v->data.function.args[0]->data.symbol.name;
        }
    }
}

/* Rename a bare binding-occurrence symbol per the rename env, else copy it. */
static Expr* rename_bound_symbol(Expr* sym, ScopingEnv* ren) {
    if (sym->type == EXPR_SYMBOL)
        for (ScopingEnv* c = ren; c; c = c->next)
            if (strcmp(sym->data.symbol.name, c->old_name) == 0)
                return expr_copy(c->replacement);
    return expr_copy(sym);
}

/* One binding-list entry: bare `L`, or `Set[L, init]`/`SetDelayed[L, init]`.
 * Rename L per `ren`.  The init value is evaluated OUTSIDE the scope, so it
 * does not see the locals and is not renamed: Module[{y = y + 1}, y] renamed
 * to Module[{y$1 = y$1 + 1}, y$1] would read the local it initialises. */
static Expr* rename_binding_entry(Expr* b, ScopingEnv* ren) {
    if (b->type == EXPR_FUNCTION && b->data.function.head->type == EXPR_SYMBOL
        && (b->data.function.head->data.symbol.name == SYM_Set
            || b->data.function.head->data.symbol.name == SYM_SetDelayed)
        && b->data.function.arg_count == 2
        && b->data.function.args[0]->type == EXPR_SYMBOL) {
        Expr* lhs = rename_bound_symbol(b->data.function.args[0], ren);
        Expr* rhs = expr_copy(b->data.function.args[1]);
        Expr* bargs[2] = { lhs, rhs };
        return expr_new_function(expr_copy(b->data.function.head), bargs, 2);
    }
    return rename_bound_symbol(b, ren);
}

/* Rebuild `e` with its own bound locals alpha-renamed per `ren`. Bodies, init
 * values and iterator limits are rewritten with substitute_scoping (which
 * respects any inner scope that re-binds the same name); binding occurrences
 * are renamed directly. */
static Expr* scoping_apply_rename(Expr* e, ScopingEnv* ren) {
    const char* h = e->data.function.head->data.symbol.name;
    size_t argc = e->data.function.arg_count;
    Expr** na = malloc(sizeof(Expr*) * (argc > 0 ? argc : 1));

    if (h == SYM_Function) {
        Expr* params = e->data.function.args[0];
        if (params->type == EXPR_FUNCTION
            && params->data.function.head->type == EXPR_SYMBOL
            && params->data.function.head->data.symbol.name == SYM_List) {
            size_t nn = params->data.function.arg_count;
            Expr** nb = malloc(sizeof(Expr*) * (nn > 0 ? nn : 1));
            for (size_t j = 0; j < nn; j++)
                nb[j] = rename_bound_symbol(params->data.function.args[j], ren);
            na[0] = expr_new_function(expr_copy(params->data.function.head), nb, nn);
            free(nb);
        } else {
            na[0] = rename_bound_symbol(params, ren);
        }
        for (size_t i = 1; i < argc; i++)
            na[i] = substitute_scoping(e->data.function.args[i], ren);
    } else {   /* Module / Block / With : args[0] = List[bindings], args[1] = body */
        Expr* vars = e->data.function.args[0];
        if (vars->type == EXPR_FUNCTION
            && vars->data.function.head->type == EXPR_SYMBOL
            && vars->data.function.head->data.symbol.name == SYM_List) {
            size_t nn = vars->data.function.arg_count;
            Expr** nb = malloc(sizeof(Expr*) * (nn > 0 ? nn : 1));
            for (size_t j = 0; j < nn; j++)
                nb[j] = rename_binding_entry(vars->data.function.args[j], ren);
            na[0] = expr_new_function(expr_copy(vars->data.function.head), nb, nn);
            free(nb);
        } else {
            na[0] = substitute_scoping(vars, ren);
        }
        for (size_t i = 1; i < argc; i++)
            na[i] = substitute_scoping(e->data.function.args[i], ren);
    }

    Expr* r = expr_new_function(expr_copy(e->data.function.head), na, argc);
    free(na);
    return r;
}

/* If substituting values carrying any name in danger[0..ndanger) into `e`'s body
 * could capture one of e's bound locals, return a fresh copy of `e` with the
 * colliding locals alpha-renamed; otherwise return NULL (caller keeps `e`). */
Expr* scoping_capture_avoid(Expr* e, const char** danger, size_t ndanger) {
    if (ndanger == 0 || !expr_is_binding_scope(e)) return NULL;

    const char* locals[64]; size_t nloc = 0;
    scoping_collect_locals(e, locals, &nloc, 64);

    const char* clash[64]; size_t nclash = 0;
    for (size_t i = 0; i < nloc && nclash < 64; i++)
        for (size_t d = 0; d < ndanger; d++)
            if (strcmp(locals[i], danger[d]) == 0) { clash[nclash++] = locals[i]; break; }
    if (nclash == 0) return NULL;

    /* A fresh L$<n> per colliding local, matching Module's own naming. */
    UniqueSrc srcs[64];
    for (size_t i = 0; i < nclash; i++) { srcs[i].prefix = clash[i]; srcs[i].dollar = true; }
    Expr* fresh[64];
    unique_make_batch(srcs, nclash, fresh);

    ScopingEnv* ren = NULL;
    for (size_t i = 0; i < nclash; i++) {
        ScopingEnv* node = malloc(sizeof(ScopingEnv));
        node->old_name = clash[i];
        node->replacement = fresh[i];   /* freed with the env below */
        node->next = ren;
        ren = node;
    }

    Expr* result = scoping_apply_rename(e, ren);

    while (ren) {
        ScopingEnv* nx = ren->next;
        expr_free(ren->replacement);
        free(ren);
        ren = nx;
    }
    return result;
}

/* Does `v` mention the symbol `name` (interned) anywhere, heads included?
 * A valid binder summary without the name's bit answers no at once. */
static bool scope_value_mentions(const Expr* v, const char* name, uint64_t bit) {
    if (!v) return false;
    if (v->type == EXPR_SYMBOL) return v->data.symbol.name == name;
    if (v->type != EXPR_FUNCTION) return false;
#ifndef MTH_NO_SYMSUM
    uint64_t b;
    if (bit && g_symsum_on && symsum_get(v, &b) && !(b & bit)) return false;
#endif
    if (scope_value_mentions(v->data.function.head, name, bit)) return true;
    for (size_t i = 0; i < v->data.function.arg_count; i++)
        if (scope_value_mentions(v->data.function.args[i], name, bit)) return true;
    return false;
}

#ifndef MTH_NO_SYMSUM
/* The binder bits of every symbol in `v`, filling the summary of each
 * immutable FUNCTION node on the way (one reached through a shared node, or
 * shared itself), so the next capture check of the same value is one
 * summary read.  A pure function applied to a stored expression asks this
 * at every nested Module / With / Function of every call: without the fill,
 * Function[x, Module[{t = x}, ...]][big] walked all of big per call. */
static uint64_t scope_value_bits(Expr* v, bool frozen) {
    if (v->type == EXPR_SYMBOL) return symsum_leaf_bits(v);
    if (v->type != EXPR_FUNCTION) return 0;
    uint64_t b;
    if (symsum_get(v, &b)) return b;
    bool cfrozen = frozen || v->refcount >= 2;
    b = scope_value_bits(v->data.function.head, cfrozen);
    for (size_t i = 0; i < v->data.function.arg_count; i++)
        if (v->data.function.args[i])
            b |= scope_value_bits(v->data.function.args[i], cfrozen);
    if (cfrozen) symsum_put(v, b);
    return b;
}
#endif

Expr* scoping_avoid_values(Expr* e, Expr* const* vals, size_t nvals,
                           const char* const* shadowed, size_t nshadowed) {
    if (!expr_is_binding_scope(e)) return NULL;
    const char* locals[64]; size_t nloc = 0;
    scoping_collect_locals(e, locals, &nloc, 64);
    const char* clash[64]; size_t nclash = 0;
    uint64_t bits[64];
    bool live[64];
    for (size_t i = 0; i < nloc; i++) {
        live[i] = true;
        for (size_t k = 0; k < nshadowed && live[i]; k++) live[i] = shadowed[k] != locals[i];
        bits[i] = 0;
#ifndef MTH_NO_SYMSUM
        /* Register every local first: a registration may advance the epoch,
         * which would invalidate a value summary computed before it. */
        if (live[i] && g_symsum_on) {
            SymbolDef* d = intern_symbol_node(locals[i]);
            symsum_register_binder(d);
            bits[i] = symsum_def_bit(d);
        }
#endif
    }
#ifndef MTH_NO_SYMSUM
    /* The values' summaries, once: a local whose bit is in none of them is
     * certainly absent (a set bit may be a shared one, so it is confirmed by
     * the exact walk below). */
    uint64_t vbits = 0;
    bool have_vbits = g_symsum_on;
    if (have_vbits)
        for (size_t k = 0; k < nvals; k++)
            if (vals[k]) vbits |= scope_value_bits(vals[k], false);
#endif
    for (size_t i = 0; i < nloc; i++) {
        if (!live[i]) continue;
#ifndef MTH_NO_SYMSUM
        if (have_vbits && bits[i] && !(vbits & bits[i])) continue;
#endif
        bool hit = false;
        for (size_t k = 0; k < nvals && !hit; k++)
            hit = scope_value_mentions(vals[k], locals[i], bits[i]);
        if (hit) clash[nclash++] = locals[i];
    }
    return nclash ? scoping_capture_avoid(e, clash, nclash) : NULL;
}

/* The local a binding-list entry names: a bare Symbol or Set[sym, v] (and, for
 * With, SetDelayed[sym, v]); NULL for any other shape. */
static const char* scoping_entry_name(const Expr* v, bool is_with) {
    if (v->type == EXPR_SYMBOL) return is_with ? NULL : v->data.symbol.name;
    if (v->type != EXPR_FUNCTION || v->data.function.arg_count != 2
        || v->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* h = v->data.function.head->data.symbol.name;
    /* x := v is a local spec of all three, as in the reference (issue #232) */
    if (h != SYM_Set && h != SYM_SetDelayed) return NULL;
    const Expr* l = v->data.function.args[0];
    return l->type == EXPR_SYMBOL ? l->data.symbol.name : NULL;
}

/* Does the binding list `vars` (a List) name one local twice?  Then report
 * Head::dup and return true: the construct stays unevaluated, as in the
 * reference.  Accepting it was not harmless for Block -- the frame saved the
 * symbol twice, the second slot capturing the first initializer's value, so
 * x = 5; Block[{x = 1, x = 2}, x] left x = 1 behind (audit Block#1).  Names
 * are interned, so this is a pointer scan; binding lists are short. */
static bool scoping_reject_duplicates(const char* head, Expr* vars, bool is_with) {
    size_t n = vars->data.function.arg_count;
    for (size_t i = 1; i < n; i++) {
        const char* a = scoping_entry_name(vars->data.function.args[i], is_with);
        if (!a) continue;
        for (size_t j = 0; j < i; j++) {
            if (scoping_entry_name(vars->data.function.args[j], is_with) != a) continue;
            char* spec = expr_to_string(vars);
            mth_message(head, "dup",
                        "Duplicate local variable %s found in local variable specification %s.",
                        a, spec ? spec : "");
            free(spec);
            return true;
        }
    }
    return false;
}

/* Does Block's binding list `vars` name a Locked symbol?  Then report
 * Block::lockv (a bare symbol) or Block::lockt (an assignment) and return
 * true: the Block stays unevaluated, as in the reference -- a Locked symbol
 * cannot be localized (issue #170).  Runs after scoping_reject_bad_specs, so
 * every entry names a symbol. */
static bool block_reject_locked(Expr* vars) {
    size_t n = vars->data.function.arg_count;
    for (size_t i = 0; i < n; i++) {
        Expr* v = vars->data.function.args[i];
        const char* a = scoping_entry_name(v, false);
        if (!a || !(get_attributes(a) & ATTR_LOCKED)) continue;
        char* spec = expr_to_string(vars);
        if (v->type == EXPR_SYMBOL) {
            mth_message(SYM_Block, "lockv",
                        "Cannot localize locked symbol %s in local variable specification %s.",
                        a, spec ? spec : "");
        } else {
            char* as = expr_to_string(v);
            mth_message(SYM_Block, "lockt",
                        "Cannot localize locked symbol %s in assignment %s from local variable specification %s.",
                        a, as ? as : "", spec ? spec : "");
            free(as);
        }
        free(spec);
        return true;
    }
    return false;
}

/* Is every entry of the binding list `vars` a well-formed local spec (a Symbol,
 * Set[sym, v] or SetDelayed[sym, v] for Module/Block; Set/SetDelayed[sym, v]
 * for With)?  Else
 * report Head::lvsym (Module, Block) or With::lvset and return true: the
 * construct stays unevaluated, as in the reference.  Skipping the entry, as
 * this did before, silently ran the body with the spec ignored (audit Block#2,
 * With#3: Block[{1}, 2] gave 2, With[{x}, x] gave x). */
static bool scoping_reject_bad_specs(const char* head, Expr* vars, bool is_with) {
    size_t n = vars->data.function.arg_count;
    for (size_t i = 0; i < n; i++) {
        Expr* v = vars->data.function.args[i];
        if (scoping_entry_name(v, is_with)) continue;
        char* spec = expr_to_string(vars);
        char* bad = expr_to_string(v);
        /* the reference's three messages: an assignment to a non-symbol
         * (lvset), a With variable without a value (lvws), anything else
         * (lvsym) */
        bool assign = v->type == EXPR_FUNCTION && v->data.function.arg_count == 2
                      && v->data.function.head->type == EXPR_SYMBOL
                      && (v->data.function.head->data.symbol.name == SYM_Set
                          || v->data.function.head->data.symbol.name == SYM_SetDelayed);
        if (assign) {
            char* lhs = expr_to_string(v->data.function.args[0]);
            mth_message(head, "lvset",
                        "Local variable specification %s contains %s, which is an assignment to %s; only assignments to symbols are allowed.",
                        spec ? spec : "", bad ? bad : "", lhs ? lhs : "");
            free(lhs);
        } else if (is_with && v->type == EXPR_SYMBOL)
            mth_message(head, "lvws",
                        "Variable %s in local variable specification %s requires a value.",
                        bad ? bad : "", spec ? spec : "");
        else
            mth_message(head, "lvsym",
                        "Local variable specification %s contains %s, which is not a symbol or an assignment to a symbol.",
                        spec ? spec : "", bad ? bad : "");
        free(spec); free(bad);
        return true;
    }
    return false;
}

/* Is the local-variable specification `vars` something other than a List?
 * Then report Head::lvlist ("Local variable specification x is not a List.")
 * and return true: the construct stays unevaluated (audit Module#4, Block#3,
 * With#6). */
static bool scoping_reject_non_list(const char* head, const Expr* vars) {
    if (head_is((Expr*)vars, SYM_List)) return false;
    char* spec = expr_to_string_outputform((Expr*)vars);
    mth_message(head, "lvlist", "Local variable specification %s is not a List.",
                spec ? spec : "");
    free(spec);
    return true;
}

/* The decimal digits of v (v >= 0 in practice; a sign is kept) into out,
 * which holds at least 21 bytes.  snprintf's format parsing cost more than
 * the rest of building a Module local. */
static void module_number_digits(char* out, long long v) {
    char tmp[24];
    size_t n = 0;
    unsigned long long u = v < 0 ? 0ULL - (unsigned long long)v : (unsigned long long)v;
    do { tmp[n++] = (char)('0' + (int)(u % 10)); u /= 10; } while (u);
    size_t k = 0;
    if (v < 0) out[k++] = '-';
    while (n) out[k++] = tmp[--n];
    out[k] = '\0';
}

/* Mark the OwnValue rule `lhs` of `def` as a delayed one (x := v), so
 * OwnValues shows it as :> -- its stored value is the held v, re-evaluated at
 * every use either way. */
static void scoping_mark_delayed(SymbolDef* def, const Expr* lhs) {
    for (Rule* r = def ? def->own_values : NULL; r; r = r->next)
        if (expr_eq(r->pattern, (Expr*)lhs)) { r->delayed = 1; return; }
}

Expr* builtin_module(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* vars = res->data.function.args[0];
    Expr* body = res->data.function.args[1];

    if (scoping_reject_non_list(SYM_Module, vars)) return NULL;
    if (scoping_reject_bad_specs(SYM_Module, vars, false)) return NULL;
    if (scoping_reject_duplicates(SYM_Module, vars, false)) return NULL;

    size_t var_count = vars->data.function.arg_count;
    ScopingEnv* env = NULL;

    /* Take this call's $ModuleNumber (see module_number_sync). */
    module_number_peek();
    /* The local's $nnn suffix: on the stack for a machine counter (the hot
     * case), in GMP text past it. */
    char mn_stack[24];
    char* mn_text = mn_stack;
    if (!g_mn_big_on) module_number_digits(mn_stack, (long long)module_number);
    else mn_text = module_number_text(0);
    size_t mn_len = strlen(mn_text);
    module_number_add(1);
    if (g_module_clock_bump) eval_clock_bump_binding(g_mn_def);

    typedef struct {
        char* new_name;
        Expr* init_val;
        SymbolDef* temp;   /* the fresh local, counted for reclamation; NULL if not */
    } VarInfo;
    VarInfo* info = calloc(var_count, sizeof(VarInfo));
    Expr* module_thrown = NULL;   /* an initializer's in-flight Throw */

    for (size_t i = 0; i < var_count; i++) {
        Expr* v = vars->data.function.args[i];
        const char* orig_name = NULL;
        Expr* init_val = NULL;
        bool delayed = false;

        if (v->type == EXPR_SYMBOL) {
            orig_name = v->data.symbol.name;
        } else if (v->type == EXPR_FUNCTION && v->data.function.head->data.symbol.name == SYM_Set && v->data.function.arg_count == 2) {
            if (v->data.function.args[0]->type == EXPR_SYMBOL) {
                orig_name = v->data.function.args[0]->data.symbol.name;
                init_val = evaluate(v->data.function.args[1]);
                /* A Throw or Abort out of an initializer leaves the Module at once (the
                 * body is skipped); the locals made so far are released below. */
                if (eval_is_inflight_unwind(init_val)) { module_thrown = init_val; break; }
            }
        } else if (v->type == EXPR_FUNCTION && v->data.function.head->data.symbol.name == SYM_SetDelayed
                   && v->data.function.arg_count == 2
                   && v->data.function.args[0]->type == EXPR_SYMBOL) {
            /* x := v: the local holds v unevaluated and evaluates it at each
             * use.  As in the reference, v is not renamed: it refers to the
             * symbols outside (Module[{a = 1, b := a}, {a, b}] is {1, a}). */
            orig_name = v->data.function.args[0]->data.symbol.name;
            init_val = expr_copy(v->data.function.args[1]);
            delayed = true;
        }

        if (orig_name) {
            /* Sized to the name: a fixed buffer truncated a long name before
             * its $nnn suffix, so two Module calls shared one local (audit
             * Module#1). */
            /* name$nnn by hand: two snprintf calls per local were a quarter
             * of a small Module function's call. */
            size_t olen = strlen(orig_name);
            char* buf = malloc(olen + mn_len + 2);
            memcpy(buf, orig_name, olen);
            buf[olen] = '$';
            memcpy(buf + olen + 1, mn_text, mn_len + 1);
            info[i].new_name = buf;
            info[i].init_val = init_val;

            /* Register the temporary symbol BEFORE any node names it, so every
             * node is counted (symtab_temp_begin).  A name that already exists
             * (a user's own x$123) is used but never counted or reclaimed. */
            /* One lookup per local: create-or-find, reporting freshness (a new
             * name has no node yet), then build its node and value from the
             * SymbolDef in hand rather than re-interning buf three times. */
            bool fresh = false;
            SymbolDef* ld = symtab_intern_def(buf, &fresh);
            ld->attributes |= ATTR_TEMPORARY;
            if (fresh && symtab_temp_begin(ld)) info[i].temp = ld;

            ScopingEnv* new_node = malloc(sizeof(ScopingEnv));
            new_node->old_name = orig_name;
            new_node->replacement = expr_new_symbol_def(ld);
            new_node->next = env;
            env = new_node;
            if (init_val) {
                /* A fresh name's first binding needs no clock bump. */
                if (fresh && !g_module_clock_bump)
                    symtab_bind_fresh_local(ld, new_node->replacement, init_val);
                else
                    symtab_add_own_value_def(ld, new_node->replacement, init_val);
                if (delayed) scoping_mark_delayed(ld, new_node->replacement);
            }
        }
    }
    if (mn_text != mn_stack) free(mn_text);

    Expr* final_res;
    if (module_thrown) {
        final_res = module_thrown;
    } else {
        /* The body of a shared Module/With node is immutable: fill summaries. */
        Expr* substituted_body = substitute_scoping_in(body, env, res->refcount >= 2, false);
        final_res = evaluate(substituted_body);
        expr_free(substituted_body);
    }

    /* Trap Return[v, Module]. A plain Return[v] passes through: as in the
     * reference it leaves the enclosing definition, not this Module, so a
     * nested Module (or one inside a With or a loop) does not stop it.
     * Return[v, h] for another h is handed upward unchanged too. */
    {
        Expr* rv = NULL;
        EvalReturnAction ra = eval_classify_return_targeted(final_res, SYM_Module, &rv);
        if (ra == EVAL_RETURN_CONSUME) {
            expr_free(final_res);
            final_res = rv;
        }
        /* PROPAGATE / NONE: final_res is returned unchanged. */
    }

    // Cleanup env and info
    while (env) {
        ScopingEnv* next = env->next;
        expr_free(env->replacement);
        free(env);
        env = next;
    }
    for (size_t i = 0; i < var_count; i++) {
        if (info[i].new_name) free(info[i].new_name);
        if (info[i].init_val) expr_free(info[i].init_val);
    }
    /* Remove each local nothing refers to any more (the reference's Temporary
     * semantics); one that escaped -- returned, stored -- is retried later. */
    for (size_t i = 0; i < var_count; i++)
        if (info[i].temp) symtab_temp_release(info[i].temp);
    free(info);

    return final_res;
}

/* ---------------------------------------------------------------- Block ----
 * Block[{x, y = v}, body] gives its locals DYNAMIC scope: the body sees them
 * with no value, and whatever they had is restored on the way out. "Whatever
 * they had" is BOTH rule lists, not just OwnValues:
 *
 *     gg[a_] := "orig";
 *     Block[{gg}, gg[a_] := "patched"; gg[1]]      (* "patched"            *)
 *     gg[1]                                        (* "orig" -- restored   *)
 *
 * Restoring only own_values (as this did before) left the DownValues written
 * inside the Block installed for the rest of the session. That is not a missing
 * nicety: Block over a function symbol is the standard way to install a
 * temporary rewrite hook (ParallelMixedSpecial's ExtendedBounds does exactly
 * this over four of ParallelMixed's bound-decision symbols), so the first such
 * call would silently and permanently repoint them.
 *
 * DefaultValues (`default_options`, backing Options[f]) are deliberately NOT
 * cleared: Mathematica's Block does clear them, but Options here are registered
 * once at module-init time and nothing in the tree rebinds them under Block, so
 * clearing would be pure blast radius.
 *
 * Non-local exit. Throw/Return travel as ordinary sentinel return values, so
 * they reach the restore below normally. A TimeConstrained timeout does not --
 * it siglongjmps clean past every C frame between the deadline and
 * tc_run_guarded. Frames are therefore also threaded on a global stack so that
 * unwind can drain whatever it jumped over; see mth_block_depth_save /
 * mth_block_depth_unwind, used by tc_run_guarded exactly as it already saves
 * and restores the async-defer count and the message-suppression depth. */

typedef struct BlockSavedVar {
    char*    name;
    Rule*    old_own;
    Rule*    old_down;
#if UP_VALUES
    Rule*    old_up;
#endif
    uint32_t old_attrs;
    BuiltinFunc old_builtin;   /* the C builtin, suspended inside the Block */
    int32_t  old_dep_scoped;
} BlockSavedVar;

typedef struct BlockFrame {
    NotationRule* notation;
    BlockSavedVar*     saved;
    size_t             count;
    struct BlockFrame* next;
    Expr*              thrown;   /* an initializer's in-flight Throw, or NULL */
} BlockFrame;

static BlockFrame* block_stack = NULL;
static int         block_depth = 0;

/* Rule lists restored during a TimeConstrained UNWIND are parked here instead
 * of being freed, and released at the next top-level statement boundary
 * (mth_block_graveyard_flush, called by the REPL / script / pipe / FFI loops).
 *
 * Why.  The siglongjmp that brings us here skipped C frames mid-evaluation,
 * and code above the jump target can still be holding nodes that belong to a
 * Block-local value: a ParallelMixedSpecial memo Association restored (and
 * freed) by the unwind was read again later in the same Integrate call -- a
 * use-after-free that crashed eight Mathar corpus integrals and was timing-
 * dependent.  Deferring the free until no evaluation is in flight removes the
 * window; the cost is that the values of Blocks interrupted by a timeout live
 * until the statement finishes. */
typedef struct BlkGrave { Rule* rules; struct BlkGrave* next; } BlkGrave;
static BlkGrave* blk_graveyard = NULL;
static int       blk_unwinding = 0;

static void blk_free_rules_now(Rule* r);

static void blk_free_rules(Rule* r) {
    if (!r) return;
    if (blk_unwinding) {
        BlkGrave* g = malloc(sizeof *g);
        if (g) { g->rules = r; g->next = blk_graveyard; blk_graveyard = g; return; }
    }
    blk_free_rules_now(r);
}

void mth_block_graveyard_flush(void) {
    while (blk_graveyard) {
        BlkGrave* g = blk_graveyard;
        blk_graveyard = g->next;
        blk_free_rules_now(g->rules);
        free(g);
    }
}

/* Free one rule list wholesale (the values written inside the Block). */
static void blk_free_rules_now(Rule* r) {
    while (r) {
        Rule* next = r->next;
        expr_free(r->pattern);
        expr_free(r->replacement);
        free(r);
        r = next;
    }
}

/* Put every saved symbol back and release the frame. Idempotent per frame:
 * only ever called once, either by builtin_block or by the unwind drain. */
static void blk_restore_frame(BlockFrame* f) {
    if (f->notation || notation_rules) notation_restore(f->notation);
    /* Newest slot first: a frame that saved one symbol twice (a caller of
     * mth_block_enter that does not reject duplicates) holds, in the later
     * slot, the value the earlier slot's initializer installed; restoring in
     * forward order let that stale value win.  In reverse, the earliest slot
     * -- the value from before the Block -- is put back last. */
    for (size_t i = f->count; i-- > 0;) {
        if (!f->saved[i].name) continue;
        SymbolDef* def = symtab_get_def(f->saved[i].name);
        /* Did the symbol's values change at all?  Not when it had none before
         * and was given none inside -- the dummy of `Block[{dum}, f[a dum] /.
         * dum -> 1]`, which FeynCalc's SelectFree runs per call.  Restoring
         * such a symbol changes nothing, and invalidating for it reset every
         * INERT stamp an expression mentioning the dummy had flagged it in. */
        bool values_changed = def->own_values || def->down_values ||
                              f->saved[i].old_own || f->saved[i].old_down;
#if UP_VALUES
        if (def->up_values || f->saved[i].old_up) values_changed = true;
#endif
        blk_free_rules(def->own_values);
        blk_free_rules(def->down_values);
        def->own_values  = f->saved[i].old_own;
        def->down_values = f->saved[i].old_down;
#if UP_VALUES
        /* Free the upvalues written inside the Block, decrementing the global
         * count, then restore the saved ones (which stayed counted while shadowed). */
        { size_t k = 0; for (Rule* r = def->up_values; r; r = r->next) k++;
          blk_free_rules(def->up_values);
          symtab_up_value_count = (symtab_up_value_count >= k) ? symtab_up_value_count - k : 0; }
        def->up_values = f->saved[i].old_up;
#endif
        bool attrs_changed = def->attributes != f->saved[i].old_attrs ||
                             def->builtin_func != f->saved[i].old_builtin;
        attr_note_change(def->attributes, f->saved[i].old_attrs);
        def->attributes  = f->saved[i].old_attrs;
        def->builtin_func = f->saved[i].old_builtin;
        /* Restored directly, behind add_rule's back, so invalidate: the value
         * Block returns is evaluated again once its symbols are back, as in the
         * reference -- x = 5; Block[{x}, x + y] is 5 + y and, with
         * f[a_] := a^2, Block[{f}, f[3]] is 9.  A fixed point stamped while the
         * symbol was blocked (x + y, f[3]) used to be reused unchanged.  Only
         * stamps that can depend on this symbol are invalidated (see
         * eval_bump_definition_swap): an INERT x + y relied on x being unbound
         * and flagged it, so it goes; an unrelated INERT or GROUND node stays. */
        if (values_changed || attrs_changed) eval_bump_definition_swap(def, attrs_changed);
        def->dep_scoped = f->saved[i].old_dep_scoped;    /* after the bump: still scoped */
        free(f->saved[i].name);
    }
    free(f->saved);
    free(f);
}

/* ---- Binding frames ---------------------------------------------------------
 *
 * The lighter sibling of a Block frame: ONE variable whose OwnValues (and, on
 * request, DownValues and attributes) are set aside for the duration of a C
 * builtin that binds it itself -- the iterator of Table / Do / Sum / Product
 * and the plotters (iter_spec_shadow), the variable of NIntegrate / NSum /
 * FindRoot / NMinimize / NDSolve / ND / NLimit / NSeries / NResidue.  Each of
 * those used to save the old value in a C local and put it back on the way
 * out, and a TimeConstrained timeout siglongjmps over that restore: `k` stayed
 * bound to the last value the loop reached (k = 41006 after an interrupted
 * Do) for the rest of the session.  Kept on this stack instead, the binding is
 * put back by the same drain that restores Block frames.
 *
 * Cost.  A push or pop is a handful of stores into a static array that only
 * ever grows, so nothing is allocated per call once the stack has reached its
 * high-water mark; the per-ITERATION write of the loop value (iter_bind) does
 * not touch the stack at all.
 *
 * Order.  Binding frames and Block frames interleave (Block[{x}, Table[..,
 * {x, ..}]]), and an unwind must restore the newer one first, or the older
 * would hand back a value the newer one then frees.  Each binding frame
 * records the Block depth at its push, which tells the drain which of the two
 * stack tops is newer.  mth_block_depth_save reports the sum of both depths.
 *
 * Out-of-order pops.  A plotter shadows x then y and restores x then y; the
 * popped x frame is marked dead and the stack shrinks past dead frames once
 * the ones above them are gone.
 *
 * Async safety.  The jump can land anywhere outside libc, so a frame is made
 * visible (bind_top) only once it is filled in, and before the symbol's value
 * is detached; a restore that finds the saved chain still installed frees
 * nothing.  Growing the array copies into a new block and swaps the pointer,
 * so the stack is never seen half-moved. */

typedef struct BindFrame {
    SymbolDef* def;          /* the bound symbol (symbol form)              */
    Expr*      ivar;         /* indexed form v[k] (owned copy), else NULL   */
    Rule*      saved_own;    /* detached OwnValues, or the detached v[k] rule */
    Rule*      saved_down;   /* detached DownValues (MTH_BIND_DOWN)         */
    uint32_t   saved_attrs;  /* MTH_BIND_ATTRS                              */
    unsigned   flags;        /* MTH_BIND_* plus BIND_LIVE                   */
    int        blk_depth;    /* block_depth when pushed: interleave order   */
} BindFrame;

#define BIND_LIVE 0x100u

static BindFrame* volatile bind_stack = NULL;
static volatile int        bind_top   = 0;
static int                 bind_cap   = 0;

/* Restore one live frame.  Idempotent with respect to a jump landing inside it
 * (the drain may run it again): it frees only a chain that is not the saved
 * one, and clears BIND_LIVE before freeing. */
static void bind_restore(BindFrame* b) {
    if (b->ivar) {
        /* Indexed iterator v[k]: drop the loop's v[k] DownValue and put the
         * outer one back (re-added, as the old restore did). */
        const char* h = b->ivar->data.function.head->data.symbol.name;
        Rule* ours = symtab_detach_down_value_exact(h, b->ivar);
        Rule* saved = b->saved_own;
        Expr* ivar = b->ivar;
        b->saved_own = NULL;
        b->ivar = NULL;
        b->flags &= ~BIND_LIVE;
        if (ours) symtab_rule_free(ours);
        if (saved) {
            symtab_mark_next_rule_rhs_conditions(saved->rhs_conds);
            symtab_add_down_value_as(h, saved->pattern, saved->replacement, saved->delayed);
            symtab_rule_free(saved);
        }
        expr_free(ivar);
        return;
    }
    SymbolDef* def = b->def;
    Rule* cur_own = def->own_values;
    def->own_values = b->saved_own;
    Rule* cur_down = NULL;
    if (b->flags & MTH_BIND_DOWN) {
        cur_down = def->down_values;
        def->down_values = b->saved_down;
    }
    if (b->flags & MTH_BIND_ATTRS) {
        attr_note_change(def->attributes, b->saved_attrs);
        def->attributes = b->saved_attrs;
    }
    b->flags &= ~BIND_LIVE;
    if (cur_own != b->saved_own) blk_free_rules(cur_own);
    if (cur_down != b->saved_down) blk_free_rules(cur_down);
}

/* Make room for one more frame, keeping the old array intact until the new
 * one is installed (see "Async safety" above). */
static bool bind_reserve(void) {
    if (bind_top < bind_cap) return true;
    int ncap = bind_cap ? 2 * bind_cap : 64;
    BindFrame* n = malloc((size_t)ncap * sizeof *n);
    if (!n) return false;
    BindFrame* old = bind_stack;
    if (bind_top) memcpy(n, old, (size_t)bind_top * sizeof *n);
    bind_stack = n;
    bind_cap = ncap;
    free(old);
    return true;
}

/* Push a frame for the plain symbol `def`. */
static int bind_push_symbol(SymbolDef* def, unsigned flags) {
    if (!bind_reserve()) return -1;
    int t = bind_top;
    volatile BindFrame* b = &bind_stack[t];   /* ordered before bind_top */
    b->blk_depth = block_depth;
    b->def = def;
    b->ivar = NULL;
    b->saved_own = def->own_values;
    b->saved_down = (flags & MTH_BIND_DOWN) ? def->down_values : NULL;
    b->saved_attrs = (flags & MTH_BIND_ATTRS) ? def->attributes : 0;
    b->flags = (flags & (MTH_BIND_ATTRS | MTH_BIND_DOWN)) | BIND_LIVE;
    bind_top = t + 1;                 /* visible before anything is detached */
    def->own_values = NULL;
    if (flags & MTH_BIND_DOWN) def->down_values = NULL;
    return t;
}

int mth_bind_push(Expr* var, unsigned flags) {
    if (!var) return -1;
    if (var->type == EXPR_SYMBOL)
        return bind_push_symbol(symtab_get_def(var->data.symbol.name), flags);
    if (!iter_var_is_indexed(var) || !bind_reserve()) return -1;
    /* Indexed iterator v[k]: its value is the DownValue v[k] = ... */
    int t = bind_top;
    volatile BindFrame* b = &bind_stack[t];   /* ordered before bind_top */
    b->blk_depth = block_depth;
    b->def = NULL;
    b->ivar = expr_copy(var);
    b->saved_own = NULL;
    b->saved_down = NULL;
    b->saved_attrs = 0;
    b->flags = BIND_LIVE;
    bind_top = t + 1;
    b->saved_own = symtab_detach_down_value_exact(
        var->data.function.head->data.symbol.name, var);
    return t;
}

int mth_bind_push_name(const char* name, unsigned flags) {
    return name ? bind_push_symbol(symtab_get_def(name), flags) : -1;
}

bool mth_bind_pop(int token) {
    if (token < 0 || token >= bind_top) return false;   /* already drained */
    BindFrame* b = &bind_stack[token];
    if (!(b->flags & BIND_LIVE)) return false;
    bool had = b->saved_own != NULL || b->saved_down != NULL;
    bind_restore(b);
    while (bind_top > 0 && !(bind_stack[bind_top - 1].flags & BIND_LIVE)) bind_top--;
    return had;
}

int mth_block_depth_save(void) { return block_depth + bind_top; }

/* Drain the Block and binding stacks back down to `depth` (a value from
 * mth_block_depth_save), newest frame first, restoring each. Called after a
 * timeout siglongjmp, where the frames between here and the deadline never got
 * to run their own restore. */
void mth_block_depth_unwind(int depth) {
    blk_unwinding++;
    bool rebound = false;
    while (block_depth + bind_top > depth) {
        if (bind_top > 0 &&
            (!block_stack || bind_stack[bind_top - 1].blk_depth >= block_depth)) {
            BindFrame* b = &bind_stack[bind_top - 1];
            if (b->flags & BIND_LIVE) { bind_restore(b); rebound = true; }
            bind_top--;
        } else if (block_stack) {
            BlockFrame* f = block_stack;
            block_stack = f->next;
            block_depth--;
            blk_restore_frame(f);
        } else {
            break;
        }
    }
    /* The bindings were put back behind add_rule's back: no fixed point
     * stamped while a loop value was in force may be reused. */
    if (rebound) eval_clock_bump();
    blk_unwinding--;
    /* Defensive: a mismatched count must not leave the counter drifting. */
    if (!block_stack) block_depth = 0;
}

/* Localise the symbols named by specs[0..n): each a Symbol (left unset) or
 * Set[sym, value] (value evaluated, in order, after the earlier symbols are
 * already localised -- the order Block uses). Pushes and returns the frame;
 * mth_block_leave pops it. Specs of any other shape are skipped. */
void* mth_block_enter(Expr* const* specs, size_t n) {
    BlockFrame* frame = malloc(sizeof(BlockFrame));
    frame->notation = notation_rules ? notation_save() : NULL;
    frame->saved = n ? calloc(n, sizeof(BlockSavedVar)) : NULL;
    frame->count = n;
    frame->thrown = NULL;
    frame->next  = block_stack;
    block_stack  = frame;
    block_depth++;

    for (size_t i = 0; i < n; i++) {
        Expr* v = specs[i];
        const char* name = NULL;
        Expr* init_val = NULL;
        bool delayed = false;

        if (v->type == EXPR_SYMBOL) {
            name = v->data.symbol.name;
        } else if (v->type == EXPR_FUNCTION && v->data.function.head->data.symbol.name == SYM_Set && v->data.function.arg_count == 2) {
            if (v->data.function.args[0]->type == EXPR_SYMBOL) {
                name = v->data.function.args[0]->data.symbol.name;
                init_val = evaluate(v->data.function.args[1]);
                /* A Throw or Abort out of an initializer: stop localising; the caller
                 * (mth_block_thrown) skips the body and restores the frame. */
                if (eval_is_inflight_unwind(init_val)) { frame->thrown = init_val; break; }
            }
        } else if (v->type == EXPR_FUNCTION && v->data.function.head->data.symbol.name == SYM_SetDelayed
                   && v->data.function.arg_count == 2
                   && v->data.function.args[0]->type == EXPR_SYMBOL) {
            /* x := v (issue #232): held, evaluated at each use -- with the
             * Block's own locals in force (dynamic scope). */
            name = v->data.function.args[0]->data.symbol.name;
            init_val = expr_copy(v->data.function.args[1]);
            delayed = true;
        }

        if (name) {
            SymbolDef* def = symtab_get_def(name);
            frame->saved[i].name      = mathilda_strdup(name);
            frame->saved[i].old_own   = def->own_values;
            frame->saved[i].old_down  = def->down_values;
            frame->saved[i].old_attrs = def->attributes;
            frame->saved[i].old_builtin = def->builtin_func;
            /* Inside a dispatch frame, the frames open now enclose this Block:
             * what it writes to the symbol is gone again before they end. */
            frame->saved[i].old_dep_scoped = def->dep_scoped;
            if (g_eval_dep_depth > 0) def->dep_scoped = g_eval_dep_depth;
            bool had_values = def->own_values || def->down_values;
            def->own_values  = NULL;   /* the body sees the symbol unset ... */
            def->down_values = NULL;   /* ... in BOTH rule lists */
#if UP_VALUES
            /* Shadow upvalues too. The detached list stays counted (it is only
             * homeless, not freed) -- the count gate is conservative, so an
             * over-count merely skips the early-out, never a real rule. */
            frame->saved[i].old_up = def->up_values;
            if (def->up_values) had_values = true;
            def->up_values = NULL;
#endif
            /* Unsetting the symbol is a change of its values too: a fixed point
             * stamped while they were in force may not be one with the symbol
             * unset -- k[x_] := 0 /; !TrueQ[flag] with flag = True leaves k[2]
             * final, but not inside Block[{flag}, ...].  Nothing changes for a
             * symbol that had no values. */
            if (had_values) eval_bump_definition_swap(def, false);
            /* Block localises attributes and built-in rules too, as in the
             * reference: inside Block[{f}, ...] the symbol has no attributes
             * (Attributes[f] is {}, an Orderless f[b, a] stays unsorted) and
             * a builtin's C code does not run (Block[{Sin}, Sin[{0, 1}]] is
             * Sin[{0, 1}]; FeynCalc's TeX preview runs //. on inert Plus and
             * Times inside Block[{Plus, Times}, ...]). */
            if (def->attributes || def->builtin_func) {
                attr_note_change(def->attributes, 0);
                def->attributes = 0;
                def->builtin_func = NULL;
                eval_bump_definition_swap(def, true);
            }

            if (init_val) {
                symtab_add_own_value_as(name, (v->type == EXPR_SYMBOL ? v : v->data.function.args[0]),
                                        init_val, delayed);
                expr_free(init_val);
            }
        }
    }
    return frame;
}

/* The in-flight Throw an initializer of the frame raised (ownership passes to
 * the caller), or NULL. */
Expr* mth_block_thrown(void* f) {
    BlockFrame* frame = f;
    if (!frame) return NULL;
    Expr* t = frame->thrown;
    frame->thrown = NULL;
    return t;
}

/* Pop and restore a frame from mth_block_enter. An inner Block always pops
 * before its outer one, so the frame is on top; one a TimeConstrained unwind
 * already drained (mth_block_depth_unwind) is no longer there and is left
 * alone. */
void mth_block_leave(void* f) {
    BlockFrame* frame = f;
    if (frame && block_stack == frame) {
        block_stack = frame->next;
        block_depth--;
        blk_restore_frame(frame);
    }
}

/* Does e mention a symbol of the Block variable list (x or x = v)? */
static bool block_result_mentions_vars(const Expr* e, const Expr* vars) {
    for (size_t i = 0; i < vars->data.function.arg_count; i++) {
        const Expr* v = vars->data.function.args[i];
        if (v->type == EXPR_FUNCTION && v->data.function.arg_count == 2)
            v = v->data.function.args[0];
        if (v->type != EXPR_SYMBOL) return true;      /* unknown: conservative */
        if (iter_expr_mentions_symbol(e, v->data.symbol.name)) return true;
    }
    return false;
}

Expr* builtin_block(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* vars = res->data.function.args[0];
    Expr* body = res->data.function.args[1];

    if (scoping_reject_non_list(SYM_Block, vars)) return NULL;
    if (scoping_reject_bad_specs(SYM_Block, vars, false)) return NULL;
    if (scoping_reject_duplicates(SYM_Block, vars, false)) return NULL;
    if (block_reject_locked(vars)) return NULL;

    void* frame = mth_block_enter(vars->data.function.args, vars->data.function.arg_count);

    Expr* thrown = mth_block_thrown(frame);
    Expr* final_res = thrown ? thrown : evaluate(body);

    /* Trap Return[v, Block] only; a plain Return passes. Symmetric to Module. */
    {
        Expr* rv = NULL;
        EvalReturnAction ra = eval_classify_return_targeted(final_res, SYM_Block, &rv);
        if (ra == EVAL_RETURN_CONSUME) {
            expr_free(final_res);
            final_res = rv;
        }
    }

    mth_block_leave(frame);
    /* The body was evaluated to its fixed point under the Block's bindings.
     * A value that mentions none of the Block's symbols cannot change when
     * they are restored, so it is final: stepping it again would re-run it
     * under the OUTER bindings, and a form a builtin held because of a
     * blocked global then evaluates differently -- Block[{$Assumptions = x
     * > 1}, Sum[x^k, {k, 0, Infinity}]] (and Assuming, which is that Block)
     * held the divergent Sum with Sum::div, and the second step closed it to
     * 1/(1 - x) (review S-W5).  The reference does not re-evaluate such a
     * value either.  A value that does mention one (x = 5; Block[{x}, x + y])
     * is stepped as before and sees the restored binding (5 + y). */
    if (!thrown && final_res && !block_result_mentions_vars(final_res, vars))
        eval_mark_fixed_point(final_res);
    return final_res;
}

/* Re-install copies of the rules of `list` (a detached OwnValue / DownValue
 * list) on `name`, in list order, keeping each rule's delayed flag. */
static void inherit_rules(const char* name, const Rule* list, bool own) {
    for (const Rule* r = list; r; r = r->next) {
        Expr* lhs = expr_copy(r->pattern);
        Expr* rhs = expr_copy(r->replacement);
        if (own) symtab_add_own_value_as(name, lhs, rhs, r->delayed != 0);
        else     symtab_add_down_value_as(name, lhs, rhs, r->delayed != 0);
        expr_free(lhs);
        expr_free(rhs);
    }
}

/* Internal`InheritedBlock[{x, y = v, ...}, body]: Block, except that each
 * local symbol starts out with its current definition -- OwnValues,
 * DownValues, attributes and built-in code -- instead of none.  Whatever the
 * body changes is undone on exit, exactly as for Block (the frame restores the
 * original rule lists; the copies made here are discarded).  An initialised
 * entry (y = v) keeps v as its value and inherits the rest. */
static Expr* builtin_inherited_block(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    static const char* const head = "Internal`InheritedBlock";
    Expr* vars = res->data.function.args[0];
    Expr* body = res->data.function.args[1];

    if (scoping_reject_non_list(head, vars)) return NULL;
    if (scoping_reject_bad_specs(head, vars, false)) return NULL;
    if (scoping_reject_duplicates(head, vars, false)) return NULL;
    if (block_reject_locked(vars)) return NULL;

    BlockFrame* frame = mth_block_enter(vars->data.function.args, vars->data.function.arg_count);
    Expr* thrown = mth_block_thrown(frame);
    if (!thrown) {
        for (size_t i = 0; i < frame->count; i++) {
            BlockSavedVar* sv = &frame->saved[i];
            if (!sv->name) continue;
            SymbolDef* def = symtab_get_def(sv->name);
            attr_note_change(def->attributes, sv->old_attrs);
            def->attributes = sv->old_attrs;
            def->builtin_func = sv->old_builtin;
            if (!def->own_values) inherit_rules(sv->name, sv->old_own, true);
            inherit_rules(sv->name, sv->old_down, false);
            eval_bump_definition_swap(def, true);
        }
    }
    Expr* final_res = thrown ? thrown : evaluate(body);
    mth_block_leave(frame);
    return final_res;
}

Expr* builtin_with(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t wargc = res->data.function.arg_count;
    /* With[{x = a}, {y = f[x]}, ..., body] nests: each later list sees the
     * earlier lists' values, so it is With[{x = a}, With[{y = f[x]}, ...]]
     * (audit With#4).  Every list is validated first. */
    if (wargc > 2) {
        for (size_t i = 0; i + 1 < wargc; i++) {
            Expr* l = res->data.function.args[i];
            if (l->type != EXPR_FUNCTION || l->data.function.head->type != EXPR_SYMBOL
                || l->data.function.head->data.symbol.name != SYM_List) return NULL;
            if (scoping_reject_bad_specs(SYM_With, l, true)) return NULL;
        }
        Expr* nest = expr_copy(res->data.function.args[wargc - 1]);
        for (size_t i = wargc - 1; i-- > 1; )
            nest = expr_new_function(expr_new_symbol(SYM_With),
                                     (Expr*[]){ expr_copy(res->data.function.args[i]), nest }, 2);
        return expr_new_function(expr_new_symbol(SYM_With),
                                 (Expr*[]){ expr_copy(res->data.function.args[0]), nest }, 2);
    }
    if (wargc != 2) return NULL;
    Expr* vars = res->data.function.args[0];
    Expr* body = res->data.function.args[1];

    if (scoping_reject_non_list(SYM_With, vars)) return NULL;
    if (scoping_reject_bad_specs(SYM_With, vars, true)) return NULL;
    if (scoping_reject_duplicates(SYM_With, vars, true)) return NULL;

    size_t var_count = vars->data.function.arg_count;
    ScopingEnv* env = NULL;

    for (size_t i = 0; i < var_count; i++) {
        Expr* v = vars->data.function.args[i];
        const char* name = NULL;
        Expr* val = NULL;

        if (v->type == EXPR_FUNCTION && v->data.function.arg_count == 2) {
            const char* h = v->data.function.head->data.symbol.name;
            if (h == SYM_Set || h == SYM_SetDelayed) {
                if (v->data.function.args[0]->type == EXPR_SYMBOL) {
                    name = v->data.function.args[0]->data.symbol.name;
                    if (h == SYM_Set) {
                        val = evaluate(v->data.function.args[1]);
                        /* A Throw or Abort out of an initializer leaves the With at once:
                         * the body must not run (it ran, with the unevaluated
                         * Throw bound to the variable -- and a body that only
                         * applies the variable, s["F"], never re-raised it). */
                        if (eval_is_inflight_unwind(val)) {
                            while (env) {
                                ScopingEnv* next = env->next;
                                expr_free(env->replacement);
                                free(env);
                                env = next;
                            }
                            return val;
                        }
                    } else {
                        val = expr_copy(v->data.function.args[1]);
                    }
                }
            }
        }

        if (name && val) {
            ScopingEnv* new_node = malloc(sizeof(ScopingEnv));
            new_node->old_name = name;
            new_node->replacement = val;
            new_node->next = env;
            env = new_node;
        }
    }

    /* The body of a shared Module/With node is immutable: fill summaries. */
    Expr* substituted_body = substitute_scoping_in(body, env, res->refcount >= 2, true);
    Expr* final_res = evaluate(substituted_body);
    expr_free(substituted_body);

    /* Trap Return[v, With] only; a plain Return passes. Symmetric to Module.
     * (The reference has no With frame once the body is substituted, so it
     * says Return::nofunc for Return[v, With]; claiming it here is a strict
     * extension.) */
    {
        Expr* rv = NULL;
        EvalReturnAction ra = eval_classify_return_targeted(final_res, SYM_With, &rv);
        if (ra == EVAL_RETURN_CONSUME) {
            expr_free(final_res);
            final_res = rv;
        }
    }

    while (env) {
        ScopingEnv* next = env->next;
        expr_free(env->replacement);
        free(env);
        env = next;
    }

    return final_res;
}
