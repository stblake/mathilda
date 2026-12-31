/* jit.c -- compile user definitions on use.
 *
 * Hand-written numeric code is mostly user functions: shaCompress[h_, blk_] :=
 * Module[{...}, Do[...]; ...], a quarter round of ChaCha, a field multiply.  The
 * interpreter pays its per-step cost on every operation of their bodies, and
 * the bodies never reach Compile[] because nobody wrapped them in it.  This
 * compiles such a definition the second time it is called with machine-typed
 * arguments, and runs the compiled program from then on:
 *
 *   f[x1_, ..., xn_] := body      (distinct names, plain blanks: Rule.all_blanks)
 *
 * The body is first REWRITTEN so the compiler can see all of it:
 *
 *   - a call g[...] of another user function with one such rule, whose right
 *     side binds nothing (no Module, Do, Function, assignment, pattern), is
 *     inlined: rotr[x_, n_] := BitOr[...] disappears into the caller.  Each
 *     inlined rule is a guard: the entry is used only while that rule is still
 *     the function's single definition, unedited (Rule.gen).
 *   - a free symbol whose value is a machine number or machine array ($M32 =
 *     2^32, shaK = {...}) becomes an extra parameter of the program, passed
 *     its CURRENT value on every call.  So no global value is ever baked in,
 *     and a global whose value changes type selects or builds another entry.
 *
 * and is then compiled with COMPILE_STRICT_JOIN | COMPILE_INFER_LOCALS: no
 * Integer is silently widened into a Real local, a Module local takes the type
 * its assignments give it, and a local read before assignment refuses the
 * body (the interpreter would see the bare symbol).
 *
 * The program runs with no interpreter fallback of its own: when it declines
 * -- an integer overflow, a Part out of range, an argument of another shape --
 * this returns NULL and the caller applies the rule exactly as it would have.
 * So the answer is the interpreter's whether or not the program runs.
 *
 * A rule's entries hang off the Rule itself (Rule.jit, a JitSlot owned by this
 * file and released with the rule by jit_rule_release), at most JIT_SIGS
 * argument signatures per rule, and are dropped when Rule.gen moves (the rule
 * was edited in place).  A body that does not compile is remembered as such and
 * never retried for that signature, however many other rules are busy: there is
 * no shared table for one rule's entry to evict another's from.  MATHILDA_NO_AUTOCOMPILE turns
 * this off with the rest of auto-compilation; Trace turns it off per call. */

#include "jit.h"
#include "compile.h"
#include "compiled_function.h"
#include "autocompile.h"
#include "../match.h"
#include "../eval.h"
#include "../attr.h"
#include "../sym_names.h"
#include "../ndarray.h"
#include "../print.h"
#include "../sym_intern.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define JIT_MAX_ARGS  16          /* parameters + hidden globals */
#define JIT_MAX_DEPS  32
#define JIT_SIGS      4
#define JIT_MAX_NODES 20000       /* rewritten body size cap */
#define JIT_INLINE_DEPTH 6
#define JIT_MAX_HOIST 4

bool eval_trace_active(void);

typedef struct {
    SymbolDef* def;
    Rule* rule;
    uint32_t gen;
} JitDep;

typedef struct {
    CompileType sig[JIT_MAX_ARGS];     /* parameters, then hidden globals */
    size_t nparam, nglob;
    SymbolDef* gdef[JIT_MAX_ARGS];     /* the hidden globals */
    JitDep dep[JIT_MAX_DEPS];
    int ndep;
    /* Module initialisers the compiler could not lower, evaluated by the
     * interpreter at each call and passed as the last parameters. */
    Expr* hoist[JIT_MAX_HOIST];
    size_t nhoist;
    CompiledFunction* cf;              /* NULL: the body did not compile */
    /* The call that built the entry already evaluated every hoisted
     * initialiser (to learn its type): those values serve that same call, so
     * an initialiser with a side effect runs once per call, as in the
     * interpreter.  first_body (the hoisted Module, owned) and first_names
     * finish that call in the interpreter when the body did not compile.
     * Cleared as soon as the building call has used them. */
    Expr* first_hv[JIT_MAX_HOIST];
    size_t nfirst;
    Expr* first_body;
    const char* first_names[JIT_MAX_ARGS];
    size_t nfirst_names;
} JitEntry;

/* A rule's parameters as the compiler sees them: f[x_, {i_, j_}] has the
 * parameters x and jit$p1 (a length-2 vector), and its body has i and j
 * replaced by jit$p1[[1]] and jit$p1[[2]]. */
typedef struct {
    bool ready, ok;
    size_t np;
    const char* pname[8];
    int listlen[8];              /* 0: any value; k: a list of exactly k elements */
    Expr* body0;                 /* owned */
} JitShape;

/* One rule's state: its shape and the entries built for it, valid while
 * (rule, gen) is unchanged.  Allocated on the rule's first machine-typed call;
 * the entries grow one at a time up to JIT_SIGS. */
struct JitSlot {
    Rule* rule;                        /* the owner: Rule.jit of no other rule */
    uint32_t gen;
    unsigned calls;
    int nent;
    JitEntry* ent;                     /* nent of them, JIT_SIGS at most */
    JitShape shape;
};
typedef struct JitSlot JitSlot;

static long g_runs, g_compiled, g_bailed;

void jit_stats(long* runs, long* compiled, long* bailed) {
    if (runs) *runs = g_runs;
    if (compiled) *compiled = g_compiled;
    if (bailed) *bailed = g_bailed;
}

static Expr* jit_rule_expr(const char* k, long v) {
    Expr* a[2] = { expr_new_string(k), expr_new_integer((int64_t)v) };
    return expr_new_function(expr_new_symbol(SYM_Rule), a, 2);
}

/* Internal`JitStats[]: {"Runs" -> n, "Compiled" -> n, "Bailed" -> n}. */
static Expr* builtin_jit_stats(Expr* res) {
    if (res->data.function.arg_count != 0) return NULL;
    Expr* r[3] = { jit_rule_expr("Runs", g_runs), jit_rule_expr("Compiled", g_compiled),
                   jit_rule_expr("Bailed", g_bailed) };
    return expr_new_function(expr_new_symbol(SYM_List), r, 3);
}

void jit_init(void) {
    symtab_add_builtin("Internal`JitStats", builtin_jit_stats);
    symtab_get_def("Internal`JitStats")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`JitStats",
        "Internal`JitStats[] gives counters since startup for user definitions "
        "compiled on use: calls answered by a compiled body, bodies compiled, and "
        "bodies that did not compile.");
}

static void entry_first_clear(JitEntry* en) {
    for (size_t h = 0; h < en->nfirst; h++) if (en->first_hv[h]) expr_free(en->first_hv[h]);
    en->nfirst = 0;
    if (en->first_body) { expr_free(en->first_body); en->first_body = NULL; }
    en->nfirst_names = 0;
}

static void entry_clear(JitEntry* en) {
    if (en->cf) compiled_function_free(en->cf);
    for (size_t h = 0; h < en->nhoist; h++) expr_free(en->hoist[h]);
    entry_first_clear(en);
    memset(en, 0, sizeof *en);
}

/* The interpreter's value of `body` with names[i] bound to args[i] (borrowed):
 * how a call is finished without evaluating its hoisted initialisers again. */
/* Finish a call in the interpreter with the values already evaluated for it:
 * the parameters and the hoisted initialisers.  names/args are laid out as the
 * program's arguments -- parameters, hidden globals [glo, ghi), hoists -- and
 * the hidden globals are NOT substituted: in the interpreter they are the
 * globals themselves.  Substituting their call-entry values froze them (a
 * global changed by a call inside the body read stale) and turned an
 * assignment to one into Set::setraw (i = 1 became 4 = 1). */
static Expr* jit_interpret(const Expr* body, const char* const* names, Expr* const* args, size_t n,
                           size_t glo, size_t ghi) {
    MatchEnv* env = env_new();
    for (size_t i = 0; i < n; i++) if (i < glo || i >= ghi) env_set(env, names[i], args[i]);
    Expr* sub = replace_bindings((Expr*)body, env);
    env_free(env);
    return eval_and_free(sub);
}

/* Drop everything built for the rule; the slot keeps its owner. */
static void slot_reset(JitSlot* s) {
    for (int i = 0; i < s->nent; i++) entry_clear(&s->ent[i]);
    free(s->ent);
    if (s->shape.body0) expr_free(s->shape.body0);
    Rule* r = s->rule;
    memset(s, 0, sizeof *s);
    s->rule = r;
}

/* The rule's own state for its current definition, or NULL (out of memory). */
static JitSlot* slot_for(Rule* r) {
    JitSlot* s = r->jit;
    if (s && s->rule != r) s = NULL;   /* a shallow copy of another rule's struct */
    if (!s) {
        s = calloc(1, sizeof *s);
        if (!s) return NULL;
        s->rule = r;
        s->gen = r->gen;
        r->jit = s;
    } else if (s->gen != r->gen) {
        slot_reset(s);                 /* the rule was redefined in place */
        s->gen = r->gen;
    }
    return s;
}

void jit_rule_release(Rule* r) {
    JitSlot* s = r ? r->jit : NULL;
    if (!s) return;
    r->jit = NULL;
    if (s->rule != r) return;          /* not this rule's to free */
    slot_reset(s);
    free(s);
}

/* ---------------------------------------------------------- value types -- */

static bool is_list(const Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_List;
}

/* The compile type of a machine value: an Integer, a Real, a packed / NDArray
 * buffer, or a rectangular List (rank <= 2) of Integers or of Reals. */
static bool value_type(const Expr* v, CompileType* t) {
    if (v->type == EXPR_INTEGER) { *t = CT_INT; return true; }
    if (v->type == EXPR_REAL) { *t = CT_REAL; return true; }
    if (v->type == EXPR_NDARRAY) {
        NDType dt = v->data.ndarray.dtype;
        int r = v->data.ndarray.rank;
        if (r < 1 || r > 4) return false;
        if (dt == NDT_INT64) { *t = CT_ARRAY(CT_INT, r); return true; }
        if (dt == NDT_FLOAT64) { *t = CT_ARRAY(CT_REAL, r); return true; }
        return false;
    }
    if (!is_list(v)) return false;
    size_t n = v->data.function.arg_count;
    if (n == 0) return false;
    const Expr* e0 = v->data.function.args[0];
    if (e0->type == EXPR_INTEGER || e0->type == EXPR_REAL) {
        ExprType want = e0->type;
        for (size_t i = 0; i < n; i++)
            if (v->data.function.args[i]->type != want) return false;
        *t = CT_ARRAY(want == EXPR_INTEGER ? CT_INT : CT_REAL, 1);
        return true;
    }
    if (!is_list(e0)) return false;
    size_t m = e0->data.function.arg_count;
    if (m == 0) return false;
    ExprType want = e0->data.function.args[0]->type;
    if (want != EXPR_INTEGER && want != EXPR_REAL) return false;
    for (size_t i = 0; i < n; i++) {
        const Expr* row = v->data.function.args[i];
        if (!is_list(row) || row->data.function.arg_count != m) return false;
        for (size_t j = 0; j < m; j++)
            if (row->data.function.args[j]->type != want) return false;
    }
    *t = CT_ARRAY(want == EXPR_INTEGER ? CT_INT : CT_REAL, 2);
    return true;
}

/* The value of a symbol whose only OwnValue is `s = v` (or `s := v`), borrowed;
 * NULL otherwise. */
static const Expr* plain_value(SymbolDef* d, const char* nm) {
    Rule* r = d->own_values;
    if (!r || r->next || r->pattern->type != EXPR_SYMBOL || r->pattern->data.symbol.name != nm)
        return NULL;
    return r->replacement;
}

static SymbolDef* def_of(const Expr* sym) {
    SymbolDef* d = sym->data.symbol.def;
    if (!d) { d = symtab_get_def(sym->data.symbol.name); ((Expr*)sym)->data.symbol.def = d; }
    return d;
}

/* ------------------------------------------------------------ rewriting -- */

typedef struct {
    const char* bound[512];
    int nb;
    const char* gname[JIT_MAX_ARGS];
    SymbolDef* gdef[JIT_MAX_ARGS];
    CompileType gtype[JIT_MAX_ARGS];
    int ng, maxg;
    JitDep dep[JIT_MAX_DEPS];
    int nd;
    long nodes;
    bool fail;
    const Expr* root;      /* the body: a global it assigns is never captured */
} Rw;

static bool rw_bound(const Rw* w, const char* nm) {
    for (int i = 0; i < w->nb; i++) if (w->bound[i] == nm) return true;
    return false;
}

static void rw_bind(Rw* w, const char* nm) {
    if (rw_bound(w, nm)) return;
    if (w->nb >= (int)(sizeof w->bound / sizeof w->bound[0])) { w->fail = true; return; }
    w->bound[w->nb++] = nm;
}

static bool head_is(const Expr* e, const char* sym) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == sym;
}

/* Every name the body binds (Module / With / Block locals, iterator variables,
 * Function parameters).  A pattern or a rule inside the body (a definition made
 * at run time) refuses the body. */
static void collect_bound(Rw* w, const Expr* e) {
    if (w->fail || !e || e->type != EXPR_FUNCTION) return;
    const Expr* hd = e->data.function.head;
    Expr** A = e->data.function.args;
    size_t na = e->data.function.arg_count;
    if (hd->type == EXPR_SYMBOL) {
        const char* h = hd->data.symbol.name;
        if (h == SYM_Pattern || h == SYM_Blank || h == SYM_BlankSequence ||
            h == SYM_BlankNullSequence || h == SYM_SetDelayed || h == SYM_RuleDelayed ||
            h == SYM_Condition) { w->fail = true; return; }
        if ((h == SYM_Module || h == SYM_With || h == SYM_Block) && na >= 1 && is_list(A[0])) {
            for (size_t i = 0; i < A[0]->data.function.arg_count; i++) {
                const Expr* sp = A[0]->data.function.args[i];
                const Expr* v = head_is(sp, SYM_Set) && sp->data.function.arg_count == 2
                                ? sp->data.function.args[0] : sp;
                if (v->type == EXPR_SYMBOL) rw_bind(w, v->data.symbol.name);
            }
        }
        if (h == SYM_Do || h == SYM_Table || h == SYM_Sum || h == SYM_Product) {
            for (size_t i = 1; i < na; i++)
                if (is_list(A[i]) && A[i]->data.function.arg_count >= 1 &&
                    A[i]->data.function.args[0]->type == EXPR_SYMBOL)
                    rw_bind(w, A[i]->data.function.args[0]->data.symbol.name);
        }
        if (h == SYM_Function && na >= 2) {
            if (A[0]->type == EXPR_SYMBOL) rw_bind(w, A[0]->data.symbol.name);
            else if (is_list(A[0]))
                for (size_t i = 0; i < A[0]->data.function.arg_count; i++)
                    if (A[0]->data.function.args[i]->type == EXPR_SYMBOL)
                        rw_bind(w, A[0]->data.function.args[i]->data.symbol.name);
        }
    } else {
        collect_bound(w, hd);
    }
    for (size_t i = 0; i < na; i++) collect_bound(w, A[i]);
}

/* A right-hand side safe to paste in: no binding construct, no assignment, no
 * pattern; and no free symbol that the caller's body binds (it would be
 * captured). */
static bool inline_safe(const Rw* w, const Expr* e, const Expr* pat) {
    if (e->type == EXPR_SYMBOL) {
        const char* nm = e->data.symbol.name;
        for (size_t i = 0; i < pat->data.function.arg_count; i++)
            if (pat->data.function.args[i]->data.function.args[0]->data.symbol.name == nm) return true;
        return !rw_bound(w, nm);
    }
    if (e->type != EXPR_FUNCTION) return true;
    const Expr* hd = e->data.function.head;
    if (hd->type == EXPR_SYMBOL) {
        const char* h = hd->data.symbol.name;
        if (h == SYM_Module || h == SYM_With || h == SYM_Block || h == SYM_Function ||
            h == SYM_Do || h == SYM_Table || h == SYM_Sum || h == SYM_Product ||
            h == SYM_Set || h == SYM_SetDelayed || h == SYM_Rule || h == SYM_RuleDelayed ||
            h == SYM_Pattern || h == SYM_Blank || h == SYM_Condition || h == SYM_Hold ||
            h == SYM_HoldComplete || h == SYM_While || h == SYM_For) return false;
    } else if (!inline_safe(w, hd, pat)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!inline_safe(w, e->data.function.args[i], pat)) return false;
    return true;
}

/* f[x1_, ..., xn_] with distinct names. */
static bool pattern_all_blanks(const Expr* pat, const char* head, size_t n) {
    if (pat->type != EXPR_FUNCTION || pat->data.function.head->type != EXPR_SYMBOL ||
        pat->data.function.head->data.symbol.name != head || pat->data.function.arg_count != n)
        return false;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = pat->data.function.args[i];
        if (!head_is(a, SYM_Pattern) || a->data.function.arg_count != 2 ||
            a->data.function.args[0]->type != EXPR_SYMBOL ||
            !head_is(a->data.function.args[1], SYM_Blank) ||
            a->data.function.args[1]->data.function.arg_count != 0) return false;
        for (size_t j = 0; j < i; j++)
            if (pat->data.function.args[j]->data.function.args[0]->data.symbol.name ==
                a->data.function.args[0]->data.symbol.name) return false;
    }
    return true;
}

static Expr* rw(Rw* w, const Expr* e, int depth);

/* Is `nm` the target of an assignment anywhere in e: x = .., x += .., x++,
 * AppendTo[x, ..], x[[i]] = .., {x, y} = ..? */
static bool lhs_names(const Expr* t, const char* nm) {
    if (t->type == EXPR_SYMBOL) return t->data.symbol.name == nm;
    if (head_is(t, SYM_Part) && t->data.function.arg_count >= 1) return lhs_names(t->data.function.args[0], nm);
    if (is_list(t))
        for (size_t i = 0; i < t->data.function.arg_count; i++)
            if (lhs_names(t->data.function.args[i], nm)) return true;
    return false;
}
static bool assigns_symbol(const Expr* e, const char* nm) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* hd = e->data.function.head;
    if (hd->type == EXPR_SYMBOL && e->data.function.arg_count >= 1) {
        const char* h = hd->data.symbol.name;
        if ((h == SYM_Set || h == SYM_SetDelayed || h == SYM_AddTo || h == SYM_SubtractFrom ||
             h == SYM_TimesBy || h == SYM_DivideBy || h == SYM_Increment || h == SYM_Decrement ||
             h == SYM_PreIncrement || h == SYM_PreDecrement || h == SYM_AppendTo ||
             h == SYM_PrependTo || h == SYM_Unset)
            && lhs_names(e->data.function.args[0], nm)) return true;
    }
    if (assigns_symbol(hd, nm)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (assigns_symbol(e->data.function.args[i], nm)) return true;
    return false;
}

static Expr* rw_call_inline(Rw* w, const Expr* e, int depth) {
    const Expr* hd = e->data.function.head;
    if (hd->type != EXPR_SYMBOL || rw_bound(w, hd->data.symbol.name) || depth >= JIT_INLINE_DEPTH)
        return NULL;
    SymbolDef* d = def_of(hd);
    Rule* r = d->down_values;
    size_t na = e->data.function.arg_count;
    if (!r || r->next || d->builtin_func || d->sub_values || d->attributes != 0) return NULL;
#if UP_VALUES
    if (d->up_values) return NULL;
#endif
    if (!pattern_all_blanks(r->pattern, d->symbol_name, na)) return NULL;
    if (!inline_safe(w, r->replacement, r->pattern)) return NULL;
    if (w->nd >= JIT_MAX_DEPS) return NULL;
    MatchEnv* env = env_new();
    Expr* args[16];
    if (na > 16) { env_free(env); return NULL; }
    for (size_t i = 0; i < na; i++) {
        args[i] = rw(w, e->data.function.args[i], depth);
        env_set(env, r->pattern->data.function.args[i]->data.function.args[0]->data.symbol.name, args[i]);
    }
    Expr* sub = replace_bindings(r->replacement, env);
    env_free(env);
    for (size_t i = 0; i < na; i++) expr_free(args[i]);
    w->dep[w->nd].def = d; w->dep[w->nd].rule = r; w->dep[w->nd].gen = r->gen; w->nd++;
    Expr* out = rw(w, sub, depth + 1);
    expr_free(sub);
    return out;
}

static Expr* rw(Rw* w, const Expr* e, int depth) {
    if (++w->nodes > JIT_MAX_NODES) w->fail = true;
    if (w->fail) return expr_copy((Expr*)e);
    if (e->type == EXPR_SYMBOL) {
        const char* nm = e->data.symbol.name;
        if (rw_bound(w, nm)) return expr_copy((Expr*)e);
        for (int i = 0; i < w->ng; i++) if (w->gname[i] == nm) return expr_copy((Expr*)e);
        SymbolDef* d = def_of(e);
        const Expr* v = plain_value(d, nm);
        CompileType t;
        if (v && value_type(v, &t)) {
            /* A global the body ASSIGNS cannot be a read-only parameter: the
             * program would write its own copy and the global would never
             * change (For[i = 1, ...] on a global i looped forever).  The
             * body stays with the interpreter. */
            if (assigns_symbol(w->root, nm)) { w->fail = true; return expr_copy((Expr*)e); }
            if (w->ng >= w->maxg) { w->fail = true; return expr_copy((Expr*)e); }
            w->gname[w->ng] = nm; w->gdef[w->ng] = d; w->gtype[w->ng] = t; w->ng++;
        }
        return expr_copy((Expr*)e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    Expr* in = rw_call_inline(w, e, depth);
    if (in) return in;
    size_t na = e->data.function.arg_count;
    Expr* head = e->data.function.head->type == EXPR_SYMBOL
                     ? expr_copy(e->data.function.head) : rw(w, e->data.function.head, depth);
    Expr* stack[16];
    Expr** a = na <= 16 ? stack : malloc(na * sizeof(Expr*));
    for (size_t i = 0; i < na; i++) a[i] = rw(w, e->data.function.args[i], depth);
    Expr* out = expr_new_function(head, a, na);
    if (a != stack) free(a);
    return out;
}

/* x_ (a plain blank): its name, else NULL. */
static const char* blank_name(const Expr* a) {
    if (!head_is(a, SYM_Pattern) || a->data.function.arg_count != 2 ||
        a->data.function.args[0]->type != EXPR_SYMBOL ||
        !head_is(a->data.function.args[1], SYM_Blank) ||
        a->data.function.args[1]->data.function.arg_count != 0) return NULL;
    return a->data.function.args[0]->data.symbol.name;
}

/* Does e mention a Temporary symbol (a Module local)?  A cache entry holds
 * the rule's body, and would keep such a local from ever being reclaimed. */
static bool mentions_temporary(const Expr* e) {
    if (e->type == EXPR_SYMBOL) {
        SymbolDef* d = e->data.symbol.def;
        if (!d) d = symtab_lookup(e->data.symbol.name);
        return d && (d->attributes & ATTR_TEMPORARY);
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (mentions_temporary(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mentions_temporary(e->data.function.args[i])) return true;
    return false;
}

bool jit_rule_shape(const Rule* rule, const SymbolDef* def) {
    const Expr* pat = rule->pattern;
    /* A Module-local function (or a body naming a Module local) is left to
     * the interpreter: its symbols must stay reclaimable. */
    if (def->attributes & ATTR_TEMPORARY) return false;
    if (mentions_temporary(rule->replacement)) return false;
    if (rule->scoped_cond || pat->type != EXPR_FUNCTION ||
        pat->data.function.head->type != EXPR_SYMBOL ||
        pat->data.function.head->data.symbol.name != def->symbol_name) return false;
    size_t n = pat->data.function.arg_count;
    if (n == 0 || n > 8) return false;
    const char* seen[64];
    int ns = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = pat->data.function.args[i];
        const char* nm = blank_name(a);
        if (nm) { seen[ns++] = nm; continue; }
        if (!is_list(a) || a->data.function.arg_count == 0 || a->data.function.arg_count > 16) return false;
        for (size_t j = 0; j < a->data.function.arg_count; j++) {
            const char* e = blank_name(a->data.function.args[j]);
            if (!e || ns >= 64) return false;
            seen[ns++] = e;
        }
    }
    for (int i = 0; i < ns; i++)
        for (int j = 0; j < i; j++) if (seen[i] == seen[j]) return false;
    return true;
}

static bool shape_init(JitShape* sh, const Rule* rule) {
    sh->ready = true;
    sh->ok = false;
    const Expr* pat = rule->pattern;
    size_t n = pat->data.function.arg_count;
    if (n == 0 || n > 8) return false;
    MatchEnv* env = NULL;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = pat->data.function.args[i];
        const char* nm = blank_name(a);
        if (nm) { sh->pname[i] = nm; sh->listlen[i] = 0; continue; }
        if (!is_list(a)) { if (env) env_free(env); return false; }
        char pn[32];
        snprintf(pn, sizeof pn, "jit$p%zu", i + 1);
        sh->pname[i] = intern_symbol(pn);
        sh->listlen[i] = (int)a->data.function.arg_count;
        if (!env) env = env_new();
        for (size_t j = 0; j < a->data.function.arg_count; j++) {
            const char* e = blank_name(a->data.function.args[j]);
            if (!e) { env_free(env); return false; }
            Expr* pa[2] = { expr_new_symbol(sh->pname[i]), expr_new_integer((int64_t)(j + 1)) };
            Expr* part = expr_new_function(expr_new_symbol(SYM_Part), pa, 2);
            env_set(env, e, part);
            expr_free(part);
        }
    }
    sh->np = n;
    sh->body0 = env ? replace_bindings(rule->replacement, env) : expr_copy(rule->replacement);
    if (env) env_free(env);
    sh->ok = true;
    return true;
}

/* ------------------------------------------------------------- the entry -- */

static bool entry_valid(const JitEntry* en) {
    for (int i = 0; i < en->ndep; i++) {
        const JitDep* d = &en->dep[i];
        if (d->def->down_values != d->rule || d->rule->next || d->rule->gen != d->gen) return false;
    }
    return true;
}

/* MATHILDA_COMPILE_DIAG=1: name each definition that did not compile and the
 * subexpression that stopped it (the autocompile diagnostic's format). */
static void jit_report_bail(const Rule* rule, const char* why, const char* what) {
    static int enabled = -1;
    if (enabled < 0) {
        const char* s = getenv("MATHILDA_COMPILE_DIAG");
        enabled = (s && *s && *s != '0') ? 1 : 0;
    }
    if (!enabled) return;
    char* lhs = expr_to_string(rule->pattern);
    fprintf(stderr, "[jit] interpreting: %s\n           cause: %s%s%s\n", lhs ? lhs : "?",
            what ? what : "(none)", why ? " -- " : "", why ? why : "");
    free(lhs);
}

/* Does e mention any of names[0..n)? */
static bool mentions_any(const Expr* e, const char* const* names, size_t n) {
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < n; i++) if (names[i] == e->data.symbol.name) return true;
        return false;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (mentions_any(e->data.function.head, names, n)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mentions_any(e->data.function.args[i], names, n)) return true;
    return false;
}

/* The interpreter's value of a hoisted initialiser for this call's arguments
 * (fresh), or NULL. */
static Expr* hoist_eval(const Expr* init, const JitShape* sh, Expr* const* args, size_t np) {
    MatchEnv* env = env_new();
    for (size_t i = 0; i < np; i++) env_set(env, sh->pname[i], args[i]);
    Expr* sub = replace_bindings((Expr*)init, env);
    env_free(env);
    return eval_and_free(sub);
}

/* body is Module[{..., v = init, ...}, b]: replace each initialiser that names
 * no local of this Module by a hidden parameter jit$hK, recording the
 * initialiser.  The interpreter evaluates them at call entry -- where the
 * Module would evaluate them, before its body, with nothing in between but the
 * other initialisers, which have no side effects the compiler accepts. */
static Expr* hoist_initialisers(const Expr* body, JitEntry* en) {
    if (!head_is(body, SYM_Module) || body->data.function.arg_count != 2 ||
        !is_list(body->data.function.args[0])) return NULL;
    const Expr* L = body->data.function.args[0];
    size_t nl = L->data.function.arg_count;
    const char* locals[64];
    if (nl > 64) return NULL;
    for (size_t i = 0; i < nl; i++) {
        const Expr* sp = L->data.function.args[i];
        const Expr* v = head_is(sp, SYM_Set) ? sp->data.function.args[0] : sp;
        locals[i] = v->type == EXPR_SYMBOL ? v->data.symbol.name : NULL;
    }
    Expr* specs[64];
    size_t nh = 0;
    for (size_t i = 0; i < nl; i++) {
        const Expr* sp = L->data.function.args[i];
        if (head_is(sp, SYM_Set) && sp->data.function.arg_count == 2 && nh < JIT_MAX_HOIST &&
            !mentions_any(sp->data.function.args[1], locals, nl)) {
            char nm[32];
            snprintf(nm, sizeof nm, "jit$h%zu", nh);
            en->hoist[nh++] = expr_copy(sp->data.function.args[1]);
            Expr* a[2] = { expr_copy(sp->data.function.args[0]), expr_new_symbol(intern_symbol(nm)) };
            specs[i] = expr_new_function(expr_new_symbol(SYM_Set), a, 2);
        } else {
            specs[i] = expr_copy((Expr*)sp);
        }
    }
    en->nhoist = nh;
    if (!nh) {
        for (size_t i = 0; i < nl; i++) expr_free(specs[i]);
        return NULL;
    }
    Expr* a[2] = { expr_new_function(expr_new_symbol(SYM_List), specs, nl),
                   expr_copy(body->data.function.args[1]) };
    return expr_new_function(expr_new_symbol(SYM_Module), a, 2);
}

static void build_entry(JitEntry* en, Rule* rule, const JitShape* sh,
                        const CompileType* ptypes, size_t np, Expr* const* args) {
    memset(en, 0, sizeof *en);
    en->nparam = np;
    for (size_t i = 0; i < np; i++) en->sig[i] = ptypes[i];
    Rw* w = calloc(1, sizeof *w);
    if (!w) return;
    w->maxg = (int)(JIT_MAX_ARGS - np - JIT_MAX_HOIST);
    for (size_t i = 0; i < np; i++) rw_bind(w, sh->pname[i]);
    collect_bound(w, sh->body0);
    w->root = sh->body0;
    Expr* body = w->fail ? NULL : rw(w, sh->body0, 0);
    if (body && !w->fail) {
        const char* names[JIT_MAX_ARGS];
        CompileType types[JIT_MAX_ARGS];
        for (size_t i = 0; i < np; i++) {
            names[i] = sh->pname[i];
            types[i] = ptypes[i];
        }
        for (int g = 0; g < w->ng; g++) {
            names[np + (size_t)g] = w->gname[g];
            types[np + (size_t)g] = w->gtype[g];
            en->sig[np + (size_t)g] = w->gtype[g];
            en->gdef[g] = w->gdef[g];
        }
        en->nglob = (size_t)w->ng;
        memcpy(en->dep, w->dep, sizeof(JitDep) * (size_t)w->nd);
        en->ndep = w->nd;
        size_t nfix = np + en->nglob;
        const unsigned flags = COMPILE_STRICT_JOIN | COMPILE_INFER_LOCALS | COMPILE_EXACT_INTS;
        CompiledFunction* cf = compiled_function_new_typed(names, types, nfix, body, flags);
        if (!(cf && compiled_function_is_compiled(cf))) {
            /* Second try: hand the interpreter what the compiler cannot lower
             * among the Module's initialisers. */
            const char* why = compiled_bail_reason();
            const char* what = compiled_bail_expr();
            char* what_copy = NULL;
            if (what) {
                size_t L = strlen(what) + 1;
                what_copy = malloc(L);
                if (what_copy) memcpy(what_copy, what, L);
            }
            if (cf) { compiled_function_free(cf); cf = NULL; }
            Expr* hb = hoist_initialisers(body, en);
            bool typed = hb != NULL;
            /* Every hoisted initialiser is evaluated exactly once here, in
             * order, and kept for this call (first_hv): stopping at the first
             * untyped one, or re-evaluating at the run, fired a side effect in
             * an initialiser one time too many (review P1.8a). */
            for (size_t h = 0; hb && h < en->nhoist; h++) {
                Expr* v = hoist_eval(en->hoist[h], sh, args, np);
                CompileType t;
                char nm[32];
                snprintf(nm, sizeof nm, "jit$h%zu", h);
                names[nfix + h] = intern_symbol(nm);
                bool ty = v && value_type(v, &t);
                if (ty) { types[nfix + h] = t; en->sig[nfix + h] = t; }
                typed = typed && ty;
                en->first_hv[h] = v;
                en->nfirst = h + 1;
            }
            if (typed) cf = compiled_function_new_typed(names, types, nfix + en->nhoist, hb, flags);
            if (hb && en->nfirst && !(cf && compiled_function_is_compiled(cf))) {
                en->first_body = hb;                 /* finishes this call, then freed */
                for (size_t i = 0; i < nfix + en->nfirst; i++) en->first_names[i] = names[i];
                en->nfirst_names = nfix + en->nfirst;
                hb = NULL;
            }
            if (hb) expr_free(hb);
            if (!(cf && compiled_function_is_compiled(cf))) {
                jit_report_bail(rule, cf ? compiled_bail_reason() : why,
                                cf ? compiled_bail_expr() : what_copy);
                if (cf) { compiled_function_free(cf); cf = NULL; }
                for (size_t h = 0; h < en->nhoist; h++) expr_free(en->hoist[h]);
                en->nhoist = 0;
            }
            free(what_copy);
        }
        if (cf) { en->cf = cf; g_compiled++; }
        else g_bailed++;
    } else {
        jit_report_bail(rule, "the body binds a pattern or defines a rule, or is too large", NULL);
        g_bailed++;
    }
    if (body) expr_free(body);
    free(w);
}

Expr* jit_try_rule(SymbolDef* def, Rule* rule, Expr* call) {
    if (!autocompile_enabled() || eval_trace_active()) return NULL;
    if (rule->jit_shape == 0) rule->jit_shape = jit_rule_shape(rule, def) ? 1 : 2;
    if (rule->jit_shape != 1) return NULL;
    size_t np = call->data.function.arg_count;
    if (np == 0 || np > 8) return NULL;
    CompileType pt[JIT_MAX_ARGS];
    for (size_t i = 0; i < np; i++)
        if (!value_type(call->data.function.args[i], &pt[i])) return NULL;
    JitSlot* s = slot_for(rule);
    if (!s) return NULL;
    if (!s->shape.ready) shape_init(&s->shape, rule);
    if (!s->shape.ok || s->shape.np != np) return NULL;
    /* A list parameter matches only a list of exactly its length. */
    for (size_t i = 0; i < np; i++) {
        int k = s->shape.listlen[i];
        if (!k) continue;
        const Expr* a = call->data.function.args[i];
        size_t len = a->type == EXPR_NDARRAY ? (size_t)a->data.ndarray.dims[0]
                                             : a->data.function.arg_count;
        if (!CT_IS_ARRAY(pt[i]) || CT_RANK(pt[i]) != 1 || len != (size_t)k) return NULL;
    }
    if (++s->calls < 2) return NULL;          /* a one-off call is not worth compiling */

    JitEntry* en = NULL;
    for (int i = 0; i < s->nent && !en; i++) {
        JitEntry* c = &s->ent[i];
        if (c->nparam != np || memcmp(c->sig, pt, np * sizeof(CompileType)) != 0) continue;
        if (!entry_valid(c)) continue;
        bool gok = true;
        for (size_t g = 0; g < c->nglob && gok; g++) {
            const Expr* v = plain_value(c->gdef[g], c->gdef[g]->symbol_name);
            CompileType t;
            gok = v && value_type(v, &t) && t == c->sig[np + g];
        }
        if (gok) en = c;
    }
    if (!en) {
        int k;
        if (s->nent < JIT_SIGS) {
            JitEntry* grown = realloc(s->ent, (size_t)(s->nent + 1) * sizeof *grown);
            if (!grown) return NULL;
            s->ent = grown;
            k = s->nent++;
            memset(&s->ent[k], 0, sizeof s->ent[k]);
        } else {
            k = (int)(s->calls % JIT_SIGS);   /* replace one */
            entry_clear(&s->ent[k]);
        }
        build_entry(&s->ent[k], rule, &s->shape, pt, np, call->data.function.args);
        en = &s->ent[k];
    }
    Expr* args[JIT_MAX_ARGS];
    Expr* hv[JIT_MAX_HOIST];
    size_t nfix = np + en->nglob;
    for (size_t i = 0; i < np; i++) args[i] = call->data.function.args[i];
    for (size_t g = 0; g < en->nglob; g++) {
        const Expr* v = plain_value(en->gdef[g], en->gdef[g]->symbol_name);
        if (!v) { entry_first_clear(en); return NULL; }   /* a global lost its value */
        args[np + g] = (Expr*)v;
    }
    /* The building call: its initialisers were evaluated by build_entry. */
    if (en->nfirst) {
        /* Taken off the entry BEFORE the call runs: the body may call this
         * same function (rfib[n_] := Module[{a = n}, ... rfib[a - 1] ...]),
         * and a nested call of the same signature found the building call's
         * values still parked here, reused a = 15 and recursed until
         * $RecursionLimit. */
        Expr* hv0[JIT_MAX_HOIST];
        const char* nm0[JIT_MAX_ARGS];
        size_t nf = en->nfirst, nn = en->nfirst_names;
        Expr* fb = en->first_body;
        for (size_t h = 0; h < nf; h++) hv0[h] = en->first_hv[h];
        for (size_t i = 0; i < nn; i++) nm0[i] = en->first_names[i];
        en->nfirst = 0; en->first_body = NULL; en->nfirst_names = 0;
        for (size_t h = 0; h < nf; h++) args[nfix + h] = hv0[h];
        Expr* r = NULL;
        bool have = true;
        for (size_t h = 0; h < nf; h++) have = have && hv0[h];
        CompiledFunction* cf = en->cf;
        if (have && cf)
            r = compiled_function_apply(cf, args, nfix + nf);
        else if (have && fb)
            r = jit_interpret(fb, nm0, args, nn, np, nfix);
        for (size_t h = 0; h < nf; h++) if (hv0[h]) expr_free(hv0[h]);
        if (fb) expr_free(fb);
        if (r && cf) g_runs++;
        return r;
    }
    if (!en->cf) return NULL;
    size_t nh = 0;
    bool ok = true;
    for (; nh < en->nhoist; nh++) {
        hv[nh] = hoist_eval(en->hoist[nh], &s->shape, call->data.function.args, np);
        CompileType t;
        ok = ok && hv[nh] && value_type(hv[nh], &t) && t == en->sig[nfix + nh];
        args[nfix + nh] = hv[nh];
    }
    Expr* r = NULL;
    if (ok) {
        r = compiled_function_apply(en->cf, args, nfix + en->nhoist);
        if (r) g_runs++;
    } else {
        /* An initialiser's value has another type this call.  It has been
         * evaluated, so the interpreter finishes the call with these values
         * rather than re-applying the rule (which would evaluate it again). */
        bool have = true;
        for (size_t h = 0; h < nh; h++) have = have && hv[h];
        if (have)
            r = jit_interpret(compiled_function_body(en->cf), compiled_function_arg_names(en->cf),
                              args, nfix + en->nhoist, np, nfix);
    }
    for (size_t h = 0; h < nh; h++) if (hv[h]) expr_free(hv[h]);
    return r;
}
