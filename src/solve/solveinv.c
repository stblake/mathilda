/*
 * solveinv.c
 *
 * Inverse-function specialist for the `Solve` router.  Sits between
 * the polynomial specialist (src/poly/solvepoly.c) and the radicals
 * specialist (src/solverad.c) in the single-variable dispatch.
 *
 * Entry: solveinv_solve_inverse_equality.  The fast guard
 * solveinv_looks_invertible answers "is there any peelable head over
 * `var` in `expr`?" without doing real work, so the dispatch in
 * solve.c can short-circuit cheaply on polynomial-only inputs.
 *
 * The peeling itself dispatches on the outermost var-carrying head
 * through the static INV_TABLE.  Each PeelFn produces a list of
 * Branch records: an inner equation Equal[g(x), <new_rhs>] plus a
 * boolean condition that the resulting solutions are wrapped in via
 * ConditionalExpression.  Multi-branch heads (Sin, Cos, Exp, ...)
 * mint a fresh integer parameter symbol of the form C[k] using the
 * shared per-call SolveInvCtx::param_counter.
 *
 * Recursion: each inner equation is solved by hand-off to solvepoly,
 * solveinv_solve_inverse_equality (depth-capped at SOLVEINV_MAX_DEPTH),
 * and solverad in turn -- never back through builtin_solve, so the
 * inexact-rationalisation pre-pass in solve.c runs only once.
 */

#include "solveinv.h"
#include "solve.h"   /* solve_ifun_claim */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "attr.h"
#include "eval.h"
#include "expr.h"
#include "message.h"   /* mth_msg_suppressed(): quiet internal probes */
#include "poly/solvepoly.h"
#include "simp/simp_log.h"   /* simp_log_fuse_all(): combine multi-log residuals */
#include "solve_explog.h"     /* exact log-linear exponential equations */
#include "solverad.h"
#include "solve_canon.h"   /* solve_canon_flatten: the affine layers */
#include "sym_intern.h"
#include "sym_names.h"
#include "symtab.h"
#include "zero_test.h"   /* zero_test_decide: a log argument vanishing at a root */

/* ------------------------------------------------------------------ *
 *  Configuration.                                                     *
 * ------------------------------------------------------------------ */

#define SOLVEINV_MAX_DEPTH 8

/* ------------------------------------------------------------------ *
 *  Per-call context.                                                  *
 * ------------------------------------------------------------------ */

typedef struct {
    const SolveInvOpts* opts;
    Expr* dom;             /* borrowed; may be NULL                    */
    int   param_counter;   /* ordinal of the last parameter minted     */
    int*  excl;            /* sorted head[k] indices to avoid (owned)  */
    size_t nexcl;
    int   depth;           /* recursion guard                          */
    bool  ifun_warned;     /* one-shot Solve::ifun per call            */
} SolveInvCtx;

/* ------------------------------------------------------------------ *
 *  Expression-building shorthand.  Each helper takes ownership of    *
 *  its pointer arguments; callers pass freshly built or expr_copy()'d *
 *  pointers.                                                          *
 * ------------------------------------------------------------------ */

static Expr* mk_int(int64_t v) { return expr_new_integer(v); }
static Expr* mk_sym(const char* name) { return expr_new_symbol(name); }

static Expr* mk_fn1(const char* head, Expr* a) {
    return expr_new_function(mk_sym(head), (Expr*[]){ a }, 1);
}
static Expr* mk_fn2(const char* head, Expr* a, Expr* b) {
    return expr_new_function(mk_sym(head), (Expr*[]){ a, b }, 2);
}
static Expr* mk_fn3(const char* head, Expr* a, Expr* b, Expr* c) {
    return expr_new_function(mk_sym(head), (Expr*[]){ a, b, c }, 3);
}
static Expr* mk_fn5(const char* head, Expr* a, Expr* b, Expr* c,
                    Expr* d, Expr* e) {
    return expr_new_function(mk_sym(head),
                             (Expr*[]){ a, b, c, d, e }, 5);
}

static Expr* mk_neg(Expr* e) { return mk_fn2("Times", mk_int(-1), e); }
static Expr* mk_pi(void)     { return mk_sym("Pi"); }
static Expr* mk_I(void)      { return mk_sym("I"); }
static Expr* mk_E(void)      { return mk_sym("E"); }
static Expr* mk_true(void)   { return mk_sym("True"); }

static Expr* mk_pow(Expr* base, Expr* exp_) {
    return mk_fn2("Power", base, exp_);
}

/* Rational p/q (small integers).  Returns p/q in canonical form. */
static Expr* mk_rat(int64_t p, int64_t q) {
    return mk_fn2("Times", mk_int(p), mk_pow(mk_int(q), mk_int(-1)));
}

/* ------------------------------------------------------------------ *
 *  Var containment.                                                   *
 * ------------------------------------------------------------------ */

static bool contains_var(const Expr* e, const Expr* var) {
    if (!e || !var || var->type != EXPR_SYMBOL) return false;
    const char* vname = var->data.symbol.name;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == vname;
    if (e->type != EXPR_FUNCTION) return false;
    if (contains_var(e->data.function.head, var)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (contains_var(e->data.function.args[i], var)) return true;
    }
    return false;
}

static bool head_is(const Expr* e, const char* sym) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == sym;
}

/* ------------------------------------------------------------------ *
 *  Branch records.                                                    *
 * ------------------------------------------------------------------ */

typedef struct {
    Expr* inner_eq;    /* Equal[g(x), branch_rhs] -- owned */
    Expr* condition;   /* boolean condition -- owned */
} Branch;

static void branches_free(Branch* arr, size_t n) {
    if (!arr) return;
    for (size_t i = 0; i < n; i++) {
        if (arr[i].inner_eq)  expr_free(arr[i].inner_eq);
        if (arr[i].condition) expr_free(arr[i].condition);
    }
}

/* ------------------------------------------------------------------ *
 *  Solve::ifun emission.  One-shot per builtin_solve call.            *
 *                                                                     *
 *  The message means "an inverse function's principal value stood in  *
 *  for a whole solution set, so some solutions may be missing".  It   *
 *  is therefore emitted only where a principal branch is taken (a     *
 *  symbolic-exponent root, a named inverse such as InverseErf, a      *
 *  single Lambert branch).  The periodic peels (Exp, Sin, ..., Csch)  *
 *  and the exp-log families return EVERY solution as a C[k] family,   *
 *  so they emit nothing -- as the reference does for Exp[3 x] == 2    *
 *  or Sin[y] == w (#179).                                             *
 * ------------------------------------------------------------------ */

static void emit_ifun(SolveInvCtx* ctx) {
    solve_ifun_note_incomplete();           /* the answer is incomplete, printed or not */
    if (!ctx || ctx->ifun_warned) return;   /* one-shot per builtin_solve call */
    /* Reduce on the stack: the "use Reduce" advice is self-contradictory and is
     * genuinely NOT a message in that context, so return before noting -- an
     * enclosing Check[Reduce[...]] must not see it either. */
    if (mth_msg_ifun_suppressed()) return;
    ctx->ifun_warned = true;
    if (!solve_ifun_claim()) return;      /* already reported by this Solve */
    /* mth_message notes the firing (so Check sees it, even under Quiet) then
     * prints unless a quiet internal probe (e.g. FindInstance) suppressed it. */
    mth_message("Solve", "ifun",
        "Inverse functions are being used by Solve, "
        "so some solutions may not be found; "
        "use Reduce for complete solution information.");
}

/* ------------------------------------------------------------------ *
 *  C[k] minting.                                                      *
 * ------------------------------------------------------------------ */

/* The registry: every (head, k) a Solve call has mentioned (tag NULL) or
 * generated (tag: the unknown whose family it parameterises, owned).  A
 * system re-solves an equation once per branch of the others; tagging lets
 * every branch of one unknown's family share its parameter (as in the
 * reference) while still avoiding the other families'. */
typedef struct { const char* head; int k; Expr* tag; } ParamUse;
static ParamUse* g_param_used = NULL;
static size_t    g_param_n = 0, g_param_cap = 0;

void solveinv_params_reset(void) {
    for (size_t i = 0; i < g_param_n; i++)
        if (g_param_used[i].tag) expr_free(g_param_used[i].tag);
    g_param_n = 0;
}

static void params_add(const char* head, int k, const Expr* tag) {
    for (size_t i = 0; i < g_param_n; i++)
        if (g_param_used[i].k == k && g_param_used[i].head == head) return;
    if (g_param_n == g_param_cap) {
        size_t nc = g_param_cap ? 2 * g_param_cap : 32;
        ParamUse* nu = realloc(g_param_used, nc * sizeof(ParamUse));
        if (!nu) return;
        g_param_used = nu; g_param_cap = nc;
    }
    g_param_used[g_param_n].head = head;
    g_param_used[g_param_n].k = k;
    g_param_used[g_param_n].tag = tag ? expr_copy((Expr*)tag) : NULL;
    g_param_n++;
}

/* Calls f(head, k, data) for every head[k] in e (a symbol head, one positive
 * integer argument). */
static void params_walk(const Expr* e, void (*f)(const char*, int, void*), void* data) {
    if (!e || e->type != EXPR_FUNCTION) return;
    const Expr* h = e->data.function.head;
    if (h && h->type == EXPR_SYMBOL && e->data.function.arg_count == 1) {
        const Expr* a = e->data.function.args[0];
        if (a && a->type == EXPR_INTEGER && a->data.integer > 0
            && a->data.integer <= 1000000)
            f(h->data.symbol.name, (int)a->data.integer, data);
    }
    params_walk(h, f, data);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        params_walk(e->data.function.args[i], f, data);
}

static void params_note_cb(const char* head, int k, void* data) {
    params_add(head, k, (const Expr*)data);
}

void solveinv_params_note(const Expr* e) { params_walk(e, params_note_cb, NULL); }

/* The avoided indices of one head, collected into a growable int array. */
typedef struct { const char* head; int* v; size_t n, cap; } ExclSet;

static void excl_push(ExclSet* x, int k) {
    if (x->n == x->cap) {
        size_t nc = x->cap ? 2 * x->cap : 16;
        int* nv = realloc(x->v, nc * sizeof(int));
        if (!nv) return;
        x->v = nv; x->cap = nc;
    }
    x->v[x->n++] = k;
}

static void excl_cb(const char* head, int k, void* data) {
    ExclSet* x = (ExclSet*)data;
    if (head == x->head) excl_push(x, k);
}

static int cmp_int(const void* a, const void* b) {
    int x = *(const int*)a, y = *(const int*)b;
    return (x > y) - (x < y);
}

/* The indices of `head` a new family parameter must avoid: those of the
 * equation and the unknown, and, inside a Solve, the registry's.  Sorted,
 * duplicates removed. */
static void params_exclusions(const Expr* equation, const Expr* var, const char* head,
                              int** out, size_t* nout) {
    ExclSet x = { head, NULL, 0, 0 };
    params_walk(equation, excl_cb, &x);
    params_walk(var, excl_cb, &x);
    if (solve_in_progress())
        for (size_t i = 0; i < g_param_n; i++)
            if (g_param_used[i].head == head
                && !(g_param_used[i].tag && expr_eq(g_param_used[i].tag, var)))
                excl_push(&x, g_param_used[i].k);
    if (x.n > 1) {
        qsort(x.v, x.n, sizeof(int), cmp_int);
        size_t m = 1;
        for (size_t i = 1; i < x.n; i++) if (x.v[i] != x.v[m - 1]) x.v[m++] = x.v[i];
        x.n = m;
    }
    *out = x.v; *nout = x.n;
}

/* The ordinal-th smallest positive index not in the sorted ctx->excl.  The
 * ordinal (param_counter) is what the branch logic counts and rewinds, so
 * every branch of one family shares its parameter. */
static Expr* mint_param(SolveInvCtx* ctx) {
    int k = ++ctx->param_counter;
    for (size_t i = 0; i < ctx->nexcl; i++) {
        if (ctx->excl[i] <= k) k++;
        else break;
    }
    const char* head_name = (ctx && ctx->opts && ctx->opts->param_head)
                                ? ctx->opts->param_head : "C";
    return expr_new_function(mk_sym(head_name),
                             (Expr*[]){ mk_int(k) }, 1);
}

/* ------------------------------------------------------------------ *
 *  Forward decl for recursive solver re-entry.                        *
 * ------------------------------------------------------------------ */

static Expr* solve_inner_equation(Expr* inner_eq, Expr* var,
                                  SolveInvCtx* ctx);
static Expr* solveinv_drive(Expr* equation, Expr* var,
                            SolveInvCtx* ctx);

/* ------------------------------------------------------------------ *
 *  Peel-function table.                                               *
 * ------------------------------------------------------------------ */

typedef bool (*PeelFn)(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                       Branch* out, size_t* n_out);

typedef struct {
    const char* head_name;  /* interned symbol pointer */
    PeelFn      fn;
    bool        multi_branch_warn;  /* emit Solve::ifun when used */
} InvRule;

/* ============================================================ *
 *  Exponential / Logarithmic                                    *
 * ============================================================ */

/* Log[g] == a  ->  g == E^a, cond: -Pi < Im[a] <= Pi */
static bool peel_log(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                     Branch* out, size_t* n_out) {
    (void)var; (void)ctx;
    Expr* rhs  = mk_pow(mk_E(), expr_copy(a));
    Expr* cond = mk_fn5("Inequality",
                        mk_neg(mk_pi()), mk_sym("Less"),
                        mk_fn1("Im", expr_copy(a)),
                        mk_sym("LessEqual"),
                        mk_pi());
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs));
    out[0].condition = eval_and_free(cond);
    *n_out = 1;
    return true;
}

/* Exp[g] == a  ->  g == 2 I Pi C[k] + Log[a], cond: Element[C[k], Integers] */
static bool peel_exp(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                     Branch* out, size_t* n_out) {
    (void)var;
    Expr* Ck = mint_param(ctx);
    Expr* term1 = expr_new_function(mk_sym("Times"),
        (Expr*[]){ mk_int(2), mk_I(), mk_pi(), expr_copy(Ck) }, 4);
    Expr* rhs = mk_fn2("Plus", term1, mk_fn1("Log", expr_copy(a)));
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs));
    out[0].condition = eval_and_free(mk_fn2("Element", expr_copy(Ck),
                                            mk_sym("Integers")));
    expr_free(Ck);
    *n_out = 1;
    return true;
}

/* ============================================================ *
 *  Forward trig: principal + periodic family                    *
 *  All emit two branches sharing the same C[k].                 *
 * ============================================================ */

/* The two branches a two-family peel emits (out[0] the reflected one, out[1]
 * the principal one, both g == offset + period C[k]) are ONE family when their
 * offsets differ by a whole number of periods: Cos[x] == 1 gives 0 and -0,
 * Sin[x] == -1 gives -Pi/2 and 3 Pi/2.  Keep only the principal branch then
 * (Solve[Cos[x] == 1, x] is one solution, not the same family twice).  The
 * C[k] terms cancel in the difference; anything not provably an integer
 * multiple keeps both. */
static void collapse_coincident_branches(Branch* out, size_t* n_out, Expr* period) {
    if (*n_out != 2) { expr_free(period); return; }
    Expr* e0 = out[0].inner_eq;
    Expr* e1 = out[1].inner_eq;
    if (!head_is(e0, SYM_Equal) || e0->data.function.arg_count != 2 ||
        !head_is(e1, SYM_Equal) || e1->data.function.arg_count != 2) {
        expr_free(period);
        return;
    }
    Expr* diff = mk_fn2("Plus", expr_copy(e1->data.function.args[1]),
                        mk_neg(expr_copy(e0->data.function.args[1])));
    Expr* q = eval_and_free(mk_fn1("Together",
                  mk_fn2("Times", diff, mk_fn2("Power", period, mk_int(-1)))));
    bool same = q && expr_is_integer_like(q);
    if (q) expr_free(q);
    if (!same) return;
    expr_free(out[0].inner_eq);
    expr_free(out[0].condition);
    out[0] = out[1];
    out[1].inner_eq = NULL;
    out[1].condition = NULL;
    *n_out = 1;
}

/* Helper: build expr + 2 Pi C[k] (or - principal + 2 Pi C[k] etc.). */
static Expr* add_two_pi_Ck(Expr* base, Expr* Ck) {
    Expr* two_pi_Ck = expr_new_function(mk_sym("Times"),
        (Expr*[]){ mk_int(2), mk_pi(), expr_copy(Ck) }, 3);
    return mk_fn2("Plus", base, two_pi_Ck);
}

/* Sin[g] == a -> g == ArcSin[a]+2 Pi C[k]  /  g == Pi-ArcSin[a]+2 Pi C[k] */
static bool peel_sin(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                     Branch* out, size_t* n_out) {
    (void)var;
    Expr* Ck = mint_param(ctx);
    Expr* asn  = mk_fn1("ArcSin", expr_copy(a));
    Expr* rhs1 = add_two_pi_Ck(expr_copy(asn), Ck);
    Expr* rhs2 = add_two_pi_Ck(
        mk_fn2("Plus", mk_pi(), mk_neg(expr_copy(asn))), Ck);
    expr_free(asn);
    Expr* cond_int = eval_and_free(
        mk_fn2("Element", expr_copy(Ck), mk_sym("Integers")));
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs2));
    out[0].condition = expr_copy(cond_int);
    out[1].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs1));
    out[1].condition = cond_int;
    expr_free(Ck);
    *n_out = 2;
    collapse_coincident_branches(out, n_out, mk_fn2("Times", mk_int(2), mk_pi()));
    return true;
}

/* Cos[g] == a -> g == ArcCos[a]+2 Pi C[k]  /  g == -ArcCos[a]+2 Pi C[k] */
static bool peel_cos(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                     Branch* out, size_t* n_out) {
    (void)var;
    Expr* Ck = mint_param(ctx);
    Expr* acs  = mk_fn1("ArcCos", expr_copy(a));
    Expr* rhs1 = add_two_pi_Ck(expr_copy(acs), Ck);
    Expr* rhs2 = add_two_pi_Ck(mk_neg(expr_copy(acs)), Ck);
    expr_free(acs);
    Expr* cond_int = eval_and_free(
        mk_fn2("Element", expr_copy(Ck), mk_sym("Integers")));
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs2));
    out[0].condition = expr_copy(cond_int);
    out[1].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs1));
    out[1].condition = cond_int;
    expr_free(Ck);
    *n_out = 2;
    collapse_coincident_branches(out, n_out, mk_fn2("Times", mk_int(2), mk_pi()));
    return true;
}

/* Tan[g] == a -> g == ArcTan[a] + Pi C[k] */
static bool peel_tan(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                     Branch* out, size_t* n_out) {
    (void)var;
    Expr* Ck = mint_param(ctx);
    Expr* rhs = mk_fn2("Plus",
        mk_fn1("ArcTan", expr_copy(a)),
        mk_fn2("Times", mk_pi(), expr_copy(Ck)));
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs));
    out[0].condition = eval_and_free(
        mk_fn2("Element", expr_copy(Ck), mk_sym("Integers")));
    expr_free(Ck);
    *n_out = 1;
    return true;
}

/* Cot[g] == a -> g == ArcCot[a] + Pi C[k] */
static bool peel_cot(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                     Branch* out, size_t* n_out) {
    (void)var;
    Expr* Ck = mint_param(ctx);
    Expr* rhs = mk_fn2("Plus",
        mk_fn1("ArcCot", expr_copy(a)),
        mk_fn2("Times", mk_pi(), expr_copy(Ck)));
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs));
    out[0].condition = eval_and_free(
        mk_fn2("Element", expr_copy(Ck), mk_sym("Integers")));
    expr_free(Ck);
    *n_out = 1;
    return true;
}

/* Sec[g] == a -> g == ±ArcSec[a] + 2 Pi C[k] */
static bool peel_sec(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                     Branch* out, size_t* n_out) {
    (void)var;
    Expr* Ck = mint_param(ctx);
    Expr* asec = mk_fn1("ArcSec", expr_copy(a));
    Expr* rhs1 = add_two_pi_Ck(expr_copy(asec), Ck);
    Expr* rhs2 = add_two_pi_Ck(mk_neg(expr_copy(asec)), Ck);
    expr_free(asec);
    Expr* cond_int = eval_and_free(
        mk_fn2("Element", expr_copy(Ck), mk_sym("Integers")));
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs2));
    out[0].condition = expr_copy(cond_int);
    out[1].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs1));
    out[1].condition = cond_int;
    expr_free(Ck);
    *n_out = 2;
    collapse_coincident_branches(out, n_out, mk_fn2("Times", mk_int(2), mk_pi()));
    return true;
}

/* Csc[g] == a -> g == ArcCsc[a]+2 Pi C[k]  /  g == Pi-ArcCsc[a]+2 Pi C[k] */
static bool peel_csc(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                     Branch* out, size_t* n_out) {
    (void)var;
    Expr* Ck = mint_param(ctx);
    Expr* ac  = mk_fn1("ArcCsc", expr_copy(a));
    Expr* rhs1 = add_two_pi_Ck(expr_copy(ac), Ck);
    Expr* rhs2 = add_two_pi_Ck(
        mk_fn2("Plus", mk_pi(), mk_neg(expr_copy(ac))), Ck);
    expr_free(ac);
    Expr* cond_int = eval_and_free(
        mk_fn2("Element", expr_copy(Ck), mk_sym("Integers")));
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs2));
    out[0].condition = expr_copy(cond_int);
    out[1].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs1));
    out[1].condition = cond_int;
    expr_free(Ck);
    *n_out = 2;
    collapse_coincident_branches(out, n_out, mk_fn2("Times", mk_int(2), mk_pi()));
    return true;
}

/* ============================================================ *
 *  Forward hyperbolic                                            *
 * ============================================================ */

/* Helper: build base + 2 I Pi C[k]. */
static Expr* add_two_i_pi_Ck(Expr* base, Expr* Ck) {
    Expr* term = expr_new_function(mk_sym("Times"),
        (Expr*[]){ mk_int(2), mk_I(), mk_pi(), expr_copy(Ck) }, 4);
    return mk_fn2("Plus", base, term);
}

/* Sinh[g] == a -> g == ArcSinh[a]+2 I Pi C[k]  /
 *                  g == I Pi - ArcSinh[a] + 2 I Pi C[k] */
static bool peel_sinh(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                      Branch* out, size_t* n_out) {
    (void)var;
    Expr* Ck = mint_param(ctx);
    Expr* asnh = mk_fn1("ArcSinh", expr_copy(a));
    Expr* rhs1 = add_two_i_pi_Ck(expr_copy(asnh), Ck);
    Expr* i_pi = mk_fn2("Times", mk_I(), mk_pi());
    Expr* rhs2 = add_two_i_pi_Ck(
        mk_fn2("Plus", i_pi, mk_neg(expr_copy(asnh))), Ck);
    expr_free(asnh);
    Expr* cond_int = eval_and_free(
        mk_fn2("Element", expr_copy(Ck), mk_sym("Integers")));
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs2));
    out[0].condition = expr_copy(cond_int);
    out[1].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs1));
    out[1].condition = cond_int;
    expr_free(Ck);
    *n_out = 2;
    collapse_coincident_branches(out, n_out, expr_new_function(mk_sym("Times"), (Expr*[]){ mk_int(2), mk_I(), mk_pi() }, 3));
    return true;
}

/* Cosh[g] == a -> g == ±ArcCosh[a] + 2 I Pi C[k] */
static bool peel_cosh(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                      Branch* out, size_t* n_out) {
    (void)var;
    Expr* Ck = mint_param(ctx);
    Expr* ah = mk_fn1("ArcCosh", expr_copy(a));
    Expr* rhs1 = add_two_i_pi_Ck(expr_copy(ah), Ck);
    Expr* rhs2 = add_two_i_pi_Ck(mk_neg(expr_copy(ah)), Ck);
    expr_free(ah);
    Expr* cond_int = eval_and_free(
        mk_fn2("Element", expr_copy(Ck), mk_sym("Integers")));
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs2));
    out[0].condition = expr_copy(cond_int);
    out[1].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs1));
    out[1].condition = cond_int;
    expr_free(Ck);
    *n_out = 2;
    collapse_coincident_branches(out, n_out, expr_new_function(mk_sym("Times"), (Expr*[]){ mk_int(2), mk_I(), mk_pi() }, 3));
    return true;
}

/* Tanh[g] == a -> g == ArcTanh[a] + I Pi C[k] */
static bool peel_tanh(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                      Branch* out, size_t* n_out) {
    (void)var;
    Expr* Ck = mint_param(ctx);
    Expr* rhs = mk_fn2("Plus",
        mk_fn1("ArcTanh", expr_copy(a)),
        expr_new_function(mk_sym("Times"),
            (Expr*[]){ mk_I(), mk_pi(), expr_copy(Ck) }, 3));
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs));
    out[0].condition = eval_and_free(
        mk_fn2("Element", expr_copy(Ck), mk_sym("Integers")));
    expr_free(Ck);
    *n_out = 1;
    return true;
}

/* Coth[g] == a -> g == ArcCoth[a] + I Pi C[k] */
static bool peel_coth(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                      Branch* out, size_t* n_out) {
    (void)var;
    Expr* Ck = mint_param(ctx);
    Expr* rhs = mk_fn2("Plus",
        mk_fn1("ArcCoth", expr_copy(a)),
        expr_new_function(mk_sym("Times"),
            (Expr*[]){ mk_I(), mk_pi(), expr_copy(Ck) }, 3));
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs));
    out[0].condition = eval_and_free(
        mk_fn2("Element", expr_copy(Ck), mk_sym("Integers")));
    expr_free(Ck);
    *n_out = 1;
    return true;
}

/* Sech[g] == a -> g == ±ArcSech[a] + 2 I Pi C[k] */
static bool peel_sech(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                      Branch* out, size_t* n_out) {
    (void)var;
    Expr* Ck = mint_param(ctx);
    Expr* ah = mk_fn1("ArcSech", expr_copy(a));
    Expr* rhs1 = add_two_i_pi_Ck(expr_copy(ah), Ck);
    Expr* rhs2 = add_two_i_pi_Ck(mk_neg(expr_copy(ah)), Ck);
    expr_free(ah);
    Expr* cond_int = eval_and_free(
        mk_fn2("Element", expr_copy(Ck), mk_sym("Integers")));
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs2));
    out[0].condition = expr_copy(cond_int);
    out[1].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs1));
    out[1].condition = cond_int;
    expr_free(Ck);
    *n_out = 2;
    return true;
}

/* Csch[g] == a -> g == ArcCsch[a]+2 I Pi C[k]  /
 *                  g == I Pi - ArcCsch[a] + 2 I Pi C[k] */
static bool peel_csch(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                      Branch* out, size_t* n_out) {
    (void)var;
    Expr* Ck = mint_param(ctx);
    Expr* ah = mk_fn1("ArcCsch", expr_copy(a));
    Expr* rhs1 = add_two_i_pi_Ck(expr_copy(ah), Ck);
    Expr* i_pi = mk_fn2("Times", mk_I(), mk_pi());
    Expr* rhs2 = add_two_i_pi_Ck(
        mk_fn2("Plus", i_pi, mk_neg(expr_copy(ah))), Ck);
    expr_free(ah);
    Expr* cond_int = eval_and_free(
        mk_fn2("Element", expr_copy(Ck), mk_sym("Integers")));
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs2));
    out[0].condition = expr_copy(cond_int);
    out[1].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), rhs1));
    out[1].condition = cond_int;
    expr_free(Ck);
    *n_out = 2;
    return true;
}

/* ============================================================ *
 *  Inverse trig / hyperbolic -- single principal branch with    *
 *  a domain ConditionalExpression predicate.                     *
 * ============================================================ */

/* Build the canonical "vertical-strip" predicate:
 *   (Re[a] == lo && Im[a] >= 0) || (lo < Re[a] < hi)
 *                                || (Re[a] == hi && Im[a] <= 0)
 * Used for ArcSin (lo=-Pi/2, hi=Pi/2), ArcCos (lo=0, hi=Pi).
 */
static Expr* strip_cond_le(Expr* a, Expr* lo, Expr* hi) {
    Expr* re_a = mk_fn1("Re", expr_copy(a));
    Expr* im_a = mk_fn1("Im", expr_copy(a));
    Expr* edge_lo = mk_fn2("And",
        mk_fn2("Equal", expr_copy(re_a), expr_copy(lo)),
        mk_fn2("GreaterEqual", expr_copy(im_a), mk_int(0)));
    Expr* mid = mk_fn5("Inequality",
        expr_copy(lo), mk_sym("Less"),
        expr_copy(re_a), mk_sym("Less"),
        expr_copy(hi));
    Expr* edge_hi = mk_fn2("And",
        mk_fn2("Equal", expr_copy(re_a), expr_copy(hi)),
        mk_fn2("LessEqual", expr_copy(im_a), mk_int(0)));
    Expr* out = mk_fn3("Or", edge_lo, mid, edge_hi);
    expr_free(re_a); expr_free(im_a);
    expr_free(lo);   expr_free(hi);
    expr_free(a);
    return out;
}

/* ArcSin[g] == a -> g == Sin[a], strip cond on [-Pi/2, Pi/2]. */
static bool peel_arcsin(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                        Branch* out, size_t* n_out) {
    (void)var; (void)ctx;
    Expr* cond = strip_cond_le(expr_copy(a),
        mk_neg(mk_fn2("Times", mk_rat(1,2), mk_pi())),
        mk_fn2("Times", mk_rat(1,2), mk_pi()));
    out[0].inner_eq  = eval_and_free(
        mk_fn2("Equal", expr_copy(g), mk_fn1("Sin", expr_copy(a))));
    out[0].condition = eval_and_free(cond);
    *n_out = 1;
    return true;
}

/* ArcCos[g] == a -> g == Cos[a], strip cond on [0, Pi]. */
static bool peel_arccos(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                        Branch* out, size_t* n_out) {
    (void)var; (void)ctx;
    Expr* cond = strip_cond_le(expr_copy(a), mk_int(0), mk_pi());
    out[0].inner_eq  = eval_and_free(
        mk_fn2("Equal", expr_copy(g), mk_fn1("Cos", expr_copy(a))));
    out[0].condition = eval_and_free(cond);
    *n_out = 1;
    return true;
}

/* Generic single-branch inverse with TRUE condition (used where the
 * Mathematica strip predicate is unwieldy and the user is rarely
 * inverting in the first place).  We still flag the trig/hyperbolic
 * forms below explicitly for the common cases. */
static Expr* trivial_true_cond(void) { return mk_true(); }

/* ArcTan[g] == a -> g == Tan[a].  The range of the principal ArcTan is
 * the open strip -Pi/2 < Re < Pi/2 plus half of each edge: the branch cuts
 * (-I Infinity, -I] and [I, I Infinity) map to Re == -Pi/2 with Im < 0 and
 * Re == Pi/2 with Im > 0 (ArcTan[2 I] = Pi/2 + I Log[3]/2), so
 *   (Re[a] == -Pi/2 && Im[a] < 0)
 *   || -Pi/2 < Re[a] < Pi/2
 *   || (Re[a] == Pi/2 && Im[a] > 0)
 */
static bool peel_arctan(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                        Branch* out, size_t* n_out) {
    (void)var; (void)ctx;
    Expr* re_a = mk_fn1("Re", expr_copy(a));
    Expr* im_a = mk_fn1("Im", expr_copy(a));
    Expr* hi = mk_fn2("Times", mk_rat(1,2), mk_pi());
    Expr* lo = mk_neg(mk_fn2("Times", mk_rat(1,2), mk_pi()));
    Expr* mid = mk_fn5("Inequality",
        expr_copy(lo), mk_sym("Less"),
        expr_copy(re_a), mk_sym("Less"),
        expr_copy(hi));
    Expr* edge_lo = mk_fn2("And",
        mk_fn2("Equal", expr_copy(re_a), expr_copy(lo)),
        mk_fn2("Less", expr_copy(im_a), mk_int(0)));
    Expr* edge_hi = mk_fn2("And",
        mk_fn2("Equal", expr_copy(re_a), expr_copy(hi)),
        mk_fn2("Greater", expr_copy(im_a), mk_int(0)));
    Expr* cond = mk_fn3("Or", edge_lo, mid, edge_hi);
    expr_free(re_a); expr_free(im_a);
    expr_free(lo);   expr_free(hi);

    out[0].inner_eq  = eval_and_free(
        mk_fn2("Equal", expr_copy(g), mk_fn1("Tan", expr_copy(a))));
    out[0].condition = eval_and_free(cond);
    *n_out = 1;
    return true;
}

static bool inverse_reaches(Expr* back, const Expr* w);

/* Single-branch inverse ArcF[g] == a  ->  g == F[a].  The principal ArcF
 * takes the value a only on its range, so a numeric `a` outside it gives no
 * solution (ArcCosh[x] == -1, ArcSinh[x] == I Pi: ArcF[F[a]] != a, decided by
 * inverse_reaches); a symbolic `a` keeps the generic root with a True
 * condition (Reduce attaches the residual check to such a root). */
static bool peel_inv_with_true(const char* head_inv_name, const char* arc_name,
                               Expr* g, Expr* a,
                               Expr* var, SolveInvCtx* ctx,
                               Branch* out, size_t* n_out) {
    (void)var; (void)ctx;
    Expr* fa = eval_and_free(mk_fn1(head_inv_name, expr_copy(a)));
    bool reached = inverse_reaches(mk_fn1(arc_name, expr_copy(fa)), a);
    out[0].inner_eq  = eval_and_free(mk_fn2("Equal", expr_copy(g), fa));
    out[0].condition = reached ? trivial_true_cond() : mk_sym("False");
    *n_out = 1;
    return true;
}

static bool peel_arccot(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                        Branch* out, size_t* n_out) {
    return peel_inv_with_true("Cot", "ArcCot", g, a, var, ctx, out, n_out);
}
static bool peel_arcsec(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                        Branch* out, size_t* n_out) {
    return peel_inv_with_true("Sec", "ArcSec", g, a, var, ctx, out, n_out);
}
static bool peel_arccsc(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                        Branch* out, size_t* n_out) {
    return peel_inv_with_true("Csc", "ArcCsc", g, a, var, ctx, out, n_out);
}
static bool peel_arcsinh(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                         Branch* out, size_t* n_out) {
    return peel_inv_with_true("Sinh", "ArcSinh", g, a, var, ctx, out, n_out);
}
static bool peel_arccosh(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                         Branch* out, size_t* n_out) {
    return peel_inv_with_true("Cosh", "ArcCosh", g, a, var, ctx, out, n_out);
}
static bool peel_arctanh(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                         Branch* out, size_t* n_out) {
    return peel_inv_with_true("Tanh", "ArcTanh", g, a, var, ctx, out, n_out);
}
static bool peel_arccoth(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                         Branch* out, size_t* n_out) {
    return peel_inv_with_true("Coth", "ArcCoth", g, a, var, ctx, out, n_out);
}
static bool peel_arcsech(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                         Branch* out, size_t* n_out) {
    return peel_inv_with_true("Sech", "ArcSech", g, a, var, ctx, out, n_out);
}
static bool peel_arccsch(Expr* g, Expr* a, Expr* var, SolveInvCtx* ctx,
                         Branch* out, size_t* n_out) {
    return peel_inv_with_true("Csch", "ArcCsch", g, a, var, ctx, out, n_out);
}

/* ------------------------------------------------------------------ *
 *  Inverse table.                                                     *
 * ------------------------------------------------------------------ */

/* Filled in by solveinv_init() with interned symbol pointers; we use
 * pointer-equality lookup against the head's interned symbol name. */
static struct {
    const char* head;
    PeelFn      fn;
} INV_TABLE[] = {
    { NULL /* Log */,    peel_log    },
    { NULL /* Exp */,    peel_exp    },
    { NULL /* Sin */,    peel_sin    },
    { NULL /* Cos */,    peel_cos    },
    { NULL /* Tan */,    peel_tan    },
    { NULL /* Cot */,    peel_cot    },
    { NULL /* Sec */,    peel_sec    },
    { NULL /* Csc */,    peel_csc    },
    { NULL /* Sinh */,   peel_sinh   },
    { NULL /* Cosh */,   peel_cosh   },
    { NULL /* Tanh */,   peel_tanh   },
    { NULL /* Coth */,   peel_coth   },
    { NULL /* Sech */,   peel_sech   },
    { NULL /* Csch */,   peel_csch   },
    { NULL /* ArcSin */,  peel_arcsin },
    { NULL /* ArcCos */,  peel_arccos },
    { NULL /* ArcTan */,  peel_arctan },
    { NULL /* ArcCot */,  peel_arccot },
    { NULL /* ArcSec */,  peel_arcsec },
    { NULL /* ArcCsc */,  peel_arccsc },
    { NULL /* ArcSinh */, peel_arcsinh },
    { NULL /* ArcCosh */, peel_arccosh },
    { NULL /* ArcTanh */, peel_arctanh },
    { NULL /* ArcCoth */, peel_arccoth },
    { NULL /* ArcSech */, peel_arcsech },
    { NULL /* ArcCsch */, peel_arccsch },
};
#define INV_TABLE_N (sizeof(INV_TABLE)/sizeof(INV_TABLE[0]))

static const char* INV_TABLE_NAMES[INV_TABLE_N] = {
    "Log", "Exp",
    "Sin", "Cos", "Tan", "Cot", "Sec", "Csc",
    "Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch",
    "ArcSin", "ArcCos", "ArcTan", "ArcCot", "ArcSec", "ArcCsc",
    "ArcSinh", "ArcCosh", "ArcTanh", "ArcCoth", "ArcSech", "ArcCsch",
};

static PeelFn lookup_peel(const char* head_interned) {
    if (!head_interned) return NULL;
    for (size_t i = 0; i < INV_TABLE_N; i++) {
        if (INV_TABLE[i].head == head_interned) return INV_TABLE[i].fn;
    }
    return NULL;
}

/* ------------------------------------------------------------------ *
 *  Power[g, n] == a  with integer n >= 2:  n radical branches.        *
 *  Special form -- not part of the table because the branch count is *
 *  data-dependent on n.                                               *
 *                                                                     *
 *  We emit each k = 0..n-1 branch as g == a^(1/n) * Exp[2 Pi I k / n] *
 *  with cond = True; the polynomial specialist resolves the inner    *
 *  equation directly.                                                 *
 *                                                                     *
 *  Caveat: for n == 2 we hand off to solvepoly via the binomial      *
 *  form g^2 - a == 0 which yields the ± Sqrt[a] roots that match the *
 *  user's expected `±I Sqrt[1 - 1/E]` shape exactly.  This is        *
 *  preferred over the explicit primitive-root construction because    *
 *  solvepoly's output is already in the canonical Sqrt-bearing form. *
 * ------------------------------------------------------------------ */

static Expr* concat_lists(Expr* a, Expr* b);
static bool has_transcendental_in(const Expr* e, const Expr* var);

static Expr* peel_power_n(Expr* g, int64_t n, Expr* a, Expr* var,
                          SolveInvCtx* ctx) {
    /* g^n == 0  <=>  g == 0  for any positive integer n.  Reducing here
     * avoids re-entering the inverse peel with the identical equation
     * shape (peel_power_n -> solve_inner_equation -> solveinv_drive ->
     * peel_power_n) when g is not a polynomial in var, which used to
     * recurse to the depth cap or, before the depth fix, blow the
     * stack on inputs like Sin[x]^2 == 0. */
    bool a_is_zero = (a->type == EXPR_INTEGER && a->data.integer == 0);
    if (a_is_zero) {
        Expr* inner_eq = mk_fn2("Equal", expr_copy(g), mk_int(0));
        inner_eq = eval_and_free(inner_eq);
        Expr* sols = solve_inner_equation(inner_eq, var, ctx);
        expr_free(inner_eq);
        return sols;
    }

    /* A transcendental base (Erf[z]^2 == c): the binomial is not a
     * polynomial in var, and re-entering the inner solver would peel the
     * same power again until the depth cap.  Take the n roots of u^n == a
     * and solve g == root for each (Erf[z] == -Sqrt[c], Erf[z] == Sqrt[c]). */
    if (has_transcendental_in(g, var)) {
        Expr* u = mk_sym("Solve`PowerRoot");
        Expr* ueq = mk_fn2("Equal", mk_pow(expr_copy(u), mk_int(n)), expr_copy(a));
        SolvePolyOpts po = { false, false };
        Expr* roots = solvepoly_solve_polynomial_equality(ueq, u, NULL, &po);
        expr_free(ueq); expr_free(u);
        if (!roots || !head_is(roots, SYM_List)) { expr_free(roots); return NULL; }
        Expr* agg = NULL;
        bool ok = true;
        for (size_t i = 0; i < roots->data.function.arg_count && ok; i++) {
            Expr* row = roots->data.function.args[i];
            if (!head_is(row, SYM_List) || row->data.function.arg_count != 1
                || !head_is(row->data.function.args[0], SYM_Rule)) { ok = false; break; }
            Expr* r = row->data.function.args[0]->data.function.args[1];
            Expr* ieq = eval_and_free(mk_fn2("Equal", expr_copy(g), expr_copy(r)));
            ctx->depth++;
            Expr* s = solve_inner_equation(ieq, var, ctx);
            ctx->depth--;
            expr_free(ieq);
            if (!s) { ok = false; break; }
            agg = concat_lists(agg, s);
        }
        expr_free(roots);
        if (!ok) { expr_free(agg); return NULL; }
        return agg ? agg : expr_new_function(mk_sym("List"), NULL, 0);
    }

    /* Hand the inner binomial Equal[g^n, a] directly to the recursive
     * inner solver -- solvepoly knows how to deal with binomial
     * equations and n-th roots, and that path produces the canonical
     * Sqrt-bearing answer the user expects. */
    Expr* inner_eq = mk_fn2("Equal", mk_pow(expr_copy(g), mk_int(n)),
                            expr_copy(a));
    inner_eq = eval_and_free(inner_eq);
    Expr* sols = solve_inner_equation(inner_eq, var, ctx);
    expr_free(inner_eq);
    return sols;
}

/* ------------------------------------------------------------------ *
 *  Inner equation solver -- the recursive re-entry point.             *
 *                                                                     *
 *  Tries solvepoly -> solveinv (depth+1) -> solverad in turn.  The   *
 *  hand-off bypasses builtin_solve so the inexact pre-pass runs only *
 *  once per user call.                                                *
 * ------------------------------------------------------------------ */

static Expr* solve_inner_equation(Expr* inner_eq, Expr* var,
                                  SolveInvCtx* ctx) {
    if (!inner_eq || !var) return NULL;
    if (ctx->depth >= SOLVEINV_MAX_DEPTH) return NULL;

    /* Equation might have collapsed to True/False during eval. */
    if (inner_eq->type == EXPR_SYMBOL) {
        if (inner_eq->data.symbol.name == SYM_True) {
            Expr* empty = expr_new_function(mk_sym("List"), NULL, 0);
            return expr_new_function(mk_sym("List"),
                                     (Expr*[]){ empty }, 1);
        }
        if (inner_eq->data.symbol.name == SYM_False) {
            return expr_new_function(mk_sym("List"), NULL, 0);
        }
        return NULL;
    }

    SolvePolyOpts polyopts = { false, false };
    Expr* sols = solvepoly_solve_polynomial_equality(
        inner_eq, var, ctx->dom, &polyopts);
    if (sols) return sols;

    /* Try a nested inverse peel before the radicals specialist.
     * Re-enter solveinv_drive directly with the existing ctx so the
     * depth counter is preserved across the re-entry; routing through
     * the public solveinv_solve_inverse_equality wrapper would build a
     * fresh ctx with depth=0 and defeat SOLVEINV_MAX_DEPTH, which lets
     * pathological cases like Sin[x]^k == c recurse without bound
     * through peel_power_n -> solve_inner_equation. */
    ctx->depth++;
    sols = solveinv_drive(inner_eq, var, ctx);
    ctx->depth--;
    if (sols) return sols;

    sols = solverad_solve_radicals_equality(inner_eq, var, ctx->dom);
    return sols;
}

/* ------------------------------------------------------------------ *
 *  Wrap each solution's RHS in ConditionalExpression[rhs, cond].      *
 *                                                                     *
 *  `solutions` is a freshly-owned List[List[Rule[var, val]], ...]    *
 *  returned by the inner solver.  We rewrite each Rule's RHS into    *
 *  ConditionalExpression[rhs, cond] and let the evaluator collapse   *
 *  it when `cond` happens to be True / False.  Returns a freshly-    *
 *  owned new solution list and frees `solutions`.                     *
 * ------------------------------------------------------------------ */

static Expr* wrap_solutions_with_cond(Expr* solutions, Expr* cond) {
    if (!solutions || !cond) {
        if (solutions) expr_free(solutions);
        if (cond) expr_free(cond);
        return NULL;
    }
    if (!head_is(solutions, SYM_List)) {
        expr_free(cond);
        return solutions;
    }
    size_t n = solutions->data.function.arg_count;
    Expr** new_outer = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        Expr* inner = solutions->data.function.args[i];
        if (!head_is(inner, SYM_List)) {
            new_outer[i] = expr_copy(inner);
            continue;
        }
        size_t m = inner->data.function.arg_count;
        Expr** new_inner = (Expr**)malloc(sizeof(Expr*) * (m ? m : 1));
        for (size_t j = 0; j < m; j++) {
            Expr* rule = inner->data.function.args[j];
            if (head_is(rule, SYM_Rule) &&
                rule->data.function.arg_count == 2) {
                Expr* lhs = expr_copy(rule->data.function.args[0]);
                Expr* rhs = expr_copy(rule->data.function.args[1]);
                /* solvepoly's linear-solution shape often leaves a
                 * top-level Times[-1, Plus[-A, -B, ...]] in the RHS;
                 * one pass of Expand distributes the leading -1 and
                 * gives the canonical Mathematica form (e.g.
                 *   2 I Pi C[1] + Log[a]
                 * instead of -(-2 I Pi C[1] - Log[a])). */
                rhs = eval_and_free(mk_fn1("Expand", rhs));
                Expr* wrapped = eval_and_free(mk_fn2(
                    "ConditionalExpression", rhs, expr_copy(cond)));
                new_inner[j] = mk_fn2("Rule", lhs, wrapped);
            } else {
                new_inner[j] = expr_copy(rule);
            }
        }
        new_outer[i] = expr_new_function(mk_sym("List"), new_inner, m);
        free(new_inner);
    }
    Expr* out = expr_new_function(mk_sym("List"), new_outer, n);
    free(new_outer);
    expr_free(solutions);
    expr_free(cond);
    return out;
}

/* Concatenate two freshly-owned List[...]s; both freed. */
static Expr* concat_lists(Expr* a, Expr* b) {
    if (!a) return b;
    if (!b) return a;
    if (!head_is(a, SYM_List) || !head_is(b, SYM_List)) {
        expr_free(b); return a;
    }
    size_t na = a->data.function.arg_count;
    size_t nb = b->data.function.arg_count;
    size_t n = na + nb;
    Expr** args = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < na; i++) args[i] = expr_copy(a->data.function.args[i]);
    for (size_t i = 0; i < nb; i++) args[na + i] = expr_copy(b->data.function.args[i]);
    Expr* out = expr_new_function(mk_sym("List"), args, n);
    free(args);
    expr_free(a); expr_free(b);
    return out;
}

/* e has a transcendental subterm in var: a head other than Plus/Times/Power
 * applied to something containing var (Exp, Log, Sin, ...), or a Power whose
 * exponent contains var (E^(k + x)).  Algebraic radicands are the radical
 * solver's. */
static bool has_transcendental_in(const Expr* e, const Expr* var) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (n == SYM_Power && e->data.function.arg_count == 2) {
            if (contains_var(e->data.function.args[1], var)) return true;
            return has_transcendental_in(e->data.function.args[0], var);
        }
        if (n != SYM_Plus && n != SYM_Times && n != SYM_List && contains_var(e, var)) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_transcendental_in(e->data.function.args[i], var)) return true;
    return false;
}

/* ------------------------------------------------------------------ *
 *  Isolation pre-pass.                                                *
 *                                                                     *
 *  Given the residual `r = lhs - rhs` (Plus or atom), split the      *
 *  top-level Plus into a "with-var" portion `var_part` and a         *
 *  "free-of-var" portion `free_part`.  If `var_part` reduces to      *
 *      coeff * head[g(x)]
 *  (or just head[g(x)]), write *coeff_out, *head_out, *g_out and    *
 *  return true.  `new_rhs_out` is set to -free_part / coeff.         *
 *                                                                     *
 *  When `var_part` is a Power[g(x), n] with integer n >= 2 and the   *
 *  isolation reduces to Power[g(x), n] == new_rhs, returns true with *
 *  *head_out == SYM_Power and *pow_n_out = n.  Otherwise *pow_n_out  *
 *  = 0.                                                                *
 * ------------------------------------------------------------------ */

typedef struct {
    Expr* g;            /* freshly owned -- function arg / Power base */
    Expr* new_rhs;      /* freshly owned                              */
    const char* head;   /* interned                                   */
    int64_t pow_n;      /* nonzero only for Power[g, n] case          */
    bool named;         /* new_rhs is a named special-function inverse */
    Expr* real_cond;    /* named: condition for a real value (owned) or NULL */
} Isolation;

/* Can the principal power z^p (p = m/n rational, 0 < p < 1) take the value
 * w?  Its values have argument in (-p Pi, p Pi] (and 0), so a numeric w
 * outside that sector is never reached: Sqrt[z] == -5 has no solution.  True
 * when reachable or undecided (symbolic w, a boundary within rounding). */
static bool principal_power_reaches(const Expr* w, const Expr* p) {
    if (!head_is(p, SYM_Rational) || p->data.function.arg_count != 2) return true;
    const Expr* m = p->data.function.args[0];
    const Expr* n = p->data.function.args[1];
    if (m->type != EXPR_INTEGER || n->type != EXPR_INTEGER
        || m->data.integer <= 0 || m->data.integer >= n->data.integer) return true;
    Expr* nq = eval_and_free(mk_fn1("NumericQ", expr_copy((Expr*)w)));
    bool numeric = nq && nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
    expr_free(nq);
    if (!numeric) return true;
    Expr* a = eval_and_free(mk_fn1("N", mk_fn1("Arg", expr_copy((Expr*)w))));
    Expr* z = eval_and_free(mk_fn1("N", expr_copy((Expr*)w)));
    double arg = 0.0;
    bool have = a && a->type == EXPR_REAL;
    if (have) arg = a->data.real;
    bool zero = z && ((z->type == EXPR_REAL && z->data.real == 0.0)
                      || (z->type == EXPR_INTEGER && z->data.integer == 0));
    expr_free(a); expr_free(z);
    if (!have || zero) return true;
    double bound = 3.141592653589793 * (double)m->data.integer / (double)n->data.integer;
    const double eps = 1e-12;
    return arg > -bound + eps && arg <= bound + eps;
}

/* The range check shared by every principal-branch inverse whose range has
 * no closed-form test here.  An inverse F^-1 takes the value w iff
 * F^-1[F[w]] == w: Solve's candidate g == F[w] of F^-1[g] == w is a solution
 * exactly then.  `back` is F^-1[F[w]] (adopted), formed exactly so that a
 * value on a branch-cut image lands ON the cut (I Pi/2 E^(I Pi/2) == -Pi/2,
 * whose W_0 is I Pi/2) rather than on a rounded side of it.  False only when
 * w is numeric and back - w is provably nonzero (its magnitude at 30 digits
 * exceeds 10^-10: ProductLog[x] == -2, W_0[-2/E^2] = -0.406...); True when
 * reached or undecided (symbolic w, a branch point the 30-digit value cannot
 * resolve).  The numeric probe is internal: its diagnostics (N::meprec at a
 * branch point) are neither printed nor seen by Check[]. */
static bool inverse_reaches(Expr* back, const Expr* w) {
    Expr* nq = eval_and_free(mk_fn1("NumericQ", expr_copy((Expr*)w)));
    bool numeric = nq && nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
    expr_free(nq);
    if (!numeric) { expr_free(back); return true; }
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* d = eval_and_free(mk_fn2("Plus", back, mk_neg(expr_copy((Expr*)w))));
    bool reached = true;
    if (!(d->type == EXPR_INTEGER && d->data.integer == 0)) {
        Expr* far = eval_and_free(mk_fn2("Greater",
            mk_fn1("Abs", mk_fn2("N", d, mk_int(30))),
            mk_fn2("Power", mk_int(10), mk_int(-10))));
        d = NULL;
        reached = !(far->type == EXPR_SYMBOL && far->data.symbol.name == SYM_True);
        expr_free(far);
    }
    expr_free(d);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return reached;
}

/* Does branch k of ProductLog take the value w?  W_k(z) == w forces
 * z == w E^w, so: is W_k[w E^w] == w (inverse_reaches)?  A non-integer
 * branch index is undecided (True). */
static bool productlog_reaches(const Expr* k, const Expr* w) {
    if (k && k->type != EXPR_INTEGER) return true;
    Expr* z = eval_and_free(mk_fn2("Times", expr_copy((Expr*)w),
                                   mk_pow(mk_E(), expr_copy((Expr*)w))));
    Expr* wk = k ? mk_fn2("ProductLog", expr_copy((Expr*)k), z) : mk_fn1("ProductLog", z);
    return inverse_reaches(wk, w);
}

/* The real values of branch k of ProductLog (`pl` the ProductLog[...] call,
 * c the value): W_0 covers [-1, Infinity), W_-1 covers (-Infinity, -1], and
 * every other branch is never real.  A symbolic branch index: the W_0 range,
 * as before. */
static Expr* productlog_real_cond(const Expr* pl, const Expr* c) {
    const Expr* k = pl->data.function.arg_count == 2 ? pl->data.function.args[0] : NULL;
    if (k && k->type == EXPR_INTEGER && k->data.integer == -1)
        return mk_fn2("LessEqual", expr_copy((Expr*)c), mk_int(-1));
    if (k && k->type == EXPR_INTEGER && k->data.integer != 0)
        return mk_sym("False");
    return mk_fn2("GreaterEqual", expr_copy((Expr*)c), mk_int(-1));
}

/* Special functions with a named inverse in the variable argument.  `pos` is
 * the argument holding the variable, `arity` the argument count, `inv` the
 * inverse head and `inv_pos` where the right side c goes in it (the other
 * arguments keep their order).  ProductLog (w E^w) is built separately. */
static const struct {
    const char* head; size_t arity; size_t pos; const char* inv; size_t inv_pos;
} NAMED_INV[] = {
    { "Erf", 1, 0, "InverseErf", 0 },
    { "Erfc", 1, 0, "InverseErfc", 0 },
    { "InverseErf", 1, 0, "Erf", 0 },
    { "InverseErfc", 1, 0, "Erfc", 0 },
    { "GammaRegularized", 2, 1, "InverseGammaRegularized", 1 },
    { "InverseGammaRegularized", 2, 1, "GammaRegularized", 1 },
    { "BetaRegularized", 3, 0, "InverseBetaRegularized", 0 },
    { "InverseBetaRegularized", 3, 0, "BetaRegularized", 0 },
    { "JacobiAmplitude", 2, 0, "EllipticF", 0 },
    { "EllipticF", 2, 0, "JacobiAmplitude", 0 },
    { "JacobiSN", 2, 0, "InverseJacobiSN", 0 },
    { "JacobiCN", 2, 0, "InverseJacobiCN", 0 },
    { "JacobiDN", 2, 0, "InverseJacobiDN", 0 },
    { "InverseJacobiSN", 2, 0, "JacobiSN", 0 },
    { "InverseJacobiCN", 2, 0, "JacobiCN", 0 },
    { "InverseJacobiDN", 2, 0, "JacobiDN", 0 },
};

/* The value of the variable argument of `payload` (a head[...] whose only
 * variable-carrying argument is the inverted one) at payload == c, or NULL
 * when the head has no named inverse there.  A right side that is the same
 * function at another point (Erf[z] == Erf[3]) gives that point. */
static Expr* named_inverse_rhs(const Expr* payload, const Expr* var, const Expr* c) {
    if (payload->type != EXPR_FUNCTION || payload->data.function.head->type != EXPR_SYMBOL)
        return NULL;
    const char* h = payload->data.function.head->data.symbol.name;
    size_t n = payload->data.function.arg_count, nvar = 0, vpos = 0;
    for (size_t i = 0; i < n; i++)
        if (contains_var(payload->data.function.args[i], var)) { nvar++; vpos = i; }
    if (nvar != 1) return NULL;
    /* ProductLog[z] / ProductLog[k, z] == c  ->  z == c E^c. */
    if (h == SYM_ProductLog && vpos == n - 1 && (n == 1 || n == 2))
        return eval_and_free(mk_fn2("Times", expr_copy((Expr*)c),
                                    mk_pow(mk_E(), expr_copy((Expr*)c))));
    for (size_t t = 0; t < sizeof(NAMED_INV) / sizeof(NAMED_INV[0]); t++) {
        if (intern_symbol(NAMED_INV[t].head) != h || NAMED_INV[t].arity != n
            || NAMED_INV[t].pos != vpos) continue;
        /* c == head[..., w, ...] with the same other arguments: w. */
        if (head_is(c, h) && c->data.function.arg_count == n) {
            bool same = true;
            for (size_t i = 0; i < n && same; i++)
                if (i != vpos && !expr_eq(c->data.function.args[i], payload->data.function.args[i]))
                    same = false;
            if (same) return expr_copy(c->data.function.args[vpos]);
        }
        Expr** a = (Expr**)malloc(n * sizeof(Expr*));
        size_t k = 0;
        for (size_t i = 0; i < n; i++) {
            if (i == vpos) continue;
            if (k == NAMED_INV[t].inv_pos) k++;
            a[k++] = expr_copy(payload->data.function.args[i]);
        }
        a[NAMED_INV[t].inv_pos] = expr_copy((Expr*)c);
        Expr* r = eval_and_free(expr_new_function(mk_sym(NAMED_INV[t].inv), a, n));
        free(a);
        return r;
    }
    return NULL;
}

/* The real-range condition on c under which a named inverse at c is real
 * (InverseErf: -1 < c < 1), or NULL when none is known.  Over the Reals the
 * solution carries it (the reference's ConditionalExpression). */
static Expr* named_inverse_real_cond(const Expr* inv) {
    if (!inv || inv->type != EXPR_FUNCTION) return NULL;
    if (head_is(inv, intern_symbol("InverseErf")) && inv->data.function.arg_count == 1)
        return mk_fn5("Inequality", mk_int(-1), mk_sym("Less"),
                      expr_copy(inv->data.function.args[0]), mk_sym("Less"), mk_int(1));
    if (head_is(inv, intern_symbol("InverseErfc")) && inv->data.function.arg_count == 1)
        return mk_fn5("Inequality", mk_int(0), mk_sym("Less"),
                      expr_copy(inv->data.function.args[0]), mk_sym("Less"), mk_int(2));
    return NULL;
}

static bool isolate_residual(Expr* residual, Expr* var, Isolation* out);

/* True iff `e` is a Plus, and we should walk its args. */
static bool is_plus(const Expr* e) { return head_is(e, SYM_Plus); }
static bool is_times(const Expr* e) { return head_is(e, SYM_Times); }

/* Return c such that `term = c * payload` with `c` free of var, and
 * payload is a single sub-expression containing var, or return false. */
static bool split_coeff_payload(Expr* term, Expr* var,
                                Expr** coeff_out, Expr** payload_out) {
    if (!contains_var(term, var)) return false;

    if (!is_times(term)) {
        *coeff_out = mk_int(1);
        *payload_out = expr_copy(term);
        return true;
    }

    size_t n = term->data.function.arg_count;
    /* Count factors containing var. */
    size_t var_factor_count = 0;
    size_t var_factor_idx = 0;
    for (size_t i = 0; i < n; i++) {
        if (contains_var(term->data.function.args[i], var)) {
            var_factor_count++;
            var_factor_idx = i;
        }
    }
    if (var_factor_count != 1) return false;

    Expr** coeff_args = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    size_t cnt = 0;
    for (size_t i = 0; i < n; i++) {
        if (i == var_factor_idx) continue;
        coeff_args[cnt++] = expr_copy(term->data.function.args[i]);
    }
    Expr* coeff;
    if (cnt == 0) {
        coeff = mk_int(1);
    } else if (cnt == 1) {
        coeff = coeff_args[0];
    } else {
        coeff = expr_new_function(mk_sym("Times"), coeff_args, cnt);
        free(coeff_args);
        coeff_args = NULL;
        coeff = eval_and_free(coeff);
    }
    if (coeff_args) free(coeff_args);
    *coeff_out = coeff;
    *payload_out = expr_copy(term->data.function.args[var_factor_idx]);
    return true;
}

/* Split `residual` into its one var-carrying summand and the sum of the
 * var-free summands (0 when there are none).  False when var occurs in no
 * summand or in more than one.  Both outputs are fresh. */
static bool split_var_summand(Expr* residual, Expr* var,
                              Expr** var_part_out, Expr** free_part_out) {
    if (!is_plus(residual)) {
        if (!contains_var(residual, var)) return false;
        *var_part_out = expr_copy(residual);
        *free_part_out = mk_int(0);
        return true;
    }
    size_t n = residual->data.function.arg_count, nv = 0, vi = 0, nf = 0;
    for (size_t i = 0; i < n; i++)
        if (contains_var(residual->data.function.args[i], var)) { nv++; vi = i; }
    if (nv != 1) return false;
    Expr** free_acc = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++)
        if (i != vi) free_acc[nf++] = expr_copy(residual->data.function.args[i]);
    *var_part_out = expr_copy(residual->data.function.args[vi]);
    if (nf == 0) {
        *free_part_out = mk_int(0);
        free(free_acc);
    } else if (nf == 1) {
        *free_part_out = free_acc[0];
        free(free_acc);
    } else {
        *free_part_out = eval_and_free(expr_new_function(mk_sym("Plus"), free_acc, nf));
        free(free_acc);
    }
    return true;
}

static bool isolate_residual(Expr* residual, Expr* var, Isolation* out) {
    if (!residual || !var || !out) return false;
    out->g = NULL; out->new_rhs = NULL; out->head = NULL; out->pow_n = 0;
    out->named = false; out->real_cond = NULL;

    Expr* var_part = NULL;
    Expr* free_part = NULL;
    if (!split_var_summand(residual, var, &var_part, &free_part)) return false;

    /* var_part = coeff * payload (payload contains var). */
    Expr* coeff = NULL;
    Expr* payload = NULL;
    if (!split_coeff_payload(var_part, var, &coeff, &payload)) {
        expr_free(var_part); expr_free(free_part);
        return false;
    }
    expr_free(var_part);

    /* Build new_rhs = -free_part / coeff. */
    Expr* numerator = eval_and_free(mk_neg(free_part));
    Expr* new_rhs;
    if (coeff && coeff->type == EXPR_INTEGER && coeff->data.integer == 1) {
        expr_free(coeff);
        new_rhs = numerator;
    } else {
        new_rhs = eval_and_free(mk_fn2("Times", numerator,
                                       mk_pow(coeff, mk_int(-1))));
    }

    /* Classify payload. */
    if (payload->type != EXPR_FUNCTION
        || payload->data.function.head->type != EXPR_SYMBOL) {
        expr_free(payload); expr_free(new_rhs);
        return false;
    }
    const char* h = payload->data.function.head->data.symbol.name;

    if (h == SYM_Power && payload->data.function.arg_count == 2) {
        Expr* base = payload->data.function.args[0];
        Expr* exp_ = payload->data.function.args[1];
        if (contains_var(base, var) && !contains_var(exp_, var)) {
            int64_t n_int = 0;
            if (exp_->type == EXPR_INTEGER && exp_->data.integer >= 2) {
                n_int = exp_->data.integer;
            }
            if (n_int >= 2) {
                out->g = expr_copy(base);
                out->new_rhs = new_rhs;
                out->head = SYM_Power;
                out->pow_n = n_int;
                expr_free(payload);
                return true;
            }
            /* g(x)^p with a SYMBOLIC var-free exponent p (not a number):
             * g(x) == rhs^(1/p), principal branch, with Solve::ifun -- as the
             * reference answers Solve[x^p == y, x] with {{x -> y^(1/p)}}.
             * Marked pow_n = -1; numeric exponents keep their own paths
             * (integers peel_power_n, rationals the radical solver). */
            bool numeric_exp = exp_->type == EXPR_INTEGER || exp_->type == EXPR_BIGINT
                            || exp_->type == EXPR_REAL || head_is(exp_, SYM_Rational)
                            || head_is(exp_, SYM_Complex);
            /* A rational exponent over a TRANSCENDENTAL base (Sqrt[E^(k + x) - c]
             * == w, the curve of a characteristic system): the radical solver
             * needs an algebraic radicand and declines, so the same principal-
             * branch inversion applies, g == w^(1/p) (Sqrt: g == w^2). */
            bool rat_transc = head_is(exp_, SYM_Rational) && has_transcendental_in(base, var);
            if (rat_transc && !principal_power_reaches(new_rhs, exp_)) {
                /* g^(m/n) == w with w outside the range of the principal
                 * power (Sqrt[g] == -5): no solution.  Squaring would
                 * return the solutions of Sqrt[g] == 5 as well. */
                out->g = expr_copy(base);
                out->new_rhs = new_rhs;
                out->head = SYM_Power;
                out->pow_n = -2;
                expr_free(payload);
                return true;
            }
            if (!numeric_exp || rat_transc) {
                out->g = expr_copy(base);
                out->new_rhs = eval_and_free(mk_pow(new_rhs, mk_pow(expr_copy(exp_), mk_int(-1))));
                out->head = SYM_Power;
                out->pow_n = -1;
                expr_free(payload);
                return true;
            }
        }
        /* Power[b, g(x)] with var-free base b -- promote to the Exp
         * peel.  When b == E we report g(x) directly (canonical
         * Exp[g(x)] form); for any other constant base we reduce
         *   b^g(x) == new_rhs    <=>    Exp[g(x) * Log[b]] == new_rhs
         * by multiplying the inner argument by Log[b], so the existing
         * peel_exp + solvepoly machinery (which produces the periodic
         *   inner == 2 Pi I C[k] + Log[new_rhs]
         * family) yields the principal + branch solutions for free.
         * Mirrors Maxima's usolve `mexpt` constant-base branch,
         * generalised to the multi-branch complex log family. */
        if (!contains_var(base, var) && contains_var(exp_, var)) {
            Expr* new_g;
            if (base->type == EXPR_SYMBOL && base->data.symbol.name == SYM_E) {
                new_g = expr_copy(exp_);
            } else {
                new_g = eval_and_free(mk_fn2("Times",
                    expr_copy(exp_),
                    mk_fn1("Log", expr_copy(base))));
            }
            out->g = new_g;
            out->new_rhs = new_rhs;
            out->head = intern_symbol("Exp");
            out->pow_n = 0;
            expr_free(payload);
            return true;
        }
        expr_free(payload); expr_free(new_rhs);
        return false;
    }

    /* A special function with a named inverse (Erf -> InverseErf,
     * GammaRegularized[a, z] -> InverseGammaRegularized[a, c], ...): the
     * variable argument equals the inverse at the right side, principal
     * branch, with Solve::ifun -- the same shape as the symbolic-power
     * inversion (pow_n = -1). */
    {
        Expr* inv = named_inverse_rhs(payload, var, new_rhs);
        if (inv && h == SYM_ProductLog
            && !productlog_reaches(payload->data.function.arg_count == 2
                                       ? payload->data.function.args[0] : NULL,
                                   new_rhs)) {
            /* w outside the range of the branch (ProductLog[x] == -2):
             * no solution, exactly as for a principal power. */
            expr_free(inv);
            out->g = expr_copy(payload->data.function.args[payload->data.function.arg_count - 1]);
            out->new_rhs = new_rhs;
            out->head = SYM_Power;
            out->pow_n = -2;
            expr_free(payload);
            return true;
        }
        if (inv) {
            size_t vpos = 0;
            for (size_t i = 0; i < payload->data.function.arg_count; i++)
                if (contains_var(payload->data.function.args[i], var)) vpos = i;
            out->g = expr_copy(payload->data.function.args[vpos]);
            out->new_rhs = inv;
            out->head = SYM_Power;
            out->pow_n = -1;
            out->named = true;
            out->real_cond = (h == SYM_ProductLog)
                ? productlog_real_cond(payload, new_rhs)
                : named_inverse_real_cond(inv);
            expr_free(new_rhs);
            expr_free(payload);
            return true;
        }
    }

    /* Generic single-arg invertible head[g(x)]. */
    if (payload->data.function.arg_count == 1) {
        Expr* g = payload->data.function.args[0];
        if (!contains_var(g, var)) {
            expr_free(payload); expr_free(new_rhs);
            return false;
        }
        out->g = expr_copy(g);
        out->new_rhs = new_rhs;
        out->head = h;     /* interned */
        out->pow_n = 0;
        expr_free(payload);
        return true;
    }

    expr_free(payload); expr_free(new_rhs);
    return false;
}

/* ------------------------------------------------------------------ *
 *  Solveinv_looks_invertible: cheap fast-fail probe.                  *
 * ------------------------------------------------------------------ */

static bool head_is_in_table(const char* interned) {
    if (!interned) return false;
    for (size_t i = 0; i < INV_TABLE_N; i++) {
        if (INV_TABLE[i].head == interned) return true;
    }
    return false;
}

bool solveinv_looks_invertible(const Expr* expr, const Expr* var) {
    if (!expr || !var) return false;
    if (expr->type == EXPR_FUNCTION) {
        if (expr->data.function.head->type == EXPR_SYMBOL) {
            const char* h = expr->data.function.head->data.symbol.name;
            if (head_is_in_table(h)
                && expr->data.function.arg_count == 1
                && contains_var(expr->data.function.args[0], var)) {
                return true;
            }
            if (contains_var(expr, var)) {
                if (h == SYM_ProductLog) return true;
                for (size_t t = 0; t < sizeof(NAMED_INV) / sizeof(NAMED_INV[0]); t++)
                    if (intern_symbol(NAMED_INV[t].head) == h) return true;
            }
            if (h == SYM_Power
                && expr->data.function.arg_count == 2) {
                const Expr* base = expr->data.function.args[0];
                const Expr* exp_ = expr->data.function.args[1];
                /* x^n with var-free n -- handled by peel_power_n. */
                if (contains_var(base, var) && !contains_var(exp_, var)) {
                    return true;
                }
                /* b^g(x) with var-free base b -- promoted to the Exp
                 * peel by try_isolate_payload. */
                if (!contains_var(base, var) && contains_var(exp_, var)) {
                    return true;
                }
            }
        }
        for (size_t i = 0; i < expr->data.function.arg_count; i++) {
            if (solveinv_looks_invertible(
                    expr->data.function.args[i], var)) return true;
        }
    }
    return false;
}

/* ------------------------------------------------------------------ *
 *  InverseFunction[] fallback.                                        *
 * ------------------------------------------------------------------ */

static Expr* make_inverse_function_solution(const char* head_name,
                                            Expr* rhs,
                                            Expr* var,
                                            SolveInvCtx* ctx) {
    emit_ifun(ctx);
    Expr* invfn = mk_fn1("InverseFunction", mk_sym(head_name));
    Expr* applied = expr_new_function(invfn,
        (Expr*[]){ expr_copy(rhs) }, 1);
    Expr* rule = mk_fn2("Rule", expr_copy(var), eval_and_free(applied));
    Expr* row  = expr_new_function(mk_sym("List"),
        (Expr*[]){ rule }, 1);
    Expr* out  = expr_new_function(mk_sym("List"),
        (Expr*[]){ row }, 1);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Recursive driver -- internal, takes the context.                   *
 * ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ *
 *  Lambert W.                                                         *
 *                                                                     *
 *  A residual with ONE var-containing term of the shape               *
 *      k (a x + b) prod_i B_i^{M_i(x)}  +  c,   B_i free of x,        *
 *  with sum_i M_i Log[B_i] = p x + q linear in x, is the Lambert      *
 *  equation: putting w = p x + p b/a,                                 *
 *      w e^w = Z,   Z = -c p e^{p b/a - q} / (k a),                   *
 *  so x = W_n(Z)/p - b/a.  This covers x e^x = 1 (the omega           *
 *  constant), x 2^x = 3, (2x+1) e^{3x-1} = y, x = e^{-x}.  Branches:  *
 *    Complexes      every W_n, as ConditionalExpression[.., n in Z];  *
 *    Reals, Z real  W_0 for Z >= 0, W_0 and W_{-1} on [-1/e, 0),      *
 *                   none below -1/e (the equation has no real root);  *
 *    otherwise      the principal W_0 with Solve::ifun.               *
 * ------------------------------------------------------------------ */
/* The terms of e as a borrowed array: Plus arguments, or e itself. */
static Expr* const* lw_terms(const Expr* e, const char* head, size_t* n,
                             const Expr** slot) {
    if (head_is(e, head)) { *n = e->data.function.arg_count; return e->data.function.args; }
    *n = 1;
    *slot = e;
    return (Expr* const*)slot;
}

/* Split an Expand-ed e as a x + b with a, b free of var.  Each term must be
 * free of var, var itself, or var times var-free factors.  On success a, b
 * are new (evaluated) and true is returned; a may be 0 (e free of var). */
static bool lw_linear(const Expr* e, const Expr* var, Expr** a, Expr** b) {
    size_t nt;
    const Expr* st = NULL;
    Expr* const* t = lw_terms(e, SYM_Plus, &nt, &st);
    Expr** av = malloc(sizeof(Expr*) * nt);
    Expr** bv = malloc(sizeof(Expr*) * nt);
    size_t na = 0, nb = 0;
    bool ok = true;
    for (size_t i = 0; i < nt && ok; i++) {
        const Expr* ti = t[i];
        if (!contains_var(ti, var)) { bv[nb++] = expr_copy((Expr*)ti); continue; }
        if (expr_eq(ti, var)) { av[na++] = mk_int(1); continue; }
        size_t nf;
        const Expr* sf = NULL;
        Expr* const* f = lw_terms(ti, SYM_Times, &nf, &sf);
        if (nf < 2) { ok = false; break; }
        Expr** rest = malloc(sizeof(Expr*) * nf);
        size_t nr = 0, nvar = 0;
        for (size_t j = 0; j < nf; j++) {
            if (expr_eq(f[j], var)) nvar++;
            else if (contains_var(f[j], var)) { ok = false; break; }
            else rest[nr++] = expr_copy(f[j]);
        }
        if (ok && nvar == 1) av[na++] = expr_new_function(mk_sym(SYM_Times), rest, nr);
        else {
            for (size_t j = 0; j < nr; j++) expr_free(rest[j]);
            ok = false;
        }
        free(rest);
    }
    if (!ok) {
        for (size_t i = 0; i < na; i++) expr_free(av[i]);
        for (size_t i = 0; i < nb; i++) expr_free(bv[i]);
    } else {
        *a = eval_and_free(expr_new_function(mk_sym(SYM_Plus), av, na));
        *b = eval_and_free(expr_new_function(mk_sym(SYM_Plus), bv, nb));
    }
    free(av); free(bv);
    return ok;
}

/* e is B^M with B free of var and M containing it. */
static bool lw_is_exp(const Expr* e, const Expr* var) {
    return head_is(e, SYM_Power) && e->data.function.arg_count == 2
        && !contains_var(e->data.function.args[0], var)
        && contains_var(e->data.function.args[1], var);
}

/* Linear coefficients of Expand[e] (e owned); false unless the x
 * coefficient is non-zero. */
static bool lw_linear_nz(Expr* e, const Expr* var, Expr** a, Expr** b) {
    Expr* x = eval_and_free(mk_fn1(SYM_Expand, e));
    bool ok = x && lw_linear(x, var, a, b);
    if (x) expr_free(x);
    if (ok && (*a)->type == EXPR_INTEGER && (*a)->data.integer == 0) {
        expr_free(*a); expr_free(*b);
        ok = false;
    }
    return ok;
}

/* Product form  k (a x + b) prod B_i^{M_i} + c  ->  {Z, p, b/a}. */
static Expr* lambert_product_form(const Expr* residual, Expr* var) {
    size_t nt;
    const Expr* st = NULL;
    Expr* const* t = lw_terms(residual, SYM_Plus, &nt, &st);
    const Expr* vt = NULL;
    Expr** fv = malloc(sizeof(Expr*) * nt);
    size_t nf = 0, nvt = 0;
    for (size_t i = 0; i < nt; i++) {
        if (contains_var(t[i], var)) { vt = t[i]; nvt++; }
        else fv[nf++] = expr_copy(t[i]);
    }
    Expr* c = eval_and_free(expr_new_function(mk_sym(SYM_Plus), fv, nf));
    free(fv);
    if (nvt != 1 || (c->type == EXPR_INTEGER && c->data.integer == 0)) {
        expr_free(c);
        return NULL;
    }
    size_t nfac;
    const Expr* sf = NULL;
    Expr* const* f = lw_terms(vt, SYM_Times, &nfac, &sf);
    Expr** mterms = malloc(sizeof(Expr*) * nfac);
    Expr** kf = malloc(sizeof(Expr*) * nfac);
    size_t nm = 0, nk = 0, nlin = 0;
    const Expr* lin = NULL;
    for (size_t j = 0; j < nfac; j++) {
        if (lw_is_exp(f[j], var))
            mterms[nm++] = mk_fn2(SYM_Times, expr_copy(f[j]->data.function.args[1]),
                                  mk_fn1(SYM_Log, expr_copy(f[j]->data.function.args[0])));
        else if (contains_var(f[j], var)) { lin = f[j]; nlin++; }
        else kf[nk++] = expr_copy(f[j]);
    }
    Expr* k = expr_new_function(mk_sym(SYM_Times), kf, nk);
    Expr* M = expr_new_function(mk_sym(SYM_Plus), mterms, nm);
    free(kf); free(mterms);
    Expr *p = NULL, *q = NULL, *a = NULL, *b = NULL, *out = NULL;
    if (nm > 0 && nlin == 1
        && lw_linear_nz(expr_copy(M), var, &p, &q)) {
        if (lw_linear_nz(expr_copy((Expr*)lin), var, &a, &b)) {
            Expr* ba = eval_and_free(mk_fn2(SYM_Times, expr_copy(b), mk_pow(expr_copy(a), mk_int(-1))));
            /* Z = -c p e^{p b/a - q} / (k a) */
            Expr* Z = mk_fn5(SYM_Times, mk_neg(c), expr_copy(p),
                mk_pow(mk_sym(SYM_E), mk_fn2(SYM_Plus, mk_fn2(SYM_Times, expr_copy(p), expr_copy(ba)),
                                             mk_neg(q))),
                mk_pow(expr_copy(k), mk_int(-1)), mk_pow(a, mk_int(-1)));
            c = NULL; q = NULL; a = NULL;
            Z = eval_and_free(mk_fn1(SYM_Simplify, Z));
            out = mk_fn3(SYM_List, Z, p, ba);
            p = NULL;
            expr_free(b);
        } else {
            expr_free(q);
        }
    }
    if (p) expr_free(p);
    if (c) expr_free(c);
    expr_free(k); expr_free(M);
    return out;
}

/* Sum form  L(x) + c + k prod B^M  (x == E^-x, x + 2^x == 0): divided by
 * the exponential it is the product form (L + c) prod B^{-M} + k. */
static Expr* lambert_sum_to_product(const Expr* residual, Expr* var) {
    size_t nt;
    const Expr* st = NULL;
    Expr* const* t = lw_terms(residual, SYM_Plus, &nt, &st);
    Expr** lv = malloc(sizeof(Expr*) * nt);
    size_t nl = 0, noth = 0;
    const Expr* oth = NULL;
    for (size_t i = 0; i < nt; i++) {
        Expr *a = NULL, *b = NULL;
        if (!contains_var(t[i], var)) { lv[nl++] = expr_copy(t[i]); continue; }
        Expr* x = eval_and_free(mk_fn1(SYM_Expand, expr_copy(t[i])));
        bool lin = x && lw_linear(x, var, &a, &b);
        if (x) expr_free(x);
        if (lin) { expr_free(a); expr_free(b); lv[nl++] = expr_copy(t[i]); }
        else { oth = t[i]; noth++; }
    }
    Expr* L = eval_and_free(expr_new_function(mk_sym(SYM_Plus), lv, nl));
    free(lv);
    bool lin_has_var = contains_var(L, var);
    if (noth != 1 || !lin_has_var) { expr_free(L); return NULL; }
    size_t nf;
    const Expr* sf = NULL;
    Expr* const* f = lw_terms(oth, SYM_Times, &nf, &sf);
    Expr** inv = malloc(sizeof(Expr*) * nf);
    Expr** kf = malloc(sizeof(Expr*) * nf);
    size_t ni = 0, nk = 0;
    bool ok = true;
    for (size_t j = 0; j < nf; j++) {
        if (lw_is_exp(f[j], var))
            inv[ni++] = mk_pow(expr_copy(f[j]->data.function.args[0]),
                               mk_neg(expr_copy(f[j]->data.function.args[1])));
        else if (contains_var(f[j], var)) ok = false;
        else kf[nk++] = expr_copy(f[j]);
    }
    Expr* out = NULL;
    if (ok && ni > 0) {
        Expr* prod = expr_new_function(mk_sym(SYM_Times), inv, ni);
        out = eval_and_free(mk_fn2(SYM_Plus, mk_fn2(SYM_Times, L, prod),
                                   expr_new_function(mk_sym(SYM_Times), kf, nk)));
        L = NULL;
    } else {
        for (size_t j = 0; j < ni; j++) expr_free(inv[j]);
        for (size_t j = 0; j < nk; j++) expr_free(kf[j]);
    }
    free(inv); free(kf);
    if (L) expr_free(L);
    return out;
}

static Expr* lambert_data(Expr* residual, Expr* var) {
    Expr* r = lambert_product_form(residual, var);
    if (r) return r;
    Expr* r2 = lambert_sum_to_product(residual, var);
    if (!r2) return NULL;
    r = lambert_product_form(r2, var);
    expr_free(r2);
    return r;
}

/* x -> W_n(Z)/p - b/a, as {{var -> value}}. */
static Expr* lambert_solution(Expr* var, Expr* n, const Expr* data) {
    Expr* w = n ? mk_fn2("ProductLog", n, expr_copy(data->data.function.args[0]))
                : mk_fn1("ProductLog", expr_copy(data->data.function.args[0]));
    Expr* val = eval_and_free(mk_fn2("Plus",
        mk_fn2("Times", w, mk_pow(expr_copy(data->data.function.args[1]), mk_int(-1))),
        mk_neg(expr_copy(data->data.function.args[2]))));
    Expr* rule = mk_fn2("Rule", expr_copy(var), val);
    return mk_fn1("List", mk_fn1("List", rule));
}

static Expr* peel_lambert(Expr* residual, Expr* var, SolveInvCtx* ctx) {
    Expr* data = lambert_data(residual, var);
    if (!data) return NULL;
    const char* dn = (ctx->dom && ctx->dom->type == EXPR_SYMBOL) ? ctx->dom->data.symbol.name : NULL;
    Expr* out = NULL;
    if (dn == SYM_Complexes) {
        Expr* Ck = mint_param(ctx);
        out = wrap_solutions_with_cond(lambert_solution(var, expr_copy(Ck), data),
            eval_and_free(mk_fn2("Element", expr_copy(Ck), mk_sym("Integers"))));
        expr_free(Ck);
    } else {
        Expr* z = data->data.function.args[0];
        Expr* nz = eval_and_free(mk_fn1("N", expr_copy(z)));
        bool real_num = nz->type == EXPR_INTEGER || nz->type == EXPR_REAL
                     || nz->type == EXPR_BIGINT || head_is(nz, SYM_Rational);
        double zv = real_num ? (nz->type == EXPR_REAL ? nz->data.real
                                : nz->type == EXPR_INTEGER ? (double)nz->data.integer : 0.0) : 0.0;
        if (real_num && head_is(nz, SYM_Rational)) real_num = false;
        expr_free(nz);
        if (dn == SYM_Reals && real_num) {
            /* -1/e = -0.36787944...; the boundary itself is the double root W = -1. */
            if (zv < -0.36787944117144233) out = expr_new_function(mk_sym("List"), NULL, 0);
            else if (zv < 0)
                out = concat_lists(lambert_solution(var, NULL, data),
                                   lambert_solution(var, mk_int(-1), data));
            else out = lambert_solution(var, NULL, data);
        } else {
            out = lambert_solution(var, NULL, data);
            emit_ifun(ctx);
        }
    }
    expr_free(data);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Exact exponential equations (solve_explog.c).                      *
 *                                                                     *
 *  c1 prod b_i^g_i(x) == c2 prod b_j^g_j(x)  (or == K) with numeric   *
 *  bases is linear in the logarithms of the bases.  solve_explog      *
 *  writes it EXACTLY over a coprime multiplicative basis, so          *
 *  8^x == 2^201 reads x - 67 == 2 Pi I C/Log[8] (never               *
 *  Log[2^201]/Log[8]).  The glue below makes it domain-aware:          *
 *    - Complexes: the periodic family, wrapped in Element[C, Integers]; *
 *    - Reals (positive real bases, real exponents): the logarithm is a  *
 *      bijection, so only lhs == 0 -- no C[k], no Solve::ifun -- and a   *
 *      constant side <= 0 has no solution;                             *
 *    - Integers / Rationals: the rational solutions are the rational    *
 *      roots of an exact decision polynomial (independence of the      *
 *      basis logarithms), else a certified numeric integer test, else   *
 *      DECLINE -- never an unproven {}.                                 *
 * ------------------------------------------------------------------ */

static const char* ctx_dom_name(const SolveInvCtx* ctx) {
    return (ctx->dom && ctx->dom->type == EXPR_SYMBOL) ? ctx->dom->data.symbol.name : NULL;
}

static Expr* empty_list(void) { return expr_new_function(mk_sym("List"), NULL, 0); }

/* 1: v is an integer; 0: v is provably not an integer (exact non-integer
 * rational, or a number certified at 40 digits to be non-real or at distance
 * > 10^-20 from every integer); -1: undecided. */
static int value_integer_status(const Expr* v) {
    if (v->type == EXPR_INTEGER || v->type == EXPR_BIGINT) return 1;
    if (head_is(v, SYM_Rational)) return 0;
    Expr* nq = eval_and_free(mk_fn1("NumericQ", expr_copy((Expr*)v)));
    bool numeric = nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
    expr_free(nq);
    if (!numeric) return -1;
    Expr* nv = eval_and_free(mk_fn2("N", expr_copy((Expr*)v), mk_int(40)));
    Expr* eps = mk_pow(mk_int(10), mk_int(-20));
    Expr* im = eval_and_free(mk_fn2("Greater",
        mk_fn1("Abs", mk_fn1("Im", expr_copy(nv))), expr_copy(eps)));
    Expr* re = eval_and_free(mk_fn1("Re", expr_copy(nv)));
    Expr* fr = eval_and_free(mk_fn2("Greater",
        mk_fn1("Abs", mk_fn2("Plus", expr_copy(re), mk_neg(mk_fn1("Round", expr_copy(re))))),
        eps));
    int st = -1;
    if ((im->type == EXPR_SYMBOL && im->data.symbol.name == SYM_True)
        || (fr->type == EXPR_SYMBOL && fr->data.symbol.name == SYM_True)) st = 0;
    expr_free(nv); expr_free(im); expr_free(re); expr_free(fr);
    return st;
}

/* Keep the rows of `sols` (consumed) whose values are integers; NULL when
 * some value is undecided. */
static Expr* filter_integer_rows(Expr* sols) {
    if (!head_is(sols, SYM_List)) { expr_free(sols); return NULL; }
    size_t n = sols->data.function.arg_count;
    Expr** kept = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    size_t nk = 0;
    bool undecided = false;
    for (size_t i = 0; i < n && !undecided; i++) {
        Expr* row = sols->data.function.args[i];
        int st = 1;
        for (size_t j = 0; head_is(row, SYM_List) && j < row->data.function.arg_count; j++) {
            Expr* r = row->data.function.args[j];
            if (!head_is(r, SYM_Rule) || r->data.function.arg_count != 2) { st = -1; break; }
            int s = value_integer_status(r->data.function.args[1]);
            if (s < st) st = s;
        }
        if (st < 0) undecided = true;
        else if (st == 1) kept[nk++] = expr_copy(row);
    }
    expr_free(sols);
    if (undecided) {
        for (size_t i = 0; i < nk; i++) expr_free(kept[i]);
        free(kept);
        return NULL;
    }
    Expr* out = expr_new_function(mk_sym("List"), kept, nk);
    free(kept);
    return out;
}

/* Solve lhs == 0 (owned equation built here) with ctx->dom temporarily `dom`. */
static Expr* explog_solve_zero(const Expr* lhs, Expr* var, SolveInvCtx* ctx,
                               Expr* dom /* borrowed, may be NULL */) {
    Expr* eq = eval_and_free(mk_fn2("Equal", expr_copy((Expr*)lhs), mk_int(0)));
    Expr* saved = ctx->dom;
    ctx->dom = dom;
    ctx->depth++;
    Expr* sols = solve_inner_equation(eq, var, ctx);
    ctx->depth--;
    ctx->dom = saved;
    expr_free(eq);
    return sols;
}

static bool is_true_sym(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True;
}

/* |N[e, 40]| > 10^-20, certified (True) for a nonzero number. */
static bool certified_nonzero(const Expr* e) {
    Expr* t = eval_and_free(mk_fn2("Greater",
        mk_fn1("Abs", mk_fn2("N", expr_copy((Expr*)e), mk_int(40))),
        mk_pow(mk_int(10), mk_int(-20))));
    bool nz = is_true_sym(t);
    expr_free(t);
    return nz;
}

static bool pzq(Expr* e /* consumed */) {
    Expr* t = eval_and_free(mk_fn1("PossibleZeroQ", e));
    bool z = is_true_sym(t);
    expr_free(t);
    return z;
}

/* The real members of the families  var -> a + b C  (C in Integers) of
 * `sols` (borrowed).  For integer C the value is real iff
 *     Im[a] + Im[b] C == 0:
 *   - Im[b] != 0: one candidate C = -Im[a]/Im[b]; kept (as a plain value)
 *     when it is an integer, verified exactly by PossibleZeroQ[Im[value]]
 *     -- (-2)^x == 4 has its real root x = 2 at C = 1, not at C = 0;
 *   - Im[b] == 0: the whole family when Im[a] == 0, else nothing.
 * Returns 1 with *out set, 0 when some value is not affine in C (the caller
 * keeps the family), -1 when a reality question is undecided (decline). */
static int explog_real_members(const Expr* sols, const Expr* Ck, Expr** out) {
    *out = NULL;
    if (!head_is(sols, SYM_List)) return 0;
    size_t n = sols->data.function.arg_count;
    Expr** rows = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    size_t nr = 0;
    int rc = 1;
    for (size_t i = 0; i < n && rc == 1; i++) {
        const Expr* row = sols->data.function.args[i];
        if (!head_is(row, SYM_List) || row->data.function.arg_count != 1
            || !head_is(row->data.function.args[0], SYM_Rule)) { rc = 0; break; }
        const Expr* rule = row->data.function.args[0];
        Expr* ve = eval_and_free(mk_fn1("Expand", expr_copy(rule->data.function.args[1])));
        Expr* a = eval_and_free(mk_fn2("ReplaceAll", expr_copy(ve),
                                       mk_fn2("Rule", expr_copy((Expr*)Ck), mk_int(0))));
        Expr* b = eval_and_free(mk_fn2("Coefficient", expr_copy(ve), expr_copy((Expr*)Ck)));
        Expr* chk = eval_and_free(mk_fn1("Expand", mk_fn2("Plus", expr_copy(ve),
            mk_neg(mk_fn2("Plus", expr_copy(a), mk_fn2("Times", expr_copy(b), expr_copy((Expr*)Ck)))))));
        bool affine = chk->type == EXPR_INTEGER && chk->data.integer == 0
                   && !contains_var(b, Ck->data.function.head) && !contains_var(a, Ck->data.function.head);
        expr_free(chk);
        Expr* ima = eval_and_free(mk_fn1("Im", expr_copy(a)));
        Expr* imb = eval_and_free(mk_fn1("Im", expr_copy(b)));
        if (!affine) rc = 0;
        else if (certified_nonzero(imb)) {
            Expr* c = eval_and_free(mk_fn2("N", mk_neg(mk_fn2("Times", expr_copy(ima),
                                     mk_pow(expr_copy(imb), mk_int(-1)))), mk_int(40)));
            Expr* k = eval_and_free(mk_fn1("Round", expr_copy(c)));
            if (k->type != EXPR_INTEGER && k->type != EXPR_BIGINT) rc = -1;
            else {
                Expr* dist = eval_and_free(mk_fn2("Plus", expr_copy(c), mk_neg(expr_copy(k))));
                bool off = certified_nonzero(dist);
                expr_free(dist);
                if (off) { expr_free(c); expr_free(k); goto next_row; } /* no integer C */

                Expr* v = eval_and_free(mk_fn1("Simplify", mk_fn2("Plus", expr_copy(a),
                                                 mk_fn2("Times", expr_copy(b), expr_copy(k)))));
                if (pzq(mk_fn1("Im", expr_copy(v))))
                    rows[nr++] = mk_fn1("List", mk_fn2("Rule",
                                     expr_copy(rule->data.function.args[0]), v));
                else { expr_free(v); rc = -1; }
            }
            expr_free(c); expr_free(k);
        next_row: ;
        } else if (pzq(expr_copy(imb))) {
            if (certified_nonzero(ima)) { /* never real */ }
            else if (pzq(expr_copy(ima)))                                  /* whole family */
                rows[nr++] = mk_fn1("List", mk_fn2("Rule", expr_copy(rule->data.function.args[0]),
                    eval_and_free(mk_fn2("ConditionalExpression", expr_copy(ve),
                        mk_fn2("Element", expr_copy((Expr*)Ck), mk_sym("Integers"))))));
            else rc = -1;
        } else rc = -1;
        expr_free(ima); expr_free(imb);
        expr_free(ve); expr_free(a); expr_free(b);
    }
    if (rc != 1) {
        for (size_t i = 0; i < nr; i++) expr_free(rows[i]);
        free(rows);
        return rc;
    }
    *out = expr_new_function(mk_sym("List"), rows, nr);
    free(rows);
    return 1;
}

static Expr* explog_solve_linear(const ExplogLinear* L, Expr* var,
                                 SolveInvCtx* ctx, bool* handled) {
    const char* dn = ctx_dom_name(ctx);
    bool intlike = dn == SYM_Integers || dn == SYM_Rationals;
    bool realish = intlike || dn == SYM_Reals;

    if (L->kind == EXPLOG_NO_SOLUTION) { *handled = true; return empty_list(); }

    if (realish && L->real_ok) {
        *handled = true;
        if (L->rhs_real == EXPLOG_RHS_NONE) return empty_list();
        if (!intlike) {
            Expr* sols = explog_solve_zero(L->lhs, var, ctx, ctx->dom);
            if (sols && L->rhs_real == EXPLOG_RHS_COND)
                sols = wrap_solutions_with_cond(sols, expr_copy(L->real_cond));
            return sols;
        }
        if (L->rational_poly && L->rhs_real == EXPLOG_RHS_POSITIVE) {
            /* Exact: the rational solutions are the rational roots of a
             * rational polynomial, which solvepoly returns exactly. */
            if (!contains_var(L->rational_poly, var)) {
                bool zero = L->rational_poly->type == EXPR_INTEGER
                         && L->rational_poly->data.integer == 0;
                return zero ? NULL : empty_list();
            }
            SolvePolyOpts po = { false, false };
            Expr* eq = mk_fn2("Equal", expr_copy(L->rational_poly), mk_int(0));
            Expr* sols = solvepoly_solve_polynomial_equality(eq, var, ctx->dom, &po);
            expr_free(eq);
            return sols;
        }
        if (dn != SYM_Integers) return NULL;     /* irrationality undecidable */
        Expr* reals = mk_sym("Reals");
        Expr* sols = explog_solve_zero(L->lhs, var, ctx, reals);
        expr_free(reals);
        return sols ? filter_integer_rows(sols) : NULL;
    }
    if (intlike) { *handled = true; return NULL; }

    /* Complexes (or Reals with a base / exponent that may be non-real: the
     * family is collapsed to its real members by Solve's Reals funnel). */
    Expr* Ck = mint_param(ctx);
    Expr* inner = eval_and_free(mk_fn2("Equal", expr_copy(L->lhs),
                                       mk_fn2("Times", expr_copy(L->period), expr_copy(Ck))));
    Expr* saved = ctx->dom;
    if (dn == SYM_Reals) ctx->dom = NULL;
    ctx->depth++;
    Expr* sols = solve_inner_equation(inner, var, ctx);
    ctx->depth--;
    ctx->dom = saved;
    expr_free(inner);
    if (!sols) { ctx->param_counter--; expr_free(Ck); return NULL; }
    if (dn == SYM_Reals) {
        /* A base or exponent that may be non-real: select the real members
         * of each family exactly instead of returning a complex family. */
        Expr* real_rows = NULL;
        int rr = explog_real_members(sols, Ck, &real_rows);
        if (rr != 0) {
            expr_free(sols);
            *handled = true;
            if (rr < 0) { expr_free(Ck); return NULL; }
            /* Rows that kept a whole family still carry C[k]; otherwise the
             * parameter was never used and its index is given back. */
            if (!contains_var(real_rows, Ck->data.function.head))
                ctx->param_counter--;
            expr_free(Ck);
            return real_rows;
        }
    }
    sols = wrap_solutions_with_cond(sols,
        eval_and_free(mk_fn2("Element", expr_copy(Ck), mk_sym("Integers"))));
    expr_free(Ck);
    *handled = true;
    return sols;
}

/* Sum of exponentials over one generator: solve the polynomial in u, then
 * u == B^(d x) for each root through the (domain-aware) driver.  Every row
 * reuses the same family parameter, as the reference output does. */
static Expr* explog_solve_kernel(const ExplogKernel* K, Expr* var,
                                 SolveInvCtx* ctx, bool* handled) {
    const char* dn = ctx_dom_name(ctx);
    bool intlike = dn == SYM_Integers || dn == SYM_Rationals;
    SolvePolyOpts po = { false, false };
    Expr* eq = mk_fn2("Equal", expr_copy(K->poly), mk_int(0));
    Expr* us = solvepoly_solve_polynomial_equality(eq, K->u, NULL, &po);
    expr_free(eq);
    if (!us || !head_is(us, SYM_List)) {
        if (us) expr_free(us);
        *handled = intlike;
        return NULL;
    }
    int base_counter = ctx->param_counter, max_counter = base_counter;
    Expr* agg = empty_list();
    bool fail = false;
    for (size_t i = 0; i < us->data.function.arg_count && !fail; i++) {
        Expr* row = us->data.function.args[i];
        if (!head_is(row, SYM_List) || row->data.function.arg_count != 1
            || !head_is(row->data.function.args[0], SYM_Rule)) { fail = true; break; }
        Expr* r = row->data.function.args[0]->data.function.args[1];
        if (r->type == EXPR_INTEGER && r->data.integer == 0) continue;  /* u != 0 */
        Expr* eq2 = eval_and_free(mk_fn2("Equal", expr_copy(K->kernel), expr_copy(r)));
        ctx->param_counter = base_counter;
        ctx->depth++;
        Expr* s = solveinv_drive(eq2, var, ctx);
        ctx->depth--;
        if (ctx->param_counter > max_counter) max_counter = ctx->param_counter;
        expr_free(eq2);
        if (!s) { fail = true; break; }
        agg = concat_lists(agg, s);
    }
    ctx->param_counter = max_counter;
    expr_free(us);
    if (fail) { expr_free(agg); *handled = intlike; return NULL; }
    *handled = true;
    return agg;
}

/* Entry: *handled is set when the residual was recognised and the answer
 * (possibly NULL = decline the whole Solve) is final. */
static Expr* peel_explog(Expr* residual, Expr* var, SolveInvCtx* ctx, bool* handled) {
    *handled = false;
    ExplogLinear L;
    if (explog_linearize(residual, var, &L)) {
        Expr* r = explog_solve_linear(&L, var, ctx, handled);
        explog_linear_free(&L);
        return r;
    }
    ExplogKernel K;
    if (explog_kernel(residual, var, &K)) {
        Expr* r = explog_solve_kernel(&K, var, ctx, handled);
        explog_kernel_free(&K);
        return r;
    }
    return NULL;
}

static Expr* solveinv_drive_core(Expr* equation, Expr* var,
                                 SolveInvCtx* ctx, Expr** fused_orig) {
    if (!equation || !var || !ctx) return NULL;
    if (!ctx->opts || !ctx->opts->enabled) return NULL;
    if (ctx->depth >= SOLVEINV_MAX_DEPTH) return NULL;
    if (!head_is(equation, SYM_Equal)
        || equation->data.function.arg_count != 2) return NULL;

    /* residual = lhs - rhs. */
    Expr* lhs = equation->data.function.args[0];
    Expr* rhs = equation->data.function.args[1];
    Expr* residual = eval_and_free(mk_fn2("Plus",
        expr_copy(lhs), mk_neg(expr_copy(rhs))));
    /* Constant factors distributed over every sum at any depth (the
     * canonical form's affine flattening, solve_canon.h): (1 + Erf[s])/2 -
     * 1/4 is Erf[s]/2 + 1/4, so the peels below see the expanded spelling
     * also when an inner equation re-enters the driver. */
    {
        Expr* flat = solve_canon_flatten(residual, &var, 1);
        expr_free(residual);
        residual = flat;
    }

    /* Combine any multi-term log block over `var` into a single Log[R(var)].
     * A residual like Log[2t] - Log[t+x] - C[1] has two var-containing terms,
     * which isolate_residual refuses to peel; fusing them to Log[2t/(t+x)]
     * leaves exactly one invertible head so the Log peel below can fire.
     * NULL (fewer than two fusable logs) leaves the residual unchanged. */
    Expr* fused = simp_log_fuse_all(residual, var);
    const bool fused_logs = (fused != NULL);
    if (fused) {
        if (fused_orig) *fused_orig = residual; else expr_free(residual);
        residual = fused;
    }

    /* Exponentials with numeric bases: the exact, domain-aware path. */
    {
        bool handled = false;
        Expr* el = peel_explog(residual, var, ctx, &handled);
        if (handled || el) { expr_free(residual); return el; }
    }

    Isolation iso = {0};
    if (!isolate_residual(residual, var, &iso)) {
        /* No single invertible head: a product of a linear factor and an
         * exponential is the Lambert equation. */
        Expr* lw = peel_lambert(residual, var, ctx);
        expr_free(residual);
        return lw;
    }
    expr_free(residual);

    /* A principal power equated to a value it never takes. */
    if (iso.head == SYM_Power && iso.pow_n == -2) {
        expr_free(iso.g); expr_free(iso.new_rhs); expr_free(iso.real_cond);
        return empty_list();
    }

    /* Power with a symbolic exponent: g == rhs^(1/p), principal branch. */
    if (iso.head == SYM_Power && iso.pow_n == -1) {
        /* A named inverse over the Reals is real only on its range:
         * Erf[z] == c gives InverseErf[c] when -1 < c < 1. */
        Expr* rc = NULL;
        if (iso.real_cond) {
            const char* dn = ctx_dom_name(ctx);
            if (dn == SYM_Reals) rc = eval_and_free(iso.real_cond);
            else expr_free(iso.real_cond);
            iso.real_cond = NULL;
            if (rc && rc->type == EXPR_SYMBOL && rc->data.symbol.name == SYM_False) {
                expr_free(rc); expr_free(iso.g); expr_free(iso.new_rhs);
                return empty_list();
            }
            if (rc && rc->type == EXPR_SYMBOL) { expr_free(rc); rc = NULL; }
        }
        emit_ifun(ctx);
        Expr* inner = mk_fn2("Equal", iso.g, iso.new_rhs);   /* consumes both */
        ctx->depth++;
        Expr* sols = solve_inner_equation(inner, var, ctx);
        ctx->depth--;
        expr_free(inner);
        if (sols && rc) sols = wrap_solutions_with_cond(sols, rc);
        else expr_free(rc);
        return sols;
    }

    /* Power-with-integer-exponent path. */
    if (iso.head == SYM_Power && iso.pow_n >= 2) {
        Expr* sols = peel_power_n(iso.g, iso.pow_n, iso.new_rhs, var, ctx);
        expr_free(iso.g); expr_free(iso.new_rhs);
        return sols;
    }

    PeelFn fn = lookup_peel(iso.head);
    if (!fn) {
        expr_free(iso.g); expr_free(iso.new_rhs);
        return NULL;
    }

    /* Dispatch peel. */
    Branch branches[4] = {0};
    size_t nb = 0;
    if (!fn(iso.g, iso.new_rhs, var, ctx, branches, &nb) || nb == 0) {
        expr_free(iso.g); expr_free(iso.new_rhs);
        return NULL;
    }
    /* A fused multi-log residual (issue #311): the principal strip
     * -Pi < Im[rhs] <= Pi belongs to the fused Log[R], not to the equation
     * as written, whose branch condition is a winding of the separate logs
     * that no strip in the right side expresses.  Solve R == E^rhs for its
     * candidates without it; solveinv_drive decides each one against the
     * original residual (solveinv_fused_root_spurious). */
    if (fused_logs && iso.head == SYM_Log) {
        for (size_t i = 0; i < nb; i++) {
            expr_free(branches[i].condition);
            branches[i].condition = mk_sym("True");
        }
    }

    /* Solve each branch and wrap. */
    Expr* aggregate = NULL;
    bool any_success = false;
    for (size_t i = 0; i < nb; i++) {
        /* A branch whose domain condition is already False has no
         * solutions: ArcSin[x] == 2 (2 is outside ArcSin's range) and
         * Log[x] == 2 I Pi give {}, not x -> Undefined (audit Solve#2). */
        Expr* bc = branches[i].condition;
        if (bc && bc->type == EXPR_SYMBOL && bc->data.symbol.name == SYM_False) {
            any_success = true;
            if (!aggregate) aggregate = expr_new_function(mk_sym("List"), NULL, 0);
            continue;
        }
        ctx->depth++;
        Expr* sols = solve_inner_equation(branches[i].inner_eq, var, ctx);
        ctx->depth--;
        if (!sols) continue;
        any_success = true;
        Expr* wrapped = wrap_solutions_with_cond(sols,
                                                 expr_copy(branches[i].condition));
        aggregate = concat_lists(aggregate, wrapped);
    }
    branches_free(branches, nb);

    if (!any_success) {
        /* InverseFunction fallback: only when peel was over var itself
         * (i.e. iso.g is exactly `var`), single-branch head, and the
         * inner equation reduced trivially. */
        bool g_is_var = iso.g && iso.g->type == EXPR_SYMBOL
                        && var->type == EXPR_SYMBOL
                        && iso.g->data.symbol.name == var->data.symbol.name;
        if (g_is_var && iso.head && iso.head != SYM_Power) {
            Expr* sols = make_inverse_function_solution(
                iso.head, iso.new_rhs, var, ctx);
            expr_free(iso.g); expr_free(iso.new_rhs);
            return sols;
        }
        expr_free(iso.g); expr_free(iso.new_rhs);
        return NULL;
    }

    expr_free(iso.g); expr_free(iso.new_rhs);
    return aggregate;
}

/* Solve#1 / issue #311: a root of the fused form against the equation as
 * written.
 *
 * Sum_i c_i Log[f_i] == Log[Prod_i f_i^c_i] holds only up to an integer
 * multiple of 2 Pi I, and Together/Cancel inside the fuser can remove a
 * common factor of the f_i.  So the fused equation Log[R(var)] + g == 0 is
 * solved for its CANDIDATES only -- the algebraic R(var) == E^-g, every root
 * of which makes the real parts of the two sides agree (|R| = |E^-g|) -- and
 * the original residual decides each candidate s.  It holds at s exactly when
 *     (a) no log argument f_i vanishes at s (Log[0] is -Infinity: the root
 *         lives only in the cancelled form -- Log[t^2 - 1] - Log[t - 1] ==
 *         Log[2] has no root t -> 1), and
 *     (b) the winding  Sum_i c_i Arg[f_i(s)] + Im[g]  is 0, not a nonzero
 *         multiple of 2 Pi (Log[x] + Log[x - 1] == Log[2] gains x -> -1,
 *         where the left side is Log[2] + 2 Pi I).
 * Neither the strip of the fused Log nor any other half-open strip in the
 * right side is this condition: Log[y] - Log[3 - y] has the roots y -> -3 at
 * Im == Pi and y -> 6 at Im == -Pi.
 *
 * Verdict, per candidate:
 *     REFUTED  some f_i(s) is identically zero, or the residual at s is a
 *              number that is certainly not zero  -> the candidate is dropped;
 *     KEPT     otherwise.  A residual that stays symbolic (parameters, C[k])
 *              is Solve's generic root -- kept unconditionally, the
 *              reference's answer.  Reduce attaches the exact residual
 *              condition 0 == residual itself (reduce_eq.c,
 *              parametric_root_condition), so its answer stays the whole
 *              truth.
 * The numeric test relies on PossibleZeroQ having no false negatives on a
 * valid root (project policy: PossibleZeroQ is the verifier; a false negative
 * there is a PossibleZeroQ bug to fix, not a reason to loosen this test). The
 * probes run under Quiet: Log[0] - Log[0] at a refuted candidate is an
 * internal question, not a user-facing Infinity::indet. */

/* Append every Log[u] argument u of `e` that contains `var` (borrowed). */
static void collect_log_args(const Expr* e, const Expr* var,
                             const Expr*** out, size_t* n, size_t* cap) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (head_is(e, SYM_Log) && e->data.function.arg_count == 1
        && contains_var(e->data.function.args[0], var)) {
        if (*n == *cap) {
            *cap = *cap ? 2 * *cap : 4;
            *out = (const Expr**)realloc((void*)*out, *cap * sizeof(Expr*));
        }
        (*out)[(*n)++] = e->data.function.args[0];
        return;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        collect_log_args(e->data.function.args[i], var, out, n, cap);
}

/* Quiet[ReplaceAll[e, sol]], evaluated; `sol` is a {var -> value} row. */
static Expr* quiet_at(const Expr* e, Expr* sol) {
    return eval_and_free(mk_fn1("Quiet",
        mk_fn2("ReplaceAll", expr_copy((Expr*)e), expr_copy(sol))));
}

static bool solveinv_fused_root_spurious(Expr* orig_residual, Expr* var,
                                         Expr* sol) {
    /* (a) a log argument that vanishes identically at the candidate. */
    const Expr** args = NULL;
    size_t na = 0, cap = 0;
    collect_log_args(orig_residual, var, &args, &na, &cap);
    bool spurious = false;
    for (size_t i = 0; i < na && !spurious; i++) {
        Expr* u = quiet_at(args[i], sol);
        if (zero_test_decide(u) == ZERO_TEST_TRUE) spurious = true;
        expr_free(u);
    }
    free((void*)args);
    if (spurious) return true;

    /* (b) the residual itself: a certainly-nonzero number is a wrong winding. */
    Expr* at = quiet_at(orig_residual, sol);
    Expr* nq = eval_and_free(mk_fn1("NumericQ", expr_copy(at)));
    if (is_true_sym(nq) && !pzq(expr_copy(at))) spurious = true;
    expr_free(nq);
    expr_free(at);
    return spurious;
}

static Expr* solveinv_drive(Expr* equation, Expr* var, SolveInvCtx* ctx) {
    Expr* orig = NULL;
    Expr* sols = solveinv_drive_core(equation, var, ctx, &orig);
    if (!orig) return sols;
    if (sols && head_is(sols, SYM_List)) {
        size_t n = sols->data.function.arg_count, w = 0;
        Expr** kept = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++) {
            Expr* si = sols->data.function.args[i];
            if (!solveinv_fused_root_spurious(orig, var, si)) kept[w++] = expr_copy(si);
        }
        expr_free(sols);
        sols = expr_new_function(expr_new_symbol(SYM_List), kept, w);
        free(kept);
    }
    expr_free(orig);
    return sols;
}

/* ------------------------------------------------------------------ *
 *  Public entry.                                                      *
 * ------------------------------------------------------------------ */

Expr* solveinv_solve_inverse_equality(Expr* equation, Expr* var,
                                      Expr* dom,
                                      const SolveInvOpts* opts) {
    if (!equation || !var || !opts || !opts->enabled) return NULL;
    /* Top-of-tree entry from solve.c (or any external caller).  A
     * fresh per-call ctx is created here; re-entry from
     * solve_inner_equation goes through solveinv_drive directly with
     * the existing ctx so SOLVEINV_MAX_DEPTH is honoured. */
    const char* ph = (opts->param_head) ? opts->param_head : intern_symbol("C");
    SolveInvCtx ctx = { opts, dom, 0, NULL, 0, 0, false };
    params_exclusions(equation, var, ph, &ctx.excl, &ctx.nexcl);
    Expr* r = solveinv_drive(equation, var, &ctx);
    free(ctx.excl);
    /* the parameters this family took are taken for the rest of the Solve */
    if (r && solve_in_progress()) params_walk(r, params_note_cb, var);
    return r;
}

/* ------------------------------------------------------------------ *
 *  Qualified-builtin entry.                                           *
 *                                                                     *
 *  `Solve`SolveInverseFunctions[lhs == rhs, var]` and                *
 *  `Solve`SolveInverseFunctions[lhs == rhs, var, dom]`.              *
 *                                                                     *
 *  Mirrors the public ABI of the polynomial / radical / linear-system *
 *  specialists.  No option arguments are consumed -- callers wanting *
 *  to override defaults should go through the parent `Solve` (whose  *
 *  option plumbing wires `InverseFunctions` and                       *
 *  `GeneratedParameters` through to this specialist).                 *
 * ------------------------------------------------------------------ */

Expr* builtin_solve_inverse_functions(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;
    Expr* equation = res->data.function.args[0];
    Expr* var      = res->data.function.args[1];
    Expr* dom      = (argc >= 3) ? res->data.function.args[2] : NULL;

    SolveInvOpts opts = { true, intern_symbol("C") };
    return solveinv_solve_inverse_equality(equation, var, dom, &opts);
    /* evaluator frees res on non-NULL return */
}

/* ------------------------------------------------------------------ *
 *  Init.                                                              *
 * ------------------------------------------------------------------ */

void solveinv_init(void) {
    /* Populate INV_TABLE.head with interned symbol pointers. */
    for (size_t i = 0; i < INV_TABLE_N; i++) {
        INV_TABLE[i].head = intern_symbol(INV_TABLE_NAMES[i]);
    }
    /* Register the context-qualified specialist entry. */
    symtab_add_builtin("Solve`SolveInverseFunctions",
                       builtin_solve_inverse_functions);
    SymbolDef* def = symtab_get_def("Solve`SolveInverseFunctions");
    if (def) def->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Solve`SolveInverseFunctions",
        "Solve`SolveInverseFunctions[lhs == rhs, var]\n"
        "Solve`SolveInverseFunctions[lhs == rhs, var, dom]\n"
        "\tThe inverse-function specialist used by Solve.  Peels the\n"
        "\toutermost var-carrying head when it is an elementary\n"
        "\tinvertible function (Log, Exp, Sin, Cos, Tan, Cot, Sec, Csc,\n"
        "\tthe hyperbolic counterparts, the inverse trig/hyperbolic\n"
        "\tforms, and Power[g, n] for integer n >= 2), recursively\n"
        "\tsolves the resulting inner equation, and wraps each\n"
        "\tsolution in ConditionalExpression with the appropriate\n"
        "\tdomain predicate.  Multi-branch heads introduce fresh\n"
        "\tinteger parameters C[1], C[2], ...  Returns NULL when the\n"
        "\tequation has no peelable head over var.");
}
