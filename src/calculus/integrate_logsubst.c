/* integrate_logsubst.c
 *
 * Definite integration by the logarithmic change of variables x = E^(+-t).
 * See integrate_logsubst.h for the contract and the class it owns.
 *
 * The stage is a pure reduction: it rewrites the integral exactly and hands
 * the result back to the whole definite cascade, so every engine that closes
 * a Laplace-type integral on the half line (the Mellin / Ramanujan stage, the
 * Gaussian stage, Newton-Leibniz, Differentiation under the integral sign)
 * closes the corresponding member of the logarithmic class too, convergence
 * condition included.  It adds no table of its own.
 *
 * Structure:
 *   ls_interval   decide the orientation sigma = +-1 and the new range
 *   ls_subst      the exact structural substitution, which also is the gate:
 *                 it declines (NULL) on any occurrence of x outside the class
 *   ls_inner      the recursive Integrate call on the t-integrand, depth-
 *                 bounded (a Log[Log[x]] integrand substitutes twice)
 */

#include "integrate_logsubst.h"
#include "integrate_newton_leibniz.h"   /* integrate_idiv_defer_begin/end */
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "sym_names.h"
#include "core.h"                       /* tc_register_unwind_counter */

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- small construction / evaluation helpers ---------------------------- */

static Expr* cp(const Expr* e) { return expr_copy((Expr*)e); }

static Expr* mk_fn1(const char* head, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(expr_new_symbol(head), args, 1);
}
static Expr* mk_fn2(const char* head, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(expr_new_symbol(head), args, 2);
}
static Expr* mk_fn3(const char* head, Expr* a, Expr* b, Expr* c) {
    Expr* args[3] = { a, b, c };
    return expr_new_function(expr_new_symbol(head), args, 3);
}

/* Evaluate `call` (taking ownership) and return the result. */
static Expr* eval_take(Expr* call) {
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

static bool head_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           strcmp(e->data.function.head->data.symbol.name, name) == 0;
}

static bool sym_named(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, name) == 0;
}

static bool is_symbol_x(const Expr* e, const Expr* x) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == x->data.symbol.name;
}

static bool contains_x(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return is_symbol_x(e, x);
    if (e->type != EXPR_FUNCTION) return false;
    if (contains_x(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_x(e->data.function.args[i], x)) return true;
    return false;
}

/* True iff evaluating `pred` (consumed) gives True. */
static bool eval_true(Expr* pred) {
    Expr* r = eval_take(pred);
    bool ok = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return ok;
}

/* A numeric constant (NumericQ) that is real and positive: the only endpoint
 * and Log-coefficient values the stage reasons about. */
static bool is_positive_numeric(const Expr* e) {
    return eval_true(mk_fn1("NumericQ", cp(e))) &&
           eval_true(mk_fn1("Positive", cp(e)));
}
/* A real numeric constant (an exponent q with Log[x^q] = q Log[x]). */
static bool is_real_numeric(const Expr* e) {
    return eval_true(mk_fn1("NumericQ", cp(e))) &&
           eval_true(mk_fn2("Element", cp(e), expr_new_symbol("Reals")));
}

static bool is_zero(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == 0;
}
static bool is_pos_infinity(const Expr* e) {
    if (sym_named(e, SYM_Infinity)) return true;
    /* DirectedInfinity[1] */
    return head_is(e, "DirectedInfinity") && e->data.function.arg_count == 1 &&
           e->data.function.args[0]->type == EXPR_INTEGER &&
           e->data.function.args[0]->data.integer == 1;
}

/* True iff the value contains no unevaluated Integrate and no divergence /
 * indeterminacy marker, and no leftover integration variable `t`. */
static bool is_closed_value(const Expr* v, const Expr* t) {
    if (!v) return false;
    if (v->type == EXPR_SYMBOL)
        return !is_symbol_x(v, t) &&
               !sym_named(v, SYM_Infinity) &&
               strcmp(v->data.symbol.name, "ComplexInfinity") != 0 &&
               strcmp(v->data.symbol.name, "Indeterminate") != 0 &&
               strcmp(v->data.symbol.name, "Undefined") != 0;
    if (v->type != EXPR_FUNCTION) return true;
    if (head_is(v, SYM_Integrate) || head_is(v, "DirectedInfinity")) return false;
    if (!is_closed_value(v->data.function.head, t)) return false;
    for (size_t i = 0; i < v->data.function.arg_count; i++)
        if (!is_closed_value(v->data.function.args[i], t)) return false;
    return true;
}

/* ---- the substitution --------------------------------------------------- */

typedef struct {
    const Expr* x;     /* the old variable (borrowed) */
    const Expr* t;     /* the new variable (borrowed) */
    const Expr* x0;    /* the anchor: x = x0 E^(sigma t), x0 > 0 (borrowed) */
    int sigma;         /* orientation, +1 or -1 */
    bool t_nonneg;     /* t >= 0 on the whole new range: (c t)^k may split */
    bool saw_log;      /* some Log[... x ...] was substituted */
} LsCtx;

/* sigma * t (fresh). */
static Expr* ls_sigma_t(const LsCtx* c) {
    return c->sigma > 0 ? cp(c->t)
                        : mk_fn2("Times", expr_new_integer(-1), cp(c->t));
}

/* The image of Log[x]: Log[x0] + sigma t (exact for x0 > 0). */
static Expr* ls_log_x(const LsCtx* c) {
    return mk_fn2("Plus", mk_fn1("Log", cp(c->x0)), ls_sigma_t(c));
}

/* The image of x^p: x0^p E^(sigma p t) -- exact for every complex p, since
 * x0 and E^(sigma t) are positive reals. */
static Expr* ls_pow_x(const LsCtx* c, const Expr* p) {
    return mk_fn2("Times", mk_fn2("Power", cp(c->x0), cp(p)),
                  mk_fn2("Power", expr_new_symbol(SYM_E),
                         mk_fn2("Times", cp(p), ls_sigma_t(c))));
}

/* The t-form of Log[arg] for an x-dependent arg, or NULL if arg is not a
 * positive monomial c x^q (c > 0 numeric, q real numeric):
 *     Log[c x^q] = Log[c] + q Log[x] = Log[c] + q (Log[x0] + sigma t).
 * Exact for x > 0; Log[x^q] = q Log[x] needs q real, Log[c y] = Log[c] + Log[y]
 * needs c > 0.  A product of such factors sums their logarithms. */
static Expr* ls_log_arg(const Expr* arg, const LsCtx* c) {
    if (is_symbol_x(arg, c->x)) return ls_log_x(c);
    if (head_is(arg, SYM_Power) && arg->data.function.arg_count == 2 &&
        is_symbol_x(arg->data.function.args[0], c->x)) {
        const Expr* q = arg->data.function.args[1];
        if (contains_x(q, c->x) || !is_real_numeric(q)) return NULL;
        return mk_fn2("Times", cp(q), ls_log_x(c));
    }
    if (head_is(arg, SYM_Times)) {
        size_t n = arg->data.function.arg_count;
        Expr** terms = (Expr**)malloc(n * sizeof(Expr*));
        if (!terms) return NULL;
        for (size_t i = 0; i < n; i++) {
            const Expr* fac = arg->data.function.args[i];
            if (!contains_x(fac, c->x)) {
                if (!is_positive_numeric(fac)) {
                    for (size_t j = 0; j < i; j++) expr_free(terms[j]);
                    free(terms);
                    return NULL;
                }
                terms[i] = mk_fn1("Log", cp(fac));
            } else {
                terms[i] = ls_log_arg(fac, c);
                if (!terms[i]) {
                    for (size_t j = 0; j < i; j++) expr_free(terms[j]);
                    free(terms);
                    return NULL;
                }
            }
        }
        Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), terms, n);
        free(terms);
        return sum;
    }
    return NULL;
}

/* Power[B, p] with B the (evaluated) substituted base: (k t)^p splits into
 * k^p t^p for numeric real k > 0, and into (-1)^p (-k)^p t^p for k < 0 --
 * both exact only for t >= 0 (principal branch: Arg(k t) = 0 or Pi).  The
 * split exposes the monomial t^p to the half-line engines, which do not read
 * a power of a negated variable.  Otherwise Power[B, p] unchanged. */
static Expr* ls_power(Expr* B, Expr* p, const LsCtx* c) {
    if (c->t_nonneg && head_is(B, SYM_Times) && B->data.function.arg_count == 2 &&
        is_symbol_x(B->data.function.args[1], c->t) &&
        is_real_numeric(B->data.function.args[0])) {
        Expr* k = B->data.function.args[0];
        Expr* tp = mk_fn2("Power", cp(c->t), cp(p));
        Expr* r;
        if (is_positive_numeric(k)) {
            r = mk_fn2("Times", mk_fn2("Power", cp(k), cp(p)), tp);
        } else {
            Expr* negk = mk_fn2("Times", expr_new_integer(-1), cp(k));
            r = mk_fn3("Times", mk_fn2("Power", expr_new_integer(-1), cp(p)),
                       mk_fn2("Power", negk, cp(p)), tp);
        }
        expr_free(B); expr_free(p);
        return r;
    }
    return mk_fn2("Power", B, p);
}

/* The exact image of e under x = E^(sigma t), or NULL when e is outside the
 * class.  `monomial_ok` is true while every ancestor of e is a Plus or a
 * Times: only there may x appear outside a logarithm (as x or x^p, which
 * become exponentials).  Under any other head x may occur only inside a
 * Log[c x^q]. */
static Expr* ls_subst(const Expr* e, LsCtx* c, bool monomial_ok) {
    if (!contains_x(e, c->x)) return cp(e);
    if (is_symbol_x(e, c->x)) {
        if (!monomial_ok) return NULL;
        Expr* one = expr_new_integer(1);
        Expr* r = ls_pow_x(c, one);
        expr_free(one);
        return r;
    }
    if (e->type != EXPR_FUNCTION) return NULL;
    if (contains_x(e->data.function.head, c->x)) return NULL;
    size_t n = e->data.function.arg_count;

    if (head_is(e, SYM_Log) && n == 1) {
        Expr* r = ls_log_arg(e->data.function.args[0], c);
        if (r) c->saw_log = true;
        return r;
    }
    if (head_is(e, SYM_Power) && n == 2) {
        const Expr* base = e->data.function.args[0];
        const Expr* p = e->data.function.args[1];
        if (is_symbol_x(base, c->x)) {
            if (!monomial_ok || contains_x(p, c->x)) return NULL;   /* x^x */
            return ls_pow_x(c, p);
        }
        /* Elsewhere in a power x may occur only inside a logarithm: E^x is
         * declined by the recursive call, E^(-Log[x]^2) is the class. */
        Expr* P = ls_subst(p, c, false);
        if (!P) return NULL;
        Expr* B = ls_subst(base, c, false);
        if (!B) { expr_free(P); return NULL; }
        B = eval_take(B);
        if (!B) { expr_free(P); return NULL; }
        return ls_power(B, P, c);
    }
    bool keep = monomial_ok && (head_is(e, SYM_Times) || head_is(e, SYM_Plus));
    Expr** args = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    if (!args) return NULL;
    for (size_t i = 0; i < n; i++) {
        args[i] = ls_subst(e->data.function.args[i], c, keep);
        if (!args[i]) {
            for (size_t j = 0; j < i; j++) expr_free(args[j]);
            free(args);
            return NULL;
        }
    }
    Expr* r = expr_new_function(cp(e->data.function.head), args, n);
    free(args);
    return r;
}

/* Collect the exponential factors of each product into one E^(Expand[sum]):
 * the monomials, the Jacobian and any E^(Log[x]^2) of G arrive as separate
 * powers of E (E^(p t) E^t E^(-t^2/2) does not combine on its own), and the
 * Gaussian and Mellin recognisers read a single exponential.  Exact.
 * Consumes g. */
static Expr* ls_merge_product(Expr* g) {
    if (!head_is(g, SYM_Times)) return g;
    size_t n = g->data.function.arg_count, ne = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* f = g->data.function.args[i];
        if (head_is(f, SYM_Power) && f->data.function.arg_count == 2 &&
            sym_named(f->data.function.args[0], SYM_E))
            ne++;
    }
    if (ne < 2) return g;
    Expr** rest = (Expr**)malloc((n + 1) * sizeof(Expr*));
    Expr** ex = (Expr**)malloc(ne * sizeof(Expr*));
    if (!rest || !ex) { free(rest); free(ex); return g; }
    size_t nr = 0, k = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* f = g->data.function.args[i];
        if (head_is(f, SYM_Power) && f->data.function.arg_count == 2 &&
            sym_named(f->data.function.args[0], SYM_E))
            ex[k++] = cp(f->data.function.args[1]);
        else
            rest[nr++] = cp(f);
    }
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), ex, ne);
    free(ex);
    rest[nr++] = mk_fn2("Power", expr_new_symbol(SYM_E), mk_fn1("Expand", sum));
    Expr* r = eval_take(expr_new_function(expr_new_symbol(SYM_Times), rest, nr));
    free(rest);
    if (!r) return g;
    expr_free(g);
    return r;
}

static Expr* ls_merge_exponentials(Expr* g) {
    if (!head_is(g, SYM_Plus)) return ls_merge_product(g);
    size_t n = g->data.function.arg_count;
    Expr** terms = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    if (!terms) return g;
    for (size_t i = 0; i < n; i++)
        terms[i] = ls_merge_product(cp(g->data.function.args[i]));
    Expr* r = eval_take(expr_new_function(expr_new_symbol(SYM_Plus), terms, n));
    free(terms);
    if (!r) return g;
    expr_free(g);
    return r;
}

/* ---- the transformed integral -------------------------------------------- */

/* Nesting depth of the recursive call.  Each level re-enters the whole
 * definite cascade, which may substitute again: Log[Log[x]] / x^2 on
 * [1, Infinity) becomes Log[t] E^(-t) on [0, Infinity), whose own logarithm
 * is a second member of the class on the whole line.  Two levels cover every
 * nested-logarithm member worth closing; deeper declines.  Registered as an
 * unwind counter so an abort cannot leave it raised. */
#define LS_MAX_DEPTH 2
static int g_ls_depth = 0;

static Expr* ls_inner(Expr* g, const Expr* t, Expr* lo, Expr* hi,
                      const Expr* assumptions, bool* diverged) {
    Expr* spec = mk_fn3(SYM_List, cp(t), lo, hi);
    Expr* call = assumptions
        ? mk_fn3(SYM_Integrate, g, spec,
                 mk_fn2(SYM_Rule, expr_new_symbol(SYM_Assumptions), cp(assumptions)))
        : mk_fn2(SYM_Integrate, g, spec);
    /* A divergent transformed integral is reported by the stage that owns the
     * user's interval, not under the stage's private variable. */
    bool saved = integrate_idiv_defer_begin();
    g_ls_depth++;
    Expr* r = eval_take(call);
    g_ls_depth--;
    *diverged = integrate_idiv_defer_end(saved);
    return r;
}

/* The coefficient c and exponent q of a positive monomial arg = c x^q (c a
 * product of the x-free factors, q the sum of the exponents of x), or false. */
static bool ls_monomial_cq(const Expr* arg, const Expr* x, Expr** c, Expr** q) {
    if (is_symbol_x(arg, x)) {
        *c = expr_new_integer(1); *q = expr_new_integer(1);
        return true;
    }
    if (head_is(arg, SYM_Power) && arg->data.function.arg_count == 2 &&
        is_symbol_x(arg->data.function.args[0], x) &&
        !contains_x(arg->data.function.args[1], x)) {
        *c = expr_new_integer(1); *q = cp(arg->data.function.args[1]);
        return true;
    }
    if (head_is(arg, SYM_Times)) {
        Expr* cc = expr_new_integer(1);
        Expr* qq = expr_new_integer(0);
        for (size_t i = 0; i < arg->data.function.arg_count; i++) {
            const Expr* fac = arg->data.function.args[i];
            if (!contains_x(fac, x)) { cc = mk_fn2("Times", cc, cp(fac)); continue; }
            Expr *c1, *q1;
            if (!ls_monomial_cq(fac, x, &c1, &q1)) {
                expr_free(cc); expr_free(qq); return false;
            }
            cc = mk_fn2("Times", cc, c1);
            qq = mk_fn2("Plus", qq, q1);
        }
        *c = eval_take(cc); *q = eval_take(qq);
        return *c && *q;
    }
    return false;
}

/* Walks e for logarithms of x: each Log[c x^q] vanishes at c^(-1/q).  *x0 is
 * that point when every logarithm agrees on it, else 1 (*conflict).  Sets
 * *seen when some logarithm of a monomial was found. */
static void ls_anchor_walk(const Expr* e, const Expr* x, Expr** x0, bool* seen,
                           bool* conflict) {
    if (*conflict || e->type != EXPR_FUNCTION || !contains_x(e, x)) return;
    if (head_is(e, SYM_Log) && e->data.function.arg_count == 1) {
        Expr *c, *q;
        if (!ls_monomial_cq(e->data.function.args[0], x, &c, &q)) return;
        Expr* p = eval_take(mk_fn2("Power", c,
                                   mk_fn2("Times", expr_new_integer(-1),
                                          mk_fn2("Power", q, expr_new_integer(-1)))));
        if (!p) return;
        *seen = true;
        if (!*x0) { *x0 = p; return; }
        if (!expr_eq(*x0, p)) *conflict = true;
        expr_free(p);
        return;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        ls_anchor_walk(e->data.function.args[i], x, x0, seen, conflict);
}

/* The anchor of the substitution (owned), or NULL when f has no logarithm of
 * a monomial in x.  A disagreeing set of logarithms, or a point that is not a
 * positive number, anchors at 1. */
static Expr* ls_anchor(const Expr* f, const Expr* x) {
    Expr* x0 = NULL;
    bool seen = false, conflict = false;
    ls_anchor_walk(f, x, &x0, &seen, &conflict);
    if (!seen) { if (x0) expr_free(x0); return NULL; }
    if (conflict || !x0 || !is_positive_numeric(x0)) {
        if (x0) expr_free(x0);
        return expr_new_integer(1);
    }
    return x0;
}

Expr* integrate_logsubst_try(Expr* f, Expr* x, Expr* a, Expr* b, Expr* assumptions) {
    if (!f || !x || x->type != EXPR_SYMBOL || !a || !b) return NULL;
    if (g_ls_depth >= LS_MAX_DEPTH) return NULL;

    /* Orientation and new range.  Only an improper end (0 or Infinity) maps
     * to an infinite t-end; a proper [a, b] with 0 < a < b < Infinity has no
     * improper character to remove, and Newton-Leibniz owns it. */
    bool a0 = is_zero(a), binf = is_pos_infinity(b);
    if (!a0 && !binf) return NULL;
    if (!a0 && !is_positive_numeric(a)) return NULL;
    if (!binf && !is_positive_numeric(b)) return NULL;

    LsCtx c;
    c.x = x;
    c.sigma = (a0 && !binf) ? -1 : 1;
    c.saw_log = false;

    /* x = x0 E^(sigma t) with the anchor x0 where the logarithms vanish, so
     * Log[c x^q] becomes exactly q sigma t (see ls_anchor):
     *     [a, Infinity):  x = x0 E^t,    t in [Log[a/x0], Infinity)
     *     (0, b]:         x = x0 E^(-t), t in [Log[x0/b], Infinity)
     *     (0, Infinity):  x = x0 E^t,    t in (-Infinity, Infinity)
     * The half-line engines read [0, Infinity) best; an anchor away from the
     * finite end gives an incomplete-gamma range [Log 2, Infinity) instead of a
     * shifted logarithm (Log[2] + t)^k, which they read worse. */
    Expr* x0 = ls_anchor(f, x);
    if (!x0) return NULL;                    /* no logarithm of x: not the class */
    c.x0 = x0;

    char name[64];
    snprintf(name, sizeof name, "Integrate`LogSubstitution`t%d", g_ls_depth + 1);
    Expr* t = expr_new_symbol(name);
    c.t = t;

    Expr *lo, *hi = expr_new_symbol(SYM_Infinity);
    if (a0 && binf) {
        lo = mk_fn2("Times", expr_new_integer(-1), expr_new_symbol(SYM_Infinity));
        c.t_nonneg = false;
    } else {
        lo = eval_take(mk_fn1("Log", binf ? mk_fn2("Times", cp(a), mk_fn2("Power", cp(x0), expr_new_integer(-1)))
                                          : mk_fn2("Times", cp(x0), mk_fn2("Power", cp(b), expr_new_integer(-1)))));
        c.t_nonneg = lo && eval_true(mk_fn2("GreaterEqual", cp(lo), expr_new_integer(0)));
    }

    Expr* body = ls_subst(f, &c, true);
    if (!body || !c.saw_log) {
        if (body) expr_free(body);
        expr_free(lo); expr_free(hi); expr_free(t); expr_free(x0);
        return NULL;
    }
    /* dx = sigma x0 E^(sigma t) dt; for sigma = -1 the reversed limits absorb
     * the sign, so both orientations carry the Jacobian x0 E^(sigma t). */
    Expr* one = expr_new_integer(1);
    Expr* jac = ls_pow_x(&c, one);
    expr_free(one);
    expr_free(x0);
    Expr* g = eval_take(mk_fn2("Times", body, jac));
    if (!g) { expr_free(lo); expr_free(hi); expr_free(t); return NULL; }
    g = ls_merge_exponentials(g);
    if (!g) { expr_free(lo); expr_free(hi); expr_free(t); return NULL; }

    bool diverged = false;
    Expr* r = ls_inner(g, t, lo, hi, assumptions, &diverged);
    if (!is_closed_value(r, t) || contains_x(r, x)) {
        if (r) expr_free(r);
        expr_free(t);
        /* The substitution is exact, so a transformed integral proved
         * divergent proves the user's integral divergent: say so under the
         * user's integrand and interval. */
        if (diverged) integrate_emit_idiv(f, a, b);
        return NULL;
    }
    expr_free(t);
    return r;
}

/* ---- builtin ------------------------------------------------------------ */

static Expr* builtin_integrate_logsubst(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;
    Expr* f = res->data.function.args[0];
    Expr* spec = res->data.function.args[1];
    if (!head_is(spec, SYM_List) || spec->data.function.arg_count != 3) return NULL;
    Expr* x = spec->data.function.args[0];
    if (x->type != EXPR_SYMBOL) return NULL;
    Expr* assumptions = NULL;
    if (argc == 3) {
        Expr* opt = res->data.function.args[2];
        if (!(head_is(opt, SYM_Rule) || head_is(opt, SYM_RuleDelayed)) ||
            opt->data.function.arg_count != 2 ||
            !sym_named(opt->data.function.args[0], SYM_Assumptions))
            return NULL;
        assumptions = opt->data.function.args[1];
    }
    return integrate_logsubst_try(f, x, spec->data.function.args[1],
                                  spec->data.function.args[2], assumptions);
}

void integrate_logsubst_init(void) {
    tc_register_unwind_counter(&g_ls_depth);
    symtab_add_builtin("Integrate`LogSubstitution", builtin_integrate_logsubst);
    symtab_get_def("Integrate`LogSubstitution")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`LogSubstitution",
        "Integrate`LogSubstitution[f, {x, a, b}] evaluates an improper definite "
        "integral (a = 0 or b = Infinity) of the form x^p G(Log[c x^q]) -- sums of "
        "monomials in x times any function of logarithms of positive monomials -- "
        "by the exact substitution x = E^t (x = E^-t on (0, b]), which turns it "
        "into a Laplace-type integral in t on a half line or the whole line, and "
        "evaluates that with Integrate, convergence conditions included.  Accepts "
        "Assumptions -> cond.  Returns unevaluated when the interval is proper, x "
        "occurs outside that form, or the transformed integral does not close.");
}
