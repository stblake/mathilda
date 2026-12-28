/*
 * solve_surd.c
 *
 * Solve and Reduce over statements with a real n-th root Surd[g, n] of a
 * variable-dependent radicand g.  The method and the semantics are in
 * solve_surd.h; in short, every distinct Surd[g_i, n_i] becomes a fresh
 * unknown u_i constrained by u_i^|n_i| == g_i, the enlarged system is solved
 * by the ordinary machinery, and only the solutions in which every u_i is the
 * real root survive (u_i real, u_i >= 0 for even n_i, u_i != 0 for n_i < 0).
 *
 * The reference reads the variables inside a Surd argument as real
 * (Solve[Surd[x^2, 3] == -4, x] is {}, although x = 8 I gives
 * Surd[-64, 3] == -4), while a variable that occurs only outside every Surd
 * keeps the domain of the call (Solve[Surd[x, 3] == -1 && y^2 == -1, {x, y}]
 * has y = +-I).  Over the Complexes (the default) the realness of those
 * values is therefore checked per solution; over the Reals the solver already
 * returns real solutions only.
 *
 * A value whose realness or sign cannot be decided (a symbolic parameter)
 * leaves the call to the ordinary path over the Complexes -- never a guess --
 * and over the Reals becomes a ConditionalExpression on the sign, as the
 * reference writes Solve[Surd[x, 2] == a, x, Reals].
 *
 * Cost: one Solve of a system with one extra polynomial equation per
 * distinct Surd, plus a constant number of evaluations per solution.
 */

#include "solve_surd.h"

#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

#include "common.h"
#include "eval.h"
#include "expr.h"
#include "message.h"   /* mth_msg_suppress_push/pop: the enlarged system is a probe */
#include "modular.h"   /* mth_scratch_symbol */
#include "sym_names.h"

/* ------------------------------------------------------------------ *
 *  The distinct Surds of a statement                                  *
 * ------------------------------------------------------------------ */

typedef struct {
    size_t n, cap;
    Expr** u;       /* fresh unknowns, owned */
    Expr** g;       /* radicands in the variables and earlier u_j, owned */
    int64_t* deg;   /* |n_i| >= 2 */
    bool* inv;      /* some occurrence is Surd[g, -n]: u_i must not vanish */
} SurdSet;

static void ss_free(SurdSet* s) {
    for (size_t i = 0; i < s->n; i++) { expr_free(s->u[i]); expr_free(s->g[i]); }
    free(s->u); free(s->g); free(s->deg); free(s->inv);
    s->u = s->g = NULL; s->deg = NULL; s->inv = NULL;
    s->n = s->cap = 0;
}

static bool is_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

/* Does `e` mention one of syms[0..k)? */
static bool mentions_any(const Expr* e, Expr* const* syms, size_t k) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < k; i++)
            if (syms[i]->type == EXPR_SYMBOL && syms[i]->data.symbol.name == e->data.symbol.name)
                return true;
        return false;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (mentions_any(e->data.function.head, syms, k)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (mentions_any(e->data.function.args[i], syms, k)) return true;
    return false;
}

static Expr* fn1(const char* h, Expr* a) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1);
}
static Expr* fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}

/* Surd[g, n] with an integer literal |n| >= 2: its degree (signed), else 0. */
static int64_t surd_degree(const Expr* e) {
    if (!head_is(e, SYM_Surd) || e->data.function.arg_count != 2) return 0;
    const Expr* n = e->data.function.args[1];
    if (n->type != EXPR_INTEGER) return 0;
    int64_t d = n->data.integer;
    return (d >= 2 || d <= -2) ? d : 0;
}

/* `e` with every Surd of a variable-dependent radicand replaced by its
 * unknown (innermost first, so a nested Surd's radicand is written in the
 * inner unknowns).  Owned. */
static Expr* ss_rewrite(const Expr* e, Expr* const* vars, size_t nv, SurdSet* s) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    int64_t d = surd_degree(e);
    if (d != 0) {
        Expr* g = ss_rewrite(e->data.function.args[0], vars, nv, s);
        if (mentions_any(g, vars, nv) || mentions_any(g, s->u, s->n)) {
            int64_t ad = d < 0 ? -d : d;
            size_t i = 0;
            while (i < s->n && !(s->deg[i] == ad && expr_eq(s->g[i], g))) i++;
            if (i == s->n) {
                if (s->n == s->cap) {
                    s->cap = s->cap ? 2 * s->cap : 4;
                    s->u = (Expr**)realloc(s->u, s->cap * sizeof(Expr*));
                    s->g = (Expr**)realloc(s->g, s->cap * sizeof(Expr*));
                    s->deg = (int64_t*)realloc(s->deg, s->cap * sizeof(int64_t));
                    s->inv = (bool*)realloc(s->inv, s->cap * sizeof(bool));
                }
                s->u[i] = mth_scratch_symbol("Solve$surd");
                s->g[i] = g;
                s->deg[i] = ad;
                s->inv[i] = false;
                s->n++;
            } else {
                expr_free(g);
            }
            if (d < 0) {
                s->inv[i] = true;
                return fn2(SYM_Power, expr_copy(s->u[i]), expr_new_integer(-1));
            }
            return expr_copy(s->u[i]);
        }
        return fn2(SYM_Surd, g, expr_copy(e->data.function.args[1]));
    }
    size_t n = e->data.function.arg_count;
    Expr* head = ss_rewrite(e->data.function.head, vars, nv, s);
    Expr** args = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) args[i] = ss_rewrite(e->data.function.args[i], vars, nv, s);
    Expr* out = expr_new_function(head, args, n);
    free(args);
    return out;
}

/* The variables *varp (a symbol or List of symbols) as an array view; a bare
 * symbol is viewed through `varp` itself, which must outlive the view. */
static void vars_view(const Expr* const* varp, Expr* const** vs, size_t* nv) {
    const Expr* vars = *varp;
    if (head_is(vars, SYM_List)) { *vs = vars->data.function.args; *nv = vars->data.function.arg_count; }
    else { *vs = (Expr* const*)varp; *nv = 1; }
}

/* stmt' && u_1^|n_1| == g_1 && ... (&& the sign conditions when `signs`, for
 * Reduce: u_i >= 0 for even n_i, u_i != 0 for an inverted occurrence).
 * Consumes `stmt`. */
static Expr* ss_conjunction(Expr* stmt, const SurdSet* s, bool signs) {
    size_t ns = head_is(stmt, SYM_List) ? stmt->data.function.arg_count : 1;
    size_t cap = ns + 3 * s->n + 1;
    Expr** cj = (Expr**)malloc(cap * sizeof(Expr*));
    size_t w = 0;
    if (head_is(stmt, SYM_List)) {
        for (size_t i = 0; i < ns; i++) cj[w++] = expr_copy(stmt->data.function.args[i]);
        expr_free(stmt);
    } else {
        cj[w++] = stmt;
    }
    for (size_t i = 0; i < s->n; i++) {
        cj[w++] = fn2(SYM_Equal, fn2(SYM_Power, expr_copy(s->u[i]), expr_new_integer(s->deg[i])),
                      expr_copy(s->g[i]));
        if (signs && s->deg[i] % 2 == 0)
            cj[w++] = fn2(SYM_GreaterEqual, expr_copy(s->u[i]), expr_new_integer(0));
        if (signs && s->inv[i])
            cj[w++] = fn2(SYM_Unequal, expr_copy(s->u[i]), expr_new_integer(0));
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_And), cj, w);
    free(cj);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Deciding a solution value                                          *
 * ------------------------------------------------------------------ */

/* Evaluate a predicate (consumed): 1 True, 0 False, -1 undecided. */
static int truth(Expr* pred) {
    Expr* r = eval_and_free(pred);
    int t = is_sym(r, SYM_True) ? 1 : is_sym(r, SYM_False) ? 0 : -1;
    expr_free(r);
    return t;
}

static bool as_double(const Expr* e, double* out) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) { *out = (double)e->data.integer; return true; }
    if (e->type == EXPR_REAL) { *out = e->data.real; return true; }
    return false;
}

/* Is `v` (borrowed) real?  1 yes, 0 no, -1 undecided.  Element decides the
 * exact forms it knows; otherwise a numeric value is real when N gives a real
 * number, and non-real when its imaginary part is not round-off. */
static int real_status(const Expr* v) {
    int t = truth(fn2(SYM_Element, expr_copy((Expr*)v), expr_new_symbol(SYM_Reals)));
    if (t >= 0) return t;
    Expr* nv = eval_and_free(fn1(SYM_N, expr_copy((Expr*)v)));
    int st = -1;
    double re, im;
    if (nv && (nv->type == EXPR_REAL || nv->type == EXPR_INTEGER
#ifdef USE_MPFR
               || nv->type == EXPR_MPFR
#endif
               || head_is(nv, SYM_Rational))) {
        st = 1;
    } else if (head_is(nv, SYM_Complex) && nv->data.function.arg_count == 2
               && as_double(nv->data.function.args[0], &re)
               && as_double(nv->data.function.args[1], &im)
               && fabs(im) > 1e-9 * (1.0 + fabs(re))) {
        st = 0;
    }
    expr_free(nv);
    return st;
}

/* The rule for `lhs` in the solution `sol` (borrowed), or NULL. */
static const Expr* rule_value(const Expr* sol, const Expr* lhs) {
    for (size_t j = 0; j < sol->data.function.arg_count; j++) {
        const Expr* r = sol->data.function.args[j];
        if (head_is(r, SYM_Rule) && r->data.function.arg_count == 2
            && expr_eq(r->data.function.args[0], lhs))
            return r->data.function.args[1];
    }
    return NULL;
}

enum { SURD_CX, SURD_RE, SURD_INT };

/* Restrict one solution of the enlarged system to the original variables.
 * Returns 1 and sets *kept (owned, NULL when the solution is dropped), or 0
 * when the solution cannot be decided (the whole call declines). */
static int ss_filter_solution(const Expr* sol, const SurdSet* s, Expr* const* vs, size_t nv,
                              int mode, Expr** kept) {
    *kept = NULL;
    if (!head_is(sol, SYM_List)) return 0;
    Expr** conds = (Expr**)malloc((2 * s->n + 1) * sizeof(Expr*));
    size_t nc = 0;
    int ok = 1;
    bool drop = false;
    for (size_t i = 0; i < s->n && ok && !drop; i++) {
        const Expr* uv = rule_value(sol, s->u[i]);
        if (!uv || mentions_any(uv, s->u, s->n)) { ok = 0; break; }
        if (mode == SURD_CX) {
            int r = real_status(uv);
            if (r == 0) { drop = true; break; }
            if (r < 0) { ok = 0; break; }
        }
        if (s->deg[i] % 2 == 0) {
            int t = truth(fn2(SYM_GreaterEqual, expr_copy((Expr*)uv), expr_new_integer(0)));
            if (t == 0) { drop = true; break; }
            if (t < 0) {
                if (mode == SURD_CX) { ok = 0; break; }
                conds[nc++] = fn2(SYM_GreaterEqual, expr_copy((Expr*)uv), expr_new_integer(0));
            }
        }
        if (s->inv[i]) {
            int t = truth(fn2(SYM_Unequal, expr_copy((Expr*)uv), expr_new_integer(0)));
            if (t == 0) { drop = true; break; }
            if (t < 0) {
                if (mode == SURD_CX) { ok = 0; break; }
                conds[nc++] = fn2(SYM_Unequal, expr_copy((Expr*)uv), expr_new_integer(0));
            }
        }
    }
    /* The variables a Surd argument mentions are real (over the Complexes
     * the solver did not impose it). */
    for (size_t k = 0; k < nv && ok && !drop && mode == SURD_CX; k++) {
        bool inside = false;
        for (size_t i = 0; i < s->n && !inside; i++)
            inside = mentions_any(s->g[i], &vs[k], 1);
        if (!inside) continue;
        const Expr* xv = rule_value(sol, vs[k]);
        if (!xv) continue;   /* a free variable of the family: real by choice */
        int r = real_status(xv);
        if (r == 0) drop = true;
        else if (r < 0) ok = 0;
    }
    if (!ok || drop) {
        for (size_t i = 0; i < nc; i++) expr_free(conds[i]);
        free(conds);
        return ok;
    }
    Expr* cond = nc == 0 ? NULL
               : nc == 1 ? conds[0]
               : expr_new_function(expr_new_symbol(SYM_And), conds, nc);
    free(conds);
    size_t n = sol->data.function.arg_count;
    Expr** rules = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    size_t w = 0;
    for (size_t j = 0; j < n && ok && !drop; j++) {
        const Expr* r = sol->data.function.args[j];
        if (!head_is(r, SYM_Rule) || r->data.function.arg_count != 2) { ok = 0; break; }
        if (mentions_any(r->data.function.args[0], s->u, s->n)) continue;
        const Expr* rhs = r->data.function.args[1];
        if (mentions_any(rhs, s->u, s->n)) { ok = 0; break; }
        if (mode == SURD_INT) {
            int t = truth(fn2(SYM_Element, expr_copy((Expr*)rhs), expr_new_symbol(SYM_Integers)));
            if (t == 0) { drop = true; break; }
            if (t < 0) { ok = 0; break; }
        }
        Expr* nr;
        if (!cond) {
            nr = expr_copy((Expr*)rhs);
        } else if (head_is(rhs, SYM_ConditionalExpression) && rhs->data.function.arg_count == 2) {
            nr = eval_and_free(fn2(SYM_ConditionalExpression, expr_copy(rhs->data.function.args[0]),
                     fn2(SYM_And, expr_copy(rhs->data.function.args[1]), expr_copy(cond))));
        } else {
            nr = eval_and_free(fn2(SYM_ConditionalExpression, expr_copy((Expr*)rhs), expr_copy(cond)));
        }
        rules[w++] = fn2(SYM_Rule, expr_copy(r->data.function.args[0]), nr);
    }
    expr_free(cond);
    if (!ok || drop) {
        for (size_t j = 0; j < w; j++) expr_free(rules[j]);
        free(rules);
        return ok;
    }
    *kept = expr_new_function(expr_new_symbol(SYM_List), rules, w);
    free(rules);
    return 1;
}

/* ------------------------------------------------------------------ *
 *  Solve                                                              *
 * ------------------------------------------------------------------ */

/* Solve[sys, vlist (, Reals), options of `res`] -- sys and vlist consumed.
 * A probe: its messages would name the internal unknowns, and a declined
 * system leaves the ordinary path to answer.  Owned result. */
static Expr* ss_solve_probe(Expr* sys, Expr* vlist, bool reals, const Expr* res, size_t pos_end) {
    size_t argc = res->data.function.arg_count;
    Expr** ca = (Expr**)malloc((argc + 3) * sizeof(Expr*));
    size_t w = 0;
    ca[w++] = eval_and_free(sys);
    ca[w++] = vlist;
    if (reals) ca[w++] = expr_new_symbol(SYM_Reals);
    for (size_t i = pos_end; i < argc; i++) ca[w++] = expr_copy(res->data.function.args[i]);
    mth_msg_suppress_push();
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Solve), ca, w));
    mth_msg_suppress_pop();
    free(ca);
    return r;
}

/* The statement stmt' (consumed) is free of the variables and no radicand
 * mentions another unknown: solve stmt' for the u_i, then, per solution,
 * g_i == u_i^n_i for the variables.  Two small solves where the joint system
 * would carry the u-values as coefficients (Surd[x, 3] == Sqrt[2]).  Returns
 * the List of joint solutions (rules for the variables and the u_i), or a
 * non-List when a stage declines. */
static Expr* ss_solve_staged(Expr* stmt, const SurdSet* s, Expr* const* vs, size_t nv,
                             bool reals, const Expr* res, size_t pos_end) {
    Expr** us = (Expr**)malloc(s->n * sizeof(Expr*));
    for (size_t i = 0; i < s->n; i++) us[i] = expr_copy(s->u[i]);
    Expr* r1 = ss_solve_probe(stmt, expr_new_function(expr_new_symbol(SYM_List), us, s->n),
                              reals, res, pos_end);
    free(us);
    if (!head_is(r1, SYM_List)) return r1;
    size_t cap = 4, n = 0;
    Expr** sols = (Expr**)malloc(cap * sizeof(Expr*));
    bool ok = true;
    for (size_t k = 0; k < r1->data.function.arg_count && ok; k++) {
        const Expr* s1 = r1->data.function.args[k];
        if (!head_is(s1, SYM_List)) { ok = false; break; }
        Expr** eqs = (Expr**)malloc(s->n * sizeof(Expr*));
        size_t ne = 0;
        bool skip = false;
        for (size_t i = 0; i < s->n && ok && !skip; i++) {
            const Expr* uv = rule_value(s1, s->u[i]);
            if (!uv) { ok = false; break; }
            if (real_status(uv) == 0) { skip = true; break; }   /* not a real root */
            eqs[ne++] = fn2(SYM_Equal, expr_copy(s->g[i]),
                            fn2(SYM_Power, expr_copy((Expr*)uv), expr_new_integer(s->deg[i])));
        }
        if (!ok || skip) {
            for (size_t i = 0; i < ne; i++) expr_free(eqs[i]);
            free(eqs);
            continue;
        }
        Expr* sys = expr_new_function(expr_new_symbol(SYM_And), eqs, ne);
        free(eqs);
        Expr** vv = (Expr**)malloc(nv * sizeof(Expr*));
        for (size_t j = 0; j < nv; j++) vv[j] = expr_copy(vs[j]);
        Expr* r2 = ss_solve_probe(sys, expr_new_function(expr_new_symbol(SYM_List), vv, nv),
                                  reals, res, pos_end);
        free(vv);
        if (!head_is(r2, SYM_List)) { expr_free(r2); ok = false; break; }
        for (size_t j = 0; j < r2->data.function.arg_count; j++) {
            const Expr* s2 = r2->data.function.args[j];
            if (!head_is(s2, SYM_List)) { ok = false; break; }
            size_t m2 = s2->data.function.arg_count, m1 = s1->data.function.arg_count;
            Expr** rr = (Expr**)malloc((m1 + m2 + 1) * sizeof(Expr*));
            for (size_t t = 0; t < m2; t++) rr[t] = expr_copy(s2->data.function.args[t]);
            for (size_t t = 0; t < m1; t++) rr[m2 + t] = expr_copy(s1->data.function.args[t]);
            if (n == cap) { cap *= 2; sols = (Expr**)realloc(sols, cap * sizeof(Expr*)); }
            sols[n++] = expr_new_function(expr_new_symbol(SYM_List), rr, m1 + m2);
            free(rr);
        }
        expr_free(r2);
    }
    expr_free(r1);
    if (!ok) {
        for (size_t i = 0; i < n; i++) expr_free(sols[i]);
        free(sols);
        return NULL;
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), sols, n);
    free(sols);
    return out;
}

/* The joint solutions `r` (consumed) restricted to the real roots and
 * projected onto the variables, without duplicates; NULL when `r` is not a
 * List or a solution cannot be decided. */
static Expr* ss_filter(Expr* r, const SurdSet* s, Expr* const* vs, size_t nv, int mode) {
    Expr* out = NULL;
    if (head_is(r, SYM_List)) {
        size_t n = r->data.function.arg_count;
        Expr** sols = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
        size_t nk = 0;
        bool ok = true;
        for (size_t i = 0; i < n && ok; i++) {
            Expr* kept = NULL;
            if (!ss_filter_solution(r->data.function.args[i], s, vs, nv, mode, &kept)) ok = false;
            else if (kept) sols[nk++] = kept;
        }
        if (ok) {
            Expr* l = expr_new_function(expr_new_symbol(SYM_List), sols, nk);
            out = eval_and_free(fn1(SYM_DeleteDuplicates, l));
        } else {
            for (size_t i = 0; i < nk; i++) expr_free(sols[i]);
        }
        free(sols);
    }
    expr_free(r);
    return out;
}

Expr* solve_surd(const Expr* res, size_t pos_end, const Expr* vars, const Expr* dom) {
    if (!res || res->type != EXPR_FUNCTION || res->data.function.arg_count < 2 || !vars) return NULL;
    int mode;
    if (!dom || is_sym(dom, SYM_Complexes)) mode = SURD_CX;
    else if (is_sym(dom, SYM_Reals)) mode = SURD_RE;
    else if (is_sym(dom, SYM_Integers)) mode = SURD_INT;
    else return NULL;

    Expr* const* vs;
    size_t nv;
    vars_view(&vars, &vs, &nv);
    SurdSet s = { 0, 0, NULL, NULL, NULL, NULL };
    Expr* stmt = ss_rewrite(res->data.function.args[0], vs, nv, &s);
    if (s.n == 0) { expr_free(stmt); return NULL; }

    /* Over the Reals for the Reals and the Integers (the u_i are real, not
     * integer); the integer restriction of the variables is applied per
     * solution. */
    bool reals = mode != SURD_CX;
    bool staged = !mentions_any(stmt, vs, nv);
    for (size_t i = 0; i < s.n && staged; i++)
        if (mentions_any(s.g[i], s.u, s.n)) staged = false;
    Expr* out = NULL;
    if (staged) {
        /* Declines when the statement does not determine the u_i alone
         * (Surd[x, 3] + Surd[x, 5] == -2); the joint system decides then. */
        out = ss_filter(ss_solve_staged(expr_copy(stmt), &s, vs, nv, reals, res, pos_end),
                        &s, vs, nv, mode);
    }
    if (!out) {
        /* Solve[stmt' && u_i^n_i == g_i, {vars, u}, dom'] */
        Expr* sys = ss_conjunction(expr_copy(stmt), &s, false);
        Expr** nvars = (Expr**)malloc((nv + s.n) * sizeof(Expr*));
        for (size_t k = 0; k < nv; k++) nvars[k] = expr_copy(vs[k]);
        for (size_t i = 0; i < s.n; i++) nvars[nv + i] = expr_copy(s.u[i]);
        Expr* vlist = expr_new_function(expr_new_symbol(SYM_List), nvars, nv + s.n);
        free(nvars);
        out = ss_filter(ss_solve_probe(sys, vlist, reals, res, pos_end), &s, vs, nv, mode);
    }
    expr_free(stmt);
    ss_free(&s);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Reduce                                                             *
 * ------------------------------------------------------------------ */

/* Sets *bad when `e` has a symbol, not in head position, that is neither
 * numeric (Pi, E, ...) nor among ok[0..nok).  Used to check that every
 * variable and parameter occurs inside a Surd argument. */
static void free_symbols_outside(const Expr* e, Expr* const* ok, size_t nok, bool* bad) {
    if (*bad || !e) return;
    if (e->type == EXPR_SYMBOL) {
        if (mentions_any(e, ok, nok)) return;
        if (is_sym(e, SYM_True) || is_sym(e, SYM_False)) return;
        if (truth(fn1(SYM_NumericQ, expr_copy((Expr*)e))) == 1) return;
        *bad = true;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        free_symbols_outside(e->data.function.args[i], ok, nok, bad);
}

/* The distinct symbols of `e` (borrowed) appended to *syms (borrowed
 * pointers into `e`). */
static void collect_symbols(const Expr* e, Expr*** syms, size_t* n, size_t* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        if (mentions_any(e, *syms, *n)) return;
        if (*n == *cap) { *cap = *cap ? 2 * *cap : 8; *syms = (Expr**)realloc(*syms, *cap * sizeof(Expr*)); }
        (*syms)[(*n)++] = (Expr*)e;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        collect_symbols(e->data.function.args[i], syms, n, cap);
}

static bool valid_vars(const Expr* v) {
    if (v->type == EXPR_SYMBOL) return true;
    if (!head_is(v, SYM_List) || v->data.function.arg_count == 0) return false;
    for (size_t i = 0; i < v->data.function.arg_count; i++)
        if (v->data.function.args[i]->type != EXPR_SYMBOL) return false;
    return true;
}

Expr* reduce_surd(const Expr* res) {
    if (!res || res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    size_t argc = res->data.function.arg_count;
    const Expr* vars = res->data.function.args[1];
    if (!valid_vars(vars)) return NULL;
    const Expr* dom = NULL;
    size_t rest = 2;
    if (argc >= 3 && res->data.function.args[2]->type == EXPR_SYMBOL) {
        dom = res->data.function.args[2];
        if (!is_sym(dom, SYM_Reals) && !is_sym(dom, SYM_Complexes)) return NULL;
        rest = 3;
    }
    Expr* const* vs;
    size_t nv;
    vars_view(&vars, &vs, &nv);
    SurdSet s = { 0, 0, NULL, NULL, NULL, NULL };
    Expr* stmt = ss_rewrite(res->data.function.args[0], vs, nv, &s);
    if (s.n == 0) { expr_free(stmt); return NULL; }

    if (!is_sym(dom, SYM_Reals)) {
        /* Over the Complexes the reading is a real one only when every
         * variable and parameter occurs inside a Surd argument (hence is
         * real); the unknowns u_i are real by construction. */
        Expr** ok = NULL;
        size_t no = 0, ocap = 0;
        for (size_t i = 0; i < s.n; i++) {
            collect_symbols(s.g[i], &ok, &no, &ocap);
            collect_symbols(s.u[i], &ok, &no, &ocap);
        }
        bool bad = false;
        free_symbols_outside(stmt, ok, no, &bad);
        for (size_t k = 0; k < nv && !bad; k++) {
            bool in = false;
            for (size_t i = 0; i < s.n && !in; i++) in = mentions_any(s.g[i], &vs[k], 1);
            if (!in) bad = true;
        }
        free(ok);
        if (bad) { expr_free(stmt); ss_free(&s); return NULL; }
    }

    Expr* body = ss_conjunction(stmt, &s, true);
    Expr** us = (Expr**)malloc(s.n * sizeof(Expr*));
    for (size_t i = 0; i < s.n; i++) us[i] = expr_copy(s.u[i]);
    Expr* ul = expr_new_function(expr_new_symbol(SYM_List), us, s.n);
    free(us);
    Expr** na = (Expr**)malloc((argc + 2) * sizeof(Expr*));
    size_t w = 0;
    na[w++] = fn2(SYM_Exists, ul, body);
    na[w++] = expr_copy((Expr*)vars);
    na[w++] = expr_new_symbol(SYM_Reals);
    for (size_t i = rest; i < argc; i++) na[w++] = expr_copy(res->data.function.args[i]);
    Expr* call = expr_new_function(expr_copy(res->data.function.head), na, w);
    free(na);
    ss_free(&s);
    return call;
}
