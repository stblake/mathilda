/* risch_logkernel.c — exact logarithm kernels for ansatz matching.
 *
 * See risch_logkernel.h for why: every distinct logarithm becomes its own
 * independent symbol, keyed by its canonical argument, so an identity matched
 * in those symbols is an identity of analytic functions over C rather than one
 * that holds only on the real line.  Shared by the Cherry dilogarithm engines
 * of the log tower (cherry_dilog.c) and of the exponential tower
 * (cherry_dilog_exp.c).
 */

#include "risch_verbose.h"   /* Risch`$VerboseLevel */
#include "sym_names.h"
#include "risch_logkernel.h"
#include "risch_util.h"
#include "message.h"             /* quiet probes */
#include "integrate_risch_transcendental.h"  /* rt_answer_verified_analytic */

#include "expr.h"
#include "eval.h"
#include "sym_intern.h"

#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void rt_logker_init(RtLogKer* K, const char* prefix) {
    K->n = 0;
    snprintf(K->prefix, sizeof(K->prefix), "%s", prefix ? prefix : "rtlk$");
}

void rt_logker_free(RtLogKer* K) {
    for (size_t i = 0; i < K->n; i++) { expr_free(K->g[i]); expr_free(K->s[i]); }
    K->n = 0;
}

/* Sign of an exact nonzero rational number e (+1 / -1), or 0 when e is not
 * one (zero, inexact, symbolic). */
static int lk_rational_sign(const Expr* e) {
    if (e->type == EXPR_INTEGER) return e->data.integer > 0 ? 1 : (e->data.integer < 0 ? -1 : 0);
    if (e->type == EXPR_BIGINT)  return mpz_sgn(e->data.bigint);
    if (e->type == EXPR_FUNCTION && rt_head_is(e, "Rational") && e->data.function.arg_count == 2)
        return lk_rational_sign(e->data.function.args[0]);
    return 0;
}

static bool lk_is_one(const Expr* e) { return e->type == EXPR_INTEGER && e->data.integer == 1; }

/* The kernel symbol of the canonical argument g (borrowed), created on first
 * sight; NULL when the table is full. */
static Expr* lk_kernel_sym(RtLogKer* K, Expr* g) {
    for (size_t i = 0; i < K->n; i++)
        if (expr_eq(K->g[i], g)) return expr_copy(K->s[i]);
    if (K->n >= RT_LOGKER_MAX) return NULL;
    char nm[48];
    snprintf(nm, sizeof(nm), "%sk%zu", K->prefix, K->n);
    K->g[K->n] = expr_copy(g);
    K->s[K->n] = expr_new_symbol(nm);
    K->n++;
    return expr_copy(K->s[K->n - 1]);
}

static Expr* lk_fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}

static Expr* lk_log(Expr* a) {
    return expr_new_function(expr_new_symbol(SYM_Log), (Expr*[]){ a }, 1);
}

/* Kernel form of Log[g], g (borrowed) already canonical: split the positive
 * rational content k of a Times (its leading numeric factor c, k = |c|, the
 * sign kept in the rest), then a kernel for a v-dependent (bar-free) rest. */
static Expr* lk_log_of_canonical(Expr* g, Expr* v, Expr* bar, RtLogKer* K) {
    Expr* k = NULL;
    Expr* rest = NULL;
    if (g->type == EXPR_FUNCTION && rt_head_is(g, "Times") && g->data.function.arg_count >= 2) {
        Expr* c = g->data.function.args[0];
        int sg = lk_rational_sign(c);
        bool unit = lk_is_one(c) || (c->type == EXPR_INTEGER && c->data.integer == -1);
        if (sg != 0 && !unit) {
            k = sg > 0 ? expr_copy(c)
                       : rt_eval_own(expr_new_function(expr_new_symbol(SYM_Times),
                             (Expr*[]){ expr_new_integer(-1), expr_copy(c) }, 2));
            size_t m = g->data.function.arg_count - 1;
            Expr** a = malloc((m + 1) * sizeof(Expr*));
            size_t na = 0;
            if (sg < 0) a[na++] = expr_new_integer(-1);
            for (size_t i = 0; i < m; i++) a[na++] = expr_copy(g->data.function.args[i + 1]);
            rest = rt_eval_own(expr_new_function(expr_new_symbol(SYM_Times), a, na));
            free(a);
            if (!rest) { expr_free(k); k = NULL; }
        }
    }
    if (!rest) rest = expr_copy(g);
    Expr* lr = NULL;
    if (!rt_free_of_x(rest, v) && (!bar || rt_free_of_x(rest, bar)))
        lr = lk_kernel_sym(K, rest);
    if (lr) expr_free(rest);
    else    lr = lk_log(rest);
    if (!k) return lr;
    return expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ lk_log(k), lr }, 2);
}

Expr* rt_logker_log(Expr* z, Expr* v, Expr* bar, RtLogKer* K) {
    if (rt_free_of_x(z, v)) return lk_log(expr_copy(z));
    Expr* g = rt_eval1("Factor", rt_eval1("Together", expr_copy(z)));
    if (!g) return lk_log(expr_copy(z));
    Expr* r = lk_log_of_canonical(g, v, bar, K);
    expr_free(g);
    return r;
}

/* Rebuild e (borrowed) with every v-dependent Log in kernel form. */
static Expr* lk_walk(Expr* e, Expr* v, Expr* bar, RtLogKer* K) {
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == intern_symbol("Log")
        && e->data.function.arg_count == 1
        && !rt_free_of_x(e->data.function.args[0], v))
        return rt_logker_log(e->data.function.args[0], v, bar, K);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = lk_walk(e->data.function.args[i], v, bar, K);
    Expr* r = expr_new_function(lk_walk(e->data.function.head, v, bar, K), a, n);
    free(a);
    return r;
}

Expr* rt_logker_normalize(Expr* e, Expr* v, Expr* bar, RtLogKer* K) {
    if (!e) return NULL;
    Expr* w = lk_walk(e, v, bar, K);
    expr_free(e);
    return rt_eval_own(w);
}

Expr* rt_logker_coefficients(Expr* p, Expr* vars) {
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* cr = rt_eval2("CoefficientRules", p, vars);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    if (!cr || !rt_head_is(cr, "List")) { if (cr) expr_free(cr); return NULL; }
    size_t n = cr->data.function.arg_count;
    Expr** v = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        Expr* r = cr->data.function.args[i];
        if (r->type != EXPR_FUNCTION || !rt_head_is(r, "Rule")
            || r->data.function.arg_count != 2) {
            for (size_t j = 0; j < i; j++) expr_free(v[j]);
            free(v); expr_free(cr); return NULL;
        }
        v[i] = expr_copy(r->data.function.args[1]);
    }
    expr_free(cr);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), v, n);
    free(v);
    return out;
}

Expr* rt_logker_varlist(const RtLogKer* K, Expr* e, Expr** extra, size_t n_extra) {
    Expr** vl = malloc((K->n + n_extra + 1) * sizeof(Expr*));
    size_t nv = 0;
    for (size_t i = 0; i < n_extra; i++) vl[nv++] = expr_copy(extra[i]);
    for (size_t k = 0; k < K->n; k++)
        if (!rt_free_of_x(e, K->s[k])) vl[nv++] = expr_copy(K->s[k]);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), vl, nv);
    free(vl);
    return out;
}

/* One ansatz level: the candidates i with lev[i] <= maxlev.  Solve
 * Fk == Sum c_i dbasis_i as an identity in {vars, kernels},
 * assemble the answer (free unknowns -> 0) and accept it only if the analytic
 * half of the cascade's verifier does (rt_answer_verified_analytic: D[Q] - f
 * is zero as a function over C, not only on the real line).  Borrows everything; returns owned or NULL. */
Expr* rt_logker_solve_level(Expr* f, Expr* x, Expr* Fk,
                            Expr** basis, Expr** dbasis, Expr** syms,
                            const int* lev, size_t nc, int maxlev,
                            const RtLogKer* K, Expr** vars, size_t nvars) {
    size_t na = 0;
    for (size_t i = 0; i < nc; i++) if (lev[i] <= maxlev) na++;
    if (na == 0) return NULL;
    Expr** rhsarr = malloc(na * sizeof(Expr*));
    Expr** ul     = malloc(na * sizeof(Expr*));
    size_t j = 0;
    for (size_t i = 0; i < nc; i++) if (lev[i] <= maxlev) {
        rhsarr[j] = expr_copy(dbasis[i]); ul[j] = expr_copy(syms[i]); j++;
    }
    Expr* rhs_sum = expr_new_function(expr_new_symbol(SYM_Plus), rhsarr, na);
    free(rhsarr);
    Expr* unklist = expr_new_function(expr_new_symbol(SYM_List), ul, na);
    free(ul);
    Expr* resid = lk_fn2("Plus", expr_copy(Fk), lk_fn2("Times", expr_new_integer(-1), rhs_sum));
    Expr* rnum = rt_eval1("Numerator", rt_eval1("Together", resid));
    Expr* sol = NULL;
    if (rnum) {
        /* variables: the tower's and the kernels that actually occur */
        Expr* varlist = rt_logker_varlist(K, rnum, vars, nvars);
        Expr* clist = rt_logker_coefficients(rnum, varlist);   /* adopts both */
        if (clist) {
            Expr* threaded = rt_eval1("Thread", lk_fn2("Equal", clist, expr_new_integer(0)));
            Expr* eqs = rt_eval2("DeleteCases", threaded, expr_new_symbol(SYM_True));
            unsigned long fired = mth_msg_fired_count();
            mth_msg_suppress_push();                /* Solve::svars on a free unknown */
            sol = rt_eval2("Solve", eqs, expr_copy(unklist));
            mth_msg_suppress_pop();
            mth_msg_fired_restore(fired);
        }
    }
    Expr* result = NULL;
    bool solved = sol && sol->type == EXPR_FUNCTION && rt_head_is(sol, "List")
        && sol->data.function.arg_count >= 1
        && sol->data.function.args[0]->type == EXPR_FUNCTION
        && rt_head_is(sol->data.function.args[0], "List");
    if (solved) {
        Expr* rulesol = sol->data.function.args[0];
        Expr** ans  = malloc(na * sizeof(Expr*));
        Expr** zero = malloc(na * sizeof(Expr*));
        j = 0;
        for (size_t i = 0; i < nc; i++) if (lev[i] <= maxlev) {
            ans[j]  = expr_copy(basis[i]);
            zero[j] = lk_fn2("Rule", expr_copy(syms[i]), expr_new_integer(0));
            j++;
        }
        Expr* Q = expr_new_function(expr_new_symbol(SYM_Plus), ans, na);
        free(ans);
        Expr* zl = expr_new_function(expr_new_symbol(SYM_List), zero, na);
        free(zero);
        Q = rt_eval_own(lk_fn2("ReplaceAll", Q, expr_copy(rulesol)));
        if (Q) Q = rt_eval_own(lk_fn2("ReplaceAll", Q, zl));
        else expr_free(zl);
        if (Q && rt_free_of_head(Q, "Integrate") && !rt_is_zero(Q)
            && rt_answer_verified_analytic(Q, f, x))
            result = Q;
        else if (Q) expr_free(Q);
    }
    if (sol) expr_free(sol);
    expr_free(unklist);
    if (RV_ON(2)) rv_note(0, "log-kernel ansatz (risch_logkernel.c, a Cherry special-function route)", "level %d, %zu candidates: %s",
                          maxlev, na, result ? "solved and verified" : "no solution");
    return result;
}

