/*
 * reduce_logsum.c
 *
 * A sum of logarithms with parameters, reduced over the Complexes from first
 * principles.  See reduce_logsum.h for the algorithm.
 */
#include "reduce_logsum.h"

#include "eval.h"
#include "message.h"         /* mth_msg_suppress_push/pop */
#include "simp_internal.h"   /* is_real_constant_symbol */
#include "sym_names.h"
#include "zero_test.h"

#include <stdint.h>
#include <stdlib.h>

/* ---- Small helpers --------------------------------------------------------- */

static bool lg_head(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == name;
}

static bool lg_sym(const Expr* e, const char* name) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == name;
}

static Expr* lg_fn1(const char* h, Expr* a) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1);
}

static Expr* lg_fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}

static Expr* lg_ev(Expr* e) { return eval_and_free(e); }

static bool lg_mentions(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == x->data.symbol.name;
    if (e->type != EXPR_FUNCTION) return false;
    if (lg_mentions(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (lg_mentions(e->data.function.args[i], x)) return true;
    return false;
}

static bool lg_is_c(const Expr* e) {
    return lg_head(e, SYM_C) && e->data.function.arg_count == 1;
}

/* Appends to ps[] (borrowed, distinct) the parameters of `e`: the symbols
 * other than x and the named constants, and the C[k]. */
static void lg_params(const Expr* e, const Expr* x, const Expr** ps, size_t* n, size_t cap) {
    if (!e) return;
    bool atom = false;
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        atom = s != x->data.symbol.name && !is_real_constant_symbol(s) && s != SYM_I
            && s != SYM_True && s != SYM_False && s != SYM_Infinity
            && s != SYM_ComplexInfinity && s != SYM_Indeterminate;
    } else if (lg_is_c(e)) {
        atom = true;
    }
    if (atom) {
        for (size_t i = 0; i < *n; i++) if (expr_eq(ps[i], (Expr*)e)) return;
        if (*n < cap) ps[(*n)++] = e;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        lg_params(e->data.function.args[i], x, ps, n, cap);
}

#define LG_MAX_PARAMS 16

static size_t lg_count_params(const Expr* e, const Expr* x) {
    const Expr* ps[LG_MAX_PARAMS + 1];
    size_t n = 0;
    lg_params(e, x, ps, &n, LG_MAX_PARAMS + 1);
    return n;
}

/* Free of every symbol but the named constants (a number such as 2, Log[2]). */
static bool lg_no_symbols(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL)
        return is_real_constant_symbol(e->data.symbol.name) || e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION) return true;
    if (lg_is_c(e)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!lg_no_symbols(e->data.function.args[i])) return false;
    return true;
}

/* A growable list of owned expressions. */
typedef struct { Expr** e; size_t n, cap; } LgList;

static void lg_push(LgList* L, Expr* e) {
    if (L->n == L->cap) {
        L->cap = L->cap ? 2 * L->cap : 8;
        L->e = (Expr**)realloc(L->e, L->cap * sizeof(Expr*));
    }
    L->e[L->n++] = e;
}

static void lg_free(LgList* L) {
    for (size_t i = 0; i < L->n; i++) expr_free(L->e[i]);
    free(L->e);
    L->e = NULL;
    L->n = L->cap = 0;
}

/* Push r unless it is True or already present; false when r is False. */
static bool lg_push_cond(LgList* L, Expr* r) {
    if (lg_sym(r, SYM_True)) { expr_free(r); return true; }
    if (lg_sym(r, SYM_False)) { expr_free(r); return false; }
    for (size_t i = 0; i < L->n; i++)
        if (expr_eq(L->e[i], r)) { expr_free(r); return true; }
    lg_push(L, r);
    return true;
}

/* ---- Conditions ------------------------------------------------------------- */

/* q == 0 (eq) or q != 0 (!eq), with the factors of q that never vanish
 * dropped -- a non-zero number, a power of E: E^C[1] x == 0 is x == 0.
 * True / False when that decides it. */
static Expr* lg_rel(bool eq, const Expr* q) {
    ZeroTestResult zt = zero_test_decide(q);
    if (zt == ZERO_TEST_TRUE) return expr_new_symbol(eq ? SYM_True : SYM_False);
    Expr* fl = lg_ev(lg_fn1(SYM_FactorList, expr_copy((Expr*)q)));
    LgList fs = { NULL, 0, 0 };
    bool shape = lg_head(fl, SYM_List);
    for (size_t i = 0; shape && i < fl->data.function.arg_count; i++)
        shape = lg_head(fl->data.function.args[i], SYM_List)
             && fl->data.function.args[i]->data.function.arg_count == 2;
    Expr* core = NULL;
    if (shape) {
        for (size_t i = 0; i < fl->data.function.arg_count; i++) {
            const Expr* f = fl->data.function.args[i]->data.function.args[0];
            bool never_zero = lg_head(f, SYM_Power) && f->data.function.arg_count == 2
                           && lg_sym(f->data.function.args[0], SYM_E);
            if (!never_zero && lg_no_symbols(f))   /* a number */
                never_zero = zero_test_decide(f) == ZERO_TEST_FALSE;
            if (!never_zero) lg_push(&fs, expr_copy((Expr*)f));
        }
        core = fs.n == 0 ? expr_new_integer(1)
             : fs.n == 1 ? fs.e[0]
             : lg_ev(expr_new_function(expr_new_symbol(SYM_Times), fs.e, fs.n));
        free(fs.e);
    } else {
        core = expr_copy((Expr*)q);
    }
    expr_free(fl);
    if (core->type == EXPR_INTEGER && core->data.integer == 1) {
        expr_free(core);
        return expr_new_symbol(eq ? SYM_False : SYM_True);
    }
    return lg_ev(lg_fn2(eq ? SYM_Equal : SYM_Unequal, core, expr_new_integer(0)));
}

/* u (rational in x) finite and non-zero at the rules: numerator != 0 and
 * denominator != 0, pushed to L; false when one fails identically. */
static bool lg_domain(LgList* L, const Expr* u, const Expr* rules) {
    Expr* uv = lg_ev(lg_fn1(SYM_Together, rules
        ? lg_ev(lg_fn2(SYM_ReplaceAll, expr_copy((Expr*)u), expr_copy((Expr*)rules)))
        : expr_copy((Expr*)u)));
    Expr* num = lg_ev(lg_fn1(SYM_Numerator, expr_copy(uv)));
    Expr* den = lg_ev(lg_fn1(SYM_Denominator, uv));
    bool ok = lg_push_cond(L, lg_rel(false, num)) && lg_push_cond(L, lg_rel(false, den));
    expr_free(num);
    expr_free(den);
    return ok;
}

/* A copy of `e` with the argument of every Log put over a common denominator,
 * for a readable residual condition (owned, unevaluated). */
static Expr* lg_tidy_logs(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (lg_head(e, SYM_Log) && e->data.function.arg_count == 1)
        return lg_fn1(SYM_Log, lg_ev(lg_fn1(SYM_Together, lg_tidy_logs(e->data.function.args[0]))));
    size_t n = e->data.function.arg_count;
    Expr** a = (Expr**)malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = lg_tidy_logs(e->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return out;
}

/* ---- Entry ------------------------------------------------------------------ */

static Expr* reduce_log_sum_impl(const Expr* poly, const Expr* var);

/* The probes (a residual at a root where a Log is infinite) must not leak
 * messages: the whole engine runs with messages suppressed. */
Expr* reduce_log_sum(const Expr* poly, const Expr* var) {
    if (!poly || !var || var->type != EXPR_SYMBOL) return NULL;
    mth_msg_suppress_push();
    Expr* r = reduce_log_sum_impl(poly, var);
    mth_msg_suppress_pop();
    return r;
}

static Expr* reduce_log_sum_impl(const Expr* poly, const Expr* var) {
    if (lg_count_params(poly, var) == 0) return NULL;

    /* sum_i k_i Log[u_i] + R */
    Expr* ex = lg_ev(lg_fn1(SYM_Expand, expr_copy((Expr*)poly)));
    size_t nt = lg_head(ex, SYM_Plus) ? ex->data.function.arg_count : 1;
    LgList us = { NULL, 0, 0 }, rs = { NULL, 0, 0 };
    int64_t* ks = (int64_t*)malloc((nt ? nt : 1) * sizeof(int64_t));
    bool ok = true;
    for (size_t i = 0; i < nt && ok; i++) {
        const Expr* t = lg_head(ex, SYM_Plus) ? ex->data.function.args[i] : ex;
        if (!lg_mentions(t, var)) { lg_push(&rs, expr_copy((Expr*)t)); continue; }
        int64_t k = 1;
        const Expr* lg = t;
        if (lg_head(t, SYM_Times) && t->data.function.arg_count == 2
            && t->data.function.args[0]->type == EXPR_INTEGER) {
            k = t->data.function.args[0]->data.integer;
            lg = t->data.function.args[1];
        }
        ok = lg_head(lg, SYM_Log) && lg->data.function.arg_count == 1 && k != 0;
        if (!ok) break;
        const Expr* u = lg->data.function.args[0];
        Expr* tu = lg_ev(lg_fn1(SYM_Together, expr_copy((Expr*)u)));
        for (int side = 0; side < 2 && ok; side++) {
            Expr* pq = lg_ev(lg_fn2(SYM_PolynomialQ,
                lg_fn1(side ? SYM_Denominator : SYM_Numerator, expr_copy(tu)), expr_copy((Expr*)var)));
            ok = lg_sym(pq, SYM_True);
            expr_free(pq);
        }
        expr_free(tu);
        if (ok) { ks[us.n] = k; lg_push(&us, expr_copy((Expr*)u)); }
    }
    expr_free(ex);
    /* one Log is inverted exactly on the ordinary route */
    if (!ok || us.n < 2) { lg_free(&us); lg_free(&rs); free(ks); return NULL; }
    Expr* R = rs.n == 0 ? expr_new_integer(0)
            : lg_ev(expr_new_function(expr_new_symbol(SYM_Plus), rs.e, rs.n));
    free(rs.e);

    /* P: the numerator of A - E^-R B */
    LgList A = { NULL, 0, 0 }, B = { NULL, 0, 0 };
    for (size_t i = 0; i < us.n; i++) {
        int64_t k = ks[i];
        Expr* pw = lg_fn2(SYM_Power, expr_copy(us.e[i]), expr_new_integer(k > 0 ? k : -k));
        lg_push(k > 0 ? &A : &B, pw);
    }
    Expr* Ae = A.n ? expr_new_function(expr_new_symbol(SYM_Times), A.e, A.n) : expr_new_integer(1);
    Expr* Be = B.n ? expr_new_function(expr_new_symbol(SYM_Times), B.e, B.n) : expr_new_integer(1);
    free(A.e);
    free(B.e);
    Expr* ER = lg_fn2(SYM_Power, expr_new_symbol(SYM_E), lg_fn2(SYM_Times, expr_new_integer(-1), R));
    Expr* P = lg_ev(lg_fn1(SYM_Expand, lg_fn1(SYM_Numerator, lg_fn1(SYM_Together,
        lg_fn2(SYM_Plus, Ae, lg_fn2(SYM_Times, expr_new_integer(-1), lg_fn2(SYM_Times, ER, Be)))))));
    {
        Expr* pq = lg_ev(lg_fn2(SYM_PolynomialQ, expr_copy(P), expr_copy((Expr*)var)));
        ok = lg_sym(pq, SYM_True) && lg_mentions(P, var);
        expr_free(pq);
    }
    Expr* D = NULL;
    if (ok) {
        mth_msg_suppress_push();
        Expr* E = lg_ev(lg_fn2(SYM_Reduce, lg_fn2(SYM_Equal, P, expr_new_integer(0)),
                               expr_copy((Expr*)var)));
        P = NULL;
        if (!lg_head(E, SYM_Reduce) && !eval_is_inflight_unwind(E))
            D = lg_ev(lg_fn1(SYM_LogicalExpand, E));
        else
            expr_free(E);
        mth_msg_suppress_pop();
        ok = D != NULL;
    }
    expr_free(P);

    LgList out = { NULL, 0, 0 };
    size_t nb = !ok ? 0 : lg_head(D, SYM_Or) ? D->data.function.arg_count
              : lg_sym(D, SYM_False) ? 0 : 1;
    for (size_t b = 0; ok && b < nb; b++) {
        const Expr* br = lg_head(D, SYM_Or) ? D->data.function.args[b] : D;
        size_t na = lg_head(br, SYM_And) ? br->data.function.arg_count : 1;
        LgList pc = { NULL, 0, 0 };      /* conditions on the parameters */
        LgList dc = { NULL, 0, 0 };      /* domain of the logs */
        const Expr* val = NULL;
        bool alive = true;
        for (size_t i = 0; i < na && ok && alive; i++) {
            const Expr* a = lg_head(br, SYM_And) ? br->data.function.args[i] : br;
            if (lg_sym(a, SYM_True)) continue;
            bool rel = (lg_head(a, SYM_Equal) || lg_head(a, SYM_Unequal)) && a->data.function.arg_count == 2;
            if (rel && lg_head(a, SYM_Equal) && expr_eq(a->data.function.args[0], (Expr*)var)
                && !lg_mentions(a->data.function.args[1], var) && !val) {
                val = a->data.function.args[1];
                continue;
            }
            if (!rel || lg_mentions(a, var)) { ok = false; break; }
            Expr* q = lg_ev(lg_fn2(SYM_Plus, expr_copy(a->data.function.args[0]),
                lg_fn2(SYM_Times, expr_new_integer(-1), expr_copy(a->data.function.args[1]))));
            alive = lg_push_cond(&pc, lg_rel(lg_head(a, SYM_Equal), q));
            expr_free(q);
        }
        Expr* cond = NULL;               /* the equation itself on the branch */
        if (ok && alive && val) {
            Expr* rl = lg_fn1(SYM_List, lg_fn2(SYM_Rule, expr_copy((Expr*)var), expr_copy((Expr*)val)));
            Expr* rv = lg_ev(lg_fn2(SYM_ReplaceAll, expr_copy((Expr*)poly), expr_copy(rl)));
            ZeroTestResult zt = zero_test_decide(rv);
            if (zt == ZERO_TEST_FALSE && lg_count_params(rv, var) == 0) alive = false;
            else if (zt != ZERO_TEST_TRUE)
                cond = lg_fn2(SYM_Equal, expr_new_integer(0), lg_ev(lg_tidy_logs(rv)));
            expr_free(rv);
            for (size_t i = 0; i < us.n && alive; i++) alive = lg_domain(&dc, us.e[i], rl);
            expr_free(rl);
        } else if (ok && alive) {
            /* the variable is free: the parameters' values make the residual
             * free of it, or the branch is undecided */
            LgList rr = { NULL, 0, 0 };
            for (size_t i = 0; i < pc.n; i++) {
                const Expr* a = pc.e[i];
                if (lg_head(a, SYM_Equal) && (a->data.function.args[0]->type == EXPR_SYMBOL
                                              || lg_is_c(a->data.function.args[0])))
                    lg_push(&rr, lg_fn2(SYM_Rule, expr_copy(a->data.function.args[0]),
                                        expr_copy(a->data.function.args[1])));
            }
            Expr* rules = expr_new_function(expr_new_symbol(SYM_List), rr.e, rr.n);
            free(rr.e);
            Expr* res = lg_ev(lg_fn1(SYM_Simplify,
                lg_ev(lg_fn2(SYM_ReplaceAll, expr_copy((Expr*)poly), expr_copy(rules)))));
            if (lg_mentions(res, var)) ok = false;
            ZeroTestResult zt = ok ? zero_test_decide(res) : ZERO_TEST_UNKNOWN;
            if (ok && zt == ZERO_TEST_FALSE && lg_count_params(res, var) == 0) alive = false;
            else if (ok && zt != ZERO_TEST_TRUE) {
                /* solved for one parameter when that is unique */
                const Expr* ps[LG_MAX_PARAMS];
                size_t np = 0;
                lg_params(res, var, ps, &np, LG_MAX_PARAMS);
                for (size_t j = 0; j < np && !cond; j++) {
                    mth_msg_suppress_push();
                    Expr* s = lg_ev(lg_fn2(SYM_Solve, lg_fn2(SYM_Equal, expr_copy(res), expr_new_integer(0)),
                                           expr_copy((Expr*)ps[j])));
                    mth_msg_suppress_pop();
                    if (lg_head(s, SYM_List) && s->data.function.arg_count == 1
                        && lg_head(s->data.function.args[0], SYM_List)
                        && s->data.function.args[0]->data.function.arg_count == 1) {
                        const Expr* r = s->data.function.args[0]->data.function.args[0];
                        const Expr* w = r->data.function.args[1];
                        if (lg_head(r, SYM_Rule) && !lg_head(w, SYM_ConditionalExpression)
                            && lg_count_params(w, var) < np)
                            cond = lg_fn2(SYM_Equal, expr_copy((Expr*)ps[j]), expr_copy((Expr*)w));
                    }
                    expr_free(s);
                }
                if (cond) {
                    /* a parameter condition the solved one implies drops out */
                    Expr* sub = lg_fn1(SYM_List, lg_fn2(SYM_Rule, expr_copy(cond->data.function.args[0]),
                                                        expr_copy(cond->data.function.args[1])));
                    LgList keep = { NULL, 0, 0 };
                    for (size_t i = 0; i < pc.n && alive; i++) {
                        Expr* t = lg_ev(lg_fn2(SYM_ReplaceAll, expr_copy(pc.e[i]), expr_copy(sub)));
                        if (lg_sym(t, SYM_True)) { expr_free(t); continue; }
                        if (lg_sym(t, SYM_False)) { expr_free(t); alive = false; break; }
                        expr_free(t);
                        lg_push(&keep, expr_copy(pc.e[i]));
                    }
                    expr_free(sub);
                    lg_free(&pc);
                    pc = keep;
                } else {
                    cond = lg_fn2(SYM_Equal, expr_new_integer(0), expr_copy(res));
                }
            }
            expr_free(res);
            for (size_t i = 0; ok && i < us.n && alive; i++) alive = lg_domain(&dc, us.e[i], rules);
            expr_free(rules);
        }
        if (ok && alive) {
            LgList parts = { NULL, 0, 0 };
            for (size_t i = 0; i < dc.n; i++) lg_push_cond(&parts, expr_copy(dc.e[i]));
            for (size_t i = 0; i < pc.n; i++) lg_push_cond(&parts, expr_copy(pc.e[i]));
            if (cond) { lg_push(&parts, cond); cond = NULL; }
            if (val) lg_push(&parts, lg_fn2(SYM_Equal, expr_copy((Expr*)var), expr_copy((Expr*)val)));
            Expr* conj = parts.n == 0 ? expr_new_symbol(SYM_True)
                       : parts.n == 1 ? parts.e[0]
                       : expr_new_function(expr_new_symbol(SYM_And), parts.e, parts.n);
            free(parts.e);
            lg_push(&out, conj);
        }
        expr_free(cond);
        lg_free(&pc);
        lg_free(&dc);
    }
    expr_free(D);
    lg_free(&us);
    free(ks);
    if (!ok) { lg_free(&out); return NULL; }
    Expr* r = out.n == 0 ? expr_new_symbol(SYM_False)
            : out.n == 1 ? out.e[0]
            : expr_new_function(expr_new_symbol(SYM_Or), out.e, out.n);
    free(out.e);
    return lg_ev(r);
}
