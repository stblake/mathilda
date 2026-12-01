/*
 * dsolve_pde_char_n.c — DSolve`PDECharacteristics: first-order LINEAR PDEs in
 * n independent variables by the method of characteristics.
 *
 *     a1(x) w_{x1} + ... + an(x) w_{xn} + c(x) w == f(x),    x = (x1, ..., xn)
 *
 * with the coefficients free of w and of its derivatives (variable coefficients
 * allowed).  Polyanin's handbook, chapters 6.6-6.9, is this class.
 *
 *  1. The characteristic system dx1/a1 = ... = dxn/an is written with one
 *     variable x_k (the "parameter", chosen with the simplest coefficient a_k:
 *     a nonzero constant, else one depending on x_k only) as independent:
 *         x_j'(x_k) = a_j / a_k,   j != k.
 *     The ODE system cascade (decoupled, triangular, linear, ...) solves it,
 *     x_j = X_j(x_k; c_1, ..., c_{n-1}).
 *  2. Solving x_j == X_j for the constants gives n - 1 functionally independent
 *     first integrals xi_i(x) = c_i -- the characteristic invariants.
 *  3. Along a characteristic w obeys the linear ODE a_k w' + c w == f, solved by
 *     the integrating factor:
 *         w = mu^-1 (C[1][xi_1, ..., xi_{n-1}] + Integral(mu f / a_k)),
 *         mu = Exp[Integral(c / a_k)],
 *     each quadrature taken in x_k at fixed c_i and kept as a DEFINITE inert
 *     integral over a dummy when it is not elementary (ds_quadrature), so it
 *     stays correct after c_i -> xi_i(x).
 *
 * The answer is verified by back-substitution (dsolve_run_pde: the PDE with the
 * multi-argument arbitrary function pinned).  Cheap structural gates (order,
 * linearity, coefficient freeness: D on the placeholder residual) run before
 * the nested DSolve, Solve or Integrate; those run under CPU budgets.
 */
#include "dsolve_common.h"
#include "../sym_names.h"
#include "../eval.h"
#include "../sym_intern.h"
#include "../symtab.h"
#include "../attr.h"
#include "../parse.h"
#include "../zero_test.h"
#include "../message.h"
#include "../core.h"          /* leaf_count_internal */
#include "../common.h"        /* head_is */
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

int ds_poly_first_integrals(Expr* const* a, const char* const* vars, size_t n, int deg,
                            int secs, Expr** out, int maxout);

#define CHN_SYSTEM_SECS 6       /* the characteristic ODE system               */
#define CHN_SOLVE_SECS  4       /* inverting X_j for the constants             */
#define CHN_QUAD_SECS   3       /* each quadrature along a characteristic      */
#define CHN_SIMP_SECS   2       /* tidying each invariant                      */
#define CHN_FI_SECS     3       /* each polynomial first-integral ansatz       */

static Expr* ev(Expr* e) { return eval_and_free(e); }
static Expr* mul(Expr* a, Expr* b) { return ev(ds_call2(SYM_Times, a, b)); }
static Expr* add(Expr* a, Expr* b) { return ev(ds_call2(SYM_Plus, a, b)); }
static Expr* divide(Expr* a, Expr* b) {
    return ev(ds_call2(SYM_Times, a, ds_call2(SYM_Power, b, expr_new_integer(-1))));
}

/* CPU-budgeted, message-muted evaluation of `call` (consumed); NULL on timeout. */
static Expr* chn_budgeted(Expr* call, int secs) {
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* r = ev(expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained),
                 (Expr*[]){ call, expr_new_integer(secs),
                            expr_new_symbol(intern_symbol("$Aborted")) }, 3));
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    if (r && r->type == EXPR_SYMBOL && r->data.symbol.name == intern_symbol("$Aborted")) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* Does e mention any of the n variables? */
static bool chn_has_vars(const Expr* e, const DSolveProblem* P) {
    for (size_t i = 0; i < P->nind; i++) if (ds_contains(e, P->ind_names[i])) return true;
    return false;
}

/* The rule list {Y_j[t] -> X_j}: from a DSolve result {{...}, ...}, the first
 * branch's right sides, in Y order (owned array of n entries, NULL slots for
 * j == k); false when a function is missing or a right side still holds one. */
static bool chn_curves(const Expr* sol, const char* const* Y, size_t n, size_t k,
                       const char* t, Expr** X) {
    if (!head_is((Expr*)sol, SYM_List) || sol->data.function.arg_count < 1) return false;
    const Expr* br = sol->data.function.args[0];
    if (!head_is((Expr*)br, SYM_List)) return false;
    for (size_t j = 0; j < n; j++) X[j] = NULL;
    for (size_t r = 0; r < br->data.function.arg_count; r++) {
        const Expr* rule = br->data.function.args[r];
        if (!head_is((Expr*)rule, SYM_Rule) || rule->data.function.arg_count != 2) return false;
        const Expr* lhs = rule->data.function.args[0];
        if (lhs->type != EXPR_FUNCTION || lhs->data.function.head->type != EXPR_SYMBOL
            || lhs->data.function.arg_count != 1) return false;
        const Expr* a0 = lhs->data.function.args[0];
        if (a0->type != EXPR_SYMBOL || a0->data.symbol.name != t) return false;
        for (size_t j = 0; j < n; j++)
            if (j != k && lhs->data.function.head->data.symbol.name == Y[j] && !X[j])
                X[j] = expr_copy(rule->data.function.args[1]);
    }
    for (size_t j = 0; j < n; j++) {
        if (j == k) continue;
        if (!X[j]) return false;
        for (size_t i = 0; i < n; i++)
            if (i != k && ds_contains(X[j], Y[i])) return false;
    }
    return true;
}

static void chn_free_arr(Expr** a, size_t n) {
    for (size_t i = 0; i < n; i++) if (a[i]) expr_free(a[i]);
}

/* The characteristic curves by the ODE SYSTEM cascade: x_j'(t) = a_j/a_k,
 * solved with constants c_i (cs), then inverted for the constants -- the
 * invariants xi_i.  X[] and xi[] filled on success (owned); false otherwise
 * (anything filled is released by the caller). */
/* The principal branch of a Solve root: ConditionalExpression[e, cond] -> e.
 * Solve inverts a Log/Exp characteristic (U == Log[x + k]) under a branch
 * condition; the invariant built on e is checked, with the answer, by
 * back-substitution, so the condition is not needed to decide (consumes e). */
static Expr* chn_principal(Expr* e) {
    if (!e || !ds_contains(e, SYM_ConditionalExpression)) return e;
    Expr* rule = parse_expression("ConditionalExpression[DSolve`chE_, _] :> DSolve`chE");
    return eval_and_free(ds_call2(SYM_ReplaceAll, e, rule));
}

static bool chn_cascade_curves(const DSolveProblem* P, Expr* const* a, size_t n, int k,
                               size_t m, const char* t, const char* const* cs,
                               Expr** X, Expr** xi) {
    bool ok;
    /* ---- 2. the characteristic curves x_j = X_j(t; c) ---- */
    const char* Y[DS_PDE_MAXIND];
    for (size_t j = 0; j < n; j++) {
        char buf[48];
        snprintf(buf, sizeof buf, "DSolve`chY%zu", j + 1);
        Y[j] = intern_symbol(buf);
    }
    /* x_j -> Y_j[t] for j != k */
    Expr* toY[DS_PDE_MAXIND] = { NULL };
    Expr** eqs = malloc(m * sizeof(Expr*));
    Expr** fun = malloc(m * sizeof(Expr*));
    size_t q = 0;
    for (size_t j = 0; j < n; j++) {
        if (j == (size_t)k) continue;
        toY[j] = ds_call1(Y[j], expr_new_symbol(t));
    }
    for (size_t j = 0; j < n; j++) {
        if (j == (size_t)k) continue;
        Expr* rhs = divide(expr_copy(a[j]), expr_copy(a[k]));
        for (size_t i = 0; i < n; i++)
            if (i != (size_t)k) rhs = ds_subst(rhs, expr_new_symbol(P->ind_names[i]), expr_copy(toY[i]));
        eqs[q] = ds_call2(SYM_Equal, ds_make_funcapp(Y[j], 1, t), rhs);
        fun[q] = expr_copy(toY[j]);
        q++;
    }
    const char* chC = intern_symbol("DSolve`chC");
    Expr* dcall = expr_new_function(expr_new_symbol(SYM_DSolve), (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_List), eqs, m),
        expr_new_function(expr_new_symbol(SYM_List), fun, m),
        expr_new_symbol(t),
        ds_call2(SYM_Rule, expr_new_symbol(SYM_GeneratedParameters), expr_new_symbol(chC)) }, 4);
    free(eqs); free(fun);
    for (size_t j = 0; j < n; j++) if (toY[j]) expr_free(toY[j]);
    Expr* sol = chn_budgeted(dcall, CHN_SYSTEM_SECS);
    ok = sol && chn_curves(sol, Y, n, (size_t)k, t, X);
    if (sol) expr_free(sol);

    /* the constants chC[i] -> plain symbols c_i; exactly m of them */
    if (ok) {
        for (size_t j = 0; j < n; j++) {
            if (!X[j]) continue;
            for (size_t i = 0; i < m; i++)
                X[j] = ds_subst(X[j], ds_call1(chC, expr_new_integer((int64_t)i + 1)),
                                expr_new_symbol(cs[i]));
            if (ds_contains(X[j], chC)) ok = false;
        }
        for (size_t i = 0; i < m && ok; i++) {
            bool seen = false;
            for (size_t j = 0; j < n && !seen; j++) if (X[j] && ds_contains(X[j], cs[i])) seen = true;
            if (!seen) ok = false;
        }
    }

    /* ---- 3. invariants: solve x_j == X_j for the constants ---- */
    if (ok) {
        Expr** se = malloc(m * sizeof(Expr*));
        Expr** sv = malloc(m * sizeof(Expr*));
        q = 0;
        for (size_t j = 0; j < n; j++) {
            if (j == (size_t)k) continue;
            se[q] = ds_call2(SYM_Equal, expr_new_symbol(P->ind_names[j]), expr_copy(X[j]));
            sv[q] = expr_new_symbol(cs[q]);
            q++;
        }
        Expr* scall = ds_call2(SYM_Solve, expr_new_function(expr_new_symbol(SYM_List), se, m),
                               expr_new_function(expr_new_symbol(SYM_List), sv, m));
        free(se); free(sv);
        Expr* ss = chn_budgeted(scall, CHN_SOLVE_SECS);
        ok = ss && head_is(ss, SYM_List) && ss->data.function.arg_count >= 1
             && head_is(ss->data.function.args[0], SYM_List);
        if (ok) {
            const Expr* br = ss->data.function.args[0];
            for (size_t r = 0; r < br->data.function.arg_count; r++) {
                const Expr* rule = br->data.function.args[r];
                if (!head_is((Expr*)rule, SYM_Rule)) continue;
                const Expr* l = rule->data.function.args[0];
                for (size_t i = 0; i < m; i++)
                    if (l->type == EXPR_SYMBOL && l->data.symbol.name == cs[i] && !xi[i])
                        xi[i] = chn_principal(expr_copy(rule->data.function.args[1]));
            }
            for (size_t i = 0; i < m && ok; i++) {
                if (!xi[i]) { ok = false; break; }
                for (size_t j = 0; j < m; j++) if (ds_contains(xi[i], cs[j])) ok = false;
                if (ds_contains(xi[i], SYM_ConditionalExpression)) ok = false;
            }
        }
        if (ss) expr_free(ss);
        /* tidy each invariant (a presentation step; the verifier checks the answer) */
        for (size_t i = 0; i < m && ok; i++) {
            Expr* sm = chn_budgeted(ds_call1(SYM_Simplify, expr_copy(xi[i])), CHN_SIMP_SECS);
            if (sm) {
                if (leaf_count_internal(sm, true) <= leaf_count_internal(xi[i], true)) { expr_free(xi[i]); xi[i] = sm; }
                else expr_free(sm);
            }
        }
    }
    return ok;
}

/* m polynomial first integrals of the characteristic field (degree 1, then
 * 2), or 0: pfi[] filled (owned) only when all m are found. */
/* Each xi_i is an exact invariant of the field: sum_j a_j d xi_i/d x_j == 0.
 * The cascade's inverted curves can come from a Solve branch (a principal-branch
 * root, an elimination through Sqrt) on which xi is not constant along the
 * characteristics; such a set is refused here, so the next source (polynomial
 * integrals) gets its turn instead of the whole method declining at the
 * verifier.  Only a decided non-zero refuses. */
static bool chn_invariants_hold(Expr* const* a, const DSolveProblem* P, Expr* const* xi, size_t m) {
    for (size_t i = 0; i < m; i++) {
        Expr* L = expr_new_integer(0);
        for (size_t j = 0; j < P->nind; j++)
            L = ds_call2(SYM_Plus, L, ds_call2(SYM_Times, expr_copy(a[j]),
                    ds_d(expr_copy(xi[i]), expr_new_symbol(P->ind_names[j]))));
        L = eval_and_free(ds_call1(SYM_Together, L));
        /* refuse only a DECIDED non-zero: opaque constants (f[0], f[1]) leave
         * zero_test undecided on a true invariant, and the verifier judges the
         * answer anyway */
        bool bad = !ds_is_zero(L) && zero_test_decide(L) == ZERO_TEST_FALSE;
        expr_free(L);
        if (bad) return false;
    }
    return true;
}

static int chn_poly_ints(Expr* const* a, const DSolveProblem* P, size_t m, Expr** pfi) {
    size_t n = P->nind;
    int np = ds_poly_first_integrals(a, P->ind_names, n, 1, CHN_FI_SECS, pfi, (int)m);
    if ((size_t)np < m) {
        chn_free_arr(pfi, (size_t)np);
        np = ds_poly_first_integrals(a, P->ind_names, n, 2, CHN_FI_SECS, pfi, (int)m);
    }
    if ((size_t)np < m) { chn_free_arr(pfi, (size_t)np); return 0; }
    return np;
}

/* The curves from m first integrals F_i: Solve[{F_i == c_i}, {x_j, j != k}],
 * first branch (the verifier judges the answer); the invariants are the F_i.
 * pfi[] consumed into xi[] on success. */
static bool chn_integral_curves(const DSolveProblem* P, size_t n, int k, size_t m,
                                const char* const* cs, Expr** pfi, Expr** X, Expr** xi) {
    Expr** se = malloc(m * sizeof(Expr*));
    Expr** sv = malloc(m * sizeof(Expr*));
    size_t q = 0;
    for (size_t i = 0; i < m; i++)
        se[i] = ds_call2(SYM_Equal, expr_copy(pfi[i]), expr_new_symbol(cs[i]));
    for (size_t j = 0; j < n; j++)
        if (j != (size_t)k) sv[q++] = expr_new_symbol(P->ind_names[j]);
    Expr* ss = chn_budgeted(ds_call2(SYM_Solve, expr_new_function(expr_new_symbol(SYM_List), se, m),
                                     expr_new_function(expr_new_symbol(SYM_List), sv, m)),
                            CHN_SOLVE_SECS);
    free(se); free(sv);
    bool ok = ss && head_is(ss, SYM_List) && ss->data.function.arg_count >= 1
              && head_is(ss->data.function.args[0], SYM_List);
    if (ok) {
        const Expr* br = ss->data.function.args[0];
        for (size_t r = 0; r < br->data.function.arg_count; r++) {
            const Expr* rule = br->data.function.args[r];
            if (!head_is((Expr*)rule, SYM_Rule)) continue;
            const Expr* l = rule->data.function.args[0];
            for (size_t j = 0; j < n; j++)
                if (j != (size_t)k && l->type == EXPR_SYMBOL
                    && l->data.symbol.name == P->ind_names[j] && !X[j])
                    X[j] = chn_principal(expr_copy(rule->data.function.args[1]));
        }
        for (size_t j = 0; j < n && ok; j++) {
            if (j == (size_t)k) continue;
            if (!X[j] || ds_contains(X[j], SYM_ConditionalExpression)) { ok = false; break; }
            for (size_t i = 0; i < n; i++)
                if (i != (size_t)k && ds_contains(X[j], P->ind_names[i])) ok = false;
        }
    }
    if (ss) expr_free(ss);
    if (ok) for (size_t i = 0; i < m; i++) { xi[i] = pfi[i]; pfi[i] = NULL; }
    return ok;
}

/* Is the characteristic system x_j' = a_j/a_k (j != k) TRIANGULAR -- can its
 * equations be ordered so each right side involves only t = x_k, its own x_j
 * and x_i solved earlier?  Then the ODE system cascade solves it equation by
 * equation, with the natural invariants (y/x^a, y - a x^2/2); otherwise the
 * equations are coupled (x' = a z, z' = b y). */
static bool chn_triangular(Expr* const* a, const DSolveProblem* P, size_t k) {
    size_t n = P->nind;
    bool dep[DS_PDE_MAXIND][DS_PDE_MAXIND] = { { false } };
    for (size_t j = 0; j < n; j++) {
        if (j == k) continue;
        for (size_t i = 0; i < n; i++)
            if (i != k && i != j && (ds_contains(a[j], P->ind_names[i]) || ds_contains(a[k], P->ind_names[i])))
                dep[j][i] = true;
    }
    bool done[DS_PDE_MAXIND] = { false };
    done[k] = true;
    for (size_t round = 0; round < n; round++) {
        bool progress = false;
        for (size_t j = 0; j < n; j++) {
            if (done[j]) continue;
            bool ready = true;
            for (size_t i = 0; i < n && ready; i++) if (dep[j][i] && !done[i]) ready = false;
            if (ready) { done[j] = true; progress = true; }
        }
        if (!progress) break;
    }
    for (size_t j = 0; j < n; j++) if (!done[j]) return false;
    return true;
}

/* The parameter x_k of the characteristics: a nonzero constant coefficient,
 * else one in its own variable only, else any nonzero one; -1 if all vanish.
 * *nz counts the nonzero coefficients. */
static int chn_pick_param(Expr* const* a, const DSolveProblem* P, int* nz) {
    size_t n = P->nind;
    int k = -1, own = -1, any = -1;
    *nz = 0;
    for (size_t i = 0; i < n; i++) {
        if (ds_is_zero(a[i])) continue;
        (*nz)++;
        if (any < 0) any = (int)i;
        bool cst = !chn_has_vars(a[i], P);
        if (cst && k < 0) k = (int)i;
        if (own < 0) {
            bool o = true;
            for (size_t j = 0; j < n && o; j++)
                if (j != i && ds_contains(a[i], P->ind_names[j])) o = false;
            if (o) own = (int)i;
        }
    }
    return k >= 0 ? k : (own >= 0 ? own : any);
}

/* The n - 1 functionally independent invariants of the vector field
 * a_1 d/dx_1 + ... + a_n d/dx_n (a, vars borrowed) -- the first integrals of
 * its characteristic system, by the same two sources as the PDE method below.
 * Used for Lagrange's quasilinear method, where the field lives on (x, y, u).
 * Returns the count (n - 1) with xi[] filled (owned), or 0. */
int ds_char_invariants(Expr* const* a, const char* const* vars, size_t n, Expr** xi) {
    if (n < 2 || n > DS_PDE_MAXIND) return 0;
    DSolveProblem Q;
    memset(&Q, 0, sizeof Q);
    Q.nind = n;
    Q.ind_names = (const char**)vars;
    int nz = 0;
    int k = chn_pick_param(a, &Q, &nz);
    if (k < 0 || nz < 2) return 0;
    size_t m = n - 1;
    const char* cs[DS_PDE_MAXIND];
    for (size_t i = 0; i < m; i++) {
        char buf[48];
        snprintf(buf, sizeof buf, "DSolve`chc%zu", i + 1);
        cs[i] = intern_symbol(buf);
    }
    bool tri = chn_triangular(a, &Q, (size_t)k);
    for (int attempt = 0; attempt < 2; attempt++) {
        bool use_ints = (attempt == 0) != tri;
        for (size_t i = 0; i < m; i++) xi[i] = NULL;
        if (use_ints) {
            if (chn_poly_ints(a, &Q, m, xi)) return (int)m;
        } else {
            Expr* X[DS_PDE_MAXIND] = { NULL };
            bool ok = chn_cascade_curves(&Q, a, n, k, m, vars[k], cs, X, xi);
            chn_free_arr(X, n);
            if (ok) return (int)m;
            chn_free_arr(xi, m);
        }
    }
    for (size_t i = 0; i < m; i++) xi[i] = NULL;
    return 0;
}

Expr** dsolve_pde_char_n_solve(DSolveProblem* P) {
    if (!P->is_pde || P->nfun != 1 || P->neq != 1) return NULL;
    size_t n = P->nind;
    if (n < 2 || n > DS_PDE_MAXIND) return NULL;
    if (ds_pde_order(P->eq_residuals[0], P) != 1) return NULL;

    /* ---- 1. cheap structural gate on the placeholder residual ---- */
    const char* U = intern_symbol("DSolve`pdeU");
    const char* p[DS_PDE_MAXIND];
    int e[DS_PDE_MAXIND] = { 0 };
    for (size_t i = 0; i < n; i++) { e[i] = 1; p[i] = ds_pde_dsym(e, n); e[i] = 0; }
    Expr* R = ds_pde_placeholders(expr_copy(P->eq_residuals[0]), P, 1, U);
    /* the unknown must not survive outside the placeholders (u[x, 0], u[y, x]) */
    if (ds_contains(R, P->fun_names[0])) { expr_free(R); return NULL; }
    Expr* a[DS_PDE_MAXIND] = { NULL };
    bool ok = true;
    for (size_t i = 0; i < n; i++) a[i] = ds_d(expr_copy(R), expr_new_symbol(p[i]));
    Expr* c = ds_d(expr_copy(R), expr_new_symbol(U));
    for (size_t i = 0; i <= n && ok; i++) {
        const Expr* q = i < n ? a[i] : c;
        if (ds_contains(q, U)) ok = false;
        for (size_t j = 0; j < n && ok; j++) if (ds_contains(q, p[j])) ok = false;
    }
    Expr* f = NULL;
    if (ok) {
        Expr* R0 = expr_copy(R);
        for (size_t i = 0; i < n; i++) R0 = ds_subst(R0, expr_new_symbol(p[i]), expr_new_integer(0));
        R0 = ds_subst(R0, expr_new_symbol(U), expr_new_integer(0));
        f = mul(expr_new_integer(-1), R0);
    }
    expr_free(R);
    int k = -1, nz = 0;
    if (ok) k = chn_pick_param(a, P, &nz);
    /* at least two derivatives: one alone is an ODE in that variable */
    if (!ok || k < 0 || nz < 2) {
        for (size_t i = 0; i < n; i++) expr_free(a[i]);
        expr_free(c); if (f) expr_free(f);
        return NULL;
    }
    const char* t = P->ind_names[k];
    size_t m = n - 1;

    /* ---- 2. the characteristic curves and invariants, from two sources:
     *  (i)  the ODE SYSTEM cascade on x_j' = a_j/a_k, inverted for the constants;
     *  (ii) POLYNOMIAL first integrals (integrable combinations,
     *       dsolve_pde_firstint.c; a linear solve, ~0.01 s), which close COUPLED
     *       systems the cascade cannot separate (Polyanin 6.6.1.10-20).
     * A triangular system tries (i) first, for its natural invariants; a coupled
     * one tries (ii) first.  With n - 1 integrals a homogeneous equation is
     * answered directly; otherwise they are solved for the curves. ---- */
    Expr* X[DS_PDE_MAXIND] = { NULL };
    Expr* xi[DS_PDE_MAXIND] = { NULL };
    Expr* pfi[DS_PDE_MAXIND] = { NULL };
    const char* cs[DS_PDE_MAXIND];
    for (size_t i = 0; i < m; i++) {
        char buf[48];
        snprintf(buf, sizeof buf, "DSolve`chc%zu", i + 1);
        cs[i] = intern_symbol(buf);
    }
    bool homog = ds_is_zero(c) && ds_is_zero(f);
    bool tri = chn_triangular(a, P, (size_t)k);
    ok = false;
    for (int attempt = 0; attempt < 2 && !ok; attempt++) {
        bool use_ints = (attempt == 0) != tri;
        chn_free_arr(X, n); chn_free_arr(xi, m);
        for (size_t j = 0; j < n; j++) { X[j] = NULL; xi[j] = NULL; }
        if (use_ints) {
            if (!chn_poly_ints(a, P, m, pfi)) continue;
            if (homog) {
                Expr** args = malloc(m * sizeof(Expr*));
                for (size_t i = 0; i < m; i++) args[i] = pfi[i];
                Expr* body = ds_arb_fn(1, args, m);
                free(args);
                for (size_t i = 0; i < n; i++) expr_free(a[i]);
                expr_free(c); expr_free(f);
                Expr** bodies = malloc(sizeof(Expr*));
                bodies[0] = body;
                return bodies;
            }
            ok = chn_integral_curves(P, n, k, m, cs, pfi, X, xi);
            chn_free_arr(pfi, m);
            for (size_t i = 0; i < m; i++) pfi[i] = NULL;
        } else {
            ok = chn_cascade_curves(P, a, n, k, m, t, cs, X, xi)
              && chn_invariants_hold(a, P, xi, m);
        }
    }

    /* ---- 4. w along the characteristic: a_k w' + c w == f ---- */
    Expr* body = NULL;
    if (ok) {
        Expr* along_c = divide(expr_copy(c), expr_copy(a[k]));
        Expr* along_f = divide(expr_copy(f), expr_copy(a[k]));
        for (size_t j = 0; j < n; j++) {
            if (!X[j]) continue;
            along_c = ds_subst(along_c, expr_new_symbol(P->ind_names[j]), expr_copy(X[j]));
            along_f = ds_subst(along_f, expr_new_symbol(P->ind_names[j]), expr_copy(X[j]));
        }
        Expr* mu = NULL;
        if (ds_is_zero(along_c)) { expr_free(along_c); mu = expr_new_integer(1); }
        else mu = ev(ds_call1(SYM_Exp, ds_quadrature(along_c, t, CHN_QUAD_SECS)));
        Expr** args = malloc(m * sizeof(Expr*));
        for (size_t i = 0; i < m; i++) args[i] = expr_new_symbol(cs[i]);
        Expr* inner = ds_arb_fn(1, args, m);
        free(args);
        if (!ds_is_zero(along_f))
            inner = add(inner, ds_quadrature(mul(expr_copy(mu), along_f), t, CHN_QUAD_SECS));
        else expr_free(along_f);
        body = divide(inner, mu);
        /* constants -> invariants */
        for (size_t i = 0; i < m; i++) body = ds_subst(body, expr_new_symbol(cs[i]), expr_copy(xi[i]));
        /* tidy the exponent and the quadratures (kept only when smaller; the
         * verifier checks whichever form is returned) */
        Expr* sm = chn_budgeted(ds_call1(SYM_Simplify, expr_copy(body)), CHN_SIMP_SECS);
        if (sm) {
            if (!ds_contains(sm, SYM_ConditionalExpression)
                && leaf_count_internal(sm, true) < leaf_count_internal(body, true)) {
                expr_free(body); body = sm;
            } else expr_free(sm);
        }
    }

    for (size_t i = 0; i < n; i++) expr_free(a[i]);
    expr_free(c); expr_free(f);
    chn_free_arr(X, n);
    chn_free_arr(xi, m);
    if (!body) return NULL;
    Expr** bodies = malloc(sizeof(Expr*));
    bodies[0] = body;
    return bodies;
}

static Expr* builtin_dsolve_pde_char_n(Expr* res) {
    return dsolve_method_builtin_pde(res, dsolve_pde_char_n_solve);
}

void dsolve_pde_char_n_init(void) {
    symtab_add_builtin("DSolve`PDECharacteristics", builtin_dsolve_pde_char_n);
    symtab_get_def("DSolve`PDECharacteristics")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("DSolve`PDECharacteristics",
        "DSolve`PDECharacteristics[eqn, w, {x1, ..., xn}] solves a first-order linear "
        "PDE a1 w_{x1} + ... + an w_{xn} + c w == f with variable coefficients "
        "(free of w) by the method of characteristics: the system dx_j/dx_k = "
        "a_j/a_k is solved by the ODE system cascade, its n - 1 first integrals "
        "xi_i are the characteristic invariants, and w = mu^-1 (C[1][xi_1, ..., "
        "xi_{n-1}] + Integral(mu f/a_k)) with mu = Exp[Integral(c/a_k)] along a "
        "characteristic; a non-elementary quadrature is kept as a definite "
        "Inactive[Integrate] over K[1].  Verified by back-substitution.  Declines "
        "nonlinear or quasilinear equations and characteristic systems the ODE "
        "cascade does not solve explicitly.");
}
