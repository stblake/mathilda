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
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

int ds_poly_first_integrals(Expr* const* a, const char* const* vars, size_t n, int deg,
                            int secs, Expr** out, int maxout);

#define CHN_SYSTEM_SECS 6       /* the characteristic ODE system               */
#define CHN_SOLVE_SECS  4       /* inverting X_j for the constants             */
#define CHN_QUAD_SECS   3       /* each quadrature along a characteristic      */
#define CHN_SIMP_SECS   2       /* tidying each invariant                      */
#define CHN_FI_SECS     3       /* each polynomial first-integral ansatz       */
#define CHN_SCALAR_SECS 3       /* each scalar ODE of the sequential fallback   */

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
/* e with every INDEFINITE inert quadrature in the parameter t,
 * Inactive[Integrate][g(t, C), t], rewritten as the definite
 * Inactive[Integrate][g(K[1], C), {K[1], 1, t}] (ds_inert_definite).  A curve
 * z = C2 + Inactive[Integrate][f[t, b t/a + C1], t] (an arbitrary f in a
 * coefficient, Polyanin 6.6.25) is inverted for its constants and C1 -> xi is
 * substituted: in the indefinite form that substitution lands inside the
 * integrand, whose t is the integration variable -- an invalid step; over the
 * dummy K[1] it is a valid one, and D's Leibniz rule differentiates it. */
static Expr* chn_definite_inert(const Expr* e, const char* t) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const Expr* h = e->data.function.head;
    /* Inactive[Integrate][g, v] or an active Integrate[g, v] left unevaluated
     * (an implicit scalar answer carries those: -Integrate[f[x, b x/a + C1], x]
     * + Integrate[1/g[z], z]); v == t, or any symbol when t is NULL */
    bool inert = head_is((Expr*)h, SYM_Inactive) && h->data.function.arg_count == 1
        && h->data.function.args[0]->type == EXPR_SYMBOL
        && h->data.function.args[0]->data.symbol.name == SYM_Integrate;
    bool active = h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Integrate;
    if ((inert || active) && e->data.function.arg_count == 2
        && e->data.function.args[1]->type == EXPR_SYMBOL
        && (!t || e->data.function.args[1]->data.symbol.name == t)) {
        const char* v = e->data.function.args[1]->data.symbol.name;
        Expr* g = chn_definite_inert(e->data.function.args[0], t);
        return ds_inert_definite(g, v, expr_new_symbol(v));
    }
    size_t n = e->data.function.arg_count;
    Expr** args = mth_xmalloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) args[i] = chn_definite_inert(e->data.function.args[i], t);
    Expr* r = expr_new_function(chn_definite_inert(h, t), args, n);
    free(args);
    return r;
}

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
                X[j] = chn_definite_inert(rule->data.function.args[1], t);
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
 * condition (and the 2 Pi I C[k] of a Log branch set to 0: the cascade names
 * its own constants DSolve`chC, so a C[k] here is Solve's); the invariant built on e is checked, with the answer, by
 * back-substitution, so the condition is not needed to decide (consumes e). */
static Expr* chn_principal(Expr* e) {
    if (!e || !ds_contains(e, SYM_ConditionalExpression)) return e;
    Expr* rule = parse_expression("ConditionalExpression[DSolve`chE_, _] :> (DSolve`chE /. C[_Integer] -> 0)");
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
    Expr** eqs = mth_xmalloc(m * sizeof(Expr*));
    Expr** fun = mth_xmalloc(m * sizeof(Expr*));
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
        Expr** se = mth_xmalloc(m * sizeof(Expr*));
        Expr** sv = mth_xmalloc(m * sizeof(Expr*));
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
        bool bad = false;
        if (!ds_is_zero(L)) {
            ZeroTestResult z = zero_test_decide(L);
            if (z == ZERO_TEST_FALSE) bad = true;
            else if (z != ZERO_TEST_TRUE) {
                /* Undecided: an invariant valid on one region only (a Solve
                 * root through a principal Sqrt, Solve::nongen) is not zero
                 * at a generic point, which PossibleZeroQ's sampling sees; a
                 * true invariant is zero identically, opaque constants too. */
                Expr* pz = eval_and_free(ds_call1(SYM_PossibleZeroQ, expr_copy(L)));
                bad = pz && pz->type == EXPR_SYMBOL && pz->data.symbol.name == SYM_False;
                expr_free(pz);
            }
        }
        expr_free(L);
        if (bad) return false;
    }
    return true;
}

static int chn_poly_ints(Expr* const* a, const DSolveProblem* P, size_t m, Expr** pfi) {
    size_t n = P->nind;
    /* degree 1, 2, then 3: x y z beside a quadratic closes the Euler-type fields
     * x (b y - c z) w_x + y (c z - a x) w_y + z (a x - b y) w_z (Polyanin 6.6.2.24,
     * 6.6.3.4).  The ansatz at degree 3 in three variables has 19 unknowns, a
     * linear solve well inside the budget. */
    int np = 0;
    for (int deg = 1; deg <= 3 && (size_t)np < m; deg++) {
        if (deg > 1) chn_free_arr(pfi, (size_t)np);
        np = ds_poly_first_integrals(a, P->ind_names, n, deg, CHN_FI_SECS, pfi, (int)m);
    }
    if ((size_t)np < m) { chn_free_arr(pfi, (size_t)np); return 0; }
    return np;
}

/* The curves from m first integrals F_i: Solve[{F_i == c_i}, {x_j, j != k}],
 * first branch (the verifier judges the answer); the invariants are the F_i.
 * pfi[] consumed into xi[] on success. */
static bool chn_integral_curves(const DSolveProblem* P, size_t n, int k, size_t m,
                                const char* const* cs, Expr** pfi, Expr** X, Expr** xi) {
    Expr** se = mth_xmalloc(m * sizeof(Expr*));
    Expr** sv = mth_xmalloc(m * sizeof(Expr*));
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
    /* dependencies of the RATIO x_j' = a_j/a_k (Together cancels a common factor,
     * so (u, -u, u^2 + (x+y)^2) is judged as (1, -1, ...)) */
    bool dep[DS_PDE_MAXIND][DS_PDE_MAXIND] = { { false } };
    for (size_t j = 0; j < n; j++) {
        if (j == k) continue;
        Expr* r = eval_and_free(ds_call1(SYM_Together, divide(expr_copy(a[j]), expr_copy(a[k]))));
        for (size_t i = 0; i < n; i++)
            if (i != k && i != j && ds_contains(r, P->ind_names[i])) dep[j][i] = true;
        expr_free(r);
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

/* The parameter x_k of the characteristics, judged on the RATIO system
 * x_j' = a_j/a_k (Together cancels a common factor: the field (u, -u, u^2 + ...)
 * of a quasilinear equation is (1, -1, ...) after dividing by u), not on the
 * raw coefficients.  Score, highest first: a triangular ratio system (solvable
 * one equation at a time); then the number of ratios free of every variable
 * but their own; then a constant a_k.  pde-70's field (y, -x, E^u) picked u
 * under the old rule ("a coefficient free of the others") -- a coupled system
 * that ran past 15 s -- where x gives the triangular y' = -x/y, u' = E^u/y.
 * *nz counts the nonzero coefficients; -1 if all vanish. */
static int chn_pick_param(Expr* const* a, const DSolveProblem* P, int* nz) {
    size_t n = P->nind;
    int best = -1, bscore = -1;
    *nz = 0;
    for (size_t i = 0; i < n; i++) if (!ds_is_zero(a[i])) (*nz)++;
    for (size_t k = 0; k < n; k++) {
        if (ds_is_zero(a[k])) continue;
        int own = 0;
        for (size_t j = 0; j < n; j++) {
            if (j == k) continue;
            Expr* r = eval_and_free(ds_call1(SYM_Together, divide(expr_copy(a[j]), expr_copy(a[k]))));
            bool o = true;
            for (size_t i = 0; i < n && o; i++)
                if (i != j && i != k && ds_contains(r, P->ind_names[i])) o = false;
            if (o) own++;
            expr_free(r);
        }
        int score = (chn_triangular(a, P, k) ? 1000 : 0) + 10 * own + (chn_has_vars(a[k], P) ? 0 : 1);
        if (score > bscore) { bscore = score; best = (int)k; }
    }
    return best;
}

/* The previous rule: a nonzero constant coefficient, else one in its own
 * variable only, else any nonzero one. */
static int chn_pick_legacy(Expr* const* a, const DSolveProblem* P) {
    size_t n = P->nind;
    int k = -1, own = -1, any = -1;
    for (size_t i = 0; i < n; i++) {
        if (ds_is_zero(a[i])) continue;
        if (any < 0) any = (int)i;
        if (k < 0 && !chn_has_vars(a[i], P)) k = (int)i;
        if (own < 0) {
            bool o = true;
            for (size_t j = 0; j < n && o; j++)
                if (j != i && ds_contains(a[i], P->ind_names[j])) o = false;
            if (o) own = (int)i;
        }
    }
    return k >= 0 ? k : (own >= 0 ? own : any);
}

/* The two parameters to try: the scored one, then the previous rule's when it
 * differs (k[1] == -1 otherwise). */
static void chn_pick_params(Expr* const* a, const DSolveProblem* P, int* nz, int* k) {
    k[0] = chn_pick_param(a, P, nz);
    int l = k[0] >= 0 ? chn_pick_legacy(a, P) : -1;
    k[1] = (l >= 0 && l != k[0]) ? l : -1;
}

/* The n - 1 functionally independent invariants of the vector field
 * a_1 d/dx_1 + ... + a_n d/dx_n (a, vars borrowed) -- the first integrals of
 * its characteristic system, by the same two sources as the PDE method below.
 * Used for Lagrange's quasilinear method, where the field lives on (x, y, u).
 * Returns the count (n - 1) with xi[] filled (owned), or 0. */
static bool chn_sequential_curves(const DSolveProblem* P, Expr* const* a, size_t n, int k, size_t m,
                                  const char* t, const char* const* cs, const Expr* c, const Expr* f,
                                  Expr** X, Expr** xi);
int ds_char_invariants(Expr* const* a, const char* const* vars, size_t n, Expr** xi) {
    if (n < 2 || n > DS_PDE_MAXIND) return 0;
    DSolveProblem Q;
    memset(&Q, 0, sizeof Q);
    Q.nind = n;
    Q.ind_names = (const char**)vars;
    int nz = 0, kk[2] = { -1, -1 };
    chn_pick_params(a, &Q, &nz, kk);
    if (kk[0] < 0 || nz < 2) return 0;
    size_t m = n - 1;
    const char* cs[DS_PDE_MAXIND];
    for (size_t i = 0; i < m; i++) {
        char buf[48];
        snprintf(buf, sizeof buf, "DSolve`chc%zu", i + 1);
        cs[i] = intern_symbol(buf);
    }
    /* the scored parameter, then the previous rule's (chn_pick_params) */
    for (int pk = 0; pk < 2 && kk[pk] >= 0; pk++) {
        int k = kk[pk];
        bool tri = chn_triangular(a, &Q, (size_t)k);
        for (int attempt = 0; attempt < 2; attempt++) {
            bool use_ints = (attempt == 0) != tri;
            for (size_t i = 0; i < m; i++) xi[i] = NULL;
            if (use_ints) {
                if (chn_poly_ints(a, &Q, m, xi)) return (int)m;
            } else {
                Expr* X[DS_PDE_MAXIND] = { NULL };
                bool ok = chn_cascade_curves(&Q, a, n, k, m, vars[k], cs, X, xi)
                       && chn_invariants_hold(a, &Q, xi, m);
                if (!ok && tri) {          /* one equation at a time (implicit solutions) */
                    chn_free_arr(X, n); chn_free_arr(xi, m);
                    for (size_t j = 0; j < n; j++) { X[j] = NULL; xi[j] = NULL; }
                    Expr* zero = expr_new_integer(0);
                    ok = chn_sequential_curves(&Q, a, n, k, m, vars[k], cs, zero, zero, X, xi)
                      && chn_invariants_hold(a, &Q, xi, m);
                    expr_free(zero);
                }
                chn_free_arr(X, n);
                if (ok) return (int)m;
                chn_free_arr(xi, m);
            }
        }
    }
    for (size_t i = 0; i < m; i++) xi[i] = NULL;
    return 0;
}

/* The first solution's value of a Solve for constant `cst`, on its principal
 * branch (chn_principal), when free of `cst`; else NULL.  eq consumed. */
static Expr* chn_solve_for(Expr* eq, const char* cst) {
    Expr* sv = chn_budgeted(ds_call2(SYM_Solve, eq, expr_new_symbol(cst)), CHN_SOLVE_SECS);
    Expr* v = NULL;
    if (sv && head_is(sv, SYM_List) && sv->data.function.arg_count >= 1
        && head_is(sv->data.function.args[0], SYM_List)) {
        const Expr* br = sv->data.function.args[0];
        for (size_t r = 0; r < br->data.function.arg_count && !v; r++) {
            const Expr* rule = br->data.function.args[r];
            if (head_is((Expr*)rule, SYM_Rule) && rule->data.function.args[0]->type == EXPR_SYMBOL
                && rule->data.function.args[0]->data.symbol.name == cst)
                v = chn_principal(expr_copy(rule->data.function.args[1]));
        }
    }
    if (sv) expr_free(sv);
    if (v && ds_contains(v, cst)) { expr_free(v); v = NULL; }
    return v;
}

/* The curves and invariants of a TRIANGULAR ratio system one equation at a
 * time -- the fallback when the system cascade's joint DSolve or its joint
 * Solve inversion fails.  In dependency order, each scalar ODE
 * x_j' = a_j/a_k(t, x_j; earlier curves) is solved alone:
 *   - an explicit curve X_j(t; c_j, earlier c) is kept, and its invariant is the
 *     Solve of x_j == X_j for c_j ALONE (a joint Solve of all the constants can
 *     fail where each equation inverts: Airy and Erf curves, pde-1391);
 *   - an IMPLICIT solution G(t, x_j; earlier c) == C is its own invariant G --
 *     the scalar cascade often answers only implicitly (separable
 *     Sin[b y]-type equations, Polyanin 6.6.14) -- accepted only when no later
 *     equation, and neither c nor f, needs x_j as an explicit curve.
 * Earlier constants in an invariant are replaced by their invariants, which is
 * valid because they are constant along each characteristic.  X[], xi[] as in
 * chn_cascade_curves (an implicit j leaves X[j] NULL); c, f borrowed. */
static bool chn_sequential_curves(const DSolveProblem* P, Expr* const* a, size_t n, int k, size_t m,
                                  const char* t, const char* const* cs, const Expr* c, const Expr* f,
                                  Expr** X, Expr** xi) {
    int qi[DS_PDE_MAXIND];
    Expr* r[DS_PDE_MAXIND] = { NULL };
    bool dep[DS_PDE_MAXIND][DS_PDE_MAXIND] = { { false } };
    size_t q = 0;
    for (size_t j = 0; j < n; j++) {
        qi[j] = -1;
        if (j == (size_t)k) continue;
        qi[j] = (int)q++;
        r[j] = eval_and_free(ds_call1(SYM_Together, divide(expr_copy(a[j]), expr_copy(a[k]))));
        for (size_t i = 0; i < n; i++)
            if (i != j && i != (size_t)k && ds_contains(r[j], P->ind_names[i])) dep[j][i] = true;
    }
    /* dependency order */
    size_t order[DS_PDE_MAXIND], no = 0;
    bool done[DS_PDE_MAXIND] = { false };
    done[k] = true;
    for (size_t round = 0; round < n && no < m; round++)
        for (size_t j = 0; j < n; j++) {
            if (done[j]) continue;
            bool ready = true;
            for (size_t i = 0; i < n && ready; i++) if (dep[j][i] && !done[i]) ready = false;
            if (ready) { done[j] = true; order[no++] = j; }
        }
    bool ok = no == m;
    /* which variables are needed as explicit curves */
    bool need[DS_PDE_MAXIND] = { false };
    for (size_t j = 0; j < n && ok; j++) {
        if (j == (size_t)k) continue;
        for (size_t i = 0; i < n; i++) if (dep[i][j]) need[j] = true;
        if (ds_contains(c, P->ind_names[j]) || ds_contains(f, P->ind_names[j])) need[j] = true;
    }
    const char* Ys = intern_symbol("DSolve`chS");
    const char* Dc = intern_symbol("DSolve`chD");
    for (size_t sidx = 0; sidx < no && ok; sidx++) {
        size_t j = order[sidx];
        int qj = qi[j];
        const char* vj = P->ind_names[j];
        /* the scalar ODE Y' = r_j(t, Y; earlier explicit curves) */
        Expr* rhs = expr_copy(r[j]);
        for (size_t i = 0; i < n; i++)
            if (dep[j][i]) {
                if (!X[i]) { ok = false; break; }
                rhs = ds_subst(rhs, expr_new_symbol(P->ind_names[i]), expr_copy(X[i]));
            }
        if (!ok) { expr_free(rhs); break; }
        Expr* Yt = ds_call1(Ys, expr_new_symbol(t));
        rhs = ds_subst(rhs, expr_new_symbol(vj), expr_copy(Yt));
        Expr* dcall = expr_new_function(expr_new_symbol(SYM_DSolve), (Expr*[]){
            ds_call2(SYM_Equal, ds_make_funcapp(Ys, 1, t), rhs), expr_copy(Yt), expr_new_symbol(t),
            ds_call2(SYM_Rule, expr_new_symbol(SYM_GeneratedParameters), expr_new_symbol(Dc)) }, 4);
        Expr* sol = chn_budgeted(dcall, CHN_SCALAR_SECS);
        const Expr* el = NULL;
        if (sol && head_is(sol, SYM_List) && sol->data.function.arg_count >= 1
            && head_is(sol->data.function.args[0], SYM_List)
            && sol->data.function.args[0]->data.function.arg_count == 1)
            el = sol->data.function.args[0]->data.function.args[0];
        Expr* Dc1 = ds_call1(Dc, expr_new_integer(1));
        Expr* inv = NULL;
        if (el && head_is((Expr*)el, SYM_Rule) && expr_eq((Expr*)el->data.function.args[0], Yt)) {
            /* explicit: the curve, and its own constant by Solve */
            Expr* Xj = ds_subst(expr_copy(el->data.function.args[1]), expr_copy(Dc1), expr_new_symbol(cs[qj]));
            X[j] = chn_definite_inert(Xj, t);
            expr_free(Xj);
            if (!ds_contains(X[j], Ys) && ds_contains(X[j], cs[qj]))
                inv = chn_solve_for(ds_call2(SYM_Equal, expr_new_symbol(vj), expr_copy(X[j])), cs[qj]);
        } else if (el && head_is((Expr*)el, SYM_Equal) && !need[j]) {
            /* implicit G == C: G is the invariant (solved for the constant) */
            Expr* G = ds_call2(SYM_Subtract, expr_copy(el->data.function.args[0]),
                               expr_copy(el->data.function.args[1]));
            G = ds_subst(eval_and_free(G), expr_copy(Yt), expr_new_symbol(vj));
            G = ds_subst(G, expr_copy(Dc1), expr_new_symbol(cs[qj]));
            if (ds_contains(G, cs[qj]) && !ds_contains(G, Ys) && !ds_contains(G, Dc))
                inv = chn_solve_for(ds_call2(SYM_Equal, G, expr_new_integer(0)), cs[qj]);
            else expr_free(G);
            if (inv) { Expr* d = chn_definite_inert(inv, NULL); expr_free(inv); inv = d; }
        }
        expr_free(Dc1); expr_free(Yt);
        if (sol) expr_free(sol);
        if (!inv) { ok = false; break; }
        /* earlier constants -> their invariants (already final) */
        for (size_t p2 = 0; p2 < sidx; p2++) {
            int qp = qi[order[p2]];
            inv = ds_subst(inv, expr_new_symbol(cs[qp]), expr_copy(xi[qp]));
        }
        xi[qj] = inv;
    }
    for (size_t j = 0; j < n; j++) if (r[j]) expr_free(r[j]);
    return ok;
}

/* The m x m Jacobian of the invariants xi over the variables other than x_k is
 * DECIDED nonzero: the invariants are functionally independent.  A dependent set
 * would still pass back-substitution (any function of invariants solves the
 * homogeneous equation) without being the general solution. */
static bool chn_independent(const DSolveProblem* P, int k, Expr* const* xi, size_t m) {
    size_t n = P->nind;
    Expr** rows = mth_xmalloc(m * sizeof(Expr*));
    for (size_t i = 0; i < m; i++) {
        Expr** row = mth_xmalloc(m * sizeof(Expr*));
        size_t q = 0;
        for (size_t j = 0; j < n; j++) {
            if (j == (size_t)k) continue;
            row[q++] = ds_d(expr_copy(xi[i]), expr_new_symbol(P->ind_names[j]));
        }
        rows[i] = expr_new_function(expr_new_symbol(SYM_List), row, m);
        free(row);
    }
    Expr* M = expr_new_function(expr_new_symbol(SYM_List), rows, m);
    free(rows);
    Expr* det = chn_budgeted(ds_call1("Det", M), CHN_SIMP_SECS);
    bool ok = det && !ds_is_zero(det) && zero_test_decide(det) == ZERO_TEST_FALSE;
    if (det) expr_free(det);
    return ok;
}

/* A first integral of the PAIR (x_i, x_j) when the ratio a_i/a_j involves only
 * x_i and x_j (pde-1481: a Tanh[b y]/(b Tanh[l x]) in x and y): the scalar ODE
 * dx_i/dx_j = a_i/a_j, solved explicitly or implicitly, gives an invariant of the
 * whole field.  Owned, or NULL. */
static Expr* chn_pair_integral(const DSolveProblem* P, Expr* const* a, size_t i, size_t j) {
    size_t n = P->nind;
    if (ds_is_zero(a[i]) || ds_is_zero(a[j])) return NULL;
    Expr* r = eval_and_free(ds_call1(SYM_Together, divide(expr_copy(a[i]), expr_copy(a[j]))));
    for (size_t v = 0; v < n; v++)
        if (v != i && v != j && ds_contains(r, P->ind_names[v])) { expr_free(r); return NULL; }
    if (!ds_contains(r, P->ind_names[i]) && !ds_contains(r, P->ind_names[j])) { expr_free(r); return NULL; }
    const char* Ys = intern_symbol("DSolve`chS");
    const char* Dc = intern_symbol("DSolve`chD");
    const char* tj = P->ind_names[j];
    const char* cst = intern_symbol("DSolve`chP");
    Expr* Yt = ds_call1(Ys, expr_new_symbol(tj));
    r = ds_subst(r, expr_new_symbol(P->ind_names[i]), expr_copy(Yt));
    Expr* sol = chn_budgeted(expr_new_function(expr_new_symbol(SYM_DSolve), (Expr*[]){
        ds_call2(SYM_Equal, ds_make_funcapp(Ys, 1, tj), r), expr_copy(Yt), expr_new_symbol(tj),
        ds_call2(SYM_Rule, expr_new_symbol(SYM_GeneratedParameters), expr_new_symbol(Dc)) }, 4),
        CHN_SCALAR_SECS);
    Expr* inv = NULL;
    const Expr* el = NULL;
    if (sol && head_is(sol, SYM_List) && sol->data.function.arg_count >= 1
        && head_is(sol->data.function.args[0], SYM_List)
        && sol->data.function.args[0]->data.function.arg_count == 1)
        el = sol->data.function.args[0]->data.function.args[0];
    if (el && (head_is((Expr*)el, SYM_Rule) || head_is((Expr*)el, SYM_Equal))) {
        Expr* G = ds_call2(SYM_Subtract, expr_copy(el->data.function.args[0]), expr_copy(el->data.function.args[1]));
        G = ds_subst(eval_and_free(G), expr_copy(Yt), expr_new_symbol(P->ind_names[i]));
        G = ds_subst(G, ds_call1(Dc, expr_new_integer(1)), expr_new_symbol(cst));
        if (ds_contains(G, cst) && !ds_contains(G, Ys) && !ds_contains(G, Dc))
            inv = chn_solve_for(ds_call2(SYM_Equal, G, expr_new_integer(0)), cst);
        else expr_free(G);
        if (inv) { Expr* d = chn_definite_inert(inv, NULL); expr_free(inv); inv = d; }
    }
    expr_free(Yt);
    if (sol) expr_free(sol);
    return inv;
}

/* W1c: REDUCTION by partial first integrals.  When the cascade and the polynomial
 * integrals give fewer than the m = n - 1 invariants, m - 1 integrals F_i (any
 * polynomial ones of degree <= 3, then pair integrals) are solved, F_i == c_i, for
 * m - 1 of the variables other than x_k; the remaining characteristic equation
 * x_j' = a_j/a_k is then ONE scalar ODE in t, solved explicitly or implicitly,
 * and its invariant G, with c_i -> F_i, completes the set.  Valid because each c_i
 * is constant along a characteristic; G's quadratures are made definite first.
 * Accepted only with every invariant exact and the set independent.  Only the
 * invariants are produced (no curves), so the caller restricts this to equations
 * whose reaction and forcing terms do not need the curves.  xi[] filled on
 * success (owned). */
static bool chn_reduction(const DSolveProblem* P, Expr* const* a, int k, size_t m, Expr** xi) {
    size_t n = P->nind;
    if (m < 2) return false;
    size_t need = m - 1;
    Expr* F[DS_PDE_MAXIND] = { NULL };
    size_t r = 0;
    /* polynomial integrals, degree 1..3 (each count r < m: the full set would
     * already have answered) */
    for (int deg = 1; deg <= 3 && r < need; deg++) {
        Expr* pf[DS_PDE_MAXIND] = { NULL };
        int np = ds_poly_first_integrals(a, P->ind_names, n, deg, CHN_FI_SECS, pf, (int)need);
        if ((size_t)np > r) { chn_free_arr(F, r); for (int i = 0; i < np; i++) F[i] = pf[i]; r = (size_t)np; }
        else chn_free_arr(pf, (size_t)np);
    }
    /* pair integrals */
    for (size_t i = 0; i < n && r < need; i++)
        for (size_t j = 0; j < n && r < need; j++) {
            if (i == j) continue;
            Expr* g = chn_pair_integral(P, a, i, j);
            if (!g) continue;
            /* independent of those already found: its gradient is not a
             * combination (checked at the end with the full set) */
            bool dup = false;
            for (size_t q = 0; q < r && !dup; q++) dup = expr_eq(F[q], g);
            if (dup) { expr_free(g); continue; }
            F[r++] = g;
        }
    if (r < need) { chn_free_arr(F, r); return false; }
    /* eliminate `need` variables other than x_k, keep one: try each choice of the
     * kept variable j */
    bool ok = false;
    const char* c0[DS_PDE_MAXIND];
    for (size_t i = 0; i < need; i++) {
        char buf[48];
        snprintf(buf, sizeof buf, "DSolve`chR%zu", i + 1);
        c0[i] = intern_symbol(buf);
    }
    const char* t = P->ind_names[k];
    for (size_t j = 0; j < n && !ok; j++) {
        if (j == (size_t)k || ds_is_zero(a[j])) continue;
        /* Solve {F_i == c_i} for the eliminated variables */
        Expr** eqs = mth_xmalloc(need * sizeof(Expr*));
        Expr** vs = mth_xmalloc(need * sizeof(Expr*));
        size_t ne = 0;
        for (size_t i = 0; i < need; i++) eqs[i] = ds_call2(SYM_Equal, expr_copy(F[i]), expr_new_symbol(c0[i]));
        for (size_t v = 0; v < n; v++) if (v != (size_t)k && v != j) vs[ne++] = expr_new_symbol(P->ind_names[v]);
        Expr* sv = chn_budgeted(ds_call2(SYM_Solve, expr_new_function(expr_new_symbol(SYM_List), eqs, need),
                                         expr_new_function(expr_new_symbol(SYM_List), vs, ne)), CHN_SOLVE_SECS);
        free(eqs); free(vs);
        Expr* rule = NULL;
        if (sv && head_is(sv, SYM_List) && sv->data.function.arg_count >= 1
            && head_is(sv->data.function.args[0], SYM_List))
            rule = chn_principal(expr_copy(sv->data.function.args[0]));
        if (sv) expr_free(sv);
        if (!rule) continue;
        /* the reduced scalar ODE x_j' = (a_j/a_k)(t, x_j; eliminated -> E(c)) */
        Expr* rj = eval_and_free(ds_call2(SYM_ReplaceAll,
                       divide(expr_copy(a[j]), expr_copy(a[k])), expr_copy(rule)));
        bool clean = true;
        for (size_t v = 0; v < n; v++)
            if (v != (size_t)k && v != j && ds_contains(rj, P->ind_names[v])) clean = false;
        Expr* G = NULL;
        if (clean) {
            const char* Ys = intern_symbol("DSolve`chS");
            const char* Dc = intern_symbol("DSolve`chD");
            const char* cst = intern_symbol("DSolve`chP");
            Expr* Yt = ds_call1(Ys, expr_new_symbol(t));
            rj = ds_subst(rj, expr_new_symbol(P->ind_names[j]), expr_copy(Yt));
            Expr* sol = chn_budgeted(expr_new_function(expr_new_symbol(SYM_DSolve), (Expr*[]){
                ds_call2(SYM_Equal, ds_make_funcapp(Ys, 1, t), rj), expr_copy(Yt), expr_new_symbol(t),
                ds_call2(SYM_Rule, expr_new_symbol(SYM_GeneratedParameters), expr_new_symbol(Dc)) }, 4),
                CHN_SCALAR_SECS);
            rj = NULL;
            const Expr* el = NULL;
            if (sol && head_is(sol, SYM_List) && sol->data.function.arg_count >= 1
                && head_is(sol->data.function.args[0], SYM_List)
                && sol->data.function.args[0]->data.function.arg_count >= 1)
                el = sol->data.function.args[0]->data.function.args[0];
            if (el && (head_is((Expr*)el, SYM_Rule) || head_is((Expr*)el, SYM_Equal))) {
                Expr* g = ds_call2(SYM_Subtract, expr_copy(el->data.function.args[0]),
                                   expr_copy(el->data.function.args[1]));
                g = ds_subst(eval_and_free(g), expr_copy(Yt), expr_new_symbol(P->ind_names[j]));
                g = ds_subst(g, ds_call1(Dc, expr_new_integer(1)), expr_new_symbol(cst));
                if (ds_contains(g, cst) && !ds_contains(g, Ys) && !ds_contains(g, Dc))
                    G = chn_solve_for(ds_call2(SYM_Equal, g, expr_new_integer(0)), cst);
                else expr_free(g);
            }
            expr_free(Yt);
            if (sol) expr_free(sol);
        }
        if (rj) expr_free(rj);
        expr_free(rule);
        if (!G) continue;
        /* definite quadratures, then c_i -> F_i */
        Expr* Gd = chn_definite_inert(G, NULL);
        expr_free(G);
        for (size_t i = 0; i < need; i++) Gd = ds_subst(Gd, expr_new_symbol(c0[i]), expr_copy(F[i]));
        for (size_t i = 0; i < need; i++) xi[i] = expr_copy(F[i]);
        xi[need] = Gd;
        ok = chn_invariants_hold(a, P, xi, m) && chn_independent(P, k, xi, m);
        if (!ok) { chn_free_arr(xi, m); for (size_t i = 0; i < m; i++) xi[i] = NULL; }
    }
    chn_free_arr(F, r);
    return ok;
}

/* Steps 2-4 of the method with the parameter x_k: the invariants (cascade or
 * polynomial integrals), then w along the characteristic.  The body (owned),
 * not yet verified, or NULL.  a, c, f borrowed. */
static Expr* chn_solve_with(const DSolveProblem* P, Expr* const* a, const Expr* c, const Expr* f, int k) {
    size_t n = P->nind;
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
    bool ok = false;
    for (int attempt = 0; attempt < 2 && !ok; attempt++) {
        bool use_ints = (attempt == 0) != tri;
        chn_free_arr(X, n); chn_free_arr(xi, m);
        for (size_t j = 0; j < n; j++) { X[j] = NULL; xi[j] = NULL; }
        if (use_ints) {
            if (!chn_poly_ints(a, P, m, pfi)) continue;
            if (homog) {
                Expr** args = mth_xmalloc(m * sizeof(Expr*));
                for (size_t i = 0; i < m; i++) args[i] = pfi[i];
                Expr* hb = ds_arb_fn(1, args, m);
                free(args);
                chn_free_arr(X, n);
                chn_free_arr(xi, m);
                return hb;
            }
            ok = chn_integral_curves(P, n, k, m, cs, pfi, X, xi);
            chn_free_arr(pfi, m);
            for (size_t i = 0; i < m; i++) pfi[i] = NULL;
        } else {
            ok = chn_cascade_curves(P, a, n, k, m, t, cs, X, xi)
              && chn_invariants_hold(a, P, xi, m);
            if (!ok && tri) {
                /* one equation at a time: implicit scalar solutions and
                 * inversions the joint Solve misses */
                chn_free_arr(X, n); chn_free_arr(xi, m);
                for (size_t j = 0; j < n; j++) { X[j] = NULL; xi[j] = NULL; }
                ok = chn_sequential_curves(P, a, n, k, m, t, cs, c, f, X, xi)
                  && chn_invariants_hold(a, P, xi, m);
            }
        }
    }

    /* ---- 3. W1c: reduction by partial integrals, when neither source gave the
     * full set; invariants only, so c and f must not need the curves ---- */
    if (!ok) {
        bool free_cf = true;
        for (size_t j = 0; j < n && free_cf; j++)
            if (j != (size_t)k && (ds_contains(c, P->ind_names[j]) || ds_contains(f, P->ind_names[j])))
                free_cf = false;
        if (free_cf) {
            chn_free_arr(X, n); chn_free_arr(xi, m);
            for (size_t j = 0; j < n; j++) { X[j] = NULL; xi[j] = NULL; }
            ok = chn_reduction(P, a, k, m, xi);
        }
    }

    /* ---- 4. w along the characteristic: a_k w' + c w == f ---- */
    Expr* body = NULL;
    if (ok) {
        Expr* along_c = divide(expr_copy((Expr*)c), expr_copy(a[k]));
        Expr* along_f = divide(expr_copy((Expr*)f), expr_copy(a[k]));
        for (size_t j = 0; j < n; j++) {
            if (!X[j]) continue;
            along_c = ds_subst(along_c, expr_new_symbol(P->ind_names[j]), expr_copy(X[j]));
            along_f = ds_subst(along_f, expr_new_symbol(P->ind_names[j]), expr_copy(X[j]));
        }
        Expr* mu = NULL;
        if (ds_is_zero(along_c)) { expr_free(along_c); mu = expr_new_integer(1); }
        else mu = ev(ds_call1(SYM_Exp, ds_quadrature(along_c, t, CHN_QUAD_SECS)));
        Expr** args = mth_xmalloc(m * sizeof(Expr*));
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

    chn_free_arr(X, n);
    chn_free_arr(xi, m);
    return body;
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
    int nz = 0, k[2] = { -1, -1 };
    if (ok) chn_pick_params(a, P, &nz, k);
    /* at least two derivatives: one alone is an ODE in that variable */
    if (!ok || k[0] < 0 || nz < 2) {
        for (size_t i = 0; i < n; i++) expr_free(a[i]);
        expr_free(c); if (f) expr_free(f);
        return NULL;
    }
    /* the scored parameter first; when it fails, or its answer does not verify,
     * the constant-coefficient one (a coupled LINEAR system, which the system
     * cascade solves exactly, can beat a triangular one whose curves branch) */
    Expr* body = NULL;
    for (int t = 0; t < 2 && !body && k[t] >= 0; t++) {
        body = chn_solve_with(P, a, c, f, k[t]);
        if (body && t == 0 && k[1] >= 0 && !ds_pde_verify_explicit(P, P->eq_residuals[0], body)) {
            expr_free(body);
            body = NULL;
        }
    }
    for (size_t i = 0; i < n; i++) expr_free(a[i]);
    expr_free(c); expr_free(f);
    if (!body) return NULL;
    Expr** bodies = mth_xmalloc(sizeof(Expr*));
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
