/* cherry_dilog_exp.c — exponential-tower dilogarithm integration (Cherry).
 *
 * The exponential-tower mirror of rt_cherry_dilog (cherry_dilog.c).  With the
 * single exponential kernel theta = E^(c x) (theta' = c theta), x = Log[theta]/c
 * is the "root at 0" tower-log and Log[theta - rho_k] are the other tower-logs
 * (so Log[1 + E^x] = Log[theta - (-1)]).  The engine handles integrands that are
 * a rational-in-theta combination of the weight-1 logs {x} u {Log[theta-rho_k]},
 * of total weight 1 — a SINGLE input form covering both x/(E^x-1) (weight-1 log
 * = x, coeff rational in theta) and Log[1+E^x] (weight-1 log = the outer log).
 *
 * The answer is a weight-2 combination
 *   Q = Sum c_ij Log[theta-rho_i] Log[theta-rho_j]
 *       + Sum (a_k x + b_k) Log[theta-rho_k]
 *       + Sum d_g PolyLog[2, g]  +  e x^2/2 + ...,
 * with g a Moebius function of theta between the special points {rho_k} u {0,∞}
 * such that both g and 1-g factor over {theta} u {theta-rho_k}.  Matching IN THE
 * TOWER: differentiate each candidate (theta known to the evaluator via
 * theta = E^(c x)), key every log by its canonical argument Factor[Together[z]]
 * (Together rewrites E^-x = 1/theta) with only a positive rational content split
 * off, give each distinct log its own kernel symbol, and require the residual to
 * vanish as a polynomial identity in {theta, x, kernels}.  No branch identity
 * is used (not Log[theta] = c x, not the PowerExpand split of a quotient), so
 * the matched identity holds as one of analytic functions over C: the answer's
 * derivative is f everywhere, not only on the real line (see "Exact logarithm
 * kernels" below).  The cascade's verifier re-checks it; any mis-generation
 * declines (NULL).
 *
 * Scope: single commensurable exponential kernel, rational roots rho_k,
 * weight-1 integrand.  Declines cleanly: weight >= 2 (-> PolyLog[3]),
 * incommensurate exponentials, algebraic roots, and a log of the integrand that
 * no candidate's derivative carries (Log[(1+E^x)/(2+E^x)]).
 */

#include "cherry_dilog_exp.h"
#include "risch_util.h"
#include "risch_singleext.h"     /* rt_exp_kernelize */
#include "integrate.h"           /* g_integrate_depth (top-level-only gating) */
#include "integrate_risch_transcendental.h"  /* rt_answer_verified */
#include "message.h"             /* quiet probes */

#include "expr.h"
#include "eval.h"
#include "print.h"
#include "sym_intern.h"

#include <stdbool.h>
#include <stddef.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

static Expr* mk_sym(const char* s)  { return expr_new_symbol(s); }
static Expr* mk_int(long n)         { return expr_new_integer(n); }
static Expr* mk_pow(Expr* b, Expr* e) {
    return expr_new_function(mk_sym("Power"), (Expr*[]){ b, e }, 2);
}
static Expr* mk_neg(Expr* a) {
    return expr_new_function(mk_sym("Times"), (Expr*[]){ mk_int(-1), a }, 2);
}
static Expr* mk_plus2(Expr* a, Expr* b) {
    return expr_new_function(mk_sym("Plus"), (Expr*[]){ a, b }, 2);
}
static Expr* mk_times2(Expr* a, Expr* b) {
    return expr_new_function(mk_sym("Times"), (Expr*[]){ a, b }, 2);
}
static Expr* mk_log(Expr* a) { return expr_new_function(mk_sym("Log"), (Expr*[]){ a }, 1); }
static Expr* mk_fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(mk_sym(h), (Expr*[]){ a, b }, 2);
}

/* Collect the distinct theta-dependent Log[p] arguments in e into ws[] (owned
 * copies, deduped), up to cap. */
static void collect_logs_th(Expr* e, Expr* th, Expr** ws, size_t* n, size_t cap) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == intern_symbol("Log")
        && e->data.function.arg_count == 1) {
        Expr* w = e->data.function.args[0];
        if (!rt_free_of_x(w, th)) {
            for (size_t i = 0; i < *n; i++) if (expr_eq(ws[i], w)) return;
            if (*n < cap) ws[(*n)++] = expr_copy(w);
            return;
        }
    }
    collect_logs_th(e->data.function.head, th, ws, n, cap);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        collect_logs_th(e->data.function.args[i], th, ws, n, cap);
}

/* Rational nonzero roots of a polynomial p in th (via Solve), appended deduped. */
static void collect_rational_roots_th(Expr* p, Expr* th, Expr** rs, size_t* n, size_t cap) {
    if (!p || rt_degree(p, th) < 1) return;
    Expr* sols = rt_eval2("Solve",
        mk_fn2("Equal", expr_copy(p), mk_int(0)), expr_copy(th));
    if (sols && sols->type == EXPR_FUNCTION && rt_head_is(sols, "List")) {
        for (size_t i = 0; i < sols->data.function.arg_count && *n < cap; i++) {
            Expr* rule = sols->data.function.args[i];
            if (rule->type != EXPR_FUNCTION || !rt_head_is(rule, "List")
                || rule->data.function.arg_count != 1) continue;
            Expr* rr = rule->data.function.args[0];
            if (rr->type != EXPR_FUNCTION || !rt_head_is(rr, "Rule")) continue;
            Expr* val = rr->data.function.args[1];
            bool rat = (val->type == EXPR_INTEGER || val->type == EXPR_BIGINT)
                || (val->type == EXPR_FUNCTION && rt_head_is(val, "Rational"));
            if (!rat || rt_is_zero(val)) continue;
            bool dup = false;
            for (size_t k = 0; k < *n; k++) if (expr_eq(rs[k], val)) { dup = true; break; }
            if (!dup) rs[(*n)++] = expr_copy(val);
        }
    }
    if (sols) expr_free(sols);
}

/* True if the normalised candidate derivative e carries a disqualifying log:
 *  (a) Complex or Pi (a reversed root pair whose 1-g < 0 leaves Log[-1]=i pi), or
 *  (b) a residual Log of a theta- or x-dependent argument (genuinely unmatched).
 * A Log of a positive constant (real transcendental Log-Log term) is kept. */
static bool has_bad_log_exp(Expr* e, Expr* x, Expr* th) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == intern_symbol("Pi");
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == intern_symbol("Complex")) return true;
        if (h == intern_symbol("Log") && e->data.function.arg_count == 1) {
            Expr* arg = e->data.function.args[0];
            if (!rt_free_of_x(arg, x) || !rt_free_of_x(arg, th)) return true;
        }
    }
    if (has_bad_log_exp(e->data.function.head, x, th)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_bad_log_exp(e->data.function.args[i], x, th)) return true;
    return false;
}

/* ------------------------------------------------------------------------ */
/* Exact logarithm kernels.                                                 */
/*                                                                          */
/* The match of step 5 is an identity in {theta, x, kernels}, and it is a   */
/* proof only if every substitution that produced it is an identity of      */
/* analytic functions.  Log[theta] -> c x and the PowerExpand split of a    */
/* quotient (Log[(theta-1)/theta] -> Log[theta-1] - Log[theta]) are not:    */
/* they hold on the real line and are off by 2 Pi I k elsewhere.  In a      */
/* Log term that is harmless (a locally constant difference), but in an     */
/* x Log term the branch constant is multiplied by x, so the identity       */
/* certified an answer whose derivative is f only on a strip:               */
/*   Integrate[x E^x/(E^x - 1), x] = -x^2/2 + x Log[E^x-1] - PolyLog[2,E^-x] */
/* has D[F] - f = Log[E^x-1] - Log[1-E^-x] - x = -2 Pi I for Im x > Pi.     */
/*                                                                          */
/* So each distinct logarithm is its own kernel symbol: Log[z] is keyed by  */
/* the canonical rational function Factor[Together[z]] of theta, with only  */
/* a positive rational content split off (Log[k g] = Log[k] + Log[g] for    */
/* k > 0 is exact).  Distinct kernels are treated as independent, so a      */
/* matched identity is an identity of analytic functions; logarithms that   */
/* differ by a branch constant simply do not cancel, and the ansatz then    */
/* needs the kernel the answer really carries (Log[1 - E^-x] above), which  */
/* the higher candidate levels (step 4) supply.                             */
/* ------------------------------------------------------------------------ */

#define CHDE_MAXK 64

typedef struct {
    Expr*  g[CHDE_MAXK];   /* canonical log argument in theta (owned) */
    Expr*  s[CHDE_MAXK];   /* its kernel symbol chde$k<i>         (owned) */
    size_t n;
} ChdeKer;

static void chde_ker_free(ChdeKer* K) {
    for (size_t i = 0; i < K->n; i++) { expr_free(K->g[i]); expr_free(K->s[i]); }
    K->n = 0;
}

/* e is an exact positive rational number. */
static bool chde_pos_rational(Expr* e) {
    if (!(e->type == EXPR_INTEGER || e->type == EXPR_BIGINT
          || (e->type == EXPR_FUNCTION && rt_head_is(e, "Rational"))))
        return false;
    Expr* p = rt_eval1("Positive", expr_copy(e));
    bool ok = p && rt_is_true(p);
    if (p) expr_free(p);
    return ok;
}

/* The kernel symbol of the canonical argument g (borrowed), created on first
 * sight; NULL when the table is full. */
static Expr* chde_kernel_sym(ChdeKer* K, Expr* g) {
    for (size_t i = 0; i < K->n; i++)
        if (expr_eq(K->g[i], g)) return expr_copy(K->s[i]);
    if (K->n >= CHDE_MAXK) return NULL;
    char nm[32];
    snprintf(nm, sizeof(nm), "chde$k%zu", K->n);
    K->g[K->n] = expr_copy(g);
    K->s[K->n] = mk_sym(nm);
    K->n++;
    return expr_copy(K->s[K->n - 1]);
}

/* Log of the canonical argument g (borrowed) in kernel form: Log[k] + kernel
 * for a theta-dependent g with positive rational content k; a constant Log for
 * a theta- and x-free g; Log[g] itself for an x-dependent g (left for
 * has_bad_log_exp to reject, as is a theta Log when the table is full). */
static Expr* chde_log_of(Expr* g, Expr* x, Expr* th, ChdeKer* K) {
    if (chde_pos_rational(g)) return mk_log(expr_copy(g));
    Expr* k = NULL;
    Expr* rest = NULL;
    if (g->type == EXPR_FUNCTION && rt_head_is(g, "Times")
        && g->data.function.arg_count >= 2
        && chde_pos_rational(g->data.function.args[0])) {
        k = expr_copy(g->data.function.args[0]);
        size_t m = g->data.function.arg_count - 1;
        Expr** a = malloc(m * sizeof(Expr*));
        for (size_t i = 0; i < m; i++) a[i] = expr_copy(g->data.function.args[i + 1]);
        rest = rt_eval_own(expr_new_function(mk_sym("Times"), a, m));
        free(a);
    }
    if (!rest) rest = expr_copy(g);
    Expr* lr = NULL;
    if (rt_free_of_x(rest, x) && !rt_free_of_x(rest, th)) {
        lr = chde_kernel_sym(K, rest);
        if (lr) expr_free(rest);
    }
    if (!lr) lr = mk_log(rest);
    return k ? mk_plus2(mk_log(k), lr) : lr;
}

/* Replace every chde$L[g] in e (borrowed) by its kernel form; returns owned. */
static Expr* chde_kernelize(Expr* e, Expr* x, Expr* th, ChdeKer* K) {
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == intern_symbol("chde$L")
        && e->data.function.arg_count == 1)
        return chde_log_of(e->data.function.args[0], x, th, K);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = chde_kernelize(e->data.function.args[i], x, th, K);
    Expr* r = expr_new_function(chde_kernelize(e->data.function.head, x, th, K), a, n);
    free(a);
    return r;
}

/* norm[e]: E^(k x) -> theta^(k/c), then Log[z] -> chde$L[Factor[Together[z]]],
 * then every chde$L to its exact kernel (above).  Adopts e; copies the rule
 * exprs; returns an owned expr or NULL. */
static Expr* norm_exp(Expr* e, Expr* ekrule, Expr* logrule,
                      Expr* x, Expr* th, ChdeKer* K) {
    Expr* a = rt_eval_own(mk_fn2("ReplaceAll", e, expr_copy(ekrule)));
    Expr* b = a ? rt_eval_own(mk_fn2("ReplaceAll", a, expr_copy(logrule))) : NULL;
    if (!b) return NULL;
    Expr* c = rt_eval_own(chde_kernelize(b, x, th, K));
    expr_free(b);
    return c;
}

/* The coefficients of the polynomial p (adopted) in vars (adopted), as a List,
 * or NULL when p is not a polynomial in vars.  Sparse (CoefficientRules), so a
 * residual in many kernel symbols costs its number of monomials, not the dense
 * CoefficientList tensor.  Quiet, with the fired count restored. */
static Expr* chde_coefficients(Expr* p, Expr* vars) {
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
    Expr* out = expr_new_function(mk_sym("List"), v, n);
    free(v);
    return out;
}

/* One ansatz level: the candidates i with lev[i] <= maxlev.  Solve
 * norm[F] == Sum c_i norm[D[term_i]] as an identity in {theta, x, kernels},
 * assemble the answer (free unknowns -> 0) and accept it only if the cascade's
 * own verifier does (rt_answer_verified: D[Q] - f is zero as a function over
 * C, not only on the real line).  Borrows everything; returns owned or NULL. */
static Expr* chde_solve_level(Expr* f, Expr* x, Expr* th, Expr* Fk,
                              Expr** basis, Expr** dbasis, Expr** syms,
                              const int* lev, size_t nc, int maxlev,
                              const ChdeKer* K) {
    size_t na = 0;
    for (size_t i = 0; i < nc; i++) if (lev[i] <= maxlev) na++;
    if (na == 0) return NULL;
    Expr** rhsarr = malloc(na * sizeof(Expr*));
    Expr** ul     = malloc(na * sizeof(Expr*));
    size_t j = 0;
    for (size_t i = 0; i < nc; i++) if (lev[i] <= maxlev) {
        rhsarr[j] = expr_copy(dbasis[i]); ul[j] = expr_copy(syms[i]); j++;
    }
    Expr* rhs_sum = expr_new_function(mk_sym("Plus"), rhsarr, na);
    free(rhsarr);
    Expr* unklist = expr_new_function(mk_sym("List"), ul, na);
    free(ul);
    Expr* resid = mk_plus2(expr_copy(Fk), mk_neg(rhs_sum));
    Expr* rnum = rt_eval1("Numerator", rt_eval1("Together", resid));
    Expr* sol = NULL;
    if (rnum) {
        /* variables: theta, x and the kernels that actually occur */
        Expr** vl = malloc((K->n + 2) * sizeof(Expr*));
        size_t nv = 0;
        vl[nv++] = expr_copy(th);
        vl[nv++] = expr_copy(x);
        for (size_t k = 0; k < K->n; k++)
            if (!rt_free_of_x(rnum, K->s[k])) vl[nv++] = expr_copy(K->s[k]);
        Expr* varlist = expr_new_function(mk_sym("List"), vl, nv);
        free(vl);
        Expr* clist = chde_coefficients(rnum, varlist);        /* adopts both */
        if (clist) {
            Expr* threaded = rt_eval1("Thread", mk_fn2("Equal", clist, mk_int(0)));
            Expr* eqs = rt_eval2("DeleteCases", threaded, mk_sym("True"));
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
            zero[j] = mk_fn2("Rule", expr_copy(syms[i]), mk_int(0));
            j++;
        }
        Expr* Q = expr_new_function(mk_sym("Plus"), ans, na);
        free(ans);
        Expr* zl = expr_new_function(mk_sym("List"), zero, na);
        free(zero);
        Q = rt_eval_own(mk_fn2("ReplaceAll", Q, expr_copy(rulesol)));
        if (Q) Q = rt_eval_own(mk_fn2("ReplaceAll", Q, zl));
        else expr_free(zl);
        if (Q && rt_free_of_head(Q, "Integrate") && !rt_is_zero(Q)
            && rt_answer_verified(Q, f, x))
            result = Q;
        else if (Q) expr_free(Q);
    }
    if (sol) expr_free(sol);
    expr_free(unklist);
    return result;
}

Expr* rt_cherry_dilog_exp(Expr* f, Expr* x) {
    /* Fire only on the ORIGINAL top-level integrand (g_integrate_depth <= 1).  A
     * DerivativeDivides substitution (u = Log[x], depth >= 2) can turn a genuine
     * LOG-tower dilog such as Log[x]/(1-x) into the exp-tower shape -(u E^u)/(E^u
     * -1); handling it here would pre-empt the direct log-tower engine
     * rt_cherry_dilog, which gives the cleaner PolyLog[2, 1-x] form.  Declining in
     * nested recursion lets that engine win, exactly as the nonelem message is
     * gated to depth <= 1 (integrate_risch_transcendental.c). */
    if (g_integrate_depth > 1) return NULL;
    /* 1. kernelize E^(c x) -> theta = rmT; derive the rate c from the primitive. */
    if (!rt_find_exp_of_x(f, x)) return NULL;
    Expr* u = NULL;
    Expr* F = rt_exp_kernelize(f, x, &u);          /* F in rmT, u the primitive */
    if (!F || !u) { if (F) expr_free(F); if (u) expr_free(u); return NULL; }
    Expr* th = mk_sym("rmT");
    if (!rt_is_poly(u, x) || rt_degree(u, x) != 1) {
        expr_free(F); expr_free(u); expr_free(th); return NULL;
    }
    Expr* u0 = rt_coeff(u, x, 0);
    bool linok = u0 && rt_is_zero(u0);
    if (u0) expr_free(u0);
    Expr* c = rt_coeff(u, x, 1);                    /* rate c (owned) */
    expr_free(u);
    if (!linok || !c || rt_is_zero(c)) {
        if (c) expr_free(c);
        expr_free(F); expr_free(th); return NULL;
    }
    /* F must actually involve theta and be free of exp/log of x other than the
     * kernel we just peeled. */
    if (rt_free_of_x(F, th) || rt_find_exp_of_x(F, x)) {
        expr_free(F); expr_free(th); expr_free(c); return NULL;
    }

    /* 2. outer theta-logs and their roots + denominator roots. */
    Expr* ws[8]; size_t nw = 0;
    collect_logs_th(F, th, ws, &nw, 8);

    Expr* rs[16]; size_t nr = 0;
    /* denominator roots: F with every Log[_] -> 0, then Denominator[Together]. */
    Expr* zero_logs = expr_new_function(mk_sym("RuleDelayed"),
        (Expr*[]){ mk_log(expr_new_function(mk_sym("Blank"), NULL, 0)), mk_int(0) }, 2);
    Expr* Fnl = rt_eval_own(mk_fn2("ReplaceAll", expr_copy(F), zero_logs));
    if (Fnl) {
        Expr* den = rt_eval1("Denominator", rt_eval1("Together", Fnl));
        if (den) { collect_rational_roots_th(den, th, rs, &nr, 16); expr_free(den); }
    }
    for (size_t i = 0; i < nw; i++) collect_rational_roots_th(ws[i], th, rs, &nr, 16);
    if (nr == 0) {
        for (size_t i = 0; i < nw; i++) expr_free(ws[i]);
        expr_free(F); expr_free(th); expr_free(c); return NULL;
    }

    /* 3. the kernel factors theta - rho_k and the normalisation rules. */
    Expr** facs = malloc(nr * sizeof(Expr*));      /* theta - rho_k */
    for (size_t k = 0; k < nr; k++)
        facs[k] = rt_eval_own(mk_plus2(expr_copy(th), mk_neg(expr_copy(rs[k]))));

    /* ekrule = Power[E, ee_] :> theta^(Coefficient[ee,x,1]/c) */
    Expr* ee = mk_sym("chde$ee");
    Expr* ekrule = expr_new_function(mk_sym("RuleDelayed"),
        (Expr*[]){ mk_pow(mk_sym("E"),
                     expr_new_function(mk_sym("Pattern"),
                        (Expr*[]){ expr_copy(ee),
                                   expr_new_function(mk_sym("Blank"), NULL, 0) }, 2)),
                   mk_pow(expr_copy(th),
                     mk_times2(expr_new_function(mk_sym("Coefficient"),
                                  (Expr*[]){ expr_copy(ee), expr_copy(x), mk_int(1) }, 3),
                               mk_pow(expr_copy(c), mk_int(-1)))) }, 2);
    expr_free(ee);
    /* logrule = Log[zz_] :> chde$L[Factor[Together[zz]]] (RHS held by :>) */
    Expr* zz = mk_sym("chde$zz");
    Expr* logrule = expr_new_function(mk_sym("RuleDelayed"),
        (Expr*[]){ mk_log(expr_new_function(mk_sym("Pattern"),
                        (Expr*[]){ expr_copy(zz),
                                   expr_new_function(mk_sym("Blank"), NULL, 0) }, 2)),
                   expr_new_function(mk_sym("chde$L"),
                        (Expr*[]){ expr_new_function(mk_sym("Factor"),
                            (Expr*[]){ expr_new_function(mk_sym("Together"),
                                (Expr*[]){ expr_copy(zz) }, 1) }, 1) }, 1) }, 2);
    expr_free(zz);

    ChdeKer K;
    K.n = 0;

    /* 4. candidate answer terms + admissibility filter.  Level 0 is the
     * classical ansatz (cross and product terms in the factors theta - rho_k).
     * The higher levels add, for each PolyLog[2, g] candidate, the logarithm its
     * derivative carries, Log[1 - g], as x Log[1 - g] and Log[1 - g]: level 1
     * for family A (g = rho/theta, the PolyLog[k, rho E^(-c x)] form of the
     * polylog ladder, cherry_polylog_exp.c), level 2 for family B, level 3 for
     * C/D, level 4 the by-parts terms x Log[w], Log[w] of the integrand's own
     * logs, and level 5 the products of the A/B logs.  Each level is tried only
     * when the ones below it have no analytic solution, so the classical form is
     * kept wherever it is right, and the smallest ansatz that closes is used
     * (a larger one admits several answers differing by a constant, and Solve's
     * choice among them is arbitrary). */
    size_t npl = 2 * nr + 2 * nr * (nr > 0 ? nr - 1 : 0);   /* polylog args */
    size_t nab = 2 * nr;                                    /* A/B 1-g args */
    size_t cap = npl                                        /* PolyLog[2, g]      */
               + 2 * nr + nr * (nr + 1) / 2                 /* level-0 logs       */
               + 2 * npl                                    /* level-1 x L, L     */
               + nab * (nab + 1) / 2                        /* level-5 products   */
               + 2 * nw                                     /* level-4 by parts   */
               + 4;
    Expr** basis  = malloc(cap * sizeof(Expr*));   /* answer term (E^(c x) form) */
    Expr** dbasis = malloc(cap * sizeof(Expr*));   /* norm[D[sym*term]]          */
    Expr** syms   = malloc(cap * sizeof(Expr*));
    int*   lev    = malloc(cap * sizeof(int));
    Expr** onemg  = malloc((npl ? npl : 1) * sizeof(Expr*)); /* 1 - g, theta form */
    int*   oglev  = malloc((npl ? npl : 1) * sizeof(int));   /* its level         */
    size_t nog = 0;
    size_t nc = 0;

    /* rmT -> E^(c x) substitution for turning a theta-form term into a real
     * differentiable expression. */
    Expr* th2exp = mk_fn2("Rule", expr_copy(th),
        mk_pow(mk_sym("E"), mk_times2(expr_copy(c), expr_copy(x))));

    #define ADD_TERM(theta_term, level)                                             \
        do {                                                                        \
            Expr* real = rt_eval_own(mk_fn2("ReplaceAll", (theta_term),             \
                                            expr_copy(th2exp)));                     \
            if (real && nc < cap) {                                                 \
                char sn[32]; snprintf(sn, sizeof(sn), "chde$c%zu", nc);             \
                Expr* s = mk_sym(sn);                                               \
                Expr* term = mk_times2(expr_copy(s), real);                         \
                Expr* d = norm_exp(rt_eval2("D", expr_copy(term), expr_copy(x)),    \
                                   ekrule, logrule, x, th, &K);                     \
                if (d && !has_bad_log_exp(d, x, th)) {                              \
                    syms[nc] = s; basis[nc] = term; dbasis[nc] = d;                 \
                    lev[nc] = (level); nc++;                                        \
                } else {                                                            \
                    expr_free(s); expr_free(term); if (d) expr_free(d);             \
                }                                                                   \
            } else if (real) expr_free(real);                                       \
        } while (0)

    /* PolyLog[2, g] — Moebius candidates from families A-D; g is kept so the
     * level-1 terms can use the log Log[1 - g] that its derivative carries. */
    #define ADD_PLOG(garg, oglevel)                                                 \
        do {                                                                        \
            Expr* g_ = (garg);                                                      \
            if (g_) {                                                               \
                oglev[nog] = (oglevel);                                             \
                onemg[nog++] = mk_plus2(mk_int(1), mk_neg(expr_copy(g_)));          \
                ADD_TERM(expr_new_function(mk_sym("PolyLog"),                       \
                    (Expr*[]){ mk_int(2), g_ }, 2), 0);                             \
            }                                                                       \
        } while (0)

    for (size_t i = 0; i < nr; i++) {
        /* (A) rho_i/theta ; (B) theta/rho_i */
        ADD_PLOG(rt_eval1("Together",
            mk_times2(expr_copy(rs[i]), mk_pow(expr_copy(th), mk_int(-1)))), 1);
        ADD_PLOG(rt_eval1("Together",
            mk_times2(expr_copy(th), mk_pow(expr_copy(rs[i]), mk_int(-1)))), 2);
    }
    size_t nog_ab = nog;
    for (size_t i = 0; i < nr; i++)
        for (size_t j = 0; j < nr; j++) {
            if (i == j) continue;
            /* (C) affine (theta-rho_i)/(rho_j-rho_i) */
            ADD_PLOG(rt_eval1("Together", mk_times2(
                    mk_plus2(expr_copy(th), mk_neg(expr_copy(rs[i]))),
                    mk_pow(mk_plus2(expr_copy(rs[j]), mk_neg(expr_copy(rs[i]))),
                           mk_int(-1)))), 3);
            /* (D) root-to-root (theta-rho_i)/(theta-rho_j) */
            ADD_PLOG(rt_eval1("Together", mk_times2(
                    mk_plus2(expr_copy(th), mk_neg(expr_copy(rs[i]))),
                    mk_pow(mk_plus2(expr_copy(th), mk_neg(expr_copy(rs[j]))),
                           mk_int(-1)))), 3);
        }
    #undef ADD_PLOG
    /* level 0: cross terms x Log[theta-rho_k], single Log[theta-rho_k], and the
     * Log-Log products. */
    for (size_t k = 0; k < nr; k++) {
        ADD_TERM(mk_times2(expr_copy(x), mk_log(expr_copy(facs[k]))), 0);
        ADD_TERM(mk_log(expr_copy(facs[k])), 0);
    }
    for (size_t i = 0; i < nr; i++)
        for (size_t j = i; j < nr; j++)
            ADD_TERM(mk_times2(mk_log(expr_copy(facs[i])), mk_log(expr_copy(facs[j]))), 0);
    /* root-at-0 monomials x^2/2 and x. */
    ADD_TERM(mk_times2(mk_pow(expr_copy(x), mk_int(2)),
                       expr_new_function(mk_sym("Rational"),
                          (Expr*[]){ mk_int(1), mk_int(2) }, 2)), 0);
    ADD_TERM(expr_copy(x), 0);
    /* levels 1-3: the polylogs' own logs Log[1 - g]; level 5: products of the
     * A/B ones. */
    for (size_t i = 0; i < nog; i++) {
        ADD_TERM(mk_times2(expr_copy(x), mk_log(expr_copy(onemg[i]))), oglev[i]);
        ADD_TERM(mk_log(expr_copy(onemg[i])), oglev[i]);
    }
    for (size_t i = 0; i < nog_ab; i++)
        for (size_t j = i; j < nog_ab; j++)
            ADD_TERM(mk_times2(mk_log(expr_copy(onemg[i])),
                               mk_log(expr_copy(onemg[j]))), 5);
    /* level 4: the integration-by-parts terms x Log[w], Log[w] of each
     * outer log Log[w] of the integrand (theta form, as collected) -- the
     * kernel a Log[w] that is not one of the above (Log[E^x + E^(2 x)]) needs. */
    for (size_t i = 0; i < nw; i++) {
        ADD_TERM(mk_times2(expr_copy(x), mk_log(expr_copy(ws[i]))), 4);
        ADD_TERM(mk_log(expr_copy(ws[i])), 4);
    }
    #undef ADD_TERM
    expr_free(th2exp);

    /* 5-6. match norm[F] == Sum dbasis level by level; verified answer or NULL. */
    Expr* Fk = norm_exp(expr_copy(F), ekrule, logrule, x, th, &K);
    Expr* result = NULL;
    if (Fk && !has_bad_log_exp(Fk, x, th) && nc > 0) {
        for (int L = 0; L <= 5 && !result; L++) {
            bool any = false;          /* a level with no new candidate adds nothing */
            for (size_t i = 0; i < nc; i++) if (lev[i] == L) { any = true; break; }
            if (any)
                result = chde_solve_level(f, x, th, Fk, basis, dbasis, syms, lev, nc, L, &K);
        }
    }
    if (Fk) expr_free(Fk);

    /* 7. cleanup. */
    for (size_t i = 0; i < nc; i++) { expr_free(basis[i]); expr_free(dbasis[i]); expr_free(syms[i]); }
    free(basis); free(dbasis); free(syms); free(lev);
    for (size_t i = 0; i < nog; i++) expr_free(onemg[i]);
    free(onemg); free(oglev);
    chde_ker_free(&K);
    for (size_t k = 0; k < nr; k++) expr_free(facs[k]);
    free(facs);
    for (size_t i = 0; i < nr; i++) expr_free(rs[i]);
    for (size_t i = 0; i < nw; i++) expr_free(ws[i]);
    expr_free(ekrule); expr_free(logrule);
    expr_free(F); expr_free(th); expr_free(c);
    return result;
}

/* Integrate`Cherry`DilogExp[f, x] — direct debuggable surface for the engine,
 * bypassing the cascade (tests and benchmarks call it head-to-head with the .m
 * prototype).  Returns the antiderivative or leaves the call unevaluated.
 * Registered by cherry_builtins_init (cherry_driver.c). */
Expr* builtin_cherry_dilog_exp(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    return rt_cherry_dilog_exp(res->data.function.args[0],
                               res->data.function.args[1]);
}
