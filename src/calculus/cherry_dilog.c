/* cherry_dilog.c — dilogarithm integration (Cherry degree-2 Sigma-decomposition).
 *
 * Integrands R(x) Log[w] whose antiderivative is a combination of Log-Log products
 * and dilogarithms PolyLog[2, g], solved by matching IN THE LOG TOWER: each Log
 * kernel is an independent variable, and D[PolyLog[2,g]] = -Log[1-g] g'/g is a
 * rational function of the kernels (Mathilda reduces PolyLog[1,g] = -Log[1-g]
 * automatically).  The dilogarithm arguments are the degree-1 Sigma-decomposition
 * candidates g_ij = (x - r_i)/(r_j - r_i) between the RATIONAL ROOTS r_k of the
 * linear factors of {w, den(R)} (g(r_i)=0, g(r_j)=1), so 1-g is again a linear
 * factor.  Setting D[ansatz] == R Log[w] as a polynomial identity in {kernels, x}
 * gives a linear system over the constants, closed by Solve.  The kernels are
 * exact (risch_logkernel.h: one independent symbol per distinct canonical log
 * argument, no PowerExpand), so the matched identity holds over C; the answer is
 * accepted only through rt_answer_verified_analytic.
 *
 * Generalises the single-term rt_try_dilog recognizer (K Log[1+p x]/x ->
 * -K PolyLog[2,-p x]) to the Log-Log + PolyLog[2] answer form:
 *   INT Log[x]/(1+x) dx = Log[x] Log[1+x] + PolyLog[2,-x],
 *   INT Log[x]/(1-x) dx = PolyLog[2, 1-x].
 *
 * Scope of THIS increment: a single log kernel Log[w] (w a monic linear factor)
 * over a rational R whose denominator splits into monic linear factors.  The
 * transcendental-constant root-spacing case (Log[2+x]/x, root spacing != 1) IS
 * handled: a dilog whose derivative leaves a Log of a CONSTANT (e.g.
 * D[PolyLog[2,-x/2]] = -Log[1+x/2]/x contributing a Log[2]) is admitted, the
 * constant flowing into a Log-Log answer term Log[2] Log[x]
 * (INT Log[2+x]/x = Log[2] Log[x] - PolyLog[2,-x/2]).  Only a residual Log of an
 * x-DEPENDENT argument (a reversed root pair -> Log[-x] = i pi shift) drops the
 * candidate.  The multi-log / higher-degree Sigma-decomposition (degree > 1 in
 * the log tower, Log[x] Log[1+x]/x) remains a later increment; it declines
 * cleanly (the higher-weight polylog is not in the candidate basis).
 */

#include "cherry_dilog.h"
#include "risch_util.h"
#include "risch_logkernel.h"       /* exact log kernels, leveled solve */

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

/* True if c is a manifestly POSITIVE real rational constant (integer > 0, or a
 * Rational with positive numerator — Mathilda normalizes denominators positive). */
static bool is_pos_rational(Expr* c) {
    if (c->type == EXPR_INTEGER) return c->data.integer > 0;
    if (c->type == EXPR_BIGINT)  return mpz_sgn(c->data.bigint) > 0;
    if (c->type == EXPR_REAL)    return c->data.real > 0;
    if (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL
        && c->data.function.head->data.symbol.name == intern_symbol("Rational")
        && c->data.function.arg_count == 2)
        return is_pos_rational(c->data.function.args[0]);
    return false;
}

/* True if the kernel-normalised candidate derivative e carries a Log that
 * disqualifies the candidate:
 *   (a) Log of an x-DEPENDENT argument -- one the kernel table could not take
 *       (a genuinely unmatched log), or
 *   (b) a constant Log that is not of a positive rational, or I / Pi.  With
 *       exact kernels these are no longer a soundness matter (a constant is a
 *       constant), only of form: they keep complex constants out of the
 *       coefficient solve, as before.
 * A Log of a POSITIVE constant (Log[2], Log[1/2] from a forward pair with root
 * spacing != 1, or the content split of a kernel) is kept -- it becomes the
 * Log-Log answer term Log[2] Log[x], closing the transcendental-root-spacing
 * case. */
static bool has_bad_log(Expr* e, Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == intern_symbol("Pi");
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == intern_symbol("Complex")) return true;   /* I from Log[-1] */
        if (h == intern_symbol("Log") && e->data.function.arg_count == 1) {
            Expr* arg = e->data.function.args[0];
            if (!rt_free_of_x(arg, x)) return true;       /* (a) x-dependent */
            if (!is_pos_rational(arg))  return true;       /* (b) non-positive const */
        }
    }
    if (has_bad_log(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_bad_log(e->data.function.args[i], x)) return true;
    return false;
}

/* True if e carries a Log of an x-dependent argument (one the kernel table
 * could not take): the integrand is then not rational in the kernels. */
static bool has_x_log(Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == intern_symbol("Log")
        && e->data.function.arg_count == 1
        && !rt_free_of_x(e->data.function.args[0], x)) return true;
    if (has_x_log(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_x_log(e->data.function.args[i], x)) return true;
    return false;
}

/* Collect the distinct x-dependent Log[w] arguments in e into ws[] (owned copies,
 * deduped), up to cap.  Returns the count. */
static void collect_logs(Expr* e, Expr* x, Expr** ws, size_t* n, size_t cap) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == intern_symbol("Log")
        && e->data.function.arg_count == 1) {
        Expr* w = e->data.function.args[0];
        if (!rt_free_of_x(w, x)) {
            for (size_t i = 0; i < *n; i++) if (expr_eq(ws[i], w)) return;
            if (*n < cap) ws[(*n)++] = expr_copy(w);
            return;
        }
    }
    collect_logs(e->data.function.head, x, ws, n, cap);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        collect_logs(e->data.function.args[i], x, ws, n, cap);
}

/* Rational roots of a polynomial p in x (via Solve), appended to rs[] deduped. */
static void collect_rational_roots(Expr* p, Expr* x, Expr** rs, size_t* n, size_t cap) {
    if (!p || rt_degree(p, x) < 1) return;
    Expr* sols = rt_eval2("Solve",
        expr_new_function(mk_sym("Equal"), (Expr*[]){ expr_copy(p), mk_int(0) }, 2),
        expr_copy(x));
    if (sols && sols->type == EXPR_FUNCTION && rt_head_is(sols, "List")) {
        for (size_t i = 0; i < sols->data.function.arg_count && *n < cap; i++) {
            Expr* rule = sols->data.function.args[i];
            if (rule->type != EXPR_FUNCTION || !rt_head_is(rule, "List")
                || rule->data.function.arg_count != 1) continue;
            Expr* rr = rule->data.function.args[0];
            if (rr->type != EXPR_FUNCTION || !rt_head_is(rr, "Rule")) continue;
            Expr* val = rr->data.function.args[1];
            /* keep only rational roots */
            bool rat = (val->type == EXPR_INTEGER || val->type == EXPR_BIGINT)
                || (val->type == EXPR_FUNCTION && rt_head_is(val, "Rational"));
            if (!rat) continue;
            bool dup = false;
            for (size_t k = 0; k < *n; k++) if (expr_eq(rs[k], val)) { dup = true; break; }
            if (!dup) rs[(*n)++] = expr_copy(val);
        }
    }
    if (sols) expr_free(sols);
}

Expr* rt_cherry_dilog(Expr* f, Expr* x) {
    /* 1. log kernels present, and F = f with each Log[w_i] -> t_i. */
    Expr* ws[8]; size_t nw = 0;
    collect_logs(f, x, ws, &nw, 8);
    if (nw == 0 || nw > 4) { for (size_t i = 0; i < nw; i++) expr_free(ws[i]); return NULL; }

    Expr** ts = malloc(nw * sizeof(Expr*));
    Expr* rules[8];
    for (size_t i = 0; i < nw; i++) {
        char nm[24]; snprintf(nm, sizeof(nm), "chdl$t%zu", i);
        ts[i] = mk_sym(nm);
        rules[i] = expr_new_function(mk_sym("Rule"),
            (Expr*[]){ mk_log(expr_copy(ws[i])), expr_copy(ts[i]) }, 2);
    }
    Expr* rl = expr_new_function(mk_sym("List"), rules, nw);
    Expr* F = rt_eval_own(expr_new_function(mk_sym("ReplaceAll"),
        (Expr*[]){ expr_copy(f), rl }, 2));
    /* require F rational in x and LINEAR (degree <= 1) in every log kernel. */
    bool ok = F && rt_free_of_head(F, "Log");
    for (size_t i = 0; ok && i < nw; i++) {
        if (rt_is_poly(F, ts[i])) { ok = rt_degree(F, ts[i]) <= 1; continue; }
        /* rt_degree borrows its argument: the numerator is ours to free. */
        Expr* num = rt_eval1("Numerator", rt_eval1("Together", expr_copy(F)));
        ok = num && rt_degree(num, ts[i]) <= 1;
        if (num) expr_free(num);
    }
    if (F) expr_free(F);
    if (!ok) { for (size_t i = 0; i < nw; i++) { expr_free(ws[i]); expr_free(ts[i]); }
               free(ts); return NULL; }

    /* 2. rational roots of {numerator and denominator of each w_i, denominator
     * of f} (a rational w such as (1 + x)/x carries the factors of both). */
    Expr* rs[16]; size_t nr = 0;
    for (size_t i = 0; i < nw; i++) {
        Expr* tw = rt_eval1("Together", expr_copy(ws[i]));
        if (!tw) continue;
        for (int part = 0; part < 2; part++) {
            Expr* p = rt_eval1(part ? "Denominator" : "Numerator", expr_copy(tw));
            if (p && rt_is_poly(p, x)) collect_rational_roots(p, x, rs, &nr, 16);
            if (p) expr_free(p);
        }
        expr_free(tw);
    }
    Expr* den = rt_eval1("Denominator", rt_eval1("Together", expr_copy(f)));
    if (den) { collect_rational_roots(den, x, rs, &nr, 16); expr_free(den); }
    if (nr < 2) { for (size_t i = 0; i < nw; i++) { expr_free(ws[i]); expr_free(ts[i]); }
                  free(ts); for (size_t i = 0; i < nr; i++) expr_free(rs[i]); return NULL; }

    /* 3. the linear factors x - r_k, and the exact log kernels
     * (risch_logkernel.h).  Every distinct logarithm is its own symbol, keyed
     * by Factor[Together[z]] with only a positive rational content split off,
     * so the identity matched in step 5 holds over C.  The PowerExpand
     * normalisation this replaced (Log[x^2] -> 2 Log[x]) holds on the positive
     * axis only: it matched Log[x^2]/(1 + x) to 2 Log[x] Log[1 + x] +
     * 2 PolyLog[2, -x], wrong for x < 0, and the final check then declined.
     * The kernels of the factors and of the integrand's own logs are
     * registered first; a candidate whose derivative needs any other kernel
     * (a reversed root pair, D[PolyLog[2, 1 + x]] = -Log[-x]/(1 + x)) goes to
     * the last level. */
    Expr** facs = malloc(nr * sizeof(Expr*));   /* x - r_k */
    for (size_t k = 0; k < nr; k++)
        facs[k] = rt_eval_own(mk_plus2(expr_copy(x), mk_neg(expr_copy(rs[k]))));  /* x - r_k */
    RtLogKer K;
    rt_logker_init(&K, "chdl$");
    for (size_t k = 0; k < nr; k++) expr_free(rt_logker_log(facs[k], x, NULL, &K));
    for (size_t i = 0; i < nw; i++) expr_free(rt_logker_log(ws[i], x, NULL, &K));
    size_t nbase = K.n;
    /* The log of each factor as the answer spells it: the integrand's own
     * Log[w] when it is the same kernel up to a positive content (Log[1 + 2 x]
     * for the factor x + 1/2), so the answer carries no Log[2] bookkeeping
     * terms; else Log[x - r_k]. */
    Expr** flog = malloc(nr * sizeof(Expr*));
    for (size_t k = 0; k < nr; k++) {
        Expr* kf = rt_logker_log(facs[k], x, NULL, &K);
        Expr* sym = NULL;              /* the kernel symbol of the factor */
        for (size_t q = 0; q < K.n && !sym; q++)
            if (!rt_free_of_x(kf, K.s[q])) sym = K.s[q];
        flog[k] = NULL;
        for (size_t i = 0; sym && i < nw && !flog[k]; i++) {
            Expr* kw = rt_logker_log(ws[i], x, NULL, &K);
            bool same = !rt_free_of_x(kw, sym)
                && (kw->type == EXPR_SYMBOL
                    || (rt_head_is(kw, "Plus") && kw->data.function.arg_count == 2));
            if (same) flog[k] = mk_log(expr_copy(ws[i]));
            expr_free(kw);
        }
        if (!flog[k]) flog[k] = mk_log(expr_copy(facs[k]));
        expr_free(kf);
    }

    /* 4. candidates + unknown coefficients, by level:
     *    0  the classical ansatz: Log-Log products of the factors, dilogs
     *       PolyLog[2, (x-r_i)/(r_j-r_i)] (ordered pairs i != j), single logs;
     *    1  the by-parts terms of the integrand's own logs Log[w]: Log[w] times
     *       each factor log, and Log[w] itself -- the kernel an answer needs
     *       when Log[w] is not a factor log (Log[x^2] Log[1 + x] +
     *       2 PolyLog[2, -x] for Log[x^2]/(1 + x));
     *    2  the products Log[w_i] Log[w_j] of the integrand's logs;
     *    3  every candidate whose derivative carries a kernel outside the base.
     *    Each level is tried only when the ones below it have no verified
     *    solution, so the classical form is kept wherever it is right. */
    size_t nll = nr * (nr + 1) / 2, ndl = nr * (nr - 1), nsl = nr;
    size_t cap = nll + ndl + nsl + nw * nr + nw * (nw + 1) / 2 + nw;
    Expr** basis  = malloc(cap * sizeof(Expr*));   /* the answer term          */
    Expr** dbasis = malloc(cap * sizeof(Expr*));   /* its derivative, kernels  */
    Expr** syms   = malloc(cap * sizeof(Expr*));
    int*   lev    = malloc(cap * sizeof(int));
    size_t ci = 0;

    /* A candidate is admissible only if its kernel-normalised derivative is
     * rational in {x, kernels} with constant logs of POSITIVE rationals only
     * (has_bad_log); its level is raised to 2 when it needs a new kernel. */
    #define ADD_TERM(answer_term, level)                                            \
        do {                                                                        \
            char sn[24]; snprintf(sn, sizeof(sn), "chdl$c%zu", ci);                 \
            Expr* s = mk_sym(sn);                                                   \
            Expr* term = mk_times2(expr_copy(s), (answer_term));                    \
            Expr* dr = rt_logker_normalize(                                         \
                rt_eval2("D", expr_copy(term), expr_copy(x)), x, NULL, &K);         \
            if (dr && ci < cap && !has_bad_log(dr, x)) {                            \
                int lv = (level);                                                   \
                for (size_t q = nbase; q < K.n; q++)                                \
                    if (!rt_free_of_x(dr, K.s[q])) { lv = 3; break; }               \
                syms[ci] = s; basis[ci] = term; dbasis[ci] = dr; lev[ci] = lv; ci++; \
            } else {                                                                \
                expr_free(s); expr_free(term); if (dr) expr_free(dr);               \
            }                                                                       \
        } while (0)

    for (size_t i = 0; i < nr; i++)
        for (size_t j = i; j < nr; j++)
            ADD_TERM(mk_times2(expr_copy(flog[i]), expr_copy(flog[j])), 0);
    for (size_t i = 0; i < nr; i++)
        for (size_t j = 0; j < nr; j++) {
            if (i == j) continue;
            Expr* g = rt_eval1("Together", mk_times2(
                mk_plus2(expr_copy(x), mk_neg(expr_copy(rs[i]))),
                mk_pow(mk_plus2(expr_copy(rs[j]), mk_neg(expr_copy(rs[i]))), mk_int(-1))));
            ADD_TERM(expr_new_function(mk_sym("PolyLog"),
                (Expr*[]){ mk_int(2), g }, 2), 0);
        }
    for (size_t k = 0; k < nr; k++)
        ADD_TERM(expr_copy(flog[k]), 0);
    for (size_t i = 0; i < nw; i++) {
        for (size_t k = 0; k < nr; k++)
            ADD_TERM(mk_times2(mk_log(expr_copy(ws[i])), expr_copy(flog[k])), 1);
        for (size_t j = i; j < nw; j++)
            ADD_TERM(mk_times2(mk_log(expr_copy(ws[i])), mk_log(expr_copy(ws[j]))), 2);
        ADD_TERM(mk_log(expr_copy(ws[i])), 1);
    }
    #undef ADD_TERM
    size_t nc = ci;                   /* actual number of admissible candidates */

    /* 5-6. match f (kernel form) == Sum dbasis level by level, as a polynomial
     * identity in {x, kernels}; coefficients by an explicit Solve for OUR
     * unknowns (a root-spacing-!=1 dilog leaves a transcendental constant Log[c]
     * that SolveAlways would try to solve for too).  The answer is accepted
     * only through rt_answer_verified_analytic: D[Q] - f vanishes over C. */
    Expr* Fk = rt_logker_normalize(expr_copy(f), x, NULL, &K);
    Expr* result = NULL;
    if (Fk && !has_x_log(Fk, x) && nc > 0) {
        for (int L = 0; L <= 3 && !result; L++) {
            bool any = false;          /* a level with no new candidate adds nothing */
            for (size_t i = 0; i < nc; i++) if (lev[i] == L) { any = true; break; }
            if (any)
                result = rt_logker_solve_level(f, x, Fk, basis, dbasis, syms, lev, nc, L,
                                               &K, (Expr*[]){ x }, 1);
        }
    }
    if (Fk) expr_free(Fk);

    for (size_t i = 0; i < nc; i++) { expr_free(basis[i]); expr_free(dbasis[i]); expr_free(syms[i]); }
    free(basis); free(dbasis); free(syms); free(lev);
    rt_logker_free(&K);
    for (size_t k = 0; k < nr; k++) { expr_free(facs[k]); expr_free(flog[k]); expr_free(rs[k]); }
    free(facs); free(flog);
    for (size_t i = 0; i < nw; i++) { expr_free(ws[i]); expr_free(ts[i]); }
    free(ts);
    return result;
}
