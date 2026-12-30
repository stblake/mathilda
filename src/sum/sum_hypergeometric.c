/*
 * sum_hypergeometric.c -- Sum`Hypergeometric: infinite hypergeometric series.
 *
 * For a summand t(k) whose term ratio t(k+1)/t(k) is a rational function of k,
 * the infinite sum from a concrete lower bound is a generalized hypergeometric
 * function:
 *
 *     Sum_{k=imin}^{Infinity} t(k) = t(imin) * pFq({a}, {b}, z),
 *
 * where the upper/lower parameters and the argument z are read off by factoring
 * the (reindexed) term ratio into monic linear factors over Q:
 *
 *     t(imin+m+1)/t(imin+m) = z * prod_i (m + a_i) / ( prod_j (m + b_j) (m+1) ).
 *
 * The (m+1) is the canonical factorial factor.  Numerator roots give the upper
 * parameters, the remaining denominator roots the lower parameters, and the
 * ratio of leading coefficients is z.  The result is handed to HypergeometricPFQ,
 * which reduces the common cases to elementary closed forms (e.g. 0F0 -> E^z,
 * the geometric 1F0(1) -> 1/(1-z)) and otherwise returns the pFq itself.
 *
 *   Sum`Hypergeometric[f, k, imin, Infinity]  -> t(imin) pFq({a},{b},z)
 *
 * Only the infinite case with a concrete integer lower bound is handled; every
 * other shape (and a non-rational term ratio, an irrational/complex root, or a
 * divergent p > q+1 series) falls through unevaluated so the cascade can try the
 * next stage or leave Sum[...] held.
 */

#include "sum_internal.h"
#include "symtab.h"
#include "eval.h"
#include "expr.h"
#include "attr.h"
#include "poly.h"
#include "arithmetic.h"   /* is_infinity_sym */
#include "sym_names.h"
#include "message.h"   /* mth_msg_suppress_push: quiet internal probes */
#include <string.h>
#include <stdlib.h>
#include <stdint.h>

#define SUM_HG_MAX_DEGREE 256   /* cap on the linear-factor deflation loop */

/* Set while Sum`Tail reads off a tail series; see hg_sum_from's boundary
 * gate. */
static bool g_hg_tail_mode = false;

/* True iff e still contains a pFq anywhere -- HypergeometricPFQ or a named
 * Hypergeometric0F1/1F1/2F1, which keep their head unevaluated -- i.e. the
 * pFq did not reduce to a closed form. */
static bool hg_contains_pfq(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_HypergeometricPFQ || h == SYM_Hypergeometric0F1 ||
            h == SYM_Hypergeometric1F1 || h == SYM_Hypergeometric2F1) return true;
    }
    if (hg_contains_pfq(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (hg_contains_pfq(e->data.function.args[i])) return true;
    return false;
}

/* Rewrite Binomial[a, b] -> a! / (b! (a-b)!) throughout e (returns an owned
 * copy; e is not consumed).  Mathilda's Simplify reduces Factorial ratios but
 * not Binomial/Gamma/Pochhammer ratios, so this exposes the rational term ratio
 * of a binomial hypergeometric term (e.g. 2^k/Binomial[2k,k]) to the detector. */
static Expr* hg_expand_binomial(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const Expr* h = e->data.function.head;
    size_t n = e->data.function.arg_count;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Binomial && n == 2) {
        Expr* a = hg_expand_binomial(e->data.function.args[0]);
        Expr* b = hg_expand_binomial(e->data.function.args[1]);
        Expr* amb = expr_new_function(expr_new_symbol(SYM_Plus),
            (Expr*[]){ expr_copy(a),
                       expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ expr_new_integer(-1), expr_copy(b) }, 2) }, 2);
        Expr* fa   = expr_new_function(expr_new_symbol(SYM_Factorial), (Expr*[]){ a }, 1);
        Expr* fb   = expr_new_function(expr_new_symbol(SYM_Factorial), (Expr*[]){ b }, 1);
        Expr* famb = expr_new_function(expr_new_symbol(SYM_Factorial), (Expr*[]){ amb }, 1);
        return expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ fa,
                       expr_new_function(expr_new_symbol(SYM_Power),
                           (Expr*[]){ fb, expr_new_integer(-1) }, 2),
                       expr_new_function(expr_new_symbol(SYM_Power),
                           (Expr*[]){ famb, expr_new_integer(-1) }, 2) }, 3);
    }
    /* Pochhammer[a, k] = Gamma[a + k]/Gamma[a]: the term ratio of a
     * Pochhammer then simplifies to the rational a + k. */
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Pochhammer && n == 2) {
        Expr* a = hg_expand_binomial(e->data.function.args[0]);
        Expr* b = hg_expand_binomial(e->data.function.args[1]);
        Expr* apb = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ expr_copy(a), b }, 2);
        return expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Gamma), (Expr*[]){ apb }, 1),
                       expr_new_function(expr_new_symbol(SYM_Power),
                           (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Gamma), (Expr*[]){ a }, 1),
                                      expr_new_integer(-1) }, 2) }, 2);
    }
    Expr** nargs = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) nargs[i] = hg_expand_binomial(e->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy((Expr*)h), nargs, n);
    free(nargs);
    return out;
}

/* e is a polynomial in var? */
static bool hg_poly_in(Expr* e, Expr* var) {
    Expr* vars[1] = { var };
    return is_polynomial(e, vars, 1);
}

/* degree of e in var (expanding first). */
static int hg_pdeg(Expr* e, Expr* var) {
    Expr* ea[1] = { expr_copy(e) };
    Expr* ex = sum_eval("Expand", ea, 1);
    int d = get_degree_poly(ex, var);
    expr_free(ex);
    return d;
}

/* Pull the first root r out of a Solve result List[List[Rule[var, r]], ...].
 * Returns an owned copy of r, or NULL if the shape is anything else (e.g. an
 * unsolved Solve[...] or an empty solution set). */
static Expr* hg_first_root(Expr* sol) {
    if (!sol || sol->type != EXPR_FUNCTION) return NULL;
    if (sol->data.function.head->type != EXPR_SYMBOL
        || sol->data.function.head->data.symbol.name != SYM_List
        || sol->data.function.arg_count < 1) return NULL;
    Expr* s0 = sol->data.function.args[0];
    if (s0->type != EXPR_FUNCTION
        || s0->data.function.head->type != EXPR_SYMBOL
        || s0->data.function.head->data.symbol.name != SYM_List
        || s0->data.function.arg_count < 1) return NULL;
    Expr* rule = s0->data.function.args[0];
    if (rule->type != EXPR_FUNCTION
        || rule->data.function.head->type != EXPR_SYMBOL
        || rule->data.function.head->data.symbol.name != SYM_Rule
        || rule->data.function.arg_count != 2) return NULL;
    return expr_copy(rule->data.function.args[1]);
}

/* Factor polynomial P (in var) as lc * prod_i (var + a_i) with each a_i free
 * of var.  On success returns true and fills *params (owned array, *np entries,
 * each owned) and *lc (owned, the remaining constant).  Returns false if P does
 * not split into rational/parametric linear factors (e.g. an irreducible
 * quadratic). */
static bool hg_linear_params(Expr* P, Expr* var,
                             Expr*** params, size_t* np, Expr** lc) {
    /* An irreducible factor of degree >= 3 has radical or Root[] roots: the
     * deflation below then does algebraic-number arithmetic on them (minutes
     * for k^5 + 2, k^6 + k + 1 -- review H1) to build a pFq whose parameters
     * are Root objects, of no use as a closed form.  Decline at once. */
    {
        Expr* fl = sum_eval("FactorList", (Expr*[]){ expr_copy(P) }, 1);
        bool high = false;
        if (fl && fl->type == EXPR_FUNCTION)
            for (size_t i = 0; i < fl->data.function.arg_count && !high; i++) {
                Expr* pr = fl->data.function.args[i];
                if (pr->type == EXPR_FUNCTION && pr->data.function.arg_count == 2
                    && hg_poly_in(pr->data.function.args[0], var)
                    && hg_pdeg(pr->data.function.args[0], var) >= 3)
                    high = true;
            }
        if (fl) expr_free(fl);
        if (high) return false;
    }
    size_t cap = 4, n = 0;
    Expr** ps = malloc(sizeof(Expr*) * cap);
    Expr* work = expr_copy(P);

    for (int guard = 0; guard < SUM_HG_MAX_DEGREE; guard++) {
        int d = hg_pdeg(work, var);
        if (d <= 0) { *params = ps; *np = n; *lc = work; return true; }

        Expr* eq = expr_new_function(expr_new_symbol(SYM_Equal),
                       (Expr*[]){ expr_copy(work), sum_int(0) }, 2);
        Expr* sol = sum_eval("Solve", (Expr*[]){ eq, expr_copy(var) }, 2);
        Expr* r = hg_first_root(sol);
        expr_free(sol);
        if (!r || !sum_free_of(r, var)) {
            if (r) expr_free(r);
            goto fail;
        }

        /* param = -r, cancelled: Solve hands back the root of p (n - k) as
         * (-p + n p)/p, and an uncancelled parameter both defeats the pFq
         * theorems' parameter tests (1 - n must read as 1 - n) and leaks into
         * the closed form as an exponent (Sum[k Binomial[n, k] p^k q^(n - k),
         * {k, 0, n}] had (1 + p/q)^((p - n p)/p)). */
        Expr* param = sum_eval("Cancel", (Expr*[]){
            sum_eval("Times", (Expr*[]){ sum_int(-1), expr_copy(r) }, 2) }, 1);
        if (n == cap) { cap *= 2; ps = realloc(ps, sizeof(Expr*) * cap); }
        ps[n++] = param;

        /* deflate: work = PolynomialQuotient[work, var - r, var] */
        Expr* lin = expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ expr_copy(var),
                                   expr_new_function(expr_new_symbol(SYM_Times),
                                       (Expr*[]){ sum_int(-1), r }, 2) }, 2);
        Expr* q = sum_eval("PolynomialQuotient",
                      (Expr*[]){ expr_copy(work), lin, expr_copy(var) }, 3);
        expr_free(work);
        work = q;
        if (hg_pdeg(work, var) >= d) goto fail;   /* degree must drop */
    }

fail:
    for (size_t i = 0; i < n; i++) expr_free(ps[i]);
    free(ps);
    expr_free(work);
    return false;
}

/* List[elems...] from an owned array (adopts the elements; copies pointers). */
static Expr* hg_make_list(Expr** elems, size_t n) {
    Expr* l = expr_new_function(expr_new_symbol(SYM_List), elems, n);
    return l;
}

Expr* builtin_sum_hypergeometric(Expr* res);

/* Is the term f at var = at zero?  A Binomial with a negative-integer lower
 * index stays symbolic (Binomial[n, -2], as in the reference) although it is 0
 * for the admissible n, so the factorial expansion is consulted as well:
 * n!/((-2)! (n + 2)!) has the pole (-2)! in its denominator and evaluates to 0.
 * Without it Sum[Binomial[n, k], {k, -2, n}] was read off its first term,
 * Binomial[n, -2] pFq(...), which is 0 at every n (the value is 2^n). */
static bool hg_term_is_zero(Expr* f, Expr* var, Expr* at) {
    /* An internal probe: a term at a pole (Binomial[n, k]/(k + 1) at
     * k = -1) is 1/0, and its Power::infy must neither print nor reach a
     * Check[] around the Sum. */
    mth_msg_suppress_push();
    Expr* t = sum_subst(f, var, at);
    bool zero = t && t->type == EXPR_INTEGER && t->data.integer == 0;
    if (!zero && t) {
        Expr* tx = hg_expand_binomial(t);
        Expr* te = evaluate(tx);
        expr_free(tx);
        zero = te && te->type == EXPR_INTEGER && te->data.integer == 0;
        if (te) expr_free(te);
    }
    if (t) expr_free(t);
    mth_msg_suppress_pop();
    return zero;
}

static bool hg_has_singular(const Expr* e);

/* Does e contain 0^p with p not a number? */
static bool hg_has_symbolic_zero_power(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2 &&
        expr_is_numeric_zero(e->data.function.args[0]) &&
        (e->data.function.args[1]->type == EXPR_FUNCTION ||
         e->data.function.args[1]->type == EXPR_SYMBOL))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (hg_has_symbolic_zero_power(e->data.function.args[i])) return true;
    return false;
}

/* A copy of e with every 0^p (p not a number) replaced by KroneckerDelta[p, 0]. */
static Expr* hg_zero_power_to_delta(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2 &&
        expr_is_numeric_zero(e->data.function.args[0]) &&
        (e->data.function.args[1]->type == EXPR_FUNCTION ||
         e->data.function.args[1]->type == EXPR_SYMBOL))
        return expr_new_function(expr_new_symbol(SYM_KroneckerDelta),
                   (Expr*[]){ expr_copy(e->data.function.args[1]), sum_int(0) }, 2);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = hg_zero_power_to_delta(e->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return out;
}

/* Does e mention a symbol other than the numeric constants? */
static bool hg_mentions_param(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        const char* n = e->data.symbol.name;
        return !(n == SYM_Pi || n == SYM_E || n == SYM_I || n == SYM_Infinity ||
                 strcmp(n, "EulerGamma") == 0 || strcmp(n, "Catalan") == 0 ||
                 strcmp(n, "GoldenRatio") == 0);
    }
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (hg_mentions_param(e->data.function.args[i])) return true;
    return false;
}

/* Does e contain a Binomial / Gamma / Factorial / Pochhammer / Beta whose
 * arguments mention a symbol? */
static bool hg_has_param_combinatorial(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (n == SYM_Binomial || n == SYM_Gamma || n == SYM_Factorial ||
            strcmp(n, "Pochhammer") == 0 || strcmp(n, "Beta") == 0) {
            for (size_t i = 0; i < e->data.function.arg_count; i++)
                if (hg_mentions_param(e->data.function.args[i]))
                    return true;
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (hg_has_param_combinatorial(e->data.function.args[i])) return true;
    return false;
}

/* Is the (parameter-dependent) first term t(imin) exactly 0 when one of its
 * parameters takes a small positive integer value (1, 2, 3)?  Only terms
 * carrying a combinatorial factor of a parameter are examined: those are the
 * zeros that move the series' natural start (Binomial[0, j] = 0 for j >= 1). */
/* Collect the parameter symbols of e (each once) into vs[*n], cap 8. */
static void hg_collect_params(const Expr* e, const Expr** vs, size_t* n) {
    if (!e || *n >= 8) return;
    if (e->type == EXPR_SYMBOL) {
        if (!hg_mentions_param(e)) return;
        for (size_t i = 0; i < *n; i++)
            if (vs[i]->data.symbol.name == e->data.symbol.name) return;
        vs[(*n)++] = e;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        hg_collect_params(e->data.function.args[i], vs, n);
}

static bool hg_vanishes_at_integer_params(Expr* t) {
    if (!hg_has_param_combinatorial(t)) return false;
    const Expr* vs[8];
    size_t nv = 0;
    hg_collect_params(t, vs, &nv);
    bool zero = false;
    mth_msg_suppress_push();
    for (size_t i = 0; i < nv && !zero; i++) {
        Expr* v = (Expr*)vs[i];
        for (int64_t c = 1; c <= 3 && !zero; c++) {
            Expr* cv = sum_int(c);
            Expr* tv = sum_subst(t, v, cv);
            expr_free(cv);
            if (tv) {
                Expr* tx = hg_expand_binomial(tv);
                Expr* te = evaluate(tx);
                expr_free(tx);
                zero = expr_is_numeric_zero(tv) || (te && expr_is_numeric_zero(te));
                if (te) expr_free(te);
                expr_free(tv);
            }
        }
    }
    mth_msg_suppress_pop();
    return zero;
}

/* Largest |d| between the requested and the natural end (or start) of a
 * terminating series that is bridged by finitely many explicit terms. */
#define HG_BOUNDARY_SHIFT_MAX 64

/* Number of indices past a vanishing term that must also vanish before a
 * nonpositive-integer upper parameter is accepted as a genuine termination. */
#define HG_TERMINATION_PROBE 8

/* Is f identically 0 at var = imin + N + 1 + j for j = 0..PROBE-1?  That is
 * what a genuine termination looks like (Binomial[5, k], 1/Gamma[n - k + 1]):
 * the term ratio's zero at m = N is a pole of the summand's denominator
 * structure, so every later term vanishes too.  A zero of a numerator FACTOR
 * ((k - 3)^2/k!) kills one term only; the ratio t(m+1)/t(m) then stops
 * describing the series, and pFq would truncate it after the zero. */
static bool hg_terminates_genuinely(Expr* f, Expr* var, Expr* imin, int64_t N) {
    for (int64_t j = 0; j < HG_TERMINATION_PROBE; j++) {
        Expr* at = sum_eval("Plus", (Expr*[]){ expr_copy(imin), sum_int(N + 1 + j) }, 2);
        bool zero = hg_term_is_zero(f, var, at);
        expr_free(at);
        if (!zero) return false;
    }
    return true;
}

/* The series from the (first nonzero) index imin; see builtin_sum_hypergeometric.
 * *split_at is set to N >= 0 (and NULL returned) when the summand has an
 * interior zero at m = N + 1 (relative to imin) that is NOT a termination: the
 * caller sums the head explicitly and restarts after it. */
static Expr* hg_sum_from(Expr* f, Expr* var, Expr* imin, Expr* nterm,
                         int64_t* split_at) {
    *split_at = -1;

    /* Term ratio t(k+1)/t(k), reduced to a rational function num/den in var.
     * Binomials are first expanded to factorials so the ratio simplifies. */
    Expr* fx = hg_expand_binomial(f);
    Expr* nv = expr_new_function(expr_new_symbol(SYM_Plus),
                   (Expr*[]){ expr_copy(var), sum_int(1) }, 2);
    Expr* tshift = sum_subst(fx, var, nv);
    expr_free(nv);
    Expr* ratio_raw = expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ expr_copy(tshift),
                                     expr_new_function(expr_new_symbol(SYM_Power),
                                         (Expr*[]){ expr_copy(fx), sum_int(-1) }, 2) }, 2);
    Expr* simp = sum_eval("Simplify", (Expr*[]){ ratio_raw }, 1);
    Expr* ratio = sum_eval("Together", (Expr*[]){ simp }, 1);
    Expr* num = sum_eval("Numerator", (Expr*[]){ expr_copy(ratio) }, 1);
    Expr* den = sum_eval("Denominator", (Expr*[]){ ratio }, 1);

    /* Simplify keeps a factorial quotient whose rational reduction is not
     * smaller: 1/(2 n + 2 k + 4)! over 1/(2 n + 2 k + 2)! stays a quotient of
     * factorials, while the reciprocal ratio (2 n + 2 k + 2)!/(2 n + 2 k + 4)!
     * reduces.  Read the ratio as 1/(t(k)/t(k+1)) before giving up. */
    if (!hg_poly_in(num, var) || !hg_poly_in(den, var)) {
        expr_free(num); expr_free(den);
        Expr* inv_raw = expr_new_function(expr_new_symbol(SYM_Times),
                            (Expr*[]){ expr_copy(fx),
                                       expr_new_function(expr_new_symbol(SYM_Power),
                                           (Expr*[]){ expr_copy(tshift), sum_int(-1) }, 2) }, 2);
        Expr* inv = sum_eval("Simplify", (Expr*[]){ inv_raw }, 1);
        Expr* r2 = sum_eval("Together", (Expr*[]){
                       expr_new_function(expr_new_symbol(SYM_Power),
                           (Expr*[]){ inv, sum_int(-1) }, 2) }, 1);
        num = sum_eval("Numerator", (Expr*[]){ expr_copy(r2) }, 1);
        den = sum_eval("Denominator", (Expr*[]){ r2 }, 1);
    }
    expr_free(tshift); expr_free(fx);
    if (!hg_poly_in(num, var) || !hg_poly_in(den, var)) {
        expr_free(num); expr_free(den);
        return NULL;
    }

    /* Reindex to m >= 0: substitute var -> var + imin (no-op when imin == 0). */
    Expr* shift = expr_new_function(expr_new_symbol(SYM_Plus),
                      (Expr*[]){ expr_copy(var), expr_copy(imin) }, 2);
    Expr* num_m = sum_subst(num, var, shift);
    Expr* den_m = sum_subst(den, var, shift);
    expr_free(shift);
    expr_free(num); expr_free(den);

    Expr **A = NULL, **B = NULL, *lcN = NULL, *lcD = NULL;
    size_t p = 0, q = 0;
    if (!hg_linear_params(num_m, var, &A, &p, &lcN)) { expr_free(num_m); expr_free(den_m); return NULL; }
    if (!hg_linear_params(den_m, var, &B, &q, &lcD)) {
        for (size_t i = 0; i < p; i++) expr_free(A[i]);
        free(A); expr_free(lcN); expr_free(num_m); expr_free(den_m);
        return NULL;
    }
    expr_free(num_m); expr_free(den_m);

    /* Upper parameters start as the numerator roots. */
    size_t up_cap = p + 1, up_n = 0;
    Expr** up = malloc(sizeof(Expr*) * (up_cap ? up_cap : 1));
    for (size_t i = 0; i < p; i++) up[up_n++] = A[i];
    free(A);

    /* Lower parameters: the denominator roots minus one canonical (m+1)
     * factorial factor (param == 1).  If none is present, introduce the
     * factorial by adding an upper parameter 1 (the (m+1) in the denominator). */
    size_t lo_cap = q ? q : 1, lo_n = 0;
    Expr** lo = malloc(sizeof(Expr*) * lo_cap);
    Expr* one = sum_int(1);
    bool factorial_removed = false;
    for (size_t j = 0; j < q; j++) {
        if (!factorial_removed && expr_eq(B[j], one)) {
            factorial_removed = true;
            expr_free(B[j]);
        } else {
            lo[lo_n++] = B[j];
        }
    }
    free(B);
    expr_free(one);
    if (!factorial_removed) up[up_n++] = sum_int(1);

    /* A nonpositive-integer upper parameter -N ends the pFq series after
     * m = N.  Accept it only when the summand genuinely terminates there;
     * otherwise report the split point (infinite series) or decline (a
     * finite symbolic range: splitting would need the bound >= N). */
    for (size_t i = 0; i < up_n; i++) {
        if (up[i]->type != EXPR_INTEGER || up[i]->data.integer > 0) continue;
        int64_t N = -up[i]->data.integer;
        if (hg_terminates_genuinely(f, var, imin, N)) continue;
        if (!nterm) *split_at = N;
        for (size_t a = 0; a < up_n; a++) expr_free(up[a]);
        for (size_t b = 0; b < lo_n; b++) expr_free(lo[b]);
        free(up); free(lo); expr_free(lcN); expr_free(lcD);
        return NULL;
    }

    /* z = lcN / lcD. */
    Expr* z = sum_eval("Times",
                  (Expr*[]){ lcN,
                             expr_new_function(expr_new_symbol(SYM_Power),
                                 (Expr*[]){ lcD, sum_int(-1) }, 2) }, 2);

    /* Convergence gate.  p <= q is entire (sums for all z).  p == q+1 converges
     * only for |z| < 1 -- outside that, the elementary closed form is the
     * analytic continuation, NOT the value of the (divergent) series, so we must
     * NOT return it (e.g. Sum[2^k, {k,0,Infinity}] must stay Infinity/unevaluated,
     * not 1/(1-2) = -1).  p > q+1 always diverges.  When z is symbolic the gate
     * passes and the closed form is returned as the conventional CAS answer. */
    /* A finite symbolic upper bound: the sum to imax is the whole series
     * exactly when the series terminates there, i.e. an upper parameter is
     * -(imax - imin) (Pfaff-Saalschutz's -n, Chu-Vandermonde's -r). */
    /* The natural end need not be the requested one: the series of
     * Binomial[n, k] p^k q^(n - k) ends at k = n whether the range stops at
     * n - 1, n or n + 1.  With -M the terminating parameter (the series is
     * m = 0 .. M) and d = nterm - M a machine integer (the largest such d:
     * the earliest termination wins):
     *   d == 0  the range is the whole series;
     *   d >  0  the range runs d terms past the end -- those terms must vanish
     *           identically (checked at the symbolic indices), and then the
     *           range is the whole series;
     *   d <  0  the range stops -d terms short -- the series minus the terms
     *           imax + 1 .. imax - d, each a finite symbolic term.
     * Sum[Binomial[n, k] p^k q^(n - k), {k, 0, n - 1}] is (p + q)^n - p^n. */
    Expr* tail = NULL;   /* terms to subtract (d < 0) */
    if (nterm) {
        bool term = false;
        int64_t dbest = INT64_MIN;
        for (size_t i = 0; i < up_n; i++) {
            Expr* d = sum_eval("Simplify", (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Plus),
                                  (Expr*[]){ expr_copy(up[i]), expr_copy(nterm) }, 2) }, 1);
            if (d && d->type == EXPR_INTEGER && d->data.integer >= -HG_BOUNDARY_SHIFT_MAX
                && d->data.integer <= HG_BOUNDARY_SHIFT_MAX && d->data.integer > dbest)
                dbest = d->data.integer;
            if (d) expr_free(d);
        }
        if (dbest != INT64_MIN) {
            term = true;
            Expr* last = sum_eval("Plus", (Expr*[]){ expr_copy(imin), expr_copy(nterm) }, 2);
            if (dbest > 0) {
                /* f(last - dbest + j) == 0 for j = 1 .. dbest */
                for (int64_t j = 1; j <= dbest && term; j++) {
                    Expr* at = sum_eval("Plus", (Expr*[]){ expr_copy(last), sum_int(j - dbest) }, 2);
                    term = hg_term_is_zero(f, var, at);
                    expr_free(at);
                }
            } else if (dbest < 0) {
                size_t nt = (size_t)(-dbest);
                Expr** tt = malloc(sizeof(Expr*) * nt);
                mth_msg_suppress_push();   /* probe: a singular tail is discarded */
                for (int64_t j = 1; j <= -dbest; j++) {
                    Expr* at = sum_eval("Plus", (Expr*[]){ expr_copy(last), sum_int(j) }, 2);
                    tt[j - 1] = sum_subst(f, var, at);
                    expr_free(at);
                }
                tail = sum_eval("Plus", tt, nt);
                mth_msg_suppress_pop();
                free(tt);
                if (hg_has_singular(tail)) { expr_free(tail); tail = NULL; term = false; }
            }
            expr_free(last);
        }
        if (!term) {
            for (size_t i = 0; i < up_n; i++) expr_free(up[i]);
            for (size_t j = 0; j < lo_n; j++) expr_free(lo[j]);
            free(up); free(lo); expr_free(z);
            return NULL;
        }
    }
    bool diverges = false, boundary = false, boundary_proved = false;
    if (nterm) {
        /* terminating: a polynomial, no convergence question */
    } else if (up_n > lo_n + 1) {
        diverges = true;
    } else if (up_n == lo_n + 1) {
        Expr* absz = sum_eval("Abs", (Expr*[]){ expr_copy(z) }, 1);
        Expr* nz = sum_eval("N", (Expr*[]){ absz }, 1);
        if (nz->type == EXPR_REAL) {
            if (nz->data.real > 1.0 + 1e-9) {
                diverges = true;                                    /* |z| > 1 */
            } else if (nz->data.real > 1.0 - 1e-9) {
                /* |z| == 1: the series converges only for z != 1 (Dirichlet:
                 * partial sums of z^k stay bounded) AND when the term magnitude
                 * decays, i.e. the growth exponent sigma = Sum(up) - Sum(lo) - 1
                 * is < 0.  Otherwise it diverges and the pFq closed form would be
                 * a spurious analytic continuation. */
                Expr** st = malloc(sizeof(Expr*) * (up_n + lo_n + 1));
                size_t sn = 0;
                for (size_t i = 0; i < up_n; i++) st[sn++] = expr_copy(up[i]);
                for (size_t j = 0; j < lo_n; j++)
                    st[sn++] = expr_new_function(expr_new_symbol(SYM_Times),
                                   (Expr*[]){ sum_int(-1), expr_copy(lo[j]) }, 2);
                st[sn++] = sum_int(-1);
                Expr* tot = expr_new_function(expr_new_symbol(SYM_Plus), st, sn);
                free(st);
                /* With s = Sum(lo) - Sum(up) = -1 - sigma, the series converges
                 * at z == 1 iff Re s > 0 (sigma < -1: Gauss, Dixon, Dougall at 1)
                 * and elsewhere on |z| == 1 iff Re s > -1 (sigma < 0: Kummer at
                 * -1).  A symbolic sigma is left to the assumptions: the boundary
                 * path below still returns only a genuine closed form. */
                /* Expanded first: parameters in a symbolic bound, 1/2 (5 + 2 k)
                 * and 1/2 (3 + 2 k), cancel only once distributed. */
                Expr* nsig = sum_eval("N", (Expr*[]){ sum_eval("Expand", (Expr*[]){ tot }, 1) }, 1);
                bool z_is_one = (z->type == EXPR_INTEGER && z->data.integer == 1);
                /* N of an exactly cancelling exponent (the parameters k + 3/2
                 * and k + 5/2 of a tail) stays the exact integer. */
                bool numeric = nsig->type == EXPR_REAL || nsig->type == EXPR_INTEGER;
                double sig = nsig->type == EXPR_REAL ? nsig->data.real
                           : nsig->type == EXPR_INTEGER ? (double)nsig->data.integer : 0.0;
                double lim = z_is_one ? -1.0 : 0.0;
                bool converges = numeric ? (sig < lim - 1e-9) : true;
                expr_free(nsig);
                if (converges) { boundary = true; boundary_proved = numeric; }
                else diverges = true;
            }
        }
        expr_free(nz);
    }
    if (diverges) {
        for (size_t i = 0; i < up_n; i++) expr_free(up[i]);
        for (size_t j = 0; j < lo_n; j++) expr_free(lo[j]);
        free(up); free(lo); expr_free(z);
        return NULL;
    }

    /* prefactor t(imin). */
    Expr* prefactor = sum_subst(f, var, imin);
    /* A first term that is a combinatorial zero at integer parameter values
     * -- Binomial[0, j], 1/Gamma[1 - j], 1/(-j)! -- makes t(imin) pFq read
     * 0 (or 0 times a pole) exactly where the series has its natural start
     * later (k = j): Sum[Binomial[k, j] x^k, {k, 0, Infinity}] came out
     * j Binomial[0, j] LerchPhi[...], 0 at j = 2 (truth x^j/(1 - x)^(j+1));
     * review W7.  Decline: the closed form is only generically right. */
    if (hg_vanishes_at_integer_params(prefactor)) {
        expr_free(prefactor);
        for (size_t i = 0; i < up_n; i++) expr_free(up[i]);
        for (size_t j = 0; j < lo_n; j++) expr_free(lo[j]);
        free(up); free(lo); expr_free(z);
        if (tail) expr_free(tail);
        return NULL;
    }

    Expr* upList = hg_make_list(up, up_n); free(up);
    Expr* loList = hg_make_list(lo, lo_n); free(lo);
    Expr* pfq = expr_new_function(expr_new_symbol(SYM_HypergeometricPFQ),
                    (Expr*[]){ upList, loList, z }, 3);
    Expr* result = sum_eval("Times", (Expr*[]){ prefactor, pfq }, 2);

    /* On the |z| == 1 boundary the pFq series is only conditionally convergent
     * (or divergent).  The closed form is safe to return ONLY when HypergeometricPFQ
     * actually reduced it to a genuine closed form (e.g. a very-well-poised
     * Ramanujan 4F3 -> 2/Pi); if it stayed a HypergeometricPFQ, returning it would
     * fabricate the divergent analytic continuation, so we leave Sum[...] held. */
    /* The tail stage (g_hg_tail_mode) keeps a pFq whose convergence on the
     * circle was PROVED from a numeric growth exponent: the series converges
     * there, so by Abel's theorem its value is the pFq's -- no continuation. */
    /* A symbolic growth exponent on the circle that "reduced" to a power of
     * 0 is the binomial theorem's (1 - z)^(-a) read at z = 1: the value only
     * where the series converges (Re a < 0) and a continuation elsewhere --
     * Sum[Binomial[k, m], {k, m, Infinity}] was 0^(-1 - m), which diverges for
     * every integer m >= 0 (review W8).  Hold. */
    if (boundary && !boundary_proved && hg_has_symbolic_zero_power(result)) {
        expr_free(result);
        if (tail) expr_free(tail);
        return NULL;
    }
    if (boundary && hg_contains_pfq(result) && !(g_hg_tail_mode && boundary_proved)) {
        expr_free(result);
        if (tail) expr_free(tail);
        return NULL;
    }
    if (tail) {
        Expr* whole = result;
        result = sum_sub(whole, tail);
        expr_free(whole);
        expr_free(tail);
    }
    return result;
}

static bool hgr_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == h;
}

/* g == c + m v with machine-integer c, m (g evaluated, borrowed). */
static bool hgr_linear(const Expr* g, const Expr* v, int64_t* c, int64_t* m) {
    *c = 0; *m = 0;
    size_t nt = hgr_head(g, SYM_Plus) ? g->data.function.arg_count : 1;
    Expr* const* t = hgr_head(g, SYM_Plus) ? g->data.function.args : (Expr* const*)&g;
    for (size_t i = 0; i < nt; i++) {
        const Expr* ti = t[i];
        if (ti->type == EXPR_INTEGER) *c += ti->data.integer;
        else if (expr_eq(ti, v)) *m += 1;
        else if (hgr_head(ti, SYM_Times) && ti->data.function.arg_count == 2
                 && ti->data.function.args[0]->type == EXPR_INTEGER
                 && expr_eq(ti->data.function.args[1], v))
            *m += ti->data.function.args[0]->data.integer;
        else return false;
    }
    return true;
}

/* A factor Gamma[c + m v]^e (e a machine integer). */
static bool hgr_gamma_factor(const Expr* f, const Expr* v, int64_t* c, int64_t* m, int64_t* e) {
    *e = 1;
    if (hgr_head(f, SYM_Power) && f->data.function.arg_count == 2
        && f->data.function.args[1]->type == EXPR_INTEGER) {
        *e = f->data.function.args[1]->data.integer;
        f = f->data.function.args[0];
    }
    return hgr_head(f, SYM_Gamma) && f->data.function.arg_count == 1
        && hgr_linear(f->data.function.args[0], v, c, m);
}

/* Gamma[c + x] (x = m v, m > 0) as Gamma[1 + x] times a rational factor. */
static Expr* hgr_shift_gamma(int64_t c, int64_t m, const Expr* v) {
    Expr* x = expr_new_function(expr_new_symbol(SYM_Times),
                                (Expr*[]){ expr_new_integer(m), expr_copy((Expr*)v) }, 2);
    int64_t lo = c >= 1 ? 1 : c, hi = c >= 1 ? c - 1 : 0;
    size_t nf = (size_t)(hi >= lo ? hi - lo + 1 : 0) + 1, w = 0;
    Expr** f = malloc(sizeof(Expr*) * nf);
    f[w++] = expr_new_function(expr_new_symbol(SYM_Gamma), (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ expr_new_integer(1), expr_copy(x) }, 2) }, 1);
    for (int64_t j = lo; j <= hi; j++) {
        Expr* xj = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ expr_copy(x), expr_new_integer(j) }, 2);
        f[w++] = c >= 1 ? xj : expr_new_function(expr_new_symbol(SYM_Power),
                                   (Expr*[]){ xj, expr_new_integer(-1) }, 2);
    }
    expr_free(x);
    Expr* r = expr_new_function(expr_new_symbol(SYM_Times), f, w);
    free(f);
    return r;
}

/* Pole-pair regularisation for a closed form in the summation bounds' symbols.
 * The bounds of an integer range are integers, so Gamma[c + m n] with integer
 * c and negative integer m is a pole at every admissible n -- Dixon's
 * Sum_{k=-n}^{n} (-1)^k Binomial[2n, k+n]^3 comes out of the 3F2 theorem as
 * Gamma[1-n] Gamma[1+3n]/((-1)^n Gamma[1-2n] Gamma[1+n]^2 Gamma[1+2n]),
 * finite only as a ratio.  Reflection writes each pole factor as
 * Pi/(Sin[Pi (c + m n)] Gamma[1 - c - m n]).  Near an integer n,
 * Sin[Pi (c + m n)] ~ (-1)^(c + m n) m Pi eps, so when the Sin factors balance
 * (as many above as below the fraction bar) the eps and Pi cancel and the ratio
 * is prod (m (-1)^(c + m n))^(-e).  The signs are collected into one exponent
 * C + M n, reduced mod 2 (n is an integer), and every remaining Gamma[c' + m' n]
 * (m' > 0) is shifted to Gamma[1 + m' n]: (3n)!/(n!)^3 for Dixon.
 * Unbalanced poles, and any non-product form, are left as they were.
 * The factors are classified structurally in C; r is consumed. */
static Expr* hg_regularise_poles(Expr* r, Expr* vars) {
    if (!hgr_head(vars, SYM_List) || vars->data.function.arg_count != 1) return r;
    const Expr* v = vars->data.function.args[0];
    size_t nf = hgr_head(r, SYM_Times) ? r->data.function.arg_count : 1;
    Expr* const* f = hgr_head(r, SYM_Times) ? r->data.function.args : &r;
    int64_t balance = 0, signC = 0, signM = 0, npole = 0;
    for (size_t i = 0; i < nf; i++) {
        int64_t c, m, e;
        if (hgr_gamma_factor(f[i], v, &c, &m, &e) && m < 0) {
            balance += e; npole++;
        }
    }
    if (npole == 0 || balance != 0) return r;
    Expr** out = malloc(sizeof(Expr*) * (nf + 2));
    size_t w = 0;
    for (size_t i = 0; i < nf; i++) {
        int64_t c, m, e;
        if (!hgr_gamma_factor(f[i], v, &c, &m, &e)) { out[w++] = expr_copy(f[i]); continue; }
        Expr* g;
        if (m < 0) {
            /* (Pi/(m (-1)^(c+mn) Gamma[1-c-mn]))^e; Pi^e cancels over the
             * balanced set and the sign goes into (signC, signM). */
            signC += e * c; signM += e * m;
            g = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                expr_new_integer(m),
                hgr_shift_gamma(1 - c, -m, v) }, 2);
            e = -e;
        } else if (m > 0) {
            g = hgr_shift_gamma(c, m, v);
        } else {
            out[w++] = expr_copy(f[i]);
            continue;
        }
        out[w++] = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ g, expr_new_integer(e) }, 2);
    }
    if (signC % 2) out[w++] = expr_new_integer(-1);
    if (signM % 2)
        out[w++] = expr_new_function(expr_new_symbol(SYM_Power),
                       (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)v) }, 2);
    Expr* prod = expr_new_function(expr_new_symbol(SYM_Times), out, w);
    free(out);
    Expr* res = sum_eval("Together", (Expr*[]){ prod }, 1);
    if (!res) return r;
    expr_free(r);
    return res;
}

static Expr* hg_sum_int_lower(Expr* f, Expr* var, int64_t lo0, Expr* nterm, bool allow_ff);

/* Sum_{k >= lo} P(k) h(k) for a summand whose polynomial factor P has an
 * integer root past lo (an interior zero, (k - 3)^2/k!).  Newton's forward
 * difference expansion about lo,
 *
 *     P(k) = Sum_{j=0}^{d} (Delta^j P(lo) / j!) (k - lo)_j,
 *     (k - lo)_j = (k - lo)(k - lo - 1)...(k - lo - j + 1)   (falling),
 *
 * splits the series into d + 1 series Sum_{k >= lo + j} (k - lo)_j h(k): the
 * falling factorial vanishes at k = lo .. lo + j - 1, so each starts at its
 * first nonzero term and has only LEADING zeros from its polynomial factor.
 * For h(k) = x^k/k! the falling factorial cancels the factorial,
 * (k)_j x^k/k! = x^j x^(k-j)/(k-j)!, so each piece is x^j E^x and the sum is
 * E^x Sum_j (Delta^j P(0)/j!) x^j (the Touchard/Dobinski form) for every
 * polynomial.  The expansion point lo is therefore h's natural start (the
 * first index above a vanishing h, 0 for x^k/k!), not the requested lower
 * limit; the terms between the two are subtracted explicitly.  Splitting the
 * head off instead left a pFq whose parameters no longer cancel
 * (27/2 + pFq({2,2},{5,1},1)/24 for 5 E).
 * NULL when f has no polynomial factor or a piece does not sum. */
#define HG_FF_MAX_DEGREE 64

/* A ComplexInfinity / Indeterminate / Infinity anywhere in e. */
static bool hg_has_singular(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        return s == SYM_ComplexInfinity || s == SYM_Indeterminate || s == SYM_Infinity
            || s == SYM_DirectedInfinity;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (hg_has_singular(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (hg_has_singular(e->data.function.args[i])) return true;
    return false;
}

static Expr* hg_sum_falling(Expr* f, Expr* var, int64_t lo_req) {
    /* f = P * h, P the product of the factors polynomial in var. */
    size_t nf = (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL
                 && f->data.function.head->data.symbol.name == SYM_Times)
                ? f->data.function.arg_count : 0;
    if (nf < 2) return NULL;
    Expr** pf = malloc(sizeof(Expr*) * nf);
    Expr** hf = malloc(sizeof(Expr*) * nf);
    size_t np = 0, nh = 0;
    for (size_t i = 0; i < nf; i++) {
        Expr* g = f->data.function.args[i];
        if (!sum_free_of(g, var) && hg_poly_in(g, var)) pf[np++] = expr_copy(g);
        else hf[nh++] = expr_copy(g);
    }
    if (np == 0 || nh == 0) {
        for (size_t i = 0; i < np; i++) expr_free(pf[i]);
        for (size_t i = 0; i < nh; i++) expr_free(hf[i]);
        free(pf); free(hf);
        return NULL;
    }
    Expr* P = sum_eval("Times", pf, np);
    Expr* h = sum_eval("Times", hf, nh);
    free(pf); free(hf);
    int d = hg_pdeg(P, var);
    if (d < 1 || d > HG_FF_MAX_DEGREE) { expr_free(P); expr_free(h); return NULL; }

    /* Expand about h's natural start L <= lo_req (the index below which h
     * vanishes: L = -c for x^k/(k + c)!), so the falling factorial (k - L)_j
     * is the one that cancels h's factorial; the terms L .. lo_req - 1 are then
     * subtracted.  Without such a start (none within the probe window, or a
     * singular term on the way down) L = lo_req. */
    int64_t lo = lo_req;
    for (int64_t L = lo_req; L > lo_req - HG_FF_MAX_DEGREE; L--) {
        Expr* below = sum_int(L - 1);
        bool zero = hg_term_is_zero(h, var, below);
        expr_free(below);
        if (zero) { lo = L; break; }
    }
    Expr* head = NULL;
    if (lo < lo_req) {
        size_t nhd = (size_t)(lo_req - lo);
        Expr** ht = malloc(sizeof(Expr*) * nhd);
        for (int64_t k = lo; k < lo_req; k++) {
            Expr* at = sum_int(k);
            ht[k - lo] = sum_subst(f, var, at);
            expr_free(at);
        }
        head = sum_eval("Plus", ht, nhd);
        free(ht);
        if (hg_has_singular(head)) {
            expr_free(head); head = NULL;
            lo = lo_req;
        }
    }

    /* diff[i] = P(lo + i), then in place diff[j] = Delta^j P(lo). */
    Expr** diff = malloc(sizeof(Expr*) * (size_t)(d + 1));
    for (int i = 0; i <= d; i++) {
        Expr* at = sum_int(lo + i);
        diff[i] = sum_subst(P, var, at);
        expr_free(at);
    }
    expr_free(P);
    for (int j = 1; j <= d; j++)
        for (int i = d; i >= j; i--)
            diff[i] = sum_eval("Plus", (Expr*[]){ diff[i],
                          sum_eval("Times", (Expr*[]){ sum_int(-1), expr_copy(diff[i - 1]) }, 2) }, 2);

    Expr** terms = malloc(sizeof(Expr*) * (size_t)(d + 2));
    size_t nt = 0;
    bool ok = true;
    Expr* ff = sum_int(1);                     /* (k - lo)_j, built up in j */
    Expr* jfact = sum_int(1);                  /* j! */
    for (int j = 0; j <= d; j++) {
        if (j > 0) {
            ff = sum_eval("Times", (Expr*[]){ ff,
                     sum_eval("Plus", (Expr*[]){ expr_copy(var), sum_int(-(lo + j - 1)) }, 2) }, 2);
            jfact = sum_eval("Times", (Expr*[]){ jfact, sum_int(j) }, 2);
        }
        if (diff[j]->type == EXPR_INTEGER && diff[j]->data.integer == 0) continue;
        Expr* piece = sum_eval("Times", (Expr*[]){ expr_copy(ff), expr_copy(h) }, 2);
        Expr* s = hg_sum_int_lower(piece, var, lo + j, NULL, false);
        expr_free(piece);
        if (!s) { ok = false; break; }
        terms[nt++] = sum_eval("Times", (Expr*[]){ expr_copy(diff[j]),
                          sum_eval("Power", (Expr*[]){ expr_copy(jfact), sum_int(-1) }, 2), s }, 3);
    }
    expr_free(ff); expr_free(jfact); expr_free(h);
    for (int i = 0; i <= d; i++) expr_free(diff[i]);
    free(diff);
    if (!ok) {
        for (size_t i = 0; i < nt; i++) expr_free(terms[i]);
        free(terms);
        if (head) expr_free(head);
        return NULL;
    }
    if (head) terms[nt++] = sum_eval("Times", (Expr*[]){ sum_int(-1), head }, 2);
    Expr* total = nt ? sum_eval("Plus", terms, nt) : sum_int(0);
    free(terms);
    /* Present it expanded (64 - 18 E^2) or factored (E^x (9 - 5 x + x^2)),
     * whichever is smaller. */
    Expr* ex = sum_eval("Expand", (Expr*[]){ total }, 1);
    Expr* fa = sum_eval("Factor", (Expr*[]){ expr_copy(ex) }, 1);
    Expr* lx = sum_eval("LeafCount", (Expr*[]){ expr_copy(ex) }, 1);
    Expr* lf = sum_eval("LeafCount", (Expr*[]){ expr_copy(fa) }, 1);
    bool take_f = lx->type == EXPR_INTEGER && lf->type == EXPR_INTEGER
                  && lf->data.integer < lx->data.integer;
    expr_free(lx); expr_free(lf);
    if (take_f) { expr_free(ex); return fa; }
    expr_free(fa);
    return ex;
}

/* Sum_{k >= lo0} f (nterm NULL), or the terminating sum of nterm + 1 terms,
 * for a concrete integer lower bound; see builtin_sum_hypergeometric.
 * allow_ff enables the falling-factorial route for an interior zero (off for
 * that route's own pieces). */
static Expr* hg_sum_int_lower(Expr* f, Expr* var, int64_t lo0, Expr* nterm, bool allow_ff) {
    int64_t lo = lo0;
    Expr* head = NULL;          /* explicit sum of the split-off terms */
    Expr* r = NULL;
    for (int pass = 0; pass < SUM_HG_MAX_DEGREE; pass++) {
        int64_t lo_eff = lo;
        bool found = false;
        for (int64_t j = lo; j < lo + 64; j++) {
            Expr* jj = sum_int(j);
            bool zero = hg_term_is_zero(f, var, jj);
            expr_free(jj);
            if (!zero) { lo_eff = j; found = true; break; }
        }
        if (!found) break;
        Expr* nt = nterm ? sum_eval("Plus", (Expr*[]){ expr_copy(nterm), sum_int(lo0 - lo_eff) }, 2)
                         : NULL;
        Expr* lo_e = sum_int(lo_eff);
        int64_t split = -1;
        r = hg_sum_from(f, var, lo_e, nt, &split);
        expr_free(lo_e);
        if (nt) expr_free(nt);
        if (r || split < 0) break;
        /* An interior zero of an infinite series: first try the
         * falling-factorial expansion of its polynomial factor, which sums
         * the whole series in closed form; else split off the head. */
        if (allow_ff && !nterm && !head) {
            r = hg_sum_falling(f, var, lo_eff);
            if (r) break;
        }
        /* Sum the head f(lo_eff) .. f(lo_eff + split) explicitly. */
        size_t nh = (size_t)split + 1 + (head ? 1 : 0), w = 0;
        Expr** ht = malloc(sizeof(Expr*) * nh);
        if (head) ht[w++] = head;
        for (int64_t j = 0; j <= split; j++) {
            Expr* jj = sum_int(lo_eff + j);
            ht[w++] = sum_subst(f, var, jj);
            expr_free(jj);
        }
        head = expr_new_function(expr_new_symbol(SYM_Plus), ht, w);
        free(ht);
        lo = lo_eff + split + 1;
    }
    if (!r) { if (head) expr_free(head); return NULL; }
    if (head) r = sum_eval("Plus", (Expr*[]){ head, r }, 2);
    return r;
}

/* Sum_{k=lo}^{lo+nterm} f (nterm NULL: to Infinity) computed from the
 * summand's NATURAL START L < lo -- the first index above a run of
 * HG_TERMINATION_PROBE vanishing terms, at most HG_BOUNDARY_SHIFT_MAX below lo
 * -- as Sum_{k=L}^{...} f minus the head terms f(L) .. f(lo - 1).  The series
 * from L is the canonical one (Binomial[n, k]'s parameters -n, not 1 - n
 * with a stray 1/2 pair).  NULL when there is no natural start below lo, a
 * head term is singular, or the extended series does not sum. */
static Expr* hg_sum_from_natural_start(Expr* f, Expr* var, int64_t lo, Expr* nterm) {
    int64_t L = lo;
    bool found = false;
    for (int64_t s = lo; s > lo - HG_BOUNDARY_SHIFT_MAX && !found; s--) {
        /* f(s - 1) .. f(s - PROBE) all vanish, and f(s) does not */
        Expr* ats = sum_int(s);
        bool nz = !hg_term_is_zero(f, var, ats);
        expr_free(ats);
        if (!nz) continue;
        bool all = true;
        for (int64_t j = 1; j <= HG_TERMINATION_PROBE && all; j++) {
            Expr* at = sum_int(s - j);
            all = hg_term_is_zero(f, var, at);
            expr_free(at);
        }
        if (all) { L = s; found = true; }
    }
    if (!found || L >= lo) return NULL;
    size_t nh = (size_t)(lo - L);
    Expr** ht = malloc(sizeof(Expr*) * nh);
    mth_msg_suppress_push();   /* probe: a singular head term is discarded */
    for (int64_t k = L; k < lo; k++) {
        Expr* at = sum_int(k);
        ht[k - L] = sum_subst(f, var, at);
        expr_free(at);
    }
    Expr* head = sum_eval("Plus", ht, nh);
    mth_msg_suppress_pop();
    free(ht);
    if (hg_has_singular(head)) { expr_free(head); return NULL; }
    Expr* nt = nterm ? sum_eval("Plus", (Expr*[]){ expr_copy(nterm), sum_int(lo - L) }, 2) : NULL;
    Expr* whole = hg_sum_int_lower(f, var, L, nt, true);
    if (nt) expr_free(nt);
    if (!whole) { expr_free(head); return NULL; }
    Expr* r = sum_sub(whole, head);
    expr_free(whole); expr_free(head);
    return r;
}

/* A closed form of a sum to a finite symbolic bound: presented for integer
 * values of the bound symbol (sum_tidy_closed_form) and, when the bounds
 * share a single symbol, verified against direct enumeration at small
 * integers (sum_verify_at_integers) -- the pFq theorems are applied to a
 * series read off symbolically, and a parameter that collides with a pole or
 * a termination the reading missed is caught here, as a decline rather than
 * a wrong answer.  r consumed; NULL when rejected. */
static Expr* hg_finish_finite(Expr* r, Expr* f, Expr* var, Expr* imin, Expr* imax, Expr* vs) {
    if (!r) return NULL;
    /* A terminating 1F0(-N; ; 1) = (1 - 1)^N reads 0^N: 1 at N = 0 and 0 for
     * N > 0, i.e. KroneckerDelta[N, 0].  Left as 0^(n - 2) it was
     * Indeterminate at n = 2, where Sum[Binomial[n, k] Binomial[k, 2] (-1)^k,
     * {k, 0, n}] is 1 (review W9).  The result is verified below. */
    if (hg_has_symbolic_zero_power(r)) {
        Expr* r2 = hg_zero_power_to_delta(r);
        expr_free(r);
        r = evaluate(r2);
        expr_free(r2);
    }
    r = sum_tidy_closed_form(r, vs);
    Expr* bv = sum_eval("Variables", (Expr*[]){ expr_new_function(expr_new_symbol(SYM_List),
                   (Expr*[]){ expr_copy(imin), expr_copy(imax) }, 2) }, 1);
    if (bv && bv->type == EXPR_FUNCTION && bv->data.function.arg_count == 1)
        r = sum_verify_and_patch(r, f, var, imin, imax, bv->data.function.args[0]);
    /* Two or more bound symbols ({k, m, n}): verify in the last one with the
     * others fixed at small integers.  Unverified, Sum[Binomial[k, m], {k, m,
     * n}] kept the tail stage's 0^(-1 - m) + Binomial[1 + n, 1 + m], a
     * continuation that is ComplexInfinity at every integer m >= 0 (review
     * W8). */
    if (r && bv && bv->type == EXPR_FUNCTION && bv->data.function.arg_count >= 2) {
        size_t nb = bv->data.function.arg_count;
        Expr* last = bv->data.function.args[nb - 1];
        for (int64_t c = 3; c <= 4 && r; c++) {
            Expr** rr = malloc(sizeof(Expr*) * (nb - 1));
            for (size_t i = 0; i + 1 < nb; i++)
                rr[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                            (Expr*[]){ expr_copy(bv->data.function.args[i]), sum_int(c) }, 2);
            Expr* rules = expr_new_function(expr_new_symbol(SYM_List), rr, nb - 1);
            free(rr);
            Expr* cr = sum_eval("ReplaceAll", (Expr*[]){ expr_copy(r), expr_copy(rules) }, 2);
            Expr* fr = sum_eval("ReplaceAll", (Expr*[]){ expr_copy(f), expr_copy(rules) }, 2);
            Expr* lr = sum_eval("ReplaceAll", (Expr*[]){ expr_copy(imin), expr_copy(rules) }, 2);
            Expr* hr = sum_eval("ReplaceAll", (Expr*[]){ expr_copy(imax), rules }, 2);
            bool ok = sum_verify_at_integers(cr, fr, var, lr, hr, last);
            expr_free(cr); expr_free(fr); expr_free(lr); expr_free(hr);
            if (!ok) { expr_free(r); r = NULL; }
        }
    }
    if (bv) expr_free(bv);
    return r;
}

static Expr* hg_stage(Expr* res);
static Expr* hg_expand_pfq_atoms(const Expr* e);

/* Is f(var = at) exactly 0 once the parameter p is pv?  Binomials are
 * expanded to factorials first, so Binomial[2, 3] style zeros are seen. */
static bool hg_zero_at_param(Expr* f, Expr* var, Expr* at, Expr* p, Expr* pv) {
    Expr* fp = sum_subst(f, p, pv);
    if (!fp) return false;
    bool z = hg_term_is_zero(fp, var, at);
    expr_free(fp);
    return z;
}

/*
 * A first term that is a combinatorial zero at integer values of a parameter
 * p (Binomial[0, j] in Sum[Binomial[k, j] x^k, {k, 0, Infinity}]): the terms
 * imin <= k < L vanish, and the series has its NATURAL START at L = p + c.
 * Read off at imin, t(imin) pFq is 0 (or 0 times a pole) at those p, which
 * is why hg_sum_from declines it (review W7).  For integer p with L >= imin
 * the sum is the series from L, which the symbolic-lower-bound branch sums:
 *
 *     Sum[Binomial[k, j] x^k, {k, 0, Infinity}]
 *         = ConditionalExpression[(1 - x)^(-1 - j) x^j, j in Integers && j >= 0].
 *
 * The condition is part of the answer: at a non-integer j no term vanishes
 * and the series is a different function (2.2732... at j = 1/2, x = 1/2,
 * where x^j/(1 - x)^(j + 1) is 2).  It is dropped when $Assumptions decides
 * it.  The offset c (|c| <= 2) is found by trial at three integer values of
 * p: f(imin .. L - 1) all 0 and f(L) not.  NULL when no parameter has such
 * a start, or the series from it does not sum.
 */
static Expr* hg_param_natural_start(Expr* f, Expr* var, Expr* imin, Expr* imax) {
    Expr* t0 = sum_subst(f, var, imin);
    if (!t0) return NULL;
    bool vanish = hg_vanishes_at_integer_params(t0);
    const Expr* ps[8];
    size_t np = 0;
    if (vanish) hg_collect_params(t0, ps, &np);
    Expr* found_p = NULL;
    int64_t found_c = 0;
    for (size_t i = 0; i < np && !found_p; i++) {
        Expr* p = (Expr*)ps[i];
        if (!sum_free_of(imax, p)) continue;
        for (int64_t c = -2; c <= 2 && !found_p; c++) {
            bool ok = true;
            for (int64_t d = 1; d <= 3 && ok; d++) {
                /* p such that L = p + c = imin + d */
                int64_t L = imin->data.integer + d;
                Expr* pv = sum_int(L - c);
                for (int64_t k = imin->data.integer; k < L && ok; k++) {
                    Expr* at = sum_int(k);
                    ok = hg_zero_at_param(f, var, at, p, pv);
                    expr_free(at);
                }
                if (ok) {
                    Expr* at = sum_int(L);
                    ok = !hg_zero_at_param(f, var, at, p, pv);
                    expr_free(at);
                }
                expr_free(pv);
            }
            if (ok) { found_p = expr_copy(p); found_c = c; }
        }
    }
    expr_free(t0);
    if (!found_p) return NULL;
    Expr* L = sum_eval("Plus", (Expr*[]){ expr_copy(found_p), sum_int(found_c) }, 2);
    Expr* r = sum_eval("Sum`Hypergeometric", (Expr*[]){ expr_copy(f), expr_copy(var),
                  expr_copy(L), expr_copy(imax) }, 4);
    if (!r || (r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
               strcmp(r->data.function.head->data.symbol.name, "Sum`Hypergeometric") == 0)) {
        if (r) expr_free(r);
        expr_free(L); expr_free(found_p);
        return NULL;
    }
    Expr* cond = sum_eval("And", (Expr*[]){
                     sum_eval("Element", (Expr*[]){ found_p, expr_new_symbol(SYM_Integers) }, 2),
                     sum_eval("Simplify", (Expr*[]){
                         sum_eval("GreaterEqual", (Expr*[]){ L, expr_copy(imin) }, 2) }, 1) }, 2);
    Expr* cr = sum_eval("Refine", (Expr*[]){ expr_copy(cond) }, 1);
    if (cr && cr->type == EXPR_SYMBOL && cr->data.symbol.name == SYM_True) {
        expr_free(cr); expr_free(cond);
        return r;
    }
    if (cr && cr->type == EXPR_SYMBOL && cr->data.symbol.name == SYM_False) {
        expr_free(cr); expr_free(cond); expr_free(r);
        return NULL;
    }
    if (cr) expr_free(cr);
    return sum_eval("ConditionalExpression", (Expr*[]){ r, cond }, 2);
}

/* The stage is an internal computation: the series it reads off is probed at
 * poles (1/0 at a lower parameter), and a message from that must neither print
 * nor turn a Check[] around the Sum -- the answer, when there is one, is
 * evaluated again by the caller. */
Expr* builtin_sum_hypergeometric(Expr* res) {
    mth_msg_suppress_push();
    Expr* r = hg_stage(res);
    mth_msg_suppress_pop();
    return r;
}

static Expr* hg_stage(Expr* res) {
    Expr *f, *var, *imin, *imax;
    bool definite;
    if (!sum_stage_args(res, &f, &var, &imin, &imax, &definite)) return NULL;
    if (!definite) return NULL;

    /* A symbolic lower bound is shifted to 0 (Dixon's Sum_{k=-n}^{n}):
     * Sum_{k=a}^{b} f(k) = Sum_{j=0}^{b-a} f(j + a). */
    if (imin->type != EXPR_INTEGER) {
        /* an infinite lower bound (either sign) cannot be shifted to 0:
         * k -> k - Infinity made every term Indeterminate (review W1) */
        if (is_infinity_sym(imin) || is_neg_infinity_form(imin)) return NULL;
        Expr* sh = expr_new_function(expr_new_symbol(SYM_Plus),
                       (Expr*[]){ expr_copy(var), expr_copy(imin) }, 2);
        Expr* f2 = sum_subst(f, var, sh);
        expr_free(sh);
        Expr* hi = is_infinity_sym(imax) ? expr_copy(imax)
                 : sum_eval("Simplify", (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Plus),
                       (Expr*[]){ expr_copy(imax), expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ sum_int(-1), expr_copy(imin) }, 2) }, 2) }, 1);
        Expr* zero = sum_int(0);
        int64_t split_unused;
        Expr* r = hg_sum_from(f2, var, zero, is_infinity_sym(hi) ? NULL : hi,
                              &split_unused);
        expr_free(zero); expr_free(f2); expr_free(hi);
        if (r) {
            Expr* vs = sum_eval("Variables", (Expr*[]){ expr_copy(imin) }, 1);
            r = hg_regularise_poles(r, vs);
            if (!is_infinity_sym(imax)) r = hg_finish_finite(r, f, var, imin, imax, vs);
            expr_free(vs);
        }
        return r;
    }
    /* A finite upper bound must be symbolic (a concrete one is enumerated
     * by the finite-sum stage); the series must terminate there. */
    Expr* nterm = NULL;
    if (!is_infinity_sym(imax)) {
        if (imax->type == EXPR_INTEGER) return NULL;
        nterm = sum_eval("Simplify", (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Plus),
                   (Expr*[]){ expr_copy(imax), expr_new_function(expr_new_symbol(SYM_Times),
                       (Expr*[]){ sum_int(-1), expr_copy(imin) }, 2) }, 2) }, 1);
    }

    /* The series is read off from its first term t(lo): the closed form is
     * t(lo) pFq(..).  When the leading terms VANISH -- k^m x^k/k! at k = 0,
     * the Dobinski/Touchard sums -- that product is identically 0 (the bug was
     * Sum[k^10/k!, {k, 0, Infinity}] == 0, true value 115975 E).  Start instead
     * at the first index whose term is nonzero; the vanishing terms contribute
     * nothing.  A term that is zero for every index scanned is left alone.
     *
     * An INTERIOR zero ((k - 3)^2/k! at k = 3) is reported by hg_sum_from as a
     * split point: the terms up to it are summed explicitly and the series
     * restarts after it (Sum[(k-3)^2/k!, {k,0,Infinity}] was 27/2, the three
     * head terms only; the value is 5 E).  Each split consumes one root of the
     * term ratio's numerator, so the loop is bounded by its degree; the
     * iteration cap only guards a pathological input. */
    Expr* r = hg_sum_int_lower(f, var, imin->data.integer, nterm, true);
    if (!r) {
        Expr* ns = hg_param_natural_start(f, var, imin, imax);
        if (ns) { if (nterm) expr_free(nterm); return ns; }
    }
    /* A range that starts past the summand's natural start: Binomial[n, k]
     * from k = 1 reads off n p q^(n-1) 2F1(1 - n, 1; 2; -p/q), a pFq whose
     * parameters no longer cancel, while the series from its natural start
     * k = 0 is the binomial theorem's 1F0.  When the direct series keeps a
     * pFq, sum from the natural start instead and subtract the head terms. */
    if ((!r || hg_contains_pfq(r))) {
        Expr* ext = hg_sum_from_natural_start(f, var, imin->data.integer, nterm);
        if (ext && (!r || !hg_contains_pfq(ext))) {
            if (r) expr_free(r);
            r = ext;
        } else if (ext) {
            expr_free(ext);
        }
    }
    if (nterm) expr_free(nterm);
    if (!r) return NULL;
    /* A pFq that FunctionExpand reduces is presented reduced: Sum[1/n!^2,
     * {n, 0, Infinity}] is BesselI[0, 2], not HypergeometricPFQ[{}, {1}, 1]
     * (which HypergeometricPFQ itself leaves alone). */
    if (hg_contains_pfq(r)) {
        Expr* rx = hg_expand_pfq_atoms(r);
        expr_free(r);
        r = rx;
    }
    /* A terminating sum to a symbolic bound comes out of the Gauss / Kummer /
     * Saalschutz theorems as a Gamma ratio in the bound's symbol, and the
     * integer bound can sit on a pole of every factor:
     * Sum[Binomial[n,k]/Binomial[2n,k], {k,0,n}] gave
     * Gamma[-1-n] Gamma[-2n]/(Gamma[-1-2n] Gamma[-n]), Indeterminate at every
     * n (the value is (2n+1)/(n+1)).  Regularise the balanced pole pairs, as
     * the symbolic-lower-bound branch already did. */
    if (!is_infinity_sym(imax)) {
        Expr* vs = sum_eval("Variables", (Expr*[]){ expr_copy(imax) }, 1);
        r = hg_regularise_poles(r, vs);
        r = hg_finish_finite(r, f, var, imin, imax, vs);
        expr_free(vs);
    }
    return r;
}

/* ------------------------------------------------------------------ */
/*  Sum`Tail: a partial sum as the whole series minus its tail          */
/* ------------------------------------------------------------------ */

/* Every pFq subterm of e that FunctionExpand turns into a pFq-free form is
 * replaced by it (1F1(1; b; z) -> incomplete Gamma, 1F1(a; a + 1; z) ->
 * incomplete Gamma, 0F1 -> Bessel, ...); the others are kept.  Owned. */
static bool hg_has_complex(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Complex) return true;
    if (hg_has_complex(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (hg_has_complex(e->data.function.args[i])) return true;
    return false;
}

/* An expansion that brings in I (the tail of (-1)^n/(2 n)! as incomplete
 * Gammas at +-I) is no simplification of a real pFq: the pFq is kept. */
static Expr* hg_expand_pfq_atoms(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* hn = h->data.symbol.name;
        if (hn == SYM_HypergeometricPFQ || hn == SYM_Hypergeometric0F1 ||
            hn == SYM_Hypergeometric1F1 || hn == SYM_Hypergeometric2F1) {
            Expr* fe = sum_eval("FunctionExpand", (Expr*[]){ expr_copy((Expr*)e) }, 1);
            if (fe && !hg_contains_pfq(fe) && !hg_has_singular(fe)
                && (hg_has_complex(e) || !hg_has_complex(fe))) return fe;
            if (fe) expr_free(fe);
            return expr_copy((Expr*)e);
        }
    }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = hg_expand_pfq_atoms(e->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy((Expr*)h), a, n);
    free(a);
    return eval_and_free(out);
}

/* S - T simplified, also with S in exponential form, the smaller kept (its
 * LeafCount in *leaves): the tail of 1/(2 n)! comes out in E^(+-1)
 * Gamma[2 k + 2, +-1], against which S = Cosh[1] cancels only as
 * (E + 1/E)/2.  Borrowed arguments; owned result. */
static Expr* hg_tail_combine(Expr* S, Expr* T, int64_t* leaves_out) {
    Expr* r = NULL;
    int64_t rleaves = INT64_MAX;
    for (int pass = 0; pass < 2; pass++) {
        Expr* Sp = pass ? sum_eval("TrigToExp", (Expr*[]){ expr_copy(S) }, 1) : expr_copy(S);
        if (pass && expr_eq(Sp, S)) { expr_free(Sp); break; }
        Expr* d = sum_sub(Sp, T);
        expr_free(Sp);
        Expr* ds = sum_eval("Simplify", (Expr*[]){ expr_copy(d) }, 1);
        if (ds && !hg_has_singular(ds)) { expr_free(d); d = ds; }
        else if (ds) expr_free(ds);
        Expr* lc = sum_eval("LeafCount", (Expr*[]){ expr_copy(d) }, 1);
        int64_t leaves = lc && lc->type == EXPR_INTEGER ? lc->data.integer : INT64_MAX - 1;
        if (lc) expr_free(lc);
        if (leaves < rleaves) { if (r) expr_free(r); r = d; rleaves = leaves; }
        else expr_free(d);
    }
    *leaves_out = rleaves;
    return r;
}

/*
 * Sum`Tail[f, k, imin, imax], imax a finite symbolic bound (Sum`Gosper and
 * Zeilberger having found no closed form):
 *
 *     Sum_{k=imin}^{imax} t(k) = Sum_{k=imin}^{Infinity} t(k)
 *                                - Sum_{m=0}^{Infinity} t(imax + 1 + m).
 *
 * The identity is exact whenever the infinite series converges; the tail of
 * a hypergeometric term is t(imax + 1) pFq(...) with parameters in imax, read
 * off exactly like an infinite series from a symbolic lower bound.  So every
 * hypergeometric term whose infinite series has a closed form gets a closed
 * form to a symbolic bound:
 *
 *     Sum[z^n/n!, {n, 0, k}]      = E^z Gamma[k + 1, z]/k!
 *     Sum[1/(2 n)!, {n, 0, k}]    = Cosh[1] - pFq({1}, {k + 3/2, k + 2}, 1/4)/(2 k + 2)!
 *
 * The tail's pFq is FunctionExpand-ed where that removes it (1F1(1; b; z) is
 * an incomplete Gamma).  The infinite sum must be a genuine closed form --
 * free of Sum and of pFq, finite -- and the result is verified against
 * direct enumeration at small integer bounds (hg_finish_finite).  The tail is
 * read first: it is cheap and fails at once for a non-hypergeometric term,
 * before the infinite sum's cascade is paid for.
 */
static Expr* hg_tail_stage(Expr* f, Expr* var, Expr* imin, Expr* imax) {
    if (is_infinity_sym(imax) || expr_is_integer_like(imax)) return NULL;
    if (is_infinity_sym(imin)) return NULL;
    {
        Expr* ni = sum_eval("Times", (Expr*[]){ sum_int(-1), expr_new_symbol(SYM_Infinity) }, 2);
        bool lower_inf = expr_eq(imin, ni) || expr_eq(imax, ni);
        expr_free(ni);
        if (lower_inf) return NULL;
    }
    if (!sum_free_of(imin, var) || !sum_free_of(imax, var)) return NULL;

    /* The tail Sum_{m>=0} t(imax + 1 + m). */
    Expr* hip = sum_eval("Plus", (Expr*[]){ expr_copy(imax), sum_int(1) }, 2);
    Expr* sh = sum_eval("Plus", (Expr*[]){ expr_copy(var), expr_copy(hip) }, 2);
    Expr* f2 = sum_subst(f, var, sh);
    expr_free(sh); expr_free(hip);
    Expr* zero = sum_int(0);
    int64_t split = -1;
    bool saved = g_hg_tail_mode;
    g_hg_tail_mode = true;
    Expr* T = hg_sum_from(f2, var, zero, NULL, &split);
    g_hg_tail_mode = saved;
    expr_free(zero); expr_free(f2);
    if (!T) return NULL;
    if (hg_has_singular(T)) { expr_free(T); return NULL; }
    Expr* Tx = hg_expand_pfq_atoms(T);

    /* The whole series. */
    Expr* spec = expr_new_function(expr_new_symbol(SYM_List),
                     (Expr*[]){ expr_copy(var), expr_copy(imin), expr_new_symbol(SYM_Infinity) }, 3);
    Expr* S = sum_eval("Sum", (Expr*[]){ expr_copy(f), spec }, 2);
    bool ok = S && !hg_has_singular(S) && !hg_contains_pfq(S);
    if (ok) {
        Expr* fq = sum_eval("FreeQ", (Expr*[]){ expr_copy(S), expr_new_symbol(SYM_Sum) }, 2);
        ok = fq && fq->type == EXPR_SYMBOL && fq->data.symbol.name == SYM_True;
        if (fq) expr_free(fq);
    }
    if (!ok) { if (S) expr_free(S); expr_free(T); expr_free(Tx); return NULL; }

    /* The tail with its pFq expanded (Tx) and as read off (T): each gives a
     * candidate, and the expanded one is kept unless it is more than half as
     * large again -- x^(2 n)/(2 n)!'s tail expands into incomplete Gammas of
     * Sqrt[x^2] many times the size of its pFq. */
    int64_t lx = 0, lr = 0;
    Expr* r = hg_tail_combine(S, Tx, &lx);
    if (!expr_eq(Tx, T)) {
        Expr* rr = hg_tail_combine(S, T, &lr);
        if (!r || (rr && 2 * lx > 3 * lr)) { if (r) expr_free(r); r = rr; }
        else if (rr) expr_free(rr);
    }
    expr_free(S); expr_free(T); expr_free(Tx);
    if (!r) return NULL;

    Expr* vs = sum_eval("Variables", (Expr*[]){ expr_copy(imax) }, 1);
    r = hg_finish_finite(r, f, var, imin, imax, vs);
    expr_free(vs);
    return r;
}

static Expr* builtin_sum_tail(Expr* res) {
    Expr *f, *var, *imin, *imax;
    bool definite;
    if (!sum_stage_args(res, &f, &var, &imin, &imax, &definite) || !definite) return NULL;
    mth_msg_suppress_push();
    Expr* r = hg_tail_stage(f, var, imin, imax);
    mth_msg_suppress_pop();
    return r;
}

void sum_hypergeometric_init(void) {
    symtab_add_builtin("Sum`Tail", builtin_sum_tail);
    symtab_get_def("Sum`Tail")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Sum`Tail",
        "Sum`Tail[f, k, imin, imax]\n"
        "\tInternal Sum stage: a sum to a finite symbolic bound imax of a\n"
        "\thypergeometric term as the infinite sum minus its tail\n"
        "\tt(imax + 1) HypergeometricPFQ[...], when the infinite sum has a closed\n"
        "\tform.  Unevaluated otherwise.");
    symtab_add_builtin("Sum`Hypergeometric", builtin_sum_hypergeometric);
    symtab_get_def("Sum`Hypergeometric")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Sum`Hypergeometric",
        "Sum`Hypergeometric[f, k, imin, Infinity]\n"
        "\tInternal Sum stage: an infinite sum whose term ratio is rational in k,\n"
        "\tfrom an integer lower bound, as t(imin) HypergeometricPFQ[{a}, {b}, z]\n"
        "\twith the parameters read off the factored term ratio.  Unevaluated for\n"
        "\tany other shape or a divergent series.");
}
