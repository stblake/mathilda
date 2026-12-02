/* radrat.c -- multi-generator radical-rational normalisation for Simplify.
 *
 * See radrat.h for the high-level contract.  The algorithm (validated on
 * D[Integrate[1/(x^3 (a+b x)^(1/3)),x],x] -> 1/(x^3 (a+b x)^(1/3))):
 *
 *   1. Collect the distinct radical bases B_1..B_n (each B_k appears as
 *      B_k^(p/q_k) with q_k > 1).  Require n >= 2 (single-generator inputs
 *      are already handled by Together/Cancel) and every B_k real-valued
 *      (symbols assumed real; only explicit complex constants are rejected)
 *      -- the reduction is an exact principal-branch rewrite for any real
 *      radicand regardless of sign.
 *   2. Substitute, outer-base-first, B_k and all its powers to a fresh
 *      polynomial generator g_k (poly_subst_radical_to_gen).
 *   3. Build the relation g_k^{q_k} - V_k for each compound base, where V_k
 *      is B_k with the OTHER generators substituted in; keep a relation
 *      only when V_k stays inside the substituted ring (drops degenerate /
 *      non-nesting cases).
 *   4. Together -> P/Q; reduce P and Q modulo every relation
 *      (PolynomialRemainder); rationalise the denominator per relation
 *      (PolynomialExtendedGCD).
 *   5. Substitute the radicals back and finish with Cancel[N / Factor[D]].
 *   6. Strict score gate: return the result only when it beats the input.
 */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <stdbool.h>
#include <stdint.h>

#include "expr.h"
#include "sym_names.h"
#include "eval.h"
#include "core.h"
#include "arithmetic.h"
#include "simp.h"
#include "simp_internal.h"
#include "radrat.h"
#include "poly.h"
#include "flint_bridge.h"
#include "nfrat.h"
#include "simp_constfield.h"
#include "flint_qqbar.h"
#include "common.h"
#include "symtab.h"          /* symtab_lookup (ir_has_var) */
#include "attr.h"            /* ATTR_CONSTANT */

/* leaf count (heads included), matching the simp scoring convention. */
static int64_t rr_leaves(const Expr* e) { return leaf_count_internal((Expr*)e, true); }

/* Cap on distinct radical generators; beyond this the multivariate
 * reduction risks a GCD blow-up, so we bail (return NULL). */
#define RR_MAX_GENS 4

/* ---- small numeric helpers ---------------------------------------- */

static int64_t rr_gcd(int64_t a, int64_t b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { int64_t r = a % b; a = b; b = r; }
    return a;
}
/* Saturating (lcm() returns INT64_MAX on overflow), so an index past
 * POLY_RADICAL_GEN_MAX_DEGREE is detected rather than wrapped. */
static int64_t rr_lcm(int64_t a, int64_t b) {
    return lcm(a, b);
}

/* ---- positive-base convention (branch safety) --------------------- */

/* True when `e` is a real-valued radicand under the symbol-is-real
 * convention: symbols and real numbers are real, and functions of real
 * things are real.  We reject only bases carrying an explicit complex
 * constant (a `Complex[..]` node or the imaginary unit `I`), which is the
 * one situation where the principal branch could genuinely differ.
 *
 * Positivity is deliberately NOT required: radrat's whole algorithm is an
 * exact rewrite on the principal branch — each radical B^(p/q) is mapped
 * to a fresh generator via the identity (B^(1/q))^q = B, generators are
 * never merged across distinct bases, and the radicals are reconstructed
 * verbatim before the final Cancel/Factor.  So the reduction is valid for
 * any real base regardless of sign (e.g. `1 - x`, negative for x > 1),
 * and the earlier positive-only gate merely blocked legitimate
 * sign-indefinite radicands such as the nested `1 + Sqrt[1 - x]`. */
static bool rr_real_base(const Expr* e) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_REAL:
        case EXPR_BIGINT:  return true;
        case EXPR_SYMBOL:  return e->data.symbol.name != SYM_I;
        case EXPR_FUNCTION: {
            const Expr* h = e->data.function.head;
            if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Complex)
                return false;
            if (!rr_real_base(h)) return false;
            for (size_t i = 0; i < e->data.function.arg_count; i++)
                if (!rr_real_base(e->data.function.args[i])) return false;
            return true;
        }
        default: return false;
    }
}

/* ---- radical detection -------------------------------------------- */

/* If `e` is Power[B, p/q] with reduced |q| > 1, set *base (borrowed) and
 * *q (positive) and return true. */
static bool rr_parse_radical(const Expr* e, const Expr** base, int64_t* q) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL || h->data.symbol.name != SYM_Power) return false;
    if (e->data.function.arg_count != 2) return false;
    int64_t p, qq;
    if (!is_rational(e->data.function.args[1], &p, &qq)) return false;
    if (qq < 0) { p = -p; qq = -qq; }
    int64_t g = rr_gcd(p, qq);
    if (g > 1) { p /= g; qq /= g; }
    if (qq <= 1) return false;
    /* An index that would be a huge generator degree is an opaque atom. */
    if (!poly_radical_exponent_bounded(p, qq)) return false;
    *base = e->data.function.args[0];
    *q = qq;
    return true;
}

/* True if `e` contains a symbol anywhere (i.e. is not a pure constant). */
static bool rr_has_symbol(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return true;
    if (e->type == EXPR_FUNCTION) {
        if (rr_has_symbol(e->data.function.head)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (rr_has_symbol(e->data.function.args[i])) return true;
    }
    return false;
}

typedef struct {
    Expr*  base;   /* owned deep copy of the radical base */
    int64_t q;     /* lcm of fractional-exponent denominators */
    char*  gen;    /* fresh generator symbol name (owned) */
} RRGen;

/* Walk `e` accumulating distinct radical bases into gens[].  Dedup by
 * structural equality; q is lcm'd across sites.  Sets *overflow when more
 * than RR_MAX_GENS distinct bases appear, or when a radical base carries an
 * explicit complex constant (branch-unsafe -> bail entirely).
 *
 * Both SYMBOLIC bases (a function/symbol radicand, e.g. the quartic in
 * Sqrt[2x^4-2x^2+1]) and CONSTANT bases (a pure number, e.g. the 2 in
 * Sqrt[2]) are collected: a rational function of one function-radical and an
 * algebraic constant such as Sqrt[2] -- the common shape of an integral and
 * its re-differentiated antiderivative -- needs the constant's relation
 * (s^2 - 2) in the ideal to reduce to the integrand.  The caller declines
 * when NO base is symbolic, leaving pure-numeric radical constants to the
 * RootReduce / qqbar coefficient pass. */
static void rr_collect(const Expr* e, RRGen* gens, int* n, bool* overflow) {
    if (!e || *overflow || e->type != EXPR_FUNCTION) return;
    const Expr* base = NULL;
    int64_t q = 0;
    if (rr_parse_radical(e, &base, &q)) {
        if (!rr_real_base(base)) { *overflow = true; return; }
        int found = -1;
        for (int i = 0; i < *n; i++)
            if (expr_eq(gens[i].base, (Expr*)base)) { found = i; break; }
        if (found >= 0) {
            gens[found].q = rr_lcm(gens[found].q, q);
            /* the combined index is the generator's degree: past the bound,
             * the relation g^q - B cannot be reduced by -- decline. */
            if (!poly_radical_index_bounded(gens[found].q)) { *overflow = true; return; }
        } else {
            if (*n >= RR_MAX_GENS) { *overflow = true; return; }
            gens[*n].base = expr_copy((Expr*)base);
            gens[*n].q = q;
            gens[*n].gen = NULL;
            (*n)++;
        }
    }
    rr_collect(e->data.function.head, gens, n, overflow);
    for (size_t i = 0; i < e->data.function.arg_count && !*overflow; i++)
        rr_collect(e->data.function.args[i], gens, n, overflow);
}

/* ---- symbol-set membership (relation usability guard) ------------- */

static void rr_collect_symnames(const Expr* e, const char*** set, int* n, int* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        for (int i = 0; i < *n; i++)
            if (strcmp((*set)[i], e->data.symbol.name) == 0) return;
        if (*n >= *cap) {
            *cap = *cap ? *cap * 2 : 8;
            *set = realloc(*set, sizeof(char*) * (size_t)*cap);
        }
        (*set)[(*n)++] = e->data.symbol.name;
        return;
    }
    if (e->type == EXPR_FUNCTION) {
        rr_collect_symnames(e->data.function.head, set, n, cap);
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            rr_collect_symnames(e->data.function.args[i], set, n, cap);
    }
}

/* Collect the distinct free VARIABLE names of `e` — like rr_collect_symnames but
 * SKIPPING each function node's operator head (Plus, Times, Power, Rational, …),
 * which name operators, not variables.  Used to count the parameter variables a
 * radical base couples: base `Sqrt[x] + x` has ONE variable (x), not four
 * (Plus/Power/Rational/x).  A non-symbol head (e.g. a Derivative[…][x] operator)
 * is still traversed. */
static void rr_collect_varnames(const Expr* e, const char*** set, int* n, int* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        for (int i = 0; i < *n; i++)
            if (strcmp((*set)[i], e->data.symbol.name) == 0) return;
        if (*n >= *cap) {
            *cap = *cap ? *cap * 2 : 8;
            *set = realloc(*set, sizeof(char*) * (size_t)*cap);
        }
        (*set)[(*n)++] = e->data.symbol.name;
        return;
    }
    if (e->type == EXPR_FUNCTION) {
        if (e->data.function.head->type != EXPR_SYMBOL)
            rr_collect_varnames(e->data.function.head, set, n, cap);
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            rr_collect_varnames(e->data.function.args[i], set, n, cap);
    }
}

/* True if `e` contains a Power[g, m] whose base g is one of the generator
 * symbols and whose exponent m is NOT a non-negative integer (a Laurent or
 * fractional generator power).  Such a term makes a relation g_k^{q_k} - V_k
 * non-polynomial in the generators; radrat's per-generator univariate
 * reduction cannot handle it, and feeding it to PolynomialRemainder /
 * PolynomialExtendedGCD blows up.  Arises with doubly-nested radicals whose
 * outer base holds an inverse inner radical, e.g. the base 1 + 1/Sqrt[1-x]
 * substitutes to 1 + g^(-2).  Relations that trip this are skipped. */
static bool rr_has_nonpoly_gen_power(const Expr* e, const RRGen* gens, int n) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* ex = e->data.function.args[1];
        if (b->type == EXPR_SYMBOL) {
            for (int i = 0; i < n; i++)
                if (gens[i].gen && strcmp(b->data.symbol.name, gens[i].gen) == 0) {
                    if (ex->type != EXPR_INTEGER || ex->data.integer < 0)
                        return true;
                    break;
                }
        }
    }
    if (rr_has_nonpoly_gen_power(h, gens, n)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rr_has_nonpoly_gen_power(e->data.function.args[i], gens, n)) return true;
    return false;
}

/* True if every symbol of `e` is a member of the name set. */
static bool rr_symbols_subset(const Expr* e, const char** set, int n) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL) {
        for (int i = 0; i < n; i++)
            if (strcmp(set[i], e->data.symbol.name) == 0) return true;
        return false;
    }
    if (e->type == EXPR_FUNCTION) {
        if (!rr_symbols_subset(e->data.function.head, set, n)) return false;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!rr_symbols_subset(e->data.function.args[i], set, n)) return false;
    }
    return true;
}

/* ---- builtin-call helpers (construct + evaluate + free call) ------ */

/* evaluate(call) then free the call node (evaluate does not free its
 * argument).  Takes ownership of `call`. */
static Expr* rr_eval_free(Expr* call) {
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* Evaluate Head[a0] ; takes ownership of a0. */
static Expr* rr_call1(const char* head, Expr* a0) {
    Expr* call = expr_new_function(expr_new_symbol(head), (Expr*[]){a0}, 1);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}
/* Evaluate Head[a0, a1, a2] ; takes ownership of a0,a1,a2. */
static Expr* rr_call3(const char* head, Expr* a0, Expr* a1, Expr* a2) {
    Expr* call = expr_new_function(expr_new_symbol(head),
                                   (Expr*[]){a0, a1, a2}, 3);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* Rewrite every g^n with n >= q as V^(n div q) g^(n mod q) in `e` (not
 * consumed); *changed is set when anything was rewritten. */
static Expr* rr_binomial_map(const Expr* e, const char* gen, int64_t q,
                             const Expr* V, bool* changed) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2
        && e->data.function.args[0]->type == EXPR_SYMBOL
        && strcmp(e->data.function.args[0]->data.symbol.name, gen) == 0
        && e->data.function.args[1]->type == EXPR_INTEGER
        && e->data.function.args[1]->data.integer >= q) {
        int64_t n = e->data.function.args[1]->data.integer;
        *changed = true;
        Expr* vp = expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ expr_copy((Expr*)V), expr_new_integer(n / q) }, 2);
        Expr* gp = expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ expr_new_symbol(gen), expr_new_integer(n % q) }, 2);
        return expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ vp, gp }, 2);
    }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++)
        a[i] = rr_binomial_map(e->data.function.args[i], gen, q, V, changed);
    Expr* r = expr_new_function(expr_copy((Expr*)h), a, n);
    free(a);
    return r;
}

/* PolynomialRemainder[poly, g^q - V, g] (poly consumed), V free of g.  The
 * relation is a monic binomial, so the remainder is exponent arithmetic:
 * g^n -> V^(n div q) g^(n mod q) on the expanded polynomial, repeated until
 * no power of g reaches q.  That is O(size of poly); the generic division
 * extracts all q coefficients and cost Theta(q^2) -- Simplify on
 * k^(1 + 1/3000)/(1 + k)^(1 + 1/3000) spent 15 s there. */
static Expr* rr_polyrem(Expr* poly, const char* gen, int64_t q, const Expr* V) {
    if (!poly) return NULL;
    Expr* cur = rr_call1("Expand", poly);
    if (!cur) return NULL;
    bool changed = false;
    Expr* m = rr_binomial_map(cur, gen, q, V, &changed);
    if (!changed) { expr_free(m); return cur; }
    expr_free(cur);
    /* V is free of g, so one expansion leaves every power of g below q. */
    return rr_call1("Expand", m);
}

/* Finalise a reduced (num, den) generator-polynomial pair into a candidate
 * result: substitute every radical back for its generator, then form
 * Cancel[num / Factor[den]].  Consumes `num` and `den`; the generators and
 * `ONE` stay owned by the caller.  Returns NULL on failure. */
static Expr* rr_finalize(Expr* num, Expr* den, const RRGen* gens, int n,
                         Expr* ONE) {
    /* Numerator reduced to a literal 0 (a proven identity): the fraction is 0
     * for any generically-nonzero denominator, so skip the radical back-subst +
     * Factor[den] + Cancel entirely -- that Factor runs the algebraic-field
     * path on the reconstructed radicals and dominates the pass (seconds on the
     * Sqrt[2]-coefficient integral-verification class).  Guard against the
     * degenerate 0/0 (den also literally 0), where 0 would be unsound. */
    if (num && num->type == EXPR_INTEGER && num->data.integer == 0
        && !(den && den->type == EXPR_INTEGER && den->data.integer == 0)) {
        expr_free(num);
        if (den) expr_free(den);
        return expr_new_integer(0);
    }
    for (int i = 0; i < n && num && den; i++) {
        Expr* nb = poly_subst_radical_from_gen(num, gens[i].base, ONE,
                                               gens[i].q, gens[i].gen);
        expr_free(num); num = nb;
        Expr* db = poly_subst_radical_from_gen(den, gens[i].base, ONE,
                                               gens[i].q, gens[i].gen);
        expr_free(den); den = db;
    }
    if (!num || !den) { if (num) expr_free(num); if (den) expr_free(den);
                        return NULL; }
    Expr* dfac = rr_call1("Factor", den);              /* consumes den */
    if (!dfac) { expr_free(num); return NULL; }
    Expr* frac = rr_eval_free(expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){num, expr_new_function(expr_new_symbol(SYM_Power),
                  (Expr*[]){dfac, expr_new_integer(-1)}, 2)}, 2));
    return rr_call1("Cancel", frac);                   /* consumes frac */
}

/* ---- the pass ----------------------------------------------------- */

Expr* simp_radical_rational(const Expr* input,
                            const AssumeCtx* ctx,
                            const Expr* complexity_func) {
    (void)ctx;
    if (!input || input->type != EXPR_FUNCTION) return NULL;

    /* Step 1: collect distinct radical generators (symbolic and constant). */
    RRGen gens[RR_MAX_GENS];
    int n = 0;
    bool overflow = false;
    rr_collect(input, gens, &n, &overflow);
    /* Engage only on a genuine function-field problem: at least two distinct
     * radical generators AND at least one with a free symbol in its base.  An
     * all-constant collection (e.g. Sqrt[2] + Sqrt[3]) is a numeric radical
     * identity owned by the RootReduce / qqbar Phase-0c pass, not this one. */
    bool any_symbolic = false;
    for (int i = 0; i < n; i++)
        if (rr_has_symbol(gens[i].base)) { any_symbolic = true; break; }
    if (overflow || n < 2 || !any_symbolic) {
        for (int i = 0; i < n; i++) expr_free(gens[i].base);
        return NULL;
    }

    /* Scope guard: the per-generator rationalisation (Step 4b) reduces the
     * denominator against g_k^{q_k} - V_k with PolynomialExtendedGCD taken
     * UNIVARIATELY in the generator g_k — its coefficient ring is Q[parameters].
     * When the generator bases span TWO OR MORE distinct parameter variables, that
     * coefficient ring is multivariate and the univariate pseudo-remainder
     * sequence suffers classic coefficient explosion (e.g. the cube root of the
     * degree-3 bivariate x (1-x) (1-k x) from the Goursat integrand: the extended
     * GCD over Q[x, k] ground the whole Simplify to a halt).  This normal-form
     * method is a decision procedure only over a single-parameter coefficient
     * field; multivariate is out of scope, so decline cleanly (Simplify falls
     * through to Together / Cancel / Factor, which reduce the same input without
     * the generator-ring blow-up).  All in-scope radical-rational simplifications
     * are single-parameter, so this never fires on them. */
    {
        const char** pset = NULL; int pn = 0, pcap = 0;
        for (int i = 0; i < n; i++)
            rr_collect_varnames(gens[i].base, &pset, &pn, &pcap);
        free(pset);
        if (pn >= 2) {
            for (int i = 0; i < n; i++) expr_free(gens[i].base);
            return NULL;
        }
    }

    /* Order outer-base-first (descending leaf count) so a containing base
     * such as (a+b x) is substituted before the contained `a`. */
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
            if (rr_leaves(gens[j].base) > rr_leaves(gens[i].base)) {
                RRGen t = gens[i]; gens[i] = gens[j]; gens[j] = t;
            }

    /* Fresh generator names (reserved prefix, collision-checked). */
    for (int i = 0; i < n; i++) {
        char buf[48];
        snprintf(buf, sizeof(buf), "$rr_radgen%d$", i);
        size_t len = strlen(buf);
        gens[i].gen = malloc(len + 1);
        memcpy(gens[i].gen, buf, len + 1);
    }

    Expr* ONE = expr_new_integer(1);

    /* Step 2: substitute every base -> its generator (outer first). */
    Expr* sub = expr_copy((Expr*)input);
    for (int i = 0; i < n; i++) {
        Expr* nx = poly_subst_radical_to_gen(sub, gens[i].base, ONE,
                                              gens[i].q, gens[i].gen);
        expr_free(sub);
        sub = nx;
    }

    /* Symbol set of the reduction ring (for the relation-usability guard).
     * This is the generator names (present in `sub`) together with the
     * problem's parameters.  The parameters must be gathered from the
     * ORIGINAL `input`, not just `sub`: a variable that appears only inside a
     * radical base (e.g. `x` in `Sqrt[1-x]` when the numerator carries no bare
     * `x`) vanishes from `sub` after substitution, yet its relation
     * g_k^{q_k} - V_k (here g1^2 - (1-x)) is genuine and needed to reduce odd
     * generator powers.  Collecting from `input` keeps such relations. */
    const char** ringset = NULL;
    int rn = 0, rcap = 0;
    rr_collect_symnames(sub, &ringset, &rn, &rcap);
    rr_collect_symnames((Expr*)input, &ringset, &rn, &rcap);

    /* Step 3: build usable relations  g_k^{q_k} - V_k. */
    Expr* rels[RR_MAX_GENS];
    char* rel_gen[RR_MAX_GENS];
    int64_t rel_q[RR_MAX_GENS];     /* rels[i] = rel_gen[i]^rel_q[i] - rel_V[i] */
    Expr* rel_V[RR_MAX_GENS];
    int nrel = 0;
    bool laurent = false;
    for (int k = 0; k < n && !laurent; k++) {
        /* A bare SYMBOL base (e.g. the `a` in a^(1/3)) is a free transcendental
         * generator and needs no relation.  A COMPOUND base (a function, e.g.
         * the quartic) and a NUMERIC CONSTANT base (e.g. the 2 in Sqrt[2]) both
         * carry a genuine relation g_k^{q_k} - base that the reduction needs. */
        if (gens[k].base->type == EXPR_SYMBOL) continue; /* free symbol: no relation */
        Expr* V = expr_copy(gens[k].base);
        for (int j = 0; j < n; j++) {
            if (j == k) continue;
            Expr* nv = poly_subst_radical_to_gen(V, gens[j].base, ONE,
                                                 gens[j].q, gens[j].gen);
            expr_free(V);
            V = nv;
        }
        if (!rr_symbols_subset(V, ringset, rn)) { expr_free(V); continue; }
        /* A generator base holding an inverse inner radical substitutes to a
         * negative generator power (e.g. 1 + 1/Sqrt[1-x] -> 1 + g^(-2)),
         * making g_k^{q_k} - V_k a Laurent, not polynomial, relation.  radrat's
         * per-generator univariate reduction cannot handle it and the downstream
         * PolynomialExtendedGCD blows up, so abandon the whole pass (the input
         * is outside this method's polynomial-ring model). */
        if (rr_has_nonpoly_gen_power(V, gens, n)) { expr_free(V); laurent = true; break; }
        /* rel = g_k^{q_k} - V */
        Expr* gpow = expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){expr_new_symbol(gens[k].gen),
                      expr_new_integer(gens[k].q)}, 2);
        Expr* Vcopy = expr_copy(V);
        Expr* negV = expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){expr_new_integer(-1), V}, 2);
        Expr* relcall = expr_new_function(expr_new_symbol(SYM_Plus),
            (Expr*[]){gpow, negV}, 2);
        Expr* rel = evaluate(relcall);
        expr_free(relcall);
        rels[nrel] = rel;
        rel_gen[nrel] = gens[k].gen;
        rel_q[nrel] = gens[k].q;
        rel_V[nrel] = Vcopy;
        nrel++;
    }
    free(ringset);

    if (laurent || nrel == 0) {
        /* Laurent relation (out of model) or nothing to reduce against -> defer. */
        expr_free(sub); expr_free(ONE);
        for (int i = 0; i < nrel; i++) { expr_free(rels[i]); expr_free(rel_V[i]); }
        for (int i = 0; i < n; i++) { expr_free(gens[i].base); free(gens[i].gen); }
        return NULL;
    }

    /* Step 4: Together, split, reduce mod the relation ideal. */
    Expr* tog = rr_call1("Together", sub);   /* consumes sub */
    if (!tog) {
        expr_free(ONE);
        for (int i = 0; i < nrel; i++) { expr_free(rels[i]); expr_free(rel_V[i]); }
        for (int i = 0; i < n; i++) { expr_free(gens[i].base); free(gens[i].gen); }
        return NULL;
    }
    Expr* num = rr_call1("Numerator", expr_copy(tog));
    Expr* den = rr_call1("Denominator", tog);  /* consumes tog */

    for (int i = 0; i < nrel && num && den; i++) {
        num = rr_polyrem(num, rel_gen[i], rel_q[i], rel_V[i]);
        den = rr_polyrem(den, rel_gen[i], rel_q[i], rel_V[i]);
    }

    /* Step 4b: rationalise the denominator against each relation. */
    for (int i = 0; i < nrel && num && den; i++) {
        Expr* gsym = expr_new_symbol(rel_gen[i]);
        int deg = get_degree_poly(den, gsym);
        expr_free(gsym);
        if (deg <= 0) continue;

        Expr* eg = rr_call3("PolynomialExtendedGCD",
                            expr_copy(den), expr_copy(rels[i]),
                            expr_new_symbol(rel_gen[i]));
        if (!eg || eg->type != EXPR_FUNCTION
            || eg->data.function.arg_count != 2
            || eg->data.function.args[1]->type != EXPR_FUNCTION
            || eg->data.function.args[1]->data.function.arg_count < 1) {
            if (eg) expr_free(eg);
            continue;
        }
        Expr* gcd_e = eg->data.function.args[0];
        Expr* u = eg->data.function.args[1]->data.function.args[0];
        Expr* gc = expr_new_symbol(rel_gen[i]);
        int gcd_deg = get_degree_poly(gcd_e, gc);
        expr_free(gc);
        if (gcd_deg != 0) { expr_free(eg); continue; }

        /* prod = num * u ; combine ; numerator reduced mod rel, denom *= gcd */
        Expr* prod = rr_eval_free(expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){expr_copy(num), expr_copy(u)}, 2));
        Expr* comb = rr_call1("Together", prod);
        Expr* pnum = rr_call1("Numerator", expr_copy(comb));
        Expr* pden = rr_call1("Denominator", comb);
        pnum = rr_polyrem(pnum, rel_gen[i], rel_q[i], rel_V[i]);
        Expr* nden = rr_eval_free(expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){expr_copy(gcd_e), pden}, 2));
        expr_free(eg);

        if (pnum && nden) {
            /* keep rationalised form only if it didn't inflate */
            int64_t before = rr_leaves(num) + rr_leaves(den);
            int64_t after = rr_leaves(pnum) + rr_leaves(nden);
            if (after <= before + 8) {
                expr_free(num); expr_free(den);
                num = pnum; den = nden;
                /* re-reduce against all relations */
                for (int j = 0; j < nrel && num && den; j++) {
                    num = rr_polyrem(num, rel_gen[j], rel_q[j], rel_V[j]);
                    den = rr_polyrem(den, rel_gen[j], rel_q[j], rel_V[j]);
                }
            } else { expr_free(pnum); expr_free(nden); }
        } else {
            if (pnum) expr_free(pnum);
            if (nden) expr_free(nden);
        }
    }

    if (!num || !den) {
        if (num) expr_free(num);
        if (den) expr_free(den);
        for (int i = 0; i < nrel; i++) { expr_free(rels[i]); expr_free(rel_V[i]); }
        expr_free(ONE);
        for (int i = 0; i < n; i++) { expr_free(gens[i].base); free(gens[i].gen); }
        return NULL;
    }

    /* Step 5: enumerate candidate representatives; keep the lowest-scoring.
     *
     * The reduced (num, den) is the polynomial-in-generators normal form, but
     * its equivalence class also holds representatives with a generator in the
     * DENOMINATOR.  Multiplying num and den by g_i^k and reducing the
     * numerator modulo g_i^{q_i} - B_i trades a numerator radical for the
     * (often simpler) base polynomial B_i -- the exact dual of the Step-4b
     * denominator rationalisation.  This folds e.g.
     *   (1 - Sqrt[1-x]) Sqrt[1+Sqrt[1-x]]  ->  x / Sqrt[1+Sqrt[1-x]]
     * back to its integrand.  Both sides are multiplied by the same
     * (generically nonzero) g_i^k, so the move is exact on the principal
     * branch; the strict score gate below keeps a variant only when it is
     * genuinely simpler than the input. */
    Expr* best = rr_finalize(expr_copy(num), expr_copy(den), gens, n, ONE);
    size_t best_score = best ? score_with_func(best, complexity_func) : SIZE_MAX;

    for (int i = 0; i < n; i++) {
        Expr* gsym = expr_new_symbol(gens[i].gen);
        int ndeg = get_degree_poly(num, gsym);
        expr_free(gsym);
        if (ndeg <= 0) continue;   /* no g_i to trade out of the numerator */

        for (int64_t k = 1; k < gens[i].q; k++) {
            /* vnum = reduce(num * g_i^k) ; vden = den * g_i^k */
            Expr* vnum = rr_eval_free(expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){expr_copy(num),
                          expr_new_function(expr_new_symbol(SYM_Power),
                              (Expr*[]){expr_new_symbol(gens[i].gen),
                                        expr_new_integer(k)}, 2)}, 2));
            for (int j = 0; j < nrel && vnum; j++)
                vnum = rr_polyrem(vnum, rel_gen[j], rel_q[j], rel_V[j]);
            if (!vnum) continue;
            Expr* vden = rr_eval_free(expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){expr_copy(den),
                          expr_new_function(expr_new_symbol(SYM_Power),
                              (Expr*[]){expr_new_symbol(gens[i].gen),
                                        expr_new_integer(k)}, 2)}, 2));
            Expr* cand = rr_finalize(vnum, vden, gens, n, ONE);
            if (!cand) continue;
            size_t cs = score_with_func(cand, complexity_func);
            if (!best || cs < best_score) {
                if (best) expr_free(best);
                best = cand; best_score = cs;
            } else {
                expr_free(cand);
            }
        }
    }

    for (int i = 0; i < nrel; i++) { expr_free(rels[i]); expr_free(rel_V[i]); }
    expr_free(num); expr_free(den);
    expr_free(ONE);
    for (int i = 0; i < n; i++) { expr_free(gens[i].base); free(gens[i].gen); }

    if (!best) return NULL;

    /* Step 6: strict score gate. */
    if (expr_eq(best, (Expr*)input)
        || best_score >= score_with_func(input, complexity_func)) {
        expr_free(best);
        return NULL;
    }
    return best;
}

/* ===================================================================== */
/*  simp_algebraic_field -- canonical form over the algebraic function   */
/*  field (see radrat.h).                                                */
/* ===================================================================== */

/* Simplify-side caps: the canonical form solves a total x total linear system
 * over Q(params), so keep the algebraic dimension and the input small enough
 * that a decline costs milliseconds. Bare-symbol radicands (x^(1/6)) cost no
 * dimension, so this admits towers like Sqrt[3], (b + a Sqrt[x])^(1/3). */
#define AF_MAX_DIM    64
#define AF_MAX_LEAVES 20000

/* True when `e` holds a radical Power[B, p/q] (q > 1) whose base has a symbol. */
static bool af_has_symbolic_radical(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* base; int64_t q;
    if (rr_parse_radical(e, &base, &q) && rr_has_symbol(base)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (af_has_symbolic_radical(e->data.function.args[i])) return true;
    return false;
}

/* True when `e` holds a circular/hyperbolic head: their atoms are related
 * (Sin^2 + Cos^2 = 1), which the field only sees over E^(I x). */
static bool af_has_trig(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const char* h = e->data.function.head->type == EXPR_SYMBOL
                        ? e->data.function.head->data.symbol.name : NULL;
    if (h && (h == SYM_Sin || h == SYM_Cos || h == SYM_Tan || h == SYM_Cot ||
              h == SYM_Sec || h == SYM_Csc || h == SYM_Sinh || h == SYM_Cosh ||
              h == SYM_Tanh || h == SYM_Coth || h == SYM_Sech || h == SYM_Csch))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (af_has_trig(e->data.function.args[i])) return true;
    return false;
}

static Expr* af_call1(const char* head, Expr* arg) {
    return eval_and_free(expr_new_function(expr_new_symbol(head), (Expr*[]){ arg }, 1));
}

/* The canonical form over the field, or its dual 1/canonical(1/r) when that
 * scores lower; NULL when the field engine declines. No gate against the
 * input. */
static Expr* af_canonical(const Expr* input, const Expr* complexity_func) {
    Expr* r = flint_algebraic_field_canonical_capped(input, AF_MAX_DIM);
    if (!r) return NULL;
    /* The dual presentation 1/canonical(1/r) writes the radicals into the
     * denominator instead ((1 - x) Sqrt[u]/x  vs  (1 + x)/(x Sqrt[u]) for
     * u = (1 + x)/(1 - x)); keep whichever scores lower, r on a tie. */
    if (rr_has_symbol(r)) {
        Expr* inv = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ expr_copy(r), expr_new_integer(-1) }, 2));
        Expr* ci = flint_algebraic_field_canonical_capped(inv, AF_MAX_DIM);
        expr_free(inv);
        if (ci) {
            Expr* dual = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                             (Expr*[]){ ci, expr_new_integer(-1) }, 2));
            if (score_with_func(dual, complexity_func) < score_with_func(r, complexity_func)) {
                expr_free(r);
                r = dual;
            } else {
                expr_free(dual);
            }
        }
    }
    return r;
}

/* The normal form in the radical function field over the number field of the
 * constant atoms (nfrat_radical_normal_form), and its compact renderings: the
 * sum over radical monomials, that sum over one denominator, and the dual
 * 1/nf(1/nf) with the radicals in the denominator.  The lowest score wins, the
 * sum on a tie; NULL when the engine declines.  No gate against the input. */
static Expr* af_rnf(const Expr* e, const NfratField* K) {
    return K ? nfrat_radical_normal_form_in(e, K, NULL) : nfrat_radical_normal_form(e, NULL);
}

static Expr* af_radical_field(const Expr* input, const Expr* complexity_func, const NfratField* K) {
    Expr* nf = af_rnf(input, K);
    if (!nf) return NULL;
    if (nf->type == EXPR_INTEGER && nf->data.integer == 0) return nf;
    size_t sb = score_with_func(nf, complexity_func);
    Expr* tg = af_call1(SYM_Together, expr_copy(nf));
    if (tg && score_with_func(tg, complexity_func) < sb) {
        sb = score_with_func(tg, complexity_func);
        expr_free(nf);
        nf = tg;
    } else if (tg) {
        expr_free(tg);
    }
    if (nfrat_has_symbolic_radical(nf)) {
        Expr* inv = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ expr_copy(nf), expr_new_integer(-1) }, 2));
        Expr* ci = af_rnf(inv, K);
        expr_free(inv);
        if (ci && !(ci->type == EXPR_INTEGER && ci->data.integer == 0)) {
            Expr* dual = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                             (Expr*[]){ ci, expr_new_integer(-1) }, 2));
            if (score_with_func(dual, complexity_func) < sb) {
                expr_free(nf);
                nf = dual;
            } else {
                expr_free(dual);
            }
        } else if (ci) {
            expr_free(ci);
        }
    }
    return nf;
}

/* Transcendental atoms as indeterminates.  The radical function field takes
 * only arithmetic over radicals, constants and symbols, and declines on any
 * other head -- a Log[-1 + 3 x] multiplying part of the residual made it give
 * up on the whole sum, while the generator engine declines on Root constants:
 * D[F, x] - f of an answer with a Root[-4 + 3 #^4 &, 2]^3 beside 3^(1/4) and a
 * Log factor reached neither, and the bottom-up search ran out of time.  Each
 * maximal non-arithmetic subtree (any head but Plus, Times, a rational-exponent
 * Power, Root, Rational, Complex) is replaced by a fresh symbol, the same
 * subtree by the same symbol.  A rational identity
 * over independent indeterminates holds at every specialisation, so the
 * rewrite is exact and a 0 is a proof; only relations among the atoms (none
 * for these residuals: they cancel coefficient by coefficient) go unseen. */
typedef struct {
    Expr** key; Expr** sym; size_t n, cap;
    bool nonelem;   /* two atoms of one special head */
    bool depexp;    /* two powers of one base with a shared exponent term */
} AfAtoms;


static bool af_arith_head(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Plus || h == SYM_Times || h == SYM_Rational || h == SYM_Complex) return true;
    /* a Root object is a constant of the field (its Function holds only slots;
     * one with a parameter is declined by the field itself) */
    if (h == SYM_Root) return true;
    if (h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* x = e->data.function.args[1];
        return x->type == EXPR_INTEGER || head_is(x, SYM_Rational);
    }
    return false;
}

/* An elementary atom: a Log, a power with a non-rational exponent (E^(2 x)), or
 * a circular or hyperbolic function or inverse.  The structure theorem makes
 * such atoms over the residual's own field independent once Simplify's
 * earlier stages have normalised them, so the abstraction loses nothing that
 * matters.  A special function whose derivative is elementary (EllipticF, Erf)
 * also appears once, with a coefficient that cancels.  Two members of one
 * special family (AppellF1[1/4, ...] and AppellF1[5/4, ...], contiguous
 * 2F1s) are dependent: the zero is never visible over independent
 * indeterminates, and the fields beside them cost up to the full budget
 * (0.2 s -> 10 s on the AppellF1 residuals of benchmark 267), so the
 * abstraction declines (AfAtoms.nonelem). */
static bool af_elementary_atom(const Expr* e) {
    static const char* const ELEM[] = {
        "Log", "Exp", "Sin", "Cos", "Tan", "Cot", "Sec", "Csc",
        "Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch",
        "ArcSin", "ArcCos", "ArcTan", "ArcCot", "ArcSec", "ArcCsc",
        "ArcSinh", "ArcCosh", "ArcTanh", "ArcCoth", "ArcSech", "ArcCsch" };
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Power) return true;
    for (size_t i = 0; i < sizeof ELEM / sizeof ELEM[0]; i++)
        if (strcmp(h, ELEM[i]) == 0) return true;
    return false;
}

/* The term of an exponent without its numeric coefficient (2 x -> x). */
static const Expr* af_exp_term_key(const Expr* t, Expr** owned) {
    *owned = NULL;
    if (head_is(t, SYM_Times) && t->data.function.arg_count >= 2 &&
        expr_is_numeric_like(t->data.function.args[0])) {
        size_t n = t->data.function.arg_count;
        if (n == 2) return t->data.function.args[1];
        Expr** a = malloc((n - 1) * sizeof(Expr*));
        for (size_t i = 1; i < n; i++) a[i - 1] = expr_copy(t->data.function.args[i]);
        *owned = expr_new_function(expr_new_symbol(SYM_Times), a, n - 1);
        free(a);
        return *owned;
    }
    return t;
}

static bool af_exp_term_in(const Expr* key, const Expr* u) {
    size_t n = head_is(u, SYM_Plus) ? u->data.function.arg_count : 1;
    for (size_t i = 0; i < n; i++) {
        const Expr* t = head_is(u, SYM_Plus) ? u->data.function.args[i] : u;
        if (expr_is_numeric_like(t)) continue;
        Expr* own; const Expr* k = af_exp_term_key(t, &own);
        bool eq = expr_eq((Expr*)k, (Expr*)key);
        if (own) expr_free(own);
        if (eq) return true;
    }
    return false;
}

/* Are b^u and b^v multiplicatively dependent through a shared exponent term
 * (E^(x + x^2) = E^x E^(x^2), E^(3 x) = (E^x)^3)? The structure theorem gives
 * independence only for exponentials whose exponents are Q-linearly
 * independent; over dependent ones as free indeterminates the zero is never
 * visible, and the field over four of them beside two radicals ran 5 s to a
 * decline where the trig-rational stage decides the residual in 2 ms
 * (benchmark 267: E^x beside E^(3 x) went from 0.06 s to a 10 s timeout). */
static bool af_exp_dependent(const Expr* a, const Expr* b) {
    if (!head_is(a, SYM_Power) || !head_is(b, SYM_Power) ||
        a->data.function.arg_count != 2 || b->data.function.arg_count != 2) return false;
    if (!expr_eq(a->data.function.args[0], b->data.function.args[0])) return false;
    const Expr* u = a->data.function.args[1];
    const Expr* v = b->data.function.args[1];
    /* Algebraic exponents can be one function spelled two ways, which no term
     * comparison sees: E^((1 + x)^(1/3) (2 - x + x^2)^(1/3)) beside
     * E^(2 + x + x^3)^(1/3) (Mathilda's answers in benchmark 267, where the
     * decider spent 1.3 s per residual to decline). */
    if (af_has_symbolic_radical(u) && af_has_symbolic_radical(v)) return true;
    size_t n = head_is(u, SYM_Plus) ? u->data.function.arg_count : 1;
    for (size_t i = 0; i < n; i++) {
        const Expr* t = head_is(u, SYM_Plus) ? u->data.function.args[i] : u;
        if (expr_is_numeric_like(t)) continue;
        Expr* own; const Expr* k = af_exp_term_key(t, &own);
        bool hit = af_exp_term_in(k, v);
        if (own) expr_free(own);
        if (hit) return true;
    }
    return false;
}

static Expr* af_abstract(const Expr* e, AfAtoms* A) {
    if (e->type != EXPR_FUNCTION || head_is(e, SYM_Root)) return expr_copy((Expr*)e);
    if (!af_arith_head(e)) {
        for (size_t i = 0; i < A->n; i++)
            if (expr_eq(A->key[i], e)) return expr_copy(A->sym[i]);
        if (A->n == A->cap) {
            A->cap = A->cap ? 2 * A->cap : 8;
            A->key = realloc(A->key, A->cap * sizeof(Expr*));
            A->sym = realloc(A->sym, A->cap * sizeof(Expr*));
        }
        if (!af_elementary_atom(e))
            for (size_t i = 0; i < A->n; i++)
                if (expr_eq(A->key[i]->data.function.head, e->data.function.head)) {
                    A->nonelem = true;
                    break;
                }
        for (size_t i = 0; i < A->n && !A->depexp; i++)
            if (af_exp_dependent(A->key[i], e)) A->depexp = true;
        char nm[40];
        snprintf(nm, sizeof nm, "Simplify`Private`afatom%zu", A->n + 1);
        A->key[A->n] = expr_copy((Expr*)e);
        A->sym[A->n] = expr_new_symbol(nm);
        return expr_copy(A->sym[A->n++]);
    }
    size_t na = e->data.function.arg_count;
    Expr** a = malloc((na ? na : 1) * sizeof(Expr*));
    for (size_t i = 0; i < na; i++) a[i] = af_abstract(e->data.function.args[i], A);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, na);
    free(a);
    return eval_and_free(out);
}

static void af_atoms_free(AfAtoms* A) {
    for (size_t i = 0; i < A->n; i++) { expr_free(A->key[i]); expr_free(A->sym[i]); }
    free(A->key); free(A->sym);
}

static bool af_holds(const Expr* e, const Expr* sym) {
    if (expr_eq((Expr*)e, (Expr*)sym)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (af_holds(e->data.function.args[i], sym)) return true;
    return false;
}

/* True when a radical of e has a radicand holding one of the atom symbols. */
static bool af_atom_in_radicand(const Expr* e, const AfAtoms* A) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* base; int64_t q;
    if (rr_parse_radical(e, &base, &q))
        for (size_t i = 0; i < A->n; i++)
            if (af_holds(base, A->sym[i])) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (af_atom_in_radicand(e->data.function.args[i], A)) return true;
    return false;
}

/* af_radical_field / af_canonical over the input with its transcendental atoms abstracted:
 * a proof that the input vanishes, or NULL.  Only the decision is taken, as for
 * the nested constants above: a nonzero form over the indeterminates is a
 * correct rewrite, but it changes what the callers of Simplify see (DSolve's
 * heat-equation solution came back as Erf[y/(2 Sqrt[nu t])] for Erf[y/(2
 * Sqrt[nu] Sqrt[t])], from an intermediate whose 1/(Sqrt[1/nu] Sqrt[nu]) the
 * field rewrote as Sqrt[1/nu] Sqrt[nu]), and the residual classes this serves
 * need only the zero. */
static Expr* af_radical_field_abstracted(const Expr* input, const Expr* complexity_func) {
    AfAtoms A = { NULL, NULL, 0, 0, false, false };
    Expr* ab = af_abstract(input, &A);
    Expr* r = NULL;
    /* The atoms only as parameters of the coefficient field: an atom inside a
     * radicand (Sqrt[3 + E^(-2 x)]) makes the radicand a polynomial in a new
     * indeterminate and the field a larger one -- beside degree-8 Root
     * constants the engines then ran past 40 s on residuals the trig-rational
     * stage decides in 3 s.  Without Root constants it is the radical field
     * alone, which is cheap: (-2 + 2 Log[3 + 3 x])^(5/4) beside 2^(3/4), 330
     * of Mathilda's answers in benchmark 261, decided in 1 ms (the bottom-up
     * search returns a residue).  The generator engine stays for the
     * coefficient-only case, the one that takes the Root constants. */
    bool in_radicand = af_atom_in_radicand(ab, &A);
    if (A.n > 0 && !A.nonelem && !A.depexp && af_has_symbolic_radical(ab) && rr_leaves(ab) <= AF_MAX_LEAVES
        && (!in_radicand || !cf_has_constant_root(ab))) {
        /* the radical field, then the generator engine (which takes the Root
         * constants the radical field declines) */
        /* the normal form alone: only its 0 is taken, and af_radical_field's
         * compact renderings of a nonzero form (Together of it, the dual
         * 1/nf(1/nf)) cost up to 12 s on a wrong answer's residual over Abs
         * atoms once nfrat stopped declining such inputs (v0.6962, rn_setup) */
        Expr* ra = af_rnf(ab, NULL);
        if (!ra && !in_radicand) ra = af_canonical(ab, complexity_func);
        if (ra && ra->type == EXPR_INTEGER && ra->data.integer == 0) r = ra;
        else if (ra) expr_free(ra);
    }
    expr_free(ab);
    af_atoms_free(&A);
    return r;
}

static Expr* algebraic_field_impl(const Expr* input, const AssumeCtx* ctx,
                                  const Expr* complexity_func, bool node) {
    if (!input || input->type != EXPR_FUNCTION) return NULL;
    if (!af_has_symbolic_radical(input)) return NULL;
    if (rr_leaves(input) > AF_MAX_LEAVES) return NULL;

    size_t s_in = score_with_func((Expr*)input, complexity_func);
    /* Nested constant radicals among the coefficients: the same radical
     * function field over the number field of the constants built as a tower
     * (simp_constant_field).  The qqbar field build below cannot take such
     * atoms once they are large (the a-priori degree bound rejects them, the
     * primitive-element search gives up after seconds), and the per-node
     * search after a decline costs minutes of expression-level radical
     * arithmetic.  Here -- this also runs on every sub-node of the general
     * search -- only its decision is taken, a proof that the input vanishes:
     * its rewritten constants can bring atoms into the per-node search (I,
     * 2^(1/4) for a radical of a negative or a non-square element) that the
     * qqbar field builds of the stages after it are slow on, so the rewrite is
     * left to the top level (simp_builtins.c).  A product vanishes only
     * through a factor, a sub-node of its own, and a sum whose value at one
     * point provably is not 0 needs no proof. */
    if (head_is(input, SYM_Plus) && cf_has_nested_constant(input)) {
        Expr* c = cf_certified_nonzero(input) ? NULL
                                              : simp_constant_field(input, ctx, complexity_func, node ? CF_DECIDE_NODE : 1);
        if (c) return c;
    }
    /* The radical function field first: several radical classes of any
     * index, constant radicals and I in a number field K, several variables.
     * Exact and canonical (see nfrat.h); the generator engine below remains
     * for what it declines (nested radicals, transcendental atoms). */
    Expr* r = af_radical_field(input, complexity_func, NULL);
    /* When the radical field took the input it has its canonical form; the
     * generator engine works in the same field (the constants as more
     * generators) and can still present it more compactly (a radicand
     * factored: 39 leaves against 44), but on a large input it costs more than
     * it gives -- the bottom-up descent paid for both on every sub-node of a
     * Trager answer -- so past 1000 leaves it only runs on a decline. */
    bool rf_took = r != NULL && rr_leaves(input) > 1000;
    if (r && score_with_func(r, complexity_func) >= s_in) { expr_free(r); r = NULL; }
    const Expr* rf_win = r;
    if (!r && !rf_took) {
        r = af_canonical(input, complexity_func);
        if (r && score_with_func(r, complexity_func) >= s_in) { expr_free(r); r = NULL; }
    }
    /* Trigonometric atoms are algebraically dependent (Sin^2 + Cos^2 = 1), so
     * as independent parameters they can hide a radicand: Bronstein writes
     * Sqrt[3 + Sin[x]] as Sqrt[(Cos[x] + I Sin[x]) (...)/2]. Over E^(I x)
     * they are rational in ONE generator, and the field sees the relation;
     * ExpToTrig reads the result back. The lower-scoring of the direct and
     * the exponential form wins (direct on a tie), both gated by the input. */
    if (af_has_trig(input)) {
        Expr* te = af_call1(SYM_TrigToExp, expr_copy((Expr*)input));
        Expr* re = (te && af_has_symbolic_radical(te) && rr_leaves(te) <= AF_MAX_LEAVES)
                       ? af_canonical(te, complexity_func) : NULL;
        if (te) expr_free(te);
        Expr* rt = re ? af_call1(SYM_ExpToTrig, re) : NULL;
        if (rt) {
            size_t st = score_with_func(rt, complexity_func);
            if (st < s_in && (!r || st < score_with_func(r, complexity_func))) {
                if (r) expr_free(r);
                r = rt;
            } else {
                expr_free(rt);
            }
        }
    }
    if (!r) return NULL;

    /* The canonical form is a reduced numerator over a generator-free
     * denominator; give the rest of the dispatcher one pass over it (Factor of
     * that numerator, say). It is a fixed point of this pass, so the re-entry
     * stops here and the strict gate keeps the better of the two. On the
     * radical field's form (coefficients already factored over K) the pass
     * pays only on small results -- it refactors a radicand, one to five
     * leaves -- while on a large one it is a whole Simplify search (~0.5 s at
     * 400 leaves, repeated across the sub-nodes of a Trager answer) that never
     * improved it, so it is kept to small forms. */
    if (r == rf_win && rr_leaves(r) > 150) return r;
    Expr* r2 = simp_dispatch(r, ctx, complexity_func);
    if (r2 && score_with_func(r2, complexity_func) < score_with_func(r, complexity_func)) {
        expr_free(r);
        return r2;
    }
    if (r2) expr_free(r2);
    return r;
}

Expr* simp_algebraic_field(const Expr* input, const AssumeCtx* ctx, const Expr* complexity_func) {
    return algebraic_field_impl(input, ctx, complexity_func, false);
}

Expr* simp_algebraic_field_node(const Expr* input, const AssumeCtx* ctx, const Expr* complexity_func) {
    return algebraic_field_impl(input, ctx, complexity_func, true);
}

/* ===================================================================== */
/*  simp_constant_field -- over the tower field of the constants         */
/* ===================================================================== */

static bool cf_is_zero_expr(const Expr* e) { return e->type == EXPR_INTEGER && e->data.integer == 0; }

/* Keep the lower-scoring of *best and cand (cand consumed). */
static void cf_keep_better(Expr** best, size_t* sb, Expr* cand, const Expr* complexity_func) {
    if (!cand) return;
    size_t sc = score_with_func(cand, complexity_func);
    if (!*best || sc < *sb) {
        if (*best) expr_free(*best);
        *best = cand; *sb = sc;
    } else {
        expr_free(cand);
    }
}

/* The engines over K declined: transcendental atoms beside the algebraic ones
 * (the Log terms of a residual, (1 + x)^(1/3) Log[1 + x^2] beside the
 * derivatives of Log[(1 + x)^(1/3) - Root[2 - 2 #1^3 + #1^6 &, 3]]).  The atoms
 * as indeterminates, under the gates of af_radical_field_abstracted except one:
 * an atom inside a radicand is a variable of the function field like any other
 * (Sqrt[-56 + 56 Sqrt[2] + 56 Log[x] + 56 Log[x]^2], FriCAS's answers over
 * Log[x] in benchmark 261, decided in 8 ms with K already built, where the
 * chain ran out of 10 s).  0 (a proof over K(atoms)), else NULL. */
static Expr* cf_zero_abstracted(const Expr* in, const NfratField* K, bool radical) {
    AfAtoms A = { NULL, NULL, 0, 0, false, false };
    Expr* ab = af_abstract(in, &A);
    Expr* z = NULL;
    if (A.n > 0 && !A.nonelem && !A.depexp && rr_leaves(ab) <= AF_MAX_LEAVES) {
        if (radical && nfrat_has_symbolic_radical(ab)) z = nfrat_radical_normal_form_in(ab, K, NULL);
        else if (!radical && !nfrat_has_symbolic_radical(ab)) z = nfrat_canonical_in(ab, K);
        if (z && !cf_is_zero_expr(z)) { expr_free(z); z = NULL; }
    }
    expr_free(ab);
    af_atoms_free(&A);
    return z;
}

/* A constant Sin, Cos, Tan, Cot, Sec or Csc of a rational multiple of Pi: an
 * algebraic number (Cos[Pi/7] = Root[1 - 4 #1 - 4 #1^2 + 8 #1^3 &, 3]). */
static bool cf_trig_pi_atom(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.arg_count != 1) return false;
    if (!(head_is(e, SYM_Sin) || head_is(e, SYM_Cos) || head_is(e, SYM_Tan) ||
          head_is(e, SYM_Cot) || head_is(e, SYM_Sec) || head_is(e, SYM_Csc))) return false;
    const Expr* a = e->data.function.args[0];
    if (a->type == EXPR_SYMBOL) return a->data.symbol.name == SYM_Pi;
    if (!head_is(a, SYM_Times) || a->data.function.arg_count != 2) return false;
    const Expr* c = a->data.function.args[0];
    const Expr* p = a->data.function.args[1];
    return p->type == EXPR_SYMBOL && p->data.symbol.name == SYM_Pi &&
           (c->type == EXPR_INTEGER || head_is(c, SYM_Rational));
}

/* e with every rational-Pi trig constant replaced by its exact algebraic form
 * (unevaluated); *n counts the replacements, *bad is set on one qqbar declined. */
static Expr* cf_trig_pi_subst(const Expr* e, int* n, bool* bad) {
    if (*bad || e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (cf_trig_pi_atom(e)) {
        Expr* q = flint_qqbar_canonical(e, QQBAR_METHOD_AUTOMATIC);
        if (!q) { *bad = true; return expr_copy((Expr*)e); }
        (*n)++;
        return q;
    }
    size_t na = e->data.function.arg_count;
    Expr** a = malloc((na ? na : 1) * sizeof(Expr*));
    for (size_t i = 0; i < na; i++) a[i] = cf_trig_pi_subst(e->data.function.args[i], n, bad);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, na);
    free(a);
    return out;
}

static bool cf_has_trig_pi(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (cf_trig_pi_atom(e)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (cf_has_trig_pi(e->data.function.args[i])) return true;
    return false;
}

Expr* simp_constant_field_trig_zero(const Expr* input) {
    if (!input || input->type != EXPR_FUNCTION || !cf_has_trig_pi(input)) return NULL;
    int n = 0; bool bad = false;
    Expr* sub = cf_trig_pi_subst(input, &n, &bad);
    if (bad || n == 0) { expr_free(sub); return NULL; }
    sub = eval_and_free(sub);
    Expr* z = cf_is_zero_expr(sub) ? sub : NULL;
    if (!z) {
        z = simp_constant_field(sub, NULL, NULL, 1);
        expr_free(sub);
    }
    return z;
}

Expr* simp_constant_field(const Expr* input, const AssumeCtx* ctx, const Expr* complexity_func,
                          int zero_only) {
    (void)ctx;                       /* the field arithmetic is exact on every value */
    if (!input || input->type != EXPR_FUNCTION) return NULL;
    bool abstract_atoms = zero_only != CF_DECIDE_NODE;
    Expr* in = eval_and_free(cf_expand_algebraic_numbers(input));
    CfField* F = cf_field_build(in);
    if (!F) { expr_free(in); return NULL; }
    const NfratField* K = cf_field_nfrat(F);
    Expr* best = NULL;
    size_t sb = 0;
    if (nfrat_has_symbolic_radical(in)) {
        /* the radical function field over K: a decision procedure for the
         * identities among the radicals (0 is a proof).  Its generators are
         * radicand classes by spelling, so the constants inside the radicands
         * are first written canonically. */
        Expr* cin = cf_field_canon_radicands(F, in);
        expr_free(in);
        in = cin;
        Expr* r = zero_only ? nfrat_radical_normal_form_in(in, K, NULL)
                            : af_radical_field(in, complexity_func, K);
        if (r && cf_is_zero_expr(r)) { cf_field_free(F); expr_free(in); return r; }
        if (!r && abstract_atoms && (r = cf_zero_abstracted(in, K, true)) != NULL) {
            cf_field_free(F); expr_free(in); return r;
        }
        if (zero_only && r) { expr_free(r); r = NULL; }
        cf_keep_better(&best, &sb, r, complexity_func);
    } else if (nfrat_has_algebraic(in)) {
        /* a rational function over K (or a constant): its canonical form */
        Expr* r = nfrat_canonical_in(in, K);
        if (r && cf_is_zero_expr(r)) { cf_field_free(F); expr_free(in); return r; }
        if (!r && abstract_atoms && (r = cf_zero_abstracted(in, K, false)) != NULL) {
            cf_field_free(F); expr_free(in); return r;
        }
        if (zero_only && r) { expr_free(r); r = NULL; }
        cf_keep_better(&best, &sb, r, complexity_func);
    }
    if (zero_only) { cf_field_free(F); expr_free(in); return NULL; }
    /* every constant in place, written compactly over the tower basis */
    cf_keep_better(&best, &sb, cf_field_tidy(F, in, complexity_func), complexity_func);
    if (best && nfrat_has_symbolic_radical(best)) {
        /* the tidy form of the normal form (its coefficients over K) */
        Expr* t = cf_field_tidy(F, best, complexity_func);
        cf_keep_better(&best, &sb, t, complexity_func);
    }
    cf_field_free(F);
    expr_free(in);
    if (best && (expr_eq(best, (Expr*)input) || sb >= score_with_func((Expr*)input, complexity_func))) {
        expr_free(best);
        return NULL;
    }
    return best;
}

/* Simplify's top level only: does the input vanish over the radical function field
 * with its transcendental atoms as indeterminates (af_radical_field_abstracted)?
 * 0, or NULL.  Not on the sub-nodes of the bottom-up search, where it would repeat
 * its cost at every node (3.4 s -> 40 s on a cbrt residual) and a sub-node's zero is
 * found by the top-level call; and not before the cheaper stages of the core chain:
 * on residuals TogetherExtension or TrigRationalTop prove 0 in milliseconds it spent
 * up to seconds to decline (benchmark 267: x (-3 + 2 x)^(1/4) Log[1 + 3 x], 2 ms ->
 * 1.3 s), so simp_builtins.c asks it only where those stages give no 0. */
Expr* simp_algebraic_atoms_zero(const Expr* input, const Expr* complexity_func) {
    if (!input || input->type != EXPR_FUNCTION) return NULL;
    if (!af_has_symbolic_radical(input)) return NULL;
    if (rr_leaves(input) > AF_MAX_LEAVES) return NULL;
    return af_radical_field_abstracted(input, complexity_func);
}

/* ===================================================================== */
/*  simp_inner_radical_zero -- the radical inside the radicands, rationalised */
/* ===================================================================== */

/* FriCAS writes the antiderivative of an algebraic integrand over a quadratic
 * denominator through ArcTan and Log of nested radicals:
 *
 *   ArcTan[c / (k Sqrt[A + B Sqrt[1 + x]] + M)],
 *
 * so D[F, x] - f lives in K(x, y, w) with y^2 = 1 + x and w^2 = A + B y.  A
 * radical of a radicand that is itself non-rational is outside every field
 * engine here (nfrat declines a nested radical; the generator engine takes the
 * nested constants as more generators and times out).  But when the inner
 * radical y is of a radicand linear in one variable v -- or quadratic, for a
 * square root -- then K(v, y) is a rational function field K(s) (genus 0):
 *
 *   y = (alpha v + beta)^(1/Q):        v = (s^Q - beta)/alpha,      y = s;
 *   y = Sqrt[a v^2 + beta v + gamma]:  v = (s^2 - gamma)/(beta + 2 Sqrt[a] s),
 *                                      y = s - Sqrt[a] v       (Euler),
 *
 * and over K(s) the outer radicals are ordinary radicals of polynomials in s,
 * which the radical function field over the constant tower decides.  The
 * change of variable is a bijection of a region (s = y, or s = Sqrt[a] v + y,
 * an analytic function of v there), and every radical of the class goes to its
 * exact value on it (principal branches: (c b)^(p/q) = c^(p/q) b^(p/q) for a
 * rational c > 0), so a 0 over K(s) proves the input vanishes on that region,
 * hence identically.  The variable may be a transcendental atom (Log[1 + 2 x]
 * in Sqrt[1 + Log[1 + 2 x]]): the atoms are abstracted first, as independent
 * indeterminates (af_abstract).  The decision only: 0, or NULL. */

#define IR_MAX_CLASS 256

typedef struct {
    const Expr* base[IR_MAX_CLASS];   /* radicands of the class (borrowed) */
    Expr*       ratio[IR_MAX_CLASS];  /* base / b0, a positive rational    */
    size_t      n;
    const Expr* b0;                   /* the class representative          */
    const char* v;                    /* its variable                      */
    int         bad;                  /* a second class, or too many       */
} IrClass;

/* Does e hold a variable: a symbol that is not a named constant (Pi, E)?  Heads
 * do not count (rr_has_symbol counts Plus). */
static bool ir_has_var(const Expr* e) {
    if (e->type == EXPR_SYMBOL) {
        SymbolDef* d = symtab_lookup(e->data.symbol.name);
        return !(d && (d->attributes & ATTR_CONSTANT));
    }
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ir_has_var(e->data.function.args[i])) return true;
    return false;
}

static Expr* ir_mk(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}

/* Is radicand b in the class of b0 (b = c b0, c a positive rational)?  The
 * ratio (owned), or NULL. */
static Expr* ir_ratio(const Expr* b, const Expr* b0) {
    if (expr_eq((Expr*)b, (Expr*)b0)) return expr_new_integer(1);
    Expr* q = af_call1(SYM_Together, ir_mk(SYM_Times, expr_copy((Expr*)b),
                  ir_mk(SYM_Power, expr_copy((Expr*)b0), expr_new_integer(-1))));
    int64_t n, d;
    if (q && is_rational(q, &n, &d) && n > 0 && d > 0) return q;
    if (q) expr_free(q);
    return NULL;
}

static long ir_class_find(const IrClass* C, const Expr* b) {
    for (size_t i = 0; i < C->n; i++)
        if (C->base[i] == b || expr_eq((Expr*)C->base[i], (Expr*)b)) return (long)i;
    return -1;
}

static long ir_class_index(IrClass* C, const Expr* b) {
    long i = ir_class_find(C, b);
    if (i >= 0) return i;
    if (C->n == IR_MAX_CLASS) { C->bad = 1; return -1; }
    Expr* r = ir_ratio(b, C->b0);
    if (!r) return -1;
    C->base[C->n] = b;
    C->ratio[C->n] = r;
    return (long)C->n++;
}

/* The radicands of the radicals that sit inside another radical's radicand:
 * the first is the class representative, every other must be in its class.
 * `gate`: only whether there is one (no class arithmetic). */
static void ir_inner(const Expr* e, bool inside, IrClass* C, bool gate) {
    if (C->bad || (gate && C->b0) || !e || e->type != EXPR_FUNCTION) return;
    const Expr* b; int64_t q;
    if (rr_parse_radical(e, &b, &q) && ir_has_var(b)) {
        if (inside) {
            if (!C->b0) C->b0 = b;
            if (gate) return;
            if (ir_class_index(C, b) < 0) { C->bad = 1; return; }
        }
        ir_inner(b, true, C, gate);
        return;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        ir_inner(e->data.function.args[i], inside, C, gate);
}

/* Q: the lcm of the indices of every radical of the class in e. */
static void ir_index(const Expr* e, IrClass* C, const Expr* vsym, int64_t* Q) {
    if (C->bad || !e || e->type != EXPR_FUNCTION) return;
    const Expr* b; int64_t q;
    if (rr_parse_radical(e, &b, &q) && ir_has_var(b)) {
        if (af_holds(b, vsym) && ir_class_index(C, b) >= 0) *Q = rr_lcm(*Q, q);
        ir_index(b, C, vsym, Q);
        return;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++) ir_index(e->data.function.args[i], C, vsym, Q);
}

typedef struct {
    const IrClass* C;
    int64_t Q;
    const Expr* X;      /* the variable as a function of s */
    const Expr* root;   /* b0^(1/Q) as a function of s    */
} IrSub;

static Expr* ir_subst(const Expr* e, const IrSub* S) {
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == S->C->v ? expr_copy((Expr*)S->X) : expr_copy((Expr*)e);
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const Expr* b; int64_t q, p, qq;
    if (rr_parse_radical(e, &b, &q) && is_rational(e->data.function.args[1], &p, &qq)) {
        long ci = ir_class_find(S->C, b);
        if (qq < 0) { p = -p; qq = -qq; }
        if (ci >= 0 && qq > 0 && S->Q % qq == 0) {
            /* (c b0)^(p/qq) = c^(p/qq) (b0^(1/Q))^(p Q/qq), c > 0 rational */
            return ir_mk(SYM_Times,
                         ir_mk(SYM_Power, expr_copy(S->C->ratio[ci]), expr_copy(e->data.function.args[1])),
                         ir_mk(SYM_Power, expr_copy((Expr*)S->root), expr_new_integer(p * (S->Q / qq))));
        }
    }
    size_t na = e->data.function.arg_count;
    Expr** a = malloc((na ? na : 1) * sizeof(Expr*));
    for (size_t i = 0; i < na; i++) a[i] = ir_subst(e->data.function.args[i], S);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, na);
    free(a);
    return out;
}

/* 0 when the substituted form vanishes over the radical function field over
 * the tower of its constants (over Q(I) without any), else NULL. */
static Expr* ir_decide(const Expr* sub) {
    if (!sub) return NULL;
    if (sub->type == EXPR_INTEGER) return sub->data.integer == 0 ? expr_new_integer(0) : NULL;
    if (sub->type != EXPR_FUNCTION || rr_leaves(sub) > AF_MAX_LEAVES) return NULL;
    Expr* z = simp_constant_field(sub, NULL, NULL, 1);
    if (z) return z;
    if (af_has_symbolic_radical(sub)) {
        Expr* r = af_rnf(sub, NULL);
        if (r && r->type == EXPR_INTEGER && r->data.integer == 0) return r;
        if (r) expr_free(r);
    }
    return NULL;
}

Expr* simp_inner_radical_zero(const Expr* input) {
    if (!input || input->type != EXPR_FUNCTION) return NULL;
    if (!af_has_symbolic_radical(input) || rr_leaves(input) > AF_MAX_LEAVES) return NULL;
    /* the cheap gate first: a radical inside a radicand, as written */
    IrClass probe; memset(&probe, 0, sizeof probe);
    ir_inner(input, false, &probe, true);
    if (!probe.b0) return NULL;

    AfAtoms A = { NULL, NULL, 0, 0, false, false };
    Expr* ab = af_abstract(input, &A);
    Expr* out = NULL;
    IrClass C; memset(&C, 0, sizeof C);
    Expr *vars = NULL, *cl = NULL, *X = NULL, *root = NULL, *sub = NULL;
    if (A.nonelem || A.depexp || !ab || ab->type != EXPR_FUNCTION) goto done;
    ir_inner(ab, false, &C, false);
    if (C.bad || !C.b0) goto done;
    /* one variable, the radicand a polynomial of degree 1 or 2 in it with
     * numeric coefficients */
    vars = af_call1(SYM_Variables, expr_copy((Expr*)C.b0));
    if (!vars || !head_is(vars, SYM_List) || vars->data.function.arg_count != 1 ||
        vars->data.function.args[0]->type != EXPR_SYMBOL) goto done;
    const Expr* vsym = vars->data.function.args[0];
    C.v = vsym->data.symbol.name;
    cl = eval_and_free(ir_mk(SYM_CoefficientList, expr_copy((Expr*)C.b0), expr_copy((Expr*)vsym)));
    if (!cl || !head_is(cl, SYM_List) || cl->data.function.arg_count < 2 ||
        cl->data.function.arg_count > 3) goto done;
    size_t deg = cl->data.function.arg_count - 1;
    for (size_t i = 0; i <= deg; i++)
        if (ir_has_var(cl->data.function.args[i])) goto done;
    int64_t Q = 1;
    ir_index(ab, &C, vsym, &Q);
    /* every radical of the class has an index dividing Q; Q bounds the degree
     * the substitution multiplies every polynomial in v by */
    if (C.bad || Q < 2 || Q > 12 || (deg == 2 && Q != 2)) goto done;
    {
        Expr* s = expr_new_symbol("Simplify`Private`irs");
        const Expr* c0 = cl->data.function.args[0];
        const Expr* c1 = cl->data.function.args[1];
        if (deg == 1) {
            /* v = (s^Q - beta)/alpha, b0^(1/Q) = s */
            X = ir_mk(SYM_Times,
                      ir_mk(SYM_Plus, ir_mk(SYM_Power, expr_copy(s), expr_new_integer(Q)),
                            ir_mk(SYM_Times, expr_new_integer(-1), expr_copy((Expr*)c0))),
                      ir_mk(SYM_Power, expr_copy((Expr*)c1), expr_new_integer(-1)));
            X = eval_and_free(X);
            root = expr_copy(s);
        } else {
            /* Euler: v = (s^2 - gamma)/(beta + 2 Sqrt[a] s), Sqrt[b0] = s - Sqrt[a] v */
            const Expr* c2 = cl->data.function.args[2];
            Expr* sa = eval_and_free(ir_mk(SYM_Power, expr_copy((Expr*)c2), make_rational(1, 2)));
            X = ir_mk(SYM_Times,
                      ir_mk(SYM_Plus, ir_mk(SYM_Power, expr_copy(s), expr_new_integer(2)),
                            ir_mk(SYM_Times, expr_new_integer(-1), expr_copy((Expr*)c0))),
                      ir_mk(SYM_Power,
                            ir_mk(SYM_Plus, expr_copy((Expr*)c1),
                                  expr_new_function(expr_new_symbol(SYM_Times),
                                      (Expr*[]){ expr_new_integer(2), expr_copy(sa), expr_copy(s) }, 3)),
                            expr_new_integer(-1)));
            X = eval_and_free(X);
            root = eval_and_free(ir_mk(SYM_Plus, expr_copy(s),
                         expr_new_function(expr_new_symbol(SYM_Times),
                             (Expr*[]){ expr_new_integer(-1), sa, expr_copy(X) }, 3)));
        }
        expr_free(s);
        IrSub S = { &C, Q, X, root };
        sub = eval_and_free(ir_subst(ab, &S));
        out = ir_decide(sub);
    }
done:
    for (size_t i = 0; i < C.n; i++) expr_free(C.ratio[i]);
    if (vars) expr_free(vars);
    if (cl) expr_free(cl);
    if (X) expr_free(X);
    if (root) expr_free(root);
    if (sub) expr_free(sub);
    if (ab) expr_free(ab);
    af_atoms_free(&A);
    return out;
}
