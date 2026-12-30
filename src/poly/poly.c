/* ====================================================================
 * poly.c -- Polynomial algebra primitives.
 *
 * This module implements Mathilda's symbolic polynomial layer:
 *
 *   PolynomialQ        -- structural polynomial test
 *   Variables          -- collect free variables of an expression
 *   Coefficient        -- pattern-matching coefficient extraction
 *   CoefficientList    -- multi-variable coefficient table
 *   PolynomialGCD/LCM  -- multivariate gcd/lcm via subresultant PRS
 *   PolynomialQuotient -- (Euclidean) division quotient
 *   PolynomialRemainder-- (Euclidean) division remainder
 *   PolynomialMod      -- reduction mod a polynomial / integer / list
 *   PolynomialExtendedGCD -- extended Euclidean algorithm
 *   Collect            -- group terms by powers of a variable
 *   Decompose          -- functional decomposition of univariate poly
 *   HornerForm         -- nested Horner representation
 *   Resultant          -- Sylvester-matrix resultant
 *   Discriminant       -- (-1)^(n(n-1)/2)/a_n * Res(p, p')
 *
 * The file is organised top-down:
 *   1. Base/exponent decomposition helpers (BPList) used by Coefficient
 *      and Collect to break terms apart.
 *   2. Fast coefficient extraction helpers used internally to avoid
 *      the full evaluator pipeline (the hottest path in this file).
 *   3. The general Coefficient[] builtin (slow path with full pattern
 *      matching) and Variables/PolynomialQ.
 *   4. Polynomial division and content/primitive-part computations.
 *   5. Multivariate GCD/LCM driven by the recursive subresultant PRS.
 *   6. Collect, CoefficientList, Decompose, HornerForm, Resultant,
 *      Discriminant, PolynomialMod, PolynomialExtendedGCD.
 *
 * Memory convention (matches the rest of Mathilda):
 *   Every helper that returns Expr* hands fresh ownership to the
 *   caller. Built-in entry points (`builtin_*`) leave the input `res`
 *   alive -- the evaluator (or `internal_call_impl`) frees it after a
 *   non-NULL return.
 * ==================================================================== */

#include "linkedlist.h"
#include "internal.h"
#include "poly.h"
#include "common.h"
#include "expsplit.h"
#include "expand.h"
#include "eval.h"
#include "core.h"          /* tc_register_unwind_counter */
#include "parse.h"         /* parse_expression: the unit strip */
#include "symtab.h"
#include "attr.h"
#include "arithmetic.h"
#include "sort.h"
#include "replace.h"
#include "print.h"
#include "message.h"       /* mth_message: CoefficientList::poly */
#include "match.h"
#include "rationalize.h"
#include "numeric.h"
#include "sym_names.h"
#include "options.h"
#include "qa.h"
#include "qaupoly.h"
#include "qafactor.h"
#include "flint_bridge.h"
#include "flint_qqbar.h"   /* exact_radical_inverse: minimal polynomial of a constant */
#include "ratfun.h"
#include "zupoly.h"
#include "poly_dense_q.h"  /* dense Q[x] division on fmpq_poly */
#include <gmp.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <limits.h>

bool contains_any_symbol_from(Expr* expr, Expr* var);

/* Forward declaration for size-budget guards in poly_gcd_internal /
 * exact_poly_div etc. Defined further down with the subresultant
 * polynomial-remainder sequence helpers. */
static int64_t subres_leaf_count(Expr* e);

/* ------------------------------------------------------------------ */
/* BasePower decomposition                                            */
/*                                                                    */
/* A `BPList` represents a product as a flat list of (base, exponent) */
/* pairs. e.g. 3 * x^2 * y^a becomes                                   */
/*    {(3,1), (x,2), (y,a)}                                            */
/* This is the canonical form used by Coefficient[] and Collect[] to  */
/* identify which factors are "the variable's powers" versus the      */
/* numeric/symbolic coefficient.                                      */
/* ------------------------------------------------------------------ */

typedef struct {
    Expr* base;
    Expr* exp;
} BasePower;

typedef struct {
    BasePower* data;
    size_t count;
    size_t capacity;
} BPList;

static void bp_init(BPList* l) {
    l->capacity = 8;
    l->count = 0;
    l->data = malloc(sizeof(BasePower) * l->capacity);
}

static void bp_add(BPList* l, Expr* base, Expr* exp) {
    for (size_t i = 0; i < l->count; i++) {
        if (expr_eq(l->data[i].base, base)) {
            Expr* new_exp = internal_plus((Expr*[]){expr_copy(l->data[i].exp), expr_copy(exp)}, 2);
            expr_free(l->data[i].exp);
            l->data[i].exp = new_exp;
            return;
        }
    }
    if (l->count == l->capacity) {
        l->capacity *= 2;
        l->data = realloc(l->data, sizeof(BasePower) * l->capacity);
    }
    l->data[l->count].base = expr_copy(base);
    l->data[l->count].exp = expr_copy(exp);
    l->count++;
}

static void bp_free(BPList* l) {
    for (size_t i = 0; i < l->count; i++) {
        expr_free(l->data[i].base);
        expr_free(l->data[i].exp);
    }
    free(l->data);
}

static void decompose_to_bp(Expr* e, BPList* l) {
    if (!e) return;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* head = e->data.function.head->data.symbol.name;
        if (head == SYM_Times) {
            for (size_t i = 0; i < e->data.function.arg_count; i++) decompose_to_bp(e->data.function.args[i], l);
            return;
        }
        /* b^(n + t) splits into b^n b^t only for b != 0: 0^(1 - a) is
         * not 0 0^(-a) (arithmetic.h), so it is one opaque factor;
         * Collect[0^(1 - a) + c, c] dropped it and gave c. */
        if (head == SYM_Power && e->data.function.arg_count == 2 &&
            !expr_is_zero_base_power(e)) {
            Expr* base = e->data.function.args[0];
            Expr* exp = e->data.function.args[1];
            if (exp->type == EXPR_INTEGER || is_rational(exp, NULL, NULL)) {
                bp_add(l, base, exp);
                return;
            }
            if (exp->type == EXPR_FUNCTION && exp->data.function.head->type == EXPR_SYMBOL &&
                exp->data.function.head->data.symbol.name == SYM_Plus) {
                for (size_t i = 0; i < exp->data.function.arg_count; i++) {
                    Expr* sub_exp = exp->data.function.args[i];
                    Expr* sub_p = internal_power((Expr*[]){expr_copy(base), expr_copy(sub_exp)}, 2);
                    decompose_to_bp(sub_p, l);
                    expr_free(sub_p);
                }
                return;
            }
        }
    }
    Expr* one = expr_new_integer(1);
    bp_add(l, e, one);
    expr_free(one);
}

static Expr* rebuild_from_bp(BPList* l) {
    if (l->count == 0) return expr_new_integer(1);
    Expr** args = malloc(sizeof(Expr*) * l->count);
    size_t count = 0;
    for (size_t i = 0; i < l->count; i++) {
        if (l->data[i].exp->type == EXPR_INTEGER) {
            int64_t exp = l->data[i].exp->data.integer;
            if (exp == 0) continue;
            if (exp == 1) args[count++] = expr_copy(l->data[i].base);
            else args[count++] = internal_power((Expr*[]){expr_copy(l->data[i].base), expr_copy(l->data[i].exp)}, 2);
        } else {
            args[count++] = internal_power((Expr*[]){expr_copy(l->data[i].base), expr_copy(l->data[i].exp)}, 2);
        }
    }
    if (count == 0) { free(args); return expr_new_integer(1); }
    if (count == 1) { Expr* res = args[0]; free(args); return res; }
    Expr* res = internal_times(args, count);
    free(args);
    return res;
}

/* ------------------------------------------------------------------ */
/* Fast coefficient extraction                                        */
/*                                                                    */
/* The general Coefficient[expr, var, n] builtin (`builtin_coefficient`*/
/* below) decomposes every term into a base/power list and uses       */
/* `get_k` to support compound monomial targets such as `x*y` or      */
/* `Sin[x]^2`. That generality is overkill for the polynomial code,   */
/* which always asks for the coefficient of an atomic variable raised */
/* to a non-negative integer power -- and which usually already has   */
/* the input fully expanded.                                          */
/*                                                                    */
/* `get_coeff_expanded` walks an already-expanded polynomial once,    */
/* computing the coefficient of var^n directly. This avoids three     */
/* layers of overhead per call:                                       */
/*   1. The evaluator pipeline (head/attr/listable/...) invoked by    */
/*      `evaluate(Coefficient[...])`.                                 */
/*   2. A redundant `expr_expand` call inside `builtin_coefficient`.  */
/*   3. The base/power bookkeeping in `decompose_to_bp` / `get_k`.    */
/*                                                                    */
/* Because polynomial division / GCD / coefficient list / resultant   */
/* repeatedly query coefficients of the same expanded polynomial,     */
/* this is one of the largest hot spots in the file.                  */
/* ------------------------------------------------------------------ */

/* True when `var` is a building block the fast path knows how to     */
/* recognise as a factor: any leaf, or a function call whose head is  */
/* not Plus/Times/Power. Compound monomials like `x*y` or `x^2` need  */
/* the slow path's pattern-matching logic.                             */
static bool var_is_atomic(Expr* var) {
    if (!var) return false;
    if (var->type == EXPR_SYMBOL || var->type == EXPR_INTEGER ||
        var->type == EXPR_REAL   || var->type == EXPR_BIGINT ||
        var->type == EXPR_STRING) return true;
    if (var->type == EXPR_FUNCTION && var->data.function.head->type == EXPR_SYMBOL) {
        const char* h = var->data.function.head->data.symbol.name;
        return h != SYM_Plus && h != SYM_Times && h != SYM_Power;
    }
    return false;
}

/* For a single multiplicand `f` and an atomic `var`, return the      */
/* exponent of var contributed by `f`:                                 */
/*    f == var               -> 1                                      */
/*    f == Power[var, k]     -> k       (k a non-negative integer)     */
/*    otherwise              -> 0       (f is treated as constant      */
/*                                       w.r.t. var)                   */
/* Returns -1 to signal "factor involves var with a non-integer or     */
/* negative exponent" -- the term is not polynomial in var, and the    */
/* caller should drop it from the coefficient sum.                     */
static int factor_var_exp(Expr* f, Expr* var) {
    if (expr_eq(f, var)) return 1;
    if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
        f->data.function.head->data.symbol.name == SYM_Power &&
        f->data.function.arg_count == 2 &&
        expr_eq(f->data.function.args[0], var)) {
        Expr* exp = f->data.function.args[1];
        if (exp->type == EXPR_INTEGER) {
            int64_t e = exp->data.integer;
            if (e < 0 || e > INT_MAX) return -1;
            return (int)e;
        }
        return -1;
    }
    return 0;
}

/* Walk `term` to compute its var-degree and accumulate every factor   */
/* that does not involve var into `*kept` (a growable array of fresh   */
/* copies). Recurses into nested Times nodes -- expanded expressions   */
/* sometimes carry Times[const, Times[...]] structure when expansion   */
/* finishes before the FLAT attribute has been re-applied. Returns     */
/* the accumulated var-degree, or -1 if `term` contains a non-integer  */
/* or negative power of var (i.e. is not polynomial in var).           */
static int collect_term_factors(Expr* term, Expr* var,
                                Expr*** kept, size_t* kept_count, size_t* kept_cap) {
    if (term->type == EXPR_FUNCTION && term->data.function.head->type == EXPR_SYMBOL &&
        term->data.function.head->data.symbol.name == SYM_Times) {
        int total_deg = 0;
        for (size_t j = 0; j < term->data.function.arg_count; j++) {
            int sub = collect_term_factors(term->data.function.args[j], var,
                                           kept, kept_count, kept_cap);
            if (sub < 0) return -1;
            total_deg += sub;
        }
        return total_deg;
    }
    int e = factor_var_exp(term, var);
    if (e < 0) return -1;
    if (e == 0) {
        if (*kept_count == *kept_cap) {
            *kept_cap = *kept_cap ? *kept_cap * 2 : 4;
            *kept = realloc(*kept, sizeof(Expr*) * (*kept_cap));
        }
        (*kept)[(*kept_count)++] = expr_copy(term);
    }
    return e;
}

/* Compute the contribution of a single expanded-polynomial term to    */
/* the coefficient of var^n. Returns NULL if the term contributes      */
/* nothing (its var-degree is not n, or it contains a non-polynomial   */
/* power of var). Otherwise returns a fresh Expr* the caller owns.     */
static Expr* term_coeff_or_null(Expr* term, Expr* var, int n) {
    Expr** kept = NULL;
    size_t kept_count = 0, kept_cap = 0;
    int deg = collect_term_factors(term, var, &kept, &kept_count, &kept_cap);
    if (deg < 0 || deg != n) {
        for (size_t k = 0; k < kept_count; k++) expr_free(kept[k]);
        free(kept);
        return NULL;
    }
    Expr* coeff;
    if (kept_count == 0)      coeff = expr_new_integer(1);
    else if (kept_count == 1) coeff = kept[0];
    else                       coeff = internal_times(kept, kept_count);
    free(kept);
    return coeff;
}

/* Return the coefficient of var^n in `expanded`, where `expanded` is  */
/* the result of a prior `expr_expand` call. `var` must be atomic      */
/* (caller's responsibility -- typically a symbol).                    */
Expr* get_coeff_expanded(Expr* expanded, Expr* var, int n) {
    if (!expanded) return expr_new_integer(0);

    bool is_plus = (expanded->type == EXPR_FUNCTION &&
                    expanded->data.function.head->type == EXPR_SYMBOL &&
                    expanded->data.function.head->data.symbol.name == SYM_Plus);
    Expr** terms = is_plus ? expanded->data.function.args : &expanded;
    size_t term_count = is_plus ? expanded->data.function.arg_count : 1;

    Expr** matches = malloc(sizeof(Expr*) * term_count);
    size_t match_count = 0;
    for (size_t i = 0; i < term_count; i++) {
        Expr* c = term_coeff_or_null(terms[i], var, n);
        if (c) matches[match_count++] = c;
    }

    Expr* result;
    if (match_count == 0)      result = expr_new_integer(0);
    else if (match_count == 1) result = matches[0];
    else                        result = internal_plus(matches, match_count);
    free(matches);
    return result;
}

/* Bulk-extract every coefficient of `expanded` in var, for indices    */
/* 0..max_deg. Single pass over the terms (O(terms) tree walks) versus */
/* the (max_deg+1) walks performed by repeatedly calling               */
/* `get_coeff_expanded`. Each output slot is a freshly-allocated Expr* */
/* the caller must free; missing degrees are filled with Integer 0.    */
/* Returns false if `var` is not atomic.                                */
bool get_all_coeffs_expanded(Expr* expanded, Expr* var, int max_deg,
                                    Expr*** out_coeffs) {
    /* max_deg + 1 slots: INT_MAX (get_degree_poly's saturation value) would
     * overflow the count (issue #172). */
    if (!var_is_atomic(var) || max_deg < 0 || max_deg == INT_MAX) return false;

    bool is_plus = (expanded && expanded->type == EXPR_FUNCTION &&
                    expanded->data.function.head->type == EXPR_SYMBOL &&
                    expanded->data.function.head->data.symbol.name == SYM_Plus);
    Expr** terms = is_plus ? expanded->data.function.args : &expanded;
    size_t term_count = expanded ? (is_plus ? expanded->data.function.arg_count : 1) : 0;

    /* Per-degree growable bucket of contributions. */
    Expr*** buckets = calloc((size_t)(max_deg + 1), sizeof(Expr**));
    size_t* bucket_count = calloc((size_t)(max_deg + 1), sizeof(size_t));
    size_t* bucket_cap   = calloc((size_t)(max_deg + 1), sizeof(size_t));

    for (size_t i = 0; i < term_count; i++) {
        Expr** kept = NULL;
        size_t kept_count = 0, kept_cap = 0;
        int deg = collect_term_factors(terms[i], var, &kept, &kept_count, &kept_cap);
        if (deg < 0 || deg > max_deg) {
            for (size_t k = 0; k < kept_count; k++) expr_free(kept[k]);
            free(kept);
            continue;
        }
        Expr* coeff;
        if (kept_count == 0)      coeff = expr_new_integer(1);
        else if (kept_count == 1) coeff = kept[0];
        else                       coeff = internal_times(kept, kept_count);
        free(kept);

        if (bucket_count[deg] == bucket_cap[deg]) {
            bucket_cap[deg] = bucket_cap[deg] ? bucket_cap[deg] * 2 : 4;
            buckets[deg] = realloc(buckets[deg], sizeof(Expr*) * bucket_cap[deg]);
        }
        buckets[deg][bucket_count[deg]++] = coeff;
    }

    Expr** out = malloc(sizeof(Expr*) * (size_t)(max_deg + 1));
    for (int d = 0; d <= max_deg; d++) {
        size_t bc = bucket_count[d];
        if (bc == 0)      out[d] = expr_new_integer(0);
        else if (bc == 1) out[d] = buckets[d][0];
        else              out[d] = internal_plus(buckets[d], bc);
        free(buckets[d]);
    }
    free(buckets);
    free(bucket_count);
    free(bucket_cap);

    *out_coeffs = out;
    return true;
}

/* ------------------------------------------------------------------ */
/* Slow-path Coefficient[] (full pattern-matching support)            */
/* ------------------------------------------------------------------ */

/* For a target monomial decomposed into its base/power list, count    */
/* how many copies (k) the term contains. Returns 0 when the term has  */
/* no coefficient contribution (target factors missing or matched a    */
/* fractional/negative number of times).                               */
static int64_t get_k(BPList* term_bp, BPList* target_bp) {
    if (target_bp->count == 0) return 0;
    int64_t k_val = -1;
    for (size_t i = 0; i < target_bp->count; i++) {
        Expr* t_base = target_bp->data[i].base;
        Expr* t_exp = target_bp->data[i].exp;
        bool found = false;
        for (size_t j = 0; j < term_bp->count; j++) {
            if (expr_eq(t_base, term_bp->data[j].base)) {
                found = true;
                Expr* trm_exp = term_bp->data[j].exp;
                if (t_exp->type == EXPR_INTEGER && trm_exp->type == EXPR_INTEGER) {
                    if (trm_exp->data.integer % t_exp->data.integer != 0) return 0;
                    int64_t ratio = trm_exp->data.integer / t_exp->data.integer;
                    if (ratio <= 0) return 0;
                    if (k_val == -1) k_val = ratio;
                    else if (k_val != ratio) return 0;
                } else if (expr_eq(t_exp, trm_exp)) {
                    if (k_val == -1) k_val = 1;
                    else if (k_val != 1) return 0;
                } else {
                    /* Symbolic-exponent ratio test (general algorithm):
                     * compute Cancel[trm_exp / t_exp] and accept the term
                     * iff the ratio is a positive integer >= 2. Handles
                     * Collect[a x^(2c) + b x^(2c), x^c] (ratio 2) and
                     * Collect[a x^(c+1) + b x^(2c+2), x^(c+1)] (ratio 2)
                     * uniformly without touching the integer fast path. */
                    Expr* div_args[2];
                    div_args[0] = expr_copy(trm_exp);
                    Expr* inv_args[2] = { expr_copy(t_exp), expr_new_integer(-1) };
                    div_args[1] = expr_new_function(expr_new_symbol(SYM_Power), inv_args, 2);
                    Expr* div = expr_new_function(expr_new_symbol(SYM_Times), div_args, 2);
                    Expr* canc_args[1] = { div };
                    Expr* ratio = internal_cancel(canc_args, 1);
                    bool ok = (ratio && ratio->type == EXPR_INTEGER &&
                               ratio->data.integer >= 2);
                    int64_t r_val = ok ? ratio->data.integer : 0;
                    if (ratio) expr_free(ratio);
                    if (!ok) return 0;
                    if (k_val == -1) k_val = r_val;
                    else if (k_val != r_val) return 0;
                }
                break;
            }
        }
        if (!found) return 0;
    }
    return k_val == -1 ? 0 : k_val;
}

/* get_k for Coefficient: the multiplier k (negative allowed: a/x has k = -1
 * for form x), with *ok = false for a term that contains a target factor at
 * a power that is not a whole multiple of it (x^3 for form x^2), which is
 * then no term of any order. 0 with *ok when the target is absent. get_k
 * itself conflates both with 0, which Collect's grouping relies on. */
static int64_t get_k_strict(BPList* term_bp, BPList* target_bp, bool* ok) {
    *ok = true;
    if (target_bp->count == 0) return 0;
    int64_t k_val = INT64_MIN;
    size_t absent = 0;
    for (size_t i = 0; i < target_bp->count; i++) {
        Expr* t_base = target_bp->data[i].base;
        Expr* t_exp = target_bp->data[i].exp;
        bool found = false;
        for (size_t j = 0; j < term_bp->count; j++) {
            if (!expr_eq(t_base, term_bp->data[j].base)) continue;
            found = true;
            Expr* trm_exp = term_bp->data[j].exp;
            int64_t r;
            if (t_exp->type == EXPR_INTEGER && trm_exp->type == EXPR_INTEGER &&
                t_exp->data.integer != 0) {
                if (trm_exp->data.integer % t_exp->data.integer != 0) { *ok = false; return 0; }
                r = trm_exp->data.integer / t_exp->data.integer;
            } else if (expr_eq(t_exp, trm_exp)) {
                r = 1;
            } else {
                BPList one_t, one_target;
                bp_init(&one_t); bp_init(&one_target);
                bp_add(&one_t, term_bp->data[j].base, trm_exp);
                bp_add(&one_target, t_base, t_exp);
                r = get_k(&one_t, &one_target);
                bp_free(&one_t); bp_free(&one_target);
                if (r == 0) { *ok = false; return 0; }
            }
            if (k_val == INT64_MIN) k_val = r;
            else if (k_val != r) { *ok = false; return 0; }
            break;
        }
        if (!found) absent++;
    }
    if (absent == target_bp->count) return 0;
    if (absent > 0) { *ok = false; return 0; }   /* x y form, term with x only */
    return k_val;
}

/* Does e contain sub (structurally)? */
static bool coef_contains(const Expr* e, const Expr* sub) {
    if (expr_eq(e, sub)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (coef_contains(e->data.function.head, sub)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (coef_contains(e->data.function.args[i], sub)) return true;
    return false;
}

/* Does a factor of the term (other than the target factors themselves) put
 * a target base in a denominator -- x/(1 + x) for form x? Such a term is not
 * a polynomial term in the form, and has no coefficient of any order. */
static bool coef_term_has_var_denominator(BPList* term_bp, BPList* target_bp) {
    for (size_t j = 0; j < term_bp->count; j++) {
        Expr* e = term_bp->data[j].exp;
        bool neg = (e->type == EXPR_INTEGER && e->data.integer < 0) ||
                   (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
                    e->data.function.head->data.symbol.name == SYM_Rational &&
                    e->data.function.args[0]->type == EXPR_INTEGER &&
                    e->data.function.args[0]->data.integer < 0);
        if (!neg) continue;
        bool is_target = false;
        for (size_t t = 0; t < target_bp->count; t++)
            if (expr_eq(term_bp->data[j].base, target_bp->data[t].base)) { is_target = true; break; }
        if (is_target) continue;
        for (size_t t = 0; t < target_bp->count; t++)
            if (coef_contains(term_bp->data[j].base, target_bp->data[t].base)) return true;
    }
    return false;
}

/* Coefficient[expr, form, n=1]                                        */
/*                                                                     */
/* Mathematica-compatible coefficient extraction supporting compound   */
/* monomial forms (e.g. `Coefficient[expr, x*y]` or                    */
/* `Coefficient[expr, Sin[x]^2]`). Algorithm: expand once, decompose   */
/* the target into a base/power list, then for each summand check that */
/* every target factor appears with the same multiplier `k`. The       */
/* matching multiplier `k` is computed by `get_k`.                     */
/*                                                                     */
/* For the much more common atomic-variable case, internal callers     */
/* should use `get_coeff_expanded` directly to skip the BP machinery.  */
/* An explicit number (NumberQ): Integer, Real, BigInt, MPFR, or Rational /
 * Complex of numbers.  Symbolic constants (Pi, E, Sqrt[2]) are not numbers in
 * this sense -- they are valid Coefficient forms. */
static bool coef_is_explicit_number(const Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL || e->type == EXPR_BIGINT) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if ((head_is(e, SYM_Rational) || head_is(e, SYM_Complex)) && e->data.function.arg_count == 2)
        return coef_is_explicit_number(e->data.function.args[0]) &&
               coef_is_explicit_number(e->data.function.args[1]);
    return false;
}

Expr* builtin_coefficient(Expr* res) {
    if (res->type != EXPR_FUNCTION || (res->data.function.arg_count < 2 || res->data.function.arg_count > 3)) return NULL;
    Expr* original_expr = res->data.function.args[0];
    Expr* form = res->data.function.args[1];
    /* A number is not a variable: Coefficient[2.05 + 0.29 x^2, 1] is
     * Coefficient::ivar and stays unevaluated, as in the reference (the
     * constant term is Coefficient[expr, x, 0]).  It answered 0 -- and 1 for
     * (1 + x)^2, where the literal 1 term matched -- and Coefficient[2 x + 3, 2]
     * answered x. */
    if (coef_is_explicit_number(form)) {
        char* t = expr_to_string(form);
        mth_message("Coefficient", "ivar", "%s is not a valid variable.", t ? t : "?");
        free(t);
        return NULL;
    }
    /* A non-integer exponent (a symbol, Real, or Rational) has no determined
     * coefficient: stay unevaluated rather than silently reading it as n = 1.
     * Coefficient[t + 2 t^2, t, i] with symbolic i must NOT return 1 -- that
     * poisoned Sum[Coefficient[...] t^i, {i, ...}] (MATHILDA_DIVERGENCES A15b). */
    /* An exponent past int64 (10^20): the coefficient of form^n, which the
     * one-argument walk reads with a BigInt exponent (audit Coefficient#2). */
    if (res->data.function.arg_count == 3 && res->data.function.args[2]->type == EXPR_BIGINT) {
        Expr* pw = expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ expr_copy(form), expr_copy(res->data.function.args[2]) }, 2);
        Expr* ca[2] = { expr_copy(original_expr), pw };
        return expr_new_function(expr_new_symbol(SYM_Coefficient), ca, 2);
    }
    if (res->data.function.arg_count == 3 && res->data.function.args[2]->type != EXPR_INTEGER)
        return NULL;
    int64_t n = (res->data.function.arg_count == 3) ? res->data.function.args[2]->data.integer : 1;

    /* A power series is the sum of its terms: Coefficient[Series[E^x, {x, 0, 5}],
     * x, 3] is 1/6, the coefficient of its Normal form (audit Coefficient#1). */
    if (head_is(original_expr, SYM_SeriesData)) {
        Expr* na[1] = { expr_copy(original_expr) };
        Expr* normal = eval_and_free(expr_new_function(expr_new_symbol(SYM_Normal), na, 1));
        if (!normal || head_is(normal, SYM_SeriesData)) { if (normal) expr_free(normal); return NULL; }
        size_t argc = res->data.function.arg_count;
        Expr** ca = malloc(sizeof(Expr*) * argc);
        ca[0] = normal;
        for (size_t i = 1; i < argc; i++) ca[i] = expr_copy(res->data.function.args[i]);
        Expr* call = expr_new_function(expr_new_symbol(SYM_Coefficient), ca, argc);
        free(ca);
        return call;
    }

    BPList target_bp;
    bp_init(&target_bp);
    decompose_to_bp(form, &target_bp);

    /* As the reference does: a factor free of the form comes out first --
     * Coefficient[(a l^2 + b l^2 + c)/d, l, 2] is (a + b)/d -- and the rest
     * is expanded only in the form (Expand[e, x]), so a coefficient keeps its
     * shape: Coefficient[(a + b) x/c + d x, x] is (a + b)/c + d. */
    Expr* outer = NULL;          /* product of the factors free of the form */
    Expr* inner = original_expr; /* borrowed or owned (inner_owned) */
    bool inner_owned = false;
    if (original_expr->type == EXPR_FUNCTION && original_expr->data.function.head->type == EXPR_SYMBOL &&
        original_expr->data.function.head->data.symbol.name == SYM_Times) {
        size_t na = original_expr->data.function.arg_count, nf = 0, nd = 0;
        Expr** fr = malloc(sizeof(Expr*) * na);
        Expr** dp = malloc(sizeof(Expr*) * na);
        for (size_t i = 0; i < na; i++) {
            Expr* f = original_expr->data.function.args[i];
            bool dep = false;
            for (size_t t = 0; t < target_bp.count && !dep; t++)
                dep = coef_contains(f, target_bp.data[t].base);
            if (dep) dp[nd++] = expr_copy(f); else fr[nf++] = expr_copy(f);
        }
        if (nf > 0 && nd > 0) {
            outer = nf == 1 ? fr[0] : internal_times(fr, nf);
            inner = nd == 1 ? dp[0] : expr_new_function(expr_new_symbol(SYM_Times), dp, nd);
            if (nd == 1) dp[0] = NULL;
            inner_owned = true;
        } else {
            for (size_t i = 0; i < nf; i++) expr_free(fr[i]);
            for (size_t i = 0; i < nd; i++) expr_free(dp[i]);
        }
        free(fr); free(dp);
    }
    /* Expand in the form's bases only. */
    Expr* expanded = NULL;
    {
        Expr** alts = malloc(sizeof(Expr*) * (target_bp.count ? target_bp.count : 1));
        for (size_t t = 0; t < target_bp.count; t++) alts[t] = expr_copy(target_bp.data[t].base);
        Expr* patt = target_bp.count == 1 ? alts[0]
                   : expr_new_function(expr_new_symbol(SYM_Alternatives), alts, target_bp.count);
        free(alts);
        if (target_bp.count == 0) { expanded = expr_expand(inner); expr_free(patt); }
        else expanded = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                            (Expr*[]){ expr_copy(inner), patt }, 2));
    }
    if (inner_owned) expr_free(inner);
    if (!expanded) { if (outer) expr_free(outer); bp_free(&target_bp); return NULL; }

    size_t term_count = 1;
    Expr** terms = &expanded;
    if (expanded->type == EXPR_FUNCTION && expanded->data.function.head->type == EXPR_SYMBOL && expanded->data.function.head->data.symbol.name == SYM_Plus) {
        term_count = expanded->data.function.arg_count;
        terms = expanded->data.function.args;
    }

    Expr** coeffs = malloc(sizeof(Expr*) * term_count);
    size_t c_count = 0;

    for (size_t i = 0; i < term_count; i++) {
        Expr* term = terms[i];
        /* An explicit-number factor of a term is always part of its
         * coefficient (a number is never the form -- that is ::ivar above).
         * Kept out of the base/power decomposition, so it cannot merge with a
         * radical of the same base: 2 Sqrt[2] decomposed as 2^1 2^(1/2) =
         * 2^(3/2), and Coefficient[a + 2 Sqrt[2], Sqrt[2]] was 0, not 2. */
        Expr* numfac = NULL;            /* owned product of the number factors */
        Expr* rest = NULL;              /* owned term without them, or NULL */
        if (head_is(term, SYM_Times)) {
            size_t na = term->data.function.arg_count, nn = 0, nr = 0;
            Expr** nums = malloc(sizeof(Expr*) * na);
            Expr** oth = malloc(sizeof(Expr*) * na);
            for (size_t q = 0; q < na; q++) {
                Expr* f = term->data.function.args[q];
                if (coef_is_explicit_number(f)) nums[nn++] = expr_copy(f);
                else oth[nr++] = expr_copy(f);
            }
            if (nn > 0 && nr > 0) {
                numfac = nn == 1 ? nums[0] : internal_times(nums, nn);
                rest = nr == 1 ? oth[0] : expr_new_function(expr_new_symbol(SYM_Times), oth, nr);
            } else {
                for (size_t q = 0; q < nn; q++) expr_free(nums[q]);
                for (size_t q = 0; q < nr; q++) expr_free(oth[q]);
            }
            free(nums); free(oth);
        }
        BPList term_bp;
        bp_init(&term_bp);
        decompose_to_bp(rest ? rest : term, &term_bp);

        bool kok = true;
        int64_t k = get_k_strict(&term_bp, &target_bp, &kok);

        if (kok && k == n && !coef_term_has_var_denominator(&term_bp, &target_bp)) {
            if (n == 0) {
                coeffs[c_count++] = expr_copy(term);
            } else {
                size_t rem_count = 0;
                Expr** rem_args = malloc(sizeof(Expr*) * term_bp.count);
                for (size_t j = 0; j < term_bp.count; j++) {
                    Expr* base = term_bp.data[j].base;
                    Expr* exp = term_bp.data[j].exp;
                    bool matched = false;
                    for (size_t tj = 0; tj < target_bp.count; tj++) {
                        if (expr_eq(base, target_bp.data[tj].base)) {
                            matched = true; break;
                        }
                    }
                    if (!matched) {
                        if (exp->type == EXPR_INTEGER && exp->data.integer == 1) {
                            rem_args[rem_count++] = expr_copy(base);
                        } else {
                            rem_args[rem_count++] = internal_power((Expr*[]){expr_copy(base), expr_copy(exp)}, 2);
                        }
                    }
                }
                Expr* cf;
                if (rem_count == 0) cf = expr_new_integer(1);
                else if (rem_count == 1) cf = rem_args[0];
                else cf = internal_times(rem_args, rem_count);
                free(rem_args);
                if (numfac) { cf = internal_times((Expr*[]){ numfac, cf }, 2); numfac = NULL; }
                coeffs[c_count++] = cf;
            }
        }
        bp_free(&term_bp);
        if (numfac) expr_free(numfac);
        if (rest) expr_free(rest);
    }

    bp_free(&target_bp);
    expr_free(expanded);

    Expr* final_res;
    if (c_count == 0) final_res = expr_new_integer(0);
    else if (c_count == 1) final_res = coeffs[0];
    else final_res = internal_plus(coeffs, c_count);

    free(coeffs);
    if (outer) final_res = internal_times((Expr*[]){ outer, final_res }, 2);
    return final_res;
}

/* ------------------------------------------------------------------ */
/* Constants & Predicates                                             */
/*                                                                    */
/* These helpers classify an expression as "constant w.r.t. some set  */
/* of variables", which drives both Variables[] (collect free atoms)  */
/* and PolynomialQ[] (structural polynomial test).                    */
/* ------------------------------------------------------------------ */

static bool contains_symbol(Expr* expr, const char* sym) {
    if (!expr) return false;
    if (expr->type == EXPR_SYMBOL) return strcmp(expr->data.symbol.name, sym) == 0;
    if (expr->type == EXPR_FUNCTION) {
        if (contains_symbol(expr->data.function.head, sym)) return true;
        for (size_t i = 0; i < expr->data.function.arg_count; i++)
            if (contains_symbol(expr->data.function.args[i], sym)) return true;
    }
    return false;
}

bool contains_any_symbol_from(Expr* expr, Expr* var) {
    if (!expr || !var) return false;
    if (var->type == EXPR_SYMBOL) return contains_symbol(expr, var->data.symbol.name);
    if (var->type == EXPR_FUNCTION) {
        if (contains_any_symbol_from(expr, var->data.function.head)) return true;
        for (size_t i = 0; i < var->data.function.arg_count; i++)
            if (contains_any_symbol_from(expr, var->data.function.args[i])) return true;
    }
    return false;
}

static bool is_constant_symbol(Expr* e) {
    if (e->type != EXPR_SYMBOL) return false;
    const char* s = e->data.symbol.name;
    return (s == SYM_Pi || s == SYM_E || s == SYM_I || 
            s == SYM_Infinity || s == SYM_ComplexInfinity);
}

/* A numeric literal.  Bigints (and MPFR reals, and Rational/Complex built from
 * them) count: is_rational/is_complex only accept int64 parts, and a bigint
 * coefficient that fell through to collect_variables used to be enrolled as a
 * polynomial VARIABLE -- FactorSquareFree[3^45 (1 + t)^2] then saw a
 * "multivariate" polynomial, whose cheap squarefree probe substituted integers
 * for the coefficients and declared it squarefree (Mathar M5695: a resultant
 * K (16 + 625 t^2)^2 with K > 2^63 lost its square, and Integrate returned 0). */
static bool is_number(Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL || e->type == EXPR_BIGINT) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        (e->data.function.head->data.symbol.name == SYM_Rational ||
         e->data.function.head->data.symbol.name == SYM_Complex) &&
        e->data.function.arg_count == 2) {
        return is_number(e->data.function.args[0]) && is_number(e->data.function.args[1]);
    }
    if (is_rational(e, NULL, NULL)) return true;
    if (is_complex(e, NULL, NULL)) return true;
    return is_constant_symbol(e);
}

void collect_variables(Expr* e, Expr*** vars_ptr, size_t* count, size_t* capacity) {
    if (!e || is_number(e)) return;
    if (e->type == EXPR_LINKEDLIST) {
        /* A LinkedList is a container like List: its elements' variables. */
        const LinkedList* ll = e->data.llist;
        for (int64_t i = 0, n = ll_length(ll); i < n; i++) {
            bool own;
            Expr* el = ll_elem_view(ll, i, &own);
            collect_variables(el, vars_ptr, count, capacity);
            ll_elem_done(el, own);
        }
        return;
    }
    if (e->type == EXPR_FUNCTION) {
        const char* head = (e->data.function.head->type == EXPR_SYMBOL) ? e->data.function.head->data.symbol.name : "";
        /* A Root[poly&, k] object is a CONSTANT algebraic number, not a
         * polynomial variable (Mathematica's Variables[Root[..]+x] is {x}).
         * Enumerating each distinct Root as an independent generator is both
         * wrong and catastrophic: several algebraically-dependent roots (all
         * roots of one polynomial) give the multivariate GCD a degenerate
         * pseudo-remainder sequence that never terminates -- the Sqrt[Tan[x]]
         * antiderivative hang. Skip it (do NOT recurse into its Slot-poly body,
         * which would mine 1+#1^4 for a bogus variable). The Root stays inside
         * coefficients, where field arithmetic handles it. */
        if (head == SYM_Root) return;
        /* AlgebraicNumber[theta, {c0, c1, ...}] is the same thing in coordinate
         * form: a CONSTANT of the number field Q(theta), not a variable. The
         * Root rationale applies verbatim, and one worse besides -- Plus/Times
         * fold a rational scalar INTO the coordinate vector (algnum_times_combine,
         * times.c), so 2*AlgebraicNumber[t,{0,1}] is the structurally distinct
         * atom AlgebraicNumber[t,{0,2}]. Enrolled as variables, those two are
         * "independent" while being Q-linearly dependent, and poly_content then
         * computes a content over an inconsistent ring: PolynomialGCD of
         * (x + a y)(x + 1) and (x + a y)(x + 2) came back as the SECOND OPERAND.
         * Do not recurse into theta either -- it is the field's label, not a
         * subexpression of the coefficient. */
        if (head == SYM_AlgebraicNumber) return;
        if (head == SYM_Plus || head == SYM_Times || head == SYM_List) {
            for (size_t i = 0; i < e->data.function.arg_count; i++) collect_variables(e->data.function.args[i], vars_ptr, count, capacity);
            return;
        }
        if (head == SYM_Power && e->data.function.arg_count == 2) {
            Expr* base = e->data.function.args[0];
            if (is_number(base)) return;
            if (e->data.function.args[1]->type == EXPR_INTEGER || is_rational(e->data.function.args[1], NULL, NULL)) {
                collect_variables(base, vars_ptr, count, capacity); return;
            }
        }
    }
    for (size_t i = 0; i < *count; i++) if (expr_eq((*vars_ptr)[i], e)) return;
    /* Grow from any start, including an empty (NULL, 0) buffer: doubling a
     * zero capacity stays zero and realloc(p, 0) then gives a block the
     * write below overruns (PolynomialGCD's Modulus path starts empty). */
    if (*count == *capacity) {
        *capacity = *capacity ? *capacity * 2 : 8;
        *vars_ptr = realloc(*vars_ptr, sizeof(Expr*) * (*capacity));
    }
    (*vars_ptr)[(*count)++] = expr_copy(e);
}

int compare_expr_ptrs(const void* a, const void* b) { return expr_compare(*(Expr**)a, *(Expr**)b); }

/*
 * Does `e` carry a constant of an algebraic number field that get_int_content
 * cannot see?  Exactly the heads collect_variables refuses to enrol as
 * variables — Root objects, AlgebraicNumber coordinates, and a rational power
 * of a numeric base (Sqrt[2], 2^(1/3)).  Each is a CONSTANT of K, so
 * get_int_content returns 1 for it and the multivariate pseudo-remainder
 * sequence runs over a ring whose content it never strips.
 *
 * Complex is deliberately NOT in this set: get_int_content does understand
 * Gaussian integers, so Q(i) content is stripped and that path stays sound.
 */
static bool expr_has_field_constant(const Expr* e) {
    if (!e) return false;
    if (e->type != EXPR_FUNCTION) return false;
    const char* head = (e->data.function.head->type == EXPR_SYMBOL)
                     ? e->data.function.head->data.symbol.name : "";
    if (head == SYM_Root || head == SYM_AlgebraicNumber) return true;
    if (head == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* base = e->data.function.args[0];
        const Expr* ex   = e->data.function.args[1];
        if (is_number((Expr*)base) && ex->type != EXPR_INTEGER &&
            is_rational((Expr*)ex, NULL, NULL))
            return true;                          /* Sqrt[2], 2^(1/3), ... */
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (expr_has_field_constant(e->data.function.args[i])) return true;
    return false;
}

/* ====================================================================
 * Algebraic-generator substitution
 *
 * Detect a (base B, exponent atom A) pair such that the input is a
 * polynomial / rational function in Power[B, A] up to a common rational
 * scaling of exponents.  Substitute Power[B, A/m] -> g (g a fresh
 * symbol, m = lcm of the rational scalings' denominators) so all
 * matching Power sites become integer powers of g, let the caller run
 * a polynomial operation in g, then back-substitute g -> Power[B, A/m].
 *
 * Two flavours fall under this scheme:
 *
 *   * Radical case (A = 1, m > 1).  Power[B, p/q] -> g^(p*m/q).
 *     A bare occurrence of B (not wrapped in Power) counts as
 *     Power[B, 1] and substitutes to g^m.
 *
 *   * Exponential case (A != 1, multiple matching Power sites).
 *     For Power[B, c*A] (c rational), substitutes to g^(c*m).
 *
 * ==================================================================== */

/* Decompose an exponent expression `exp` into a leading rational
 * coefficient (c_n / c_d) and an "atom" sub-expression A, such that
 * exp = (c_n / c_d) * A.  Concretely:
 *   - If exp is itself rational, c = exp and A = 1.
 *   - If exp = Times[r, rest...] with r rational, c = r and
 *     A = Times[rest...]  (or the single rest arg if there is one).
 *   - Otherwise c = 1 and A = exp.
 * The returned A is always a fresh deep copy that the caller frees.
 */
static void decompose_exponent(Expr* exp, int64_t* c_n, int64_t* c_d, Expr** A_out) {
    int64_t p, q;
    if (is_rational(exp, &p, &q)) {
        *c_n = p; *c_d = q;
        *A_out = expr_new_integer(1);
        return;
    }
    if (exp->type == EXPR_FUNCTION &&
        exp->data.function.head->type == EXPR_SYMBOL &&
        exp->data.function.head->data.symbol.name == SYM_Times &&
        exp->data.function.arg_count >= 2 &&
        is_rational(exp->data.function.args[0], &p, &q)) {
        *c_n = p; *c_d = q;
        size_t n = exp->data.function.arg_count - 1;
        if (n == 1) {
            *A_out = expr_copy(exp->data.function.args[1]);
        } else {
            Expr** rest = malloc(sizeof(Expr*) * n);
            for (size_t i = 0; i < n; i++) {
                rest[i] = expr_copy(exp->data.function.args[i + 1]);
            }
            *A_out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), rest, n));
            free(rest);
        }
        return;
    }
    *c_n = 1; *c_d = 1;
    *A_out = expr_copy(exp);
}

/* True iff `e` is the integer 1. */
static bool atom_is_one(Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == 1;
}

/* True when `e` is an operator that BINDS or DIFFERENTIATES in a variable --
 * an unevaluated Integrate/D/Sum/Limit/Series/..., a pure Function, an
 * Inactive[op][...] form, or a Hold wrapper.  Such a node is an OPAQUE ATOM to the
 * kernel map: its value is not a function of the kernels it contains, so the
 * kernel -> generator substitution is unsound inside it.  Substituting E^Cos[x]
 * -> $g inside Integrate[E^(-Cos[x]), x] and re-evaluating gave Integrate[1/$g, x]
 * == x/$g, so Together[E^Cos[x] Integrate[E^(-Cos[x]), x]] returned x (and Cancel,
 * Factor, Simplify with it -- a wrong answer that surfaced as a mangled DSolve
 * Riccati solution, §2.2.47-4661).  The same substitution hazard exists for the
 * radical/exponential generator (poly_subst_radical_to_gen), so
 * poly_is_opaque_kernel_head below includes these heads too. */
bool poly_is_binding_operator(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_FUNCTION)               /* Inactive[Integrate][f, x] */
        return h->data.function.head->type == EXPR_SYMBOL
            && h->data.function.head->data.symbol.name == SYM_Inactive;
    if (h->type != EXPR_SYMBOL) return false;
    const char* hn = h->data.symbol.name;
    if (hn == SYM_Integrate || hn == SYM_D || hn == SYM_Sum || hn == SYM_Product ||
        hn == SYM_NIntegrate || hn == SYM_NSum || hn == SYM_NProduct ||
        hn == SYM_Function || hn == SYM_Table || hn == SYM_Do ||
        hn == SYM_Module || hn == SYM_With || hn == SYM_Block ||
        hn == SYM_Hold || hn == SYM_HoldForm || hn == SYM_HoldComplete ||
        hn == SYM_Unevaluated || hn == SYM_Inactive || hn == SYM_DSolve)
        return true;
    return hn == SYM_Dt || hn == SYM_Limit ||
           hn == SYM_Series;
}

/* True iff the symbol `name` (interned) occurs anywhere in `e`, heads included. */
static bool pbo_mentions(const Expr* e, const char* name) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (pbo_mentions(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pbo_mentions(e->data.function.args[i], name)) return true;
    return false;
}

static bool pbo_contains(const Expr* e, const Expr* t) {
    if (expr_eq(e, t)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (pbo_contains(e->data.function.head, t)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pbo_contains(e->data.function.args[i], t)) return true;
    return false;
}

/* The variable a binder spec names: x of x, {x, ...}, x -> a, x = v, x := v;
 * NULL for any other shape. */
static const Expr* pbo_spec_var(const Expr* s) {
    if (s->type == EXPR_SYMBOL) return s;
    if (s->type != EXPR_FUNCTION || s->data.function.head->type != EXPR_SYMBOL ||
        s->data.function.arg_count < 1) return NULL;
    const char* h = s->data.function.head->data.symbol.name;
    if (h == SYM_List || h == SYM_Rule || h == SYM_Set || h == SYM_SetDelayed) {
        const Expr* v = s->data.function.args[0];
        return v->type == EXPR_SYMBOL ? v : NULL;
    }
    return NULL;
}

/* True when one of the specs args[from..to) names a variable `target` mentions;
 * a List of specs ({x, y} of Module, {x -> 0, y -> 0} of Limit) is read element
 * by element as well as as one spec. */
static bool pbo_specs_capture(const Expr* e, size_t from, size_t to, const Expr* target) {
    for (size_t i = from; i < to && i < e->data.function.arg_count; i++) {
        const Expr* s = e->data.function.args[i];
        const Expr* v = pbo_spec_var(s);
        if (v && pbo_mentions(target, v->data.symbol.name)) return true;
        if (s->type == EXPR_FUNCTION && s->data.function.head->type == EXPR_SYMBOL &&
            s->data.function.head->data.symbol.name == SYM_List)
            for (size_t j = 0; j < s->data.function.arg_count; j++) {
                const Expr* w = pbo_spec_var(s->data.function.args[j]);
                if (w && pbo_mentions(target, w->data.symbol.name)) return true;
            }
    }
    return false;
}

bool poly_binding_operator_captures(const Expr* e, const Expr* target) {
    if (!poly_is_binding_operator(e) || !pbo_contains(e, target)) return false;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return true;              /* Inactive[op][...] */
    const char* hn = h->data.symbol.name;
    size_t n = e->data.function.arg_count;
    /* The iterator and differentiation heads: every spec after the body. */
    if (hn == SYM_Integrate || hn == SYM_D || hn == SYM_Dt || hn == SYM_Sum ||
        hn == SYM_Product || hn == SYM_NIntegrate || hn == SYM_NSum ||
        hn == SYM_NProduct || hn == SYM_Table || hn == SYM_Do ||
        hn == SYM_Limit || hn == SYM_Series)
        return pbo_specs_capture(e, 1, n, target);
    /* Function[x, body] / Function[{x, y}, body]; Function[body] binds slots. */
    if (hn == SYM_Function) return n >= 2 && pbo_specs_capture(e, 0, 1, target);
    if (hn == SYM_Module || hn == SYM_With || hn == SYM_Block)
        return pbo_specs_capture(e, 0, 1, target);
    return true;                     /* Hold*, Unevaluated, Inactive, DSolve */
}

/* Opaque analytic-kernel heads: Log / (inverse) circular & hyperbolic. A radical
 * inside such a kernel's argument (e.g. Log[.../Sqrt[3]]) is part of that opaque
 * generator of the outer rational function, NOT a free algebraic generator — so
 * the radical-to-generator substitution must NOT descend into it (matching how
 * collect_variables treats Log[u]/Cos[u] as atoms). Descending there fabricates a
 * bogus polynomial in a nested-radical "variable" and the downstream multivariate
 * GCD explodes (the Together[Log[...]/Sqrt[3]] hang from the Risch LogToReal
 * reconstruction). */
static bool poly_is_opaque_kernel_head(const Expr* e) {
    if (poly_is_binding_operator(e)) return true;  /* Integrate/D/Sum/... (above) */
    if (!e || e->type != EXPR_FUNCTION ||
        e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (strncmp(h, "Arc", 3) == 0) return true;   /* ArcSin … ArcCsch */
    static const char* const ks[] = {
        "Log", "Sin", "Cos", "Tan", "Cot", "Sec", "Csc",
        "Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch", NULL };
    for (int i = 0; ks[i]; i++) if (strcmp(h, ks[i]) == 0) return true;
    return false;
}

/* Find the first Power[B, exp] subterm with a non-trivial decomposition:
 *   - exp is rational with non-trivial denominator (radical case), or
 *   - exp has a non-trivial atom (exponential case).
 * Returns a fresh deep-copy of B in *base_out and of the atom in
 * *atom_out (always non-null on success). */
static bool walk_find_radical_base(Expr* e, Expr** base_out, Expr** atom_out) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (poly_is_opaque_kernel_head(e)) return false;   /* don't peek inside Log/trig */
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2) {
        Expr* exp = e->data.function.args[1];
        int64_t cn, cd;
        Expr* A = NULL;
        decompose_exponent(exp, &cn, &cd, &A);
        bool A_one = atom_is_one(A);
        if ((A_one && cd != 1) || !A_one) {
            *base_out = expr_copy(e->data.function.args[0]);
            *atom_out = A;
            return true;
        }
        expr_free(A);
    }
    if (walk_find_radical_base(e->data.function.head, base_out, atom_out)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (walk_find_radical_base(e->data.function.args[i], base_out, atom_out)) return true;
    }
    return false;
}

/* Test whether `e` is a "target Power" for the (B, A) pair: either
 *   - e == Power[B, c*A] with c rational, or
 *   - A is integer 1 and e == B (bare base, treated as c = 1).
 * On success, populate *c_n / *c_d with the rational coefficient. */
static bool is_target_power(Expr* e, Expr* B, Expr* A, int64_t* c_n, int64_t* c_d) {
    if (!e) return false;
    bool A_one = atom_is_one(A);
    /* A LITERAL rational-number base (e.g. the 2 of Sqrt[2]) is a ground-field
     * CONSTANT in the RADICAL case: only its genuine radical powers Power[B, p/q]
     * with q > 1 are the fresh generator.  Its bare form and its integer powers
     * (2, 2^3, ...) are ordinary rational coefficients and must never be swept
     * into the generator -- doing so rewrites every coefficient power of B across
     * the expression (2 -> g^2, ...) and corrupts both the substituted body and
     * the generator relations.  A symbolic/compound base keeps the original
     * behaviour (there B and all its powers genuinely belong to the generator),
     * and so does the EXPONENTIAL case (A != 1, e.g. the base 2 of 2^x, or E of
     * E^x), where B^(k A) legitimately maps to g^k for integer k.  This guard is
     * therefore gated on A_one.  It uses a strict literal-number test, NOT
     * is_number(), which also reports constant SYMBOLS (E, Pi) -- an E^x
     * generator must keep matching its integer powers.  The only caller that
     * ever passes such a base is radrat; the single-radical path declines
     * numeric bases at poly_find_radical_gen. */
    bool numeric_literal_base =
        (B->type == EXPR_INTEGER || B->type == EXPR_REAL || B->type == EXPR_BIGINT
         || (B->type == EXPR_FUNCTION && B->data.function.head->type == EXPR_SYMBOL
             && B->data.function.head->data.symbol.name == SYM_Rational));
    if (A_one && expr_eq(e, B)) {
        if (numeric_literal_base) return false;  /* bare numeric constant: not the gen */
        *c_n = 1; *c_d = 1;
        return true;
    }
    if (e->type == EXPR_FUNCTION &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2 &&
        expr_eq(e->data.function.args[0], B)) {
        Expr* exp = e->data.function.args[1];
        int64_t cn, cd;
        Expr* A_actual = NULL;
        decompose_exponent(exp, &cn, &cd, &A_actual);
        bool match = expr_eq(A_actual, A);
        expr_free(A_actual);
        if (match) {
            /* radical case only: an integer power of a numeric constant is a
             * coefficient, not the generator. */
            if (A_one && numeric_literal_base && cd <= 1) return false;
            *c_n = cn;
            *c_d = cd;
            return true;
        }
    }
    return false;
}

/* Walk e: at every (B, A)-matching Power site update *m_out with lcm of
 * c-denominators, increment *count_out, and set *nontrivial_out true if
 * the c coefficient there is anything other than 1.  Also track
 * *varied_out: true if at least two matching sites have *different*
 * (cn, cd) pairs.  When varied_out stays false the substitution would
 * just rename one repeated power -> a single g^k and gain nothing,
 * while regressing the GCD path from Q[B^(1/m)][x] (B^(1/m) opaque) to
 * Q[g, x] bivariate (which can blow up via subresultant PRS). */
static void walk_gather(Expr* e, Expr* B, Expr* A,
                        int64_t* m_out, size_t* count_out,
                        bool* nontrivial_out,
                        bool* seen_out, int64_t* first_cn, int64_t* first_cd,
                        bool* varied_out, double* max_c_out) {
    if (!e) return;
    int64_t cn, cd;
    if (is_target_power(e, B, A, &cn, &cd)) {
        int64_t qa = cd < 0 ? -cd : cd;
        double c = (double)cn / (double)qa;
        if (c < 0) c = -c;
        if (c > *max_c_out) *max_c_out = c;
        *m_out = lcm(*m_out, qa);
        (*count_out)++;
        if (!(cn == 1 && cd == 1)) *nontrivial_out = true;
        if (!*seen_out) {
            *seen_out = true;
            *first_cn = cn;
            *first_cd = cd;
        } else if (cn != *first_cn || cd != *first_cd) {
            *varied_out = true;
        }
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    /* A radical nested inside an opaque kernel's argument (Log[.../Sqrt[3]]) is
     * part of that opaque generator — do not gather it. But when the kernel IS the
     * radical's base (Sqrt[Log[r]] -> base = Log[r]), its own occurrences are
     * genuine and must be counted, so only skip kernels other than B. */
    if (poly_is_opaque_kernel_head(e) && !expr_eq(e, B)) return;
    walk_gather(e->data.function.head, B, A, m_out, count_out, nontrivial_out,
                seen_out, first_cn, first_cd, varied_out, max_c_out);
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        walk_gather(e->data.function.args[i], B, A, m_out, count_out,
                    nontrivial_out, seen_out, first_cn, first_cd, varied_out,
                    max_c_out);
    }
}

bool poly_find_radical_gen(Expr* e, Expr** base_out, Expr** atom_out, int64_t* m_out) {
    Expr* base = NULL;
    Expr* atom = NULL;
    if (!walk_find_radical_base(e, &base, &atom)) return false;

    /* A pure numeric constant (no polynomial variable — e.g. (1 - I Sqrt[3])/2)
     * has nothing to cancel: substituting its radical for a fresh generator only
     * fabricates a polynomial in that generator, and the downstream multivariate
     * GCD then blows up in exact_poly_div (Simplify/Together/Cancel/Apart hang
     * over Q(i sqrt d)).  Decline for every caller; ordinary arithmetic already
     * reduces such constants.  (Radicals in a genuine polynomial — with a real
     * variable present — still substitute as before.)
     *
     * For the EXPONENTIAL case (atom A != 1, e.g. E^x with base E, atom x) the
     * generator's variable lives in the exponent atom, which collect_variables
     * on the whole expression cannot see (E is a constant symbol, so it never
     * descends into the exponent — Variables[Exp[2x]+2Exp[x]+1] == {}).  Probe
     * the atom instead so E^x (atom x -> {x}, proceed) is distinguished from a
     * genuine constant exponential like E^Sqrt[2] (atom Sqrt[2] -> {}, decline). */
    {
        Expr* probe = atom_is_one(atom) ? e : atom;
        size_t vc = 0, vcap = 8;
        Expr** vs = malloc(sizeof(Expr*) * vcap);
        collect_variables(probe, &vs, &vc, &vcap);
        for (size_t i = 0; i < vc; i++) expr_free(vs[i]);
        free(vs);
        if (vc == 0) { expr_free(base); expr_free(atom); return false; }
    }
    int64_t m = 1;
    size_t count = 0;
    bool nontrivial_c = false;
    bool seen = false;
    int64_t first_cn = 0, first_cd = 0;
    bool varied = false;
    double max_c = 0.0;
    walk_gather(e, base, atom, &m, &count, &nontrivial_c,
                &seen, &first_cn, &first_cd, &varied, &max_c);
    bool A_one = atom_is_one(atom);

    /* The substitution B^(p/q) -> g^(p m/q) turns the exponent's denominator
     * into polynomial DEGREE: k^(1 + 10^-13) becomes g^(10^13 + 1), which no
     * polynomial kernel can hold (Factor::lrgexp, then every caller -- Factor,
     * Together, Apart, Sum's pole scan -- recursing on the refusal).  When the
     * largest degree the substitution would create reaches the polynomial
     * degree bound, the power is not a usable generator: decline, and the
     * caller keeps B^(p/q) as an opaque atom, which is still exact (it only
     * forgoes combining it with B's other powers).  lcm saturates at
     * INT64_MAX, so an overflowing m declines too. */
    if ((double)m * (max_c > 1.0 ? max_c : 1.0) >= (double)POLY_RADICAL_GEN_MAX_DEGREE) {
        expr_free(base); expr_free(atom);
        return false;
    }

    /* Detect whether the substitution would create a *bivariate* (or
     * higher) polynomial problem.  If `e` already has polynomial
     * variables besides the radical's base, replacing B^(1/m) with a
     * fresh symbol g introduces a second polynomial variable that
     * appears alongside the existing one(s) in every coefficient.
     * The downstream multivariate GCD can then enter the classical
     * subresultant-PRS coefficient explosion (#hang).  When the
     * substitution merely renames a single repeated power -> g^k
     * (varied=false) we gain nothing from making g a real variable —
     * better to leave B^(1/m) as an opaque coefficient so the GCD
     * stays in K[x] with K = Q[B^(1/m)]. */
    bool has_other_var = false;
    {
        size_t v_count = 0, v_cap = 8;
        Expr** vars = malloc(sizeof(Expr*) * v_cap);
        collect_variables(e, &vars, &v_count, &v_cap);
        for (size_t i = 0; i < v_count; i++) {
            if (!expr_eq(vars[i], base)) { has_other_var = true; break; }
        }
        for (size_t i = 0; i < v_count; i++) expr_free(vars[i]);
        free(vars);
    }

    /* Trigger conditions:
     *   - Radical case (A == 1): m > 1.  When the substitution would
     *     create a bivariate problem (has_other_var) AND no two sites
     *     actually combine (`varied` false), skip — substitution is a
     *     pure rename and only hurts.  Otherwise (univariate, or genuine
     *     combination) the substitution is beneficial.
     *   - Exponential case (A != 1): at least one Power[B, c*A] with
     *     c != 1, so g^c gives a non-trivial polynomial term.  When all
     *     matching sites have c = 1 the substitution g = Power[B, A]
     *     just renames Power[B, A] -> g and the operation gains nothing.
     */
    bool trigger = A_one ? (m > 1 && (!has_other_var || varied))
                         : (count >= 1 && nontrivial_c);
    if (!trigger) {
        expr_free(base); expr_free(atom);
        return false;
    }
    *base_out = base;
    *atom_out = atom;
    *m_out = m;
    return true;
}

Expr* poly_subst_radical_to_gen(Expr* e, Expr* base, Expr* atom, int64_t m, const char* gen) {
    if (!e) return NULL;
    /* Leave radicals inside an opaque analytic kernel (Log[u], Cos[u], …) alone —
     * they belong to that opaque generator, not the outer rational function (see
     * poly_is_opaque_kernel_head).  Exception: when the kernel IS the radical base
     * (Sqrt[Log[r]] -> base = Log[r]), it must still be traversed so its own
     * powers substitute correctly. */
    if (poly_is_opaque_kernel_head(e) && !expr_eq(e, base)) return expr_copy(e);
    int64_t cn, cd;
    if (is_target_power(e, base, atom, &cn, &cd)) {
        int64_t k = cn * (m / cd);
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                  (Expr*[]){expr_new_symbol(gen), expr_new_integer(k)}, 2));
    }
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    /* A sum base B also occurs flattened into a larger sum: x (2 + y) is a whole
     * node, but 2 (2 + y)/2 evaluates to 2 + y, which Plus merges into
     * 2 + y + Sqrt[2 + y] + .... Rewriting only the whole node then gives
     * 2 + y + g + x g + x g^2 for (1 + x) (2 + y + Sqrt[2 + y]), whose factor
     * 1 + x is lost, and Cancel kept it.  A Plus holding every term of B
     * (as a sub-multiset) has B -> g^m applied to those terms, the same rule
     * the whole node gets.  Integer coefficients only: c B is not split. */
    if (atom_is_one(atom) && head_is(e, SYM_Plus) && head_is(base, SYM_Plus) &&
        !expr_eq(e, base) && base->data.function.arg_count < e->data.function.arg_count) {
        size_t ne = e->data.function.arg_count, nb = base->data.function.arg_count;
        bool* used = calloc(ne, sizeof(bool));
        bool all = true;
        for (size_t j = 0; j < nb && all; j++) {
            bool hit = false;
            for (size_t i = 0; i < ne && !hit; i++)
                if (!used[i] && expr_eq(e->data.function.args[i], base->data.function.args[j]))
                    used[i] = hit = true;
            all = hit;
        }
        if (all) {
            Expr** rest = malloc(sizeof(Expr*) * (ne - nb + 1));
            size_t k = 0;
            for (size_t i = 0; i < ne; i++)
                if (!used[i]) rest[k++] = expr_copy(e->data.function.args[i]);
            rest[k++] = expr_copy(base);           /* B itself: the node rule maps it to g^m */
            free(used);
            Expr* regrouped = expr_new_function(expr_new_symbol(SYM_Plus), rest, k);
            free(rest);
            /* held, unevaluated: evaluating would flatten B straight back in */
            size_t n2 = regrouped->data.function.arg_count;
            Expr** a2 = malloc(sizeof(Expr*) * n2);
            for (size_t i = 0; i < n2; i++)
                a2[i] = poly_subst_radical_to_gen(regrouped->data.function.args[i], base, atom, m, gen);
            expr_free(regrouped);
            Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), a2, n2));
            free(a2);
            return r;
        }
        free(used);
    }
    size_t count = e->data.function.arg_count;
    Expr** new_args = malloc(sizeof(Expr*) * count);

    /* Power[base, exp]: substitute the base only.  Exponents are
     * polynomial-degree literals (or symbolic) — never the place to
     * inject an algebraic-extension generator.  Without this guard
     * a polynomial like `-2 x^2 + 3 Sqrt[2] x` (radical-gen finds
     * base=2, atom=1) would have its bare integer `2` inside
     * Power[x, 2]'s exponent rewritten to gen^2, corrupting x^2 into
     * x^(gen^2). */
    bool is_power_node = (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Power
        && count == 2);

    for (size_t i = 0; i < count; i++) {
        if (is_power_node && i == 1) {
            new_args[i] = expr_copy(e->data.function.args[i]);
        } else {
            new_args[i] = poly_subst_radical_to_gen(e->data.function.args[i], base, atom, m, gen);
        }
    }
    Expr* new_head = poly_subst_radical_to_gen(e->data.function.head, base, atom, m, gen);
    Expr* result = eval_and_free(expr_new_function(new_head, new_args, count));
    free(new_args);
    return result;
}

/* Build Power[B, A * (k/m)] for given integer k. */
static Expr* build_back_power(Expr* base, Expr* atom, int64_t k, int64_t m) {
    if (atom_is_one(atom)) {
        Expr* exp = make_rational(k, m);
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                  (Expr*[]){expr_copy(base), exp}, 2));
    }
    /* Power[B, (k/m)*A]. */
    Expr* coeff = make_rational(k, m);
    Expr* new_exp = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                  (Expr*[]){coeff, expr_copy(atom)}, 2));
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
              (Expr*[]){expr_copy(base), new_exp}, 2));
}

Expr* poly_subst_radical_from_gen(Expr* e, Expr* base, Expr* atom, int64_t m, const char* gen) {
    if (!e) return NULL;
    /* Bare gen: g -> Power[B, A/m]. */
    if (e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, gen) == 0) {
        return build_back_power(base, atom, 1, m);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    /* Power[gen, k] -> Power[B, k*A/m]. */
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_SYMBOL &&
        strcmp(e->data.function.args[0]->data.symbol.name, gen) == 0) {
        Expr* exp = e->data.function.args[1];
        int64_t pp, qq;
        if (is_rational(exp, &pp, &qq)) {
            /* g^(pp/qq) -> Power[B, A * (pp / (qq * m))]. */
            if (atom_is_one(atom)) {
                Expr* new_exp = make_rational(pp, qq * m);
                return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                          (Expr*[]){expr_copy(base), new_exp}, 2));
            }
            Expr* coeff = make_rational(pp, qq * m);
            Expr* new_exp = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){coeff, expr_copy(atom)}, 2));
            return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                      (Expr*[]){expr_copy(base), new_exp}, 2));
        }
        /* g^exp where exp is symbolic — Power[B, exp*A/m]. */
        Expr* one_over_m = make_rational(1, m);
        Expr** factors;
        size_t nf;
        if (atom_is_one(atom)) {
            factors = malloc(sizeof(Expr*) * 2);
            factors[0] = expr_copy(exp);
            factors[1] = one_over_m;
            nf = 2;
        } else {
            factors = malloc(sizeof(Expr*) * 3);
            factors[0] = expr_copy(exp);
            factors[1] = one_over_m;
            factors[2] = expr_copy(atom);
            nf = 3;
        }
        Expr* new_exp = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), factors, nf));
        free(factors);
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                  (Expr*[]){expr_copy(base), new_exp}, 2));
    }
    size_t count = e->data.function.arg_count;
    Expr** new_args = malloc(sizeof(Expr*) * count);
    for (size_t i = 0; i < count; i++) {
        new_args[i] = poly_subst_radical_from_gen(e->data.function.args[i], base, atom, m, gen);
    }
    Expr* new_head = poly_subst_radical_from_gen(e->data.function.head, base, atom, m, gen);
    Expr* result = eval_and_free(expr_new_function(new_head, new_args, count));
    free(new_args);
    return result;
}

static bool walk_has_symbol_name(Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return strcmp(e->data.symbol.name, name) == 0;
    if (e->type == EXPR_FUNCTION) {
        if (walk_has_symbol_name(e->data.function.head, name)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (walk_has_symbol_name(e->data.function.args[i], name)) return true;
        }
    }
    return false;
}

char* poly_make_fresh_gen(Expr* e) {
    char buf[64];
    for (int n = 0; n < 1000; n++) {
        snprintf(buf, sizeof(buf), "$pc_radgen%d$", n);
        if (!walk_has_symbol_name(e, buf)) {
            size_t len = strlen(buf);
            char* out = malloc(len + 1);
            memcpy(out, buf, len + 1);
            return out;
        }
    }
    /* Fallback (collision-prone but extremely unlikely). */
    const char* fb = "$pc_radgen$";
    size_t len = strlen(fb);
    char* out = malloc(len + 1);
    memcpy(out, fb, len + 1);
    return out;
}

/* Replace each kernel of `map` by its symbol.  Descends only through the
 * ring structure collect_variables descends through (Plus, Times, List and
 * Power), so a kernel is matched exactly where it acts as a generator. */
static Expr* kern_forward(const Expr* e, const PolyKernelMap* map) {
    if (e->type == EXPR_SYMBOL) {               /* a transcendental constant kernel */
        for (size_t i = 0; i < map->n; i++)
            if (expr_eq((Expr*)e, map->kern[i])) return expr_copy(map->sym[i]);
        return expr_copy((Expr*)e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    for (size_t i = 0; i < map->n; i++)
        if (expr_eq((Expr*)e, map->kern[i])) return expr_copy(map->sym[i]);
    const Expr* h = e->data.function.head;
    const char* hn = (h->type == EXPR_SYMBOL) ? h->data.symbol.name : NULL;
    if (hn != SYM_Plus && hn != SYM_Times && hn != SYM_List && hn != SYM_Power)
        return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) args[i] = kern_forward(e->data.function.args[i], map);
    Expr* r = expr_new_function(expr_copy((Expr*)h), args, n);
    free(args);
    return r;
}

/* A transcendental constant (Pi, E, EulerGamma, Catalan). */
static bool kern_is_transc_const(const Expr* e) {
    if (e->type != EXPR_SYMBOL) return false;
    const char* n = e->data.symbol.name;
    return n == SYM_Pi || n == SYM_E || n == SYM_EulerGamma || n == SYM_Catalan;
}

/* Collect, through the ring structure (Plus, Times, List, Power), the
 * transcendental constants c and their fractional powers c^(p/q) -- Sqrt[Pi]
 * in a Gamma-function identity.  They are numbers to collect_variables, yet
 * not rational, so FLINT declined the polynomial and Factor fell back to the
 * heuristic path (60 s on a 13-generator Struve residual).  A transcendental
 * c is algebraically independent over Q, so as an indeterminate it is exact. */
static void kern_collect_consts(const Expr* e, Expr*** vars, size_t* vc, size_t* vcap) {
    const Expr* hit = NULL;
    if (kern_is_transc_const(e)) hit = e;
    else if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
             && e->data.function.head->data.symbol.name == SYM_Power
             && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* q = e->data.function.args[1];
        /* positive only: x^(-1/2) is a denominator, which Together clears */
        bool q_rational = q->type == EXPR_FUNCTION && q->data.function.head->type == EXPR_SYMBOL
                       && q->data.function.head->data.symbol.name == SYM_Rational
                       && q->data.function.arg_count == 2
                       && q->data.function.args[0]->type == EXPR_INTEGER
                       && q->data.function.args[0]->data.integer > 0;
        bool b_numeric = expr_is_numeric_quantity(b);
        if (kern_is_transc_const(b) && q->type == EXPR_INTEGER) hit = b;
        /* E^x, 2^x, Pi^x, (-1)^n: a numeric base under a symbolic exponent.
         * collect_variables counts them as numbers, so E^x y - E^x was left
         * unfactored where it is E^x (-1 + y). */
        else if (b_numeric && !expr_is_numeric_quantity(q)) hit = e;
        /* x^(1/3), (1 + x^2)^(1/4), Sqrt[2], Sqrt[Pi]: a fractional power is
         * an indeterminate of its own.  Treating it as independent of the
         * other generators can only miss a factorisation, never invent one:
         * any identity in the free variable survives substituting it back. */
        else if (q_rational && !(b->type == EXPR_FUNCTION && b->data.function.head->type == EXPR_SYMBOL
                                 && b->data.function.head->data.symbol.name == SYM_Complex))
            hit = e;
        else if (q->type != EXPR_INTEGER) return;
    }
    if (hit) {
        for (size_t i = 0; i < *vc; i++) if (expr_eq((*vars)[i], (Expr*)hit)) return;
        if (*vc == *vcap) { *vcap *= 2; *vars = realloc(*vars, sizeof(Expr*) * *vcap); }
        (*vars)[(*vc)++] = expr_copy((Expr*)hit);
        return;
    }
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return;
    const char* hn = e->data.function.head->data.symbol.name;
    if (hn != SYM_Plus && hn != SYM_Times && hn != SYM_List && hn != SYM_Power) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        kern_collect_consts(e->data.function.args[i], vars, vc, vcap);
}

Expr* poly_kernels_to_symbols(const Expr* e, PolyKernelMap* map) {
    map->kern = NULL; map->sym = NULL; map->n = 0;
    size_t vc = 0, vcap = 8;
    Expr** vars = malloc(sizeof(Expr*) * vcap);
    collect_variables((Expr*)e, &vars, &vc, &vcap);
    kern_collect_consts(e, &vars, &vc, &vcap);
    size_t nk = 0;
    for (size_t i = 0; i < vc; i++)
        if (vars[i]->type == EXPR_FUNCTION || kern_is_transc_const(vars[i])) nk++;
    if (nk == 0) {
        for (size_t i = 0; i < vc; i++) expr_free(vars[i]);
        free(vars);
        return NULL;
    }
    map->kern = malloc(sizeof(Expr*) * nk);
    map->sym  = malloc(sizeof(Expr*) * nk);
    /* Name the fresh symbols in the kernels' canonical order, with a prefix
     * that sorts after ordinary symbols under both the canonical order and
     * strcmp (the FLINT bridge's variable order).  The factorisation is the
     * same either way, but its sign / ordering convention follows the
     * variable order, so this keeps x before Sin[x] and Cos[x] before Sin[x]
     * exactly as they compare as kernels. */
    qsort(vars, vc, sizeof(Expr*), compare_expr_ptrs);
    int ctr = 0;
    char buf[48];
    for (size_t i = 0; i < vc; i++) {
        if (vars[i]->type != EXPR_FUNCTION && !kern_is_transc_const(vars[i])) { expr_free(vars[i]); continue; }
        do snprintf(buf, sizeof buf, "zzzk$%04d", ctr++);
        while (walk_has_symbol_name((Expr*)e, buf));
        map->kern[map->n] = vars[i];                  /* adopt */
        map->sym[map->n]  = expr_new_symbol(buf);
        map->n++;
    }
    free(vars);
    return kern_forward(e, map);
}

Expr* poly_symbols_to_kernels(const Expr* e, const PolyKernelMap* map) {
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < map->n; i++)
            if (strcmp(e->data.symbol.name, map->sym[i]->data.symbol.name) == 0)
                return expr_copy(map->kern[i]);
        return expr_copy((Expr*)e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) args[i] = poly_symbols_to_kernels(e->data.function.args[i], map);
    Expr* r = expr_new_function(poly_symbols_to_kernels(e->data.function.head, map), args, n);
    free(args);
    return r;
}

void poly_kernel_map_free(PolyKernelMap* map) {
    for (size_t i = 0; i < map->n; i++) { expr_free(map->kern[i]); expr_free(map->sym[i]); }
    free(map->kern); free(map->sym);
    map->kern = NULL; map->sym = NULL; map->n = 0;
}

/* Drop the Constant-attributed symbols (EulerGamma, Catalan, Degree,
 * GoldenRatio, Khinchin, Glaisher, ...) from a Variables result: they are
 * numbers, as Pi and E already are to collect_variables (audit Variables#1).
 * Compacts vars[0..*k) in place, freeing what it drops. */
static void variables_drop_constants(Expr** vars, size_t* k) {
    size_t w = 0;
    for (size_t i = 0; i < *k; i++) {
        Expr* v = vars[i];
        if (v->type == EXPR_SYMBOL && (get_attributes(v->data.symbol.name) & ATTR_CONSTANT)) {
            expr_free(v);
            continue;
        }
        vars[w++] = v;
    }
    *k = w;
}

Expr* builtin_variables(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    /* x^(1 + e) is the monomial x (x^e): its variables are x and x^e, as in
     * the reference (expsplit.c). */
    ExpSplitTab st = {0};
    Expr* split = expsplit_abstract(res->data.function.args[0], &st);
    if (split) {
        size_t count = 0, capacity = 16;
        Expr** vars = malloc(sizeof(Expr*) * capacity);
        collect_variables(split, &vars, &count, &capacity);
        size_t k = 0;
        for (size_t i = 0; i < count; i++) {
            int g = expsplit_index(&st, vars[i]);
            if (g >= 0) {
                expr_free(vars[i]);
                vars[i] = NULL;
                if (expr_is_numeric_quantity(st.base[g])) continue;   /* 2^e: a constant */
                Expr* gen = expsplit_generator(&st, (size_t)g);
                bool dup = false;
                for (size_t j = 0; j < k && !dup; j++) dup = expr_eq(vars[j], gen);
                if (dup) { expr_free(gen); continue; }
                vars[k++] = gen;
            } else {
                vars[k++] = vars[i];
            }
        }
        variables_drop_constants(vars, &k);
        if (k > 0) qsort(vars, k, sizeof(Expr*), compare_expr_ptrs);
        Expr* list = expr_new_function(expr_new_symbol(SYM_List), vars, k);
        free(vars);
        expr_free(split);
        expsplit_free(&st);
        return list;
    }
    size_t count = 0, capacity = 16;
    Expr** vars = malloc(sizeof(Expr*) * capacity);
    collect_variables(res->data.function.args[0], &vars, &count, &capacity);
    variables_drop_constants(vars, &count);
    if (count > 0) qsort(vars, count, sizeof(Expr*), compare_expr_ptrs);
    Expr* list = expr_new_function(expr_new_symbol(SYM_List), vars, count);
    free(vars); return list;
}

/* The variables of is_polynomial, read one at a time: from an array, or from
 * a LinkedList's slots (vl set). */
typedef struct { Expr** arr; const LinkedList* vl; size_t n; bool bigint_degrees; } PolyVars;
static Expr* pv_get(const PolyVars* V, size_t i, bool* own) {
    if (!V->vl) { *own = false; return V->arr[i]; }
    return ll_elem_view(V->vl, (int64_t)i, own);
}

/* Does variable v occur in e?  A symbol occurs wherever it appears; a
 * compound variable (x[1], Sin[x]) only as a whole subexpression -- x[2] and
 * Cos[x] are free of x[1] and Sin[x], so they are coefficients (audit
 * PolynomialQ#2: they used to count as non-polynomial occurrences). */
static bool poly_var_occurs(const Expr* e, const Expr* v) {
    if (v->type == EXPR_SYMBOL) return contains_any_symbol_from((Expr*)e, (Expr*)v);
    /* a power variable b^k depends on its base: x is not a polynomial in x^2 */
    if (head_is((Expr*)v, SYM_Power) && v->data.function.arg_count == 2 &&
        poly_var_occurs(e, v->data.function.args[0])) return true;
    if (expr_eq((Expr*)e, (Expr*)v)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (poly_var_occurs(e->data.function.head, v)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (poly_var_occurs(e->data.function.args[i], v)) return true;
    return false;
}

/* Is b^m an integer power (b^k)^q, q >= 1, of the power variable b^k?  Sets
 * *q.  Exponents may be symbolic: x^(2 n) is (x^n)^2. */
static bool power_var_multiple(const Expr* m, const Expr* k, int64_t* q) {
    if (m->type == EXPR_INTEGER && k->type == EXPR_INTEGER) {
        if (k->data.integer <= 0 || m->data.integer <= 0) return false;
        if (m->data.integer % k->data.integer != 0) return false;
        *q = m->data.integer / k->data.integer;
        return true;
    }
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
        expr_copy((Expr*)m),
        expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy((Expr*)k), expr_new_integer(-1) }, 2) }, 2));
    bool ok = r->type == EXPR_INTEGER && r->data.integer >= 1;
    if (ok) *q = r->data.integer;
    expr_free(r);
    return ok;
}

/* Is the power e = b^m an integer power of one of the power variables b^k in
 * V?  x^4 is a polynomial in x^2, as in the reference
 * (PolynomialQ[e + g x^2 + i x^4 + k x^6, x^2] is True). */
static bool power_of_power_var(const Expr* e, const PolyVars* V) {
    const Expr* b = e->data.function.args[0];
    const Expr* m = e->data.function.args[1];
    for (size_t i = 0; i < V->n; i++) {
        bool o;
        Expr* v = pv_get(V, i, &o);
        bool hit = false;
        int64_t q;
        if (head_is(v, SYM_Power) && v->data.function.arg_count == 2 &&
            expr_eq((Expr*)b, v->data.function.args[0]))
            hit = power_var_multiple(m, v->data.function.args[1], &q);
        ll_elem_done(v, o);
        if (hit) return true;
    }
    return false;
}

static bool is_polynomial_v(Expr* e, const PolyVars* V) {
    if (!e) return false;
    size_t var_count = V->n;

    // Check if e is one of the variables
    for (size_t i = 0; i < var_count; i++) {
        bool o;
        Expr* v = pv_get(V, i, &o);
        bool eq = expr_eq(e, v);
        ll_elem_done(v, o);
        if (eq) return true;
    }

    // Check if e contains any of the variables.
    // If it DOES NOT contain any variable, it is a constant (polynomial of degree 0).
    bool contains_var = false;
    for (size_t i = 0; i < var_count && !contains_var; i++) {
        bool o;
        Expr* v = pv_get(V, i, &o);
        contains_var = poly_var_occurs(e, v);
        ll_elem_done(v, o);
    }
    if (!contains_var) return true;

    // If it contains a variable but didn't match expr_eq, we check its structure.
    if (e->type == EXPR_FUNCTION) {
        const char* head = (e->data.function.head->type == EXPR_SYMBOL) ? e->data.function.head->data.symbol.name : "";

        if (head == SYM_Plus || head == SYM_Times) {
            for (size_t i = 0; i < e->data.function.arg_count; i++) {
                if (!is_polynomial_v(e->data.function.args[i], V)) return false;
            }
            return true;
        }

        if (head == SYM_Power && e->data.function.arg_count == 2) {
            Expr* base = e->data.function.args[0];
            Expr* exp = e->data.function.args[1];

            if (power_of_power_var(e, V)) return true;   /* x^4 in x^2 */

            // Power[base, exp] is a polynomial if exp is a non-negative
            // integer AND base is a polynomial.
            if (exp->type == EXPR_INTEGER && exp->data.integer >= 0) {
                return is_polynomial_v(base, V);
            }
            /* x^(10^20) is a monomial too, of a degree past int64 (audit
             * PolynomialQ#1) -- for the PolynomialQ predicate only: the
             * internal callers of is_polynomial go on to read degrees as
             * machine integers, and must keep declining such a power. */
            if (V->bigint_degrees && exp->type == EXPR_BIGINT && mpz_sgn(exp->data.bigint) > 0)
                return is_polynomial_v(base, V);
            return false;
        }
    }

    // It contains a variable but isn't a simple Plus/Times/Power and didn't
    // match expr_eq: not a polynomial in those variables (Sin[x] in x).
    return false;
}

bool is_polynomial(Expr* e, Expr** vars, size_t var_count) {
    PolyVars V = { vars, NULL, var_count, false };
    return is_polynomial_v(e, &V);
}

Expr* builtin_polynomialq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* vars_expr = res->data.function.args[1];
    PolyVars V = { NULL, NULL, 0, true };
    if (vars_expr->type == EXPR_LINKEDLIST) {
        /* a LinkedList of variables, read from its slots one at a time */
        V.vl = vars_expr->data.llist;
        V.n = (size_t)ll_length(V.vl);
    } else if (vars_expr->type == EXPR_FUNCTION && vars_expr->data.function.head->type == EXPR_SYMBOL && vars_expr->data.function.head->data.symbol.name == SYM_List) {
        V.arr = vars_expr->data.function.args;
        V.n = vars_expr->data.function.arg_count;
    } else { V.arr = &res->data.function.args[1]; V.n = 1; }
    bool poly;
    const Expr* p = res->data.function.args[0];
    if (p->type == EXPR_LINKEDLIST) {
        /* As for the List of its elements: a container is a polynomial only
         * when it is free of every variable (a constant). Each element read
         * on demand. */
        const LinkedList* pl = p->data.llist;
        poly = true;
        for (int64_t i = 0, n = ll_length(pl); i < n && poly; i++) {
            bool oe;
            Expr* el = ll_elem_view(pl, i, &oe);
            for (size_t j = 0; j < V.n && poly; j++) {
                bool ov;
                Expr* v = pv_get(&V, j, &ov);
                if (contains_any_symbol_from(el, v)) poly = false;
                ll_elem_done(v, ov);
            }
            ll_elem_done(el, oe);
        }
    } else {
        poly = is_polynomial_v(res->data.function.args[0], &V);
    }
    return expr_new_symbol(poly ? "True" : "False");
}

/* Internal`RationalFunctionQ[expr, vars] -- is expr a rational function of
 * vars?  Read as the reference reads it: expr is built from Plus, Times and
 * integer Powers whose leaves are either one of vars or free of every one of
 * them (Sin[x] is a coefficient for D; Sqrt[D], D^2.5, 2^D, f[D], a List or an
 * equation are not rational in D).  vars is one expression or a List; a
 * variable may be compound (Sin[x]), so "free of" is subexpression freeness,
 * heads included.  FeynCalc's PaVeLimitTo4 checks its D-dependent prefactors
 * this way. */
static bool rfq_free_of(const Expr* e, const Expr* v) {
    if (expr_eq((Expr*)e, (Expr*)v)) return false;
    if (e->type != EXPR_FUNCTION) return true;
    if (!rfq_free_of(e->data.function.head, v)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!rfq_free_of(e->data.function.args[i], v)) return false;
    return true;
}

static bool rfq_rational(const Expr* e, Expr* const* vars, size_t nv) {
    bool free_all = true;
    for (size_t i = 0; i < nv; i++) {
        if (expr_eq((Expr*)e, vars[i])) return true;
        if (free_all && !rfq_free_of(e, vars[i])) free_all = false;
    }
    if (free_all) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Plus) || head_is(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!rfq_rational(e->data.function.args[i], vars, nv)) return false;
        return true;
    }
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        const Expr* ex = e->data.function.args[1];
        if (ex->type != EXPR_INTEGER && ex->type != EXPR_BIGINT) return false;
        return rfq_rational(e->data.function.args[0], vars, nv);
    }
    return false;
}

static Expr* builtin_rationalfunctionq(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc != 2) return builtin_arg_error("Internal`RationalFunctionQ", argc, 2, 2);
    Expr* v = res->data.function.args[1];
    Expr* const* vars = &res->data.function.args[1];
    size_t nv = 1;
    if (head_is(v, SYM_List)) { vars = v->data.function.args; nv = v->data.function.arg_count; }
    return expr_new_symbol(rfq_rational(res->data.function.args[0], vars, nv)
                           ? SYM_True : SYM_False);
}

/* ------------------------------------------------------------------ */
/* Polynomial GCD machinery                                           */
/*                                                                    */
/* The multivariate GCD is built bottom-up via the recursive          */
/* "subresultant PRS" algorithm:                                      */
/*                                                                    */
/*   poly_gcd_internal(A, B, vars, k) computes gcd(A, B) over the     */
/*   ring K[vars[0..k-1]], treating vars[k-1] as the main variable.   */
/*   Coefficient gcds in K[vars[0..k-2]] are computed by recursive    */
/*   calls. Eventually k==0 reduces to integer gcd.                   */
/*                                                                    */
/* Each level                                                         */
/*    1. Splits A and B into content (gcd of coefficients) and        */
/*       primitive part (poly / content).                             */
/*    2. Reduces the primitive parts with `pseudo_rem` until the      */
/*       remainder is zero.                                           */
/*    3. Multiplies the resulting gcd by the recursive content gcd.   */
/*                                                                    */
/* Pseudo-remainder is used (rather than the field-division remainder */
/* used by `poly_div_rem`) because it stays inside the coefficient    */
/* ring -- no rationals appear, even when the leading coefficient is  */
/* a complicated polynomial in the remaining variables.               */
/* ------------------------------------------------------------------ */

static bool cl_not_polynomial(const Expr* e, const Expr* var);

/* True if `e` is structurally / arithmetically the zero polynomial.   */
/* Cheap path covers literal 0; expanded path handles `(x-x)`-style    */
/* cancellations; deep path falls back to coefficient-list inspection. */
/* Depth-bounded helper: stops the recursion before overflowing the    */
/* C stack on inputs where CoefficientList does not strip a variable   */
/* and the recursive call sees the same expression again (e.g. when    */
/* `vars[0]` is an algebraic constant like Sqrt[5] and the polynomial  */
/* involves several Sqrt[..] mixed with x). Each recursive descent     */
/* genuinely strips one variable, so a small bound suffices for any    */
/* polynomial; an exhausted bound conservatively reports non-zero. */
#define IS_ZERO_POLY_MAX_DEPTH 32
static bool is_zero_poly_depth(Expr* e, int depth) {
    if (!e) return true;
    if (e->type == EXPR_INTEGER && e->data.integer == 0) return true;
    if (e->type == EXPR_REAL && e->data.real == 0.0) return true;
    if (depth >= IS_ZERO_POLY_MAX_DEPTH) return false;

    Expr* expanded = expr_expand(e);
    bool res = false;
    if (expanded->type == EXPR_INTEGER && expanded->data.integer == 0) res = true;
    else if (expanded->type == EXPR_REAL && expanded->data.real == 0.0) res = true;

    if (!res) {
        size_t v_count = 0, v_cap = 16;
        Expr** vars = malloc(sizeof(Expr*) * v_cap);
        collect_variables(expanded, &vars, &v_count, &v_cap);
        if (v_count > 0) {
            /* A collected kernel such as (1 + x)^n can be a variable of
             * the joint polynomial but still prevent extraction in x alone.
             * Decline the zero test before CoefficientList issues ::poly. */
            if (is_polynomial(expanded, vars, v_count) &&
                !cl_not_polynomial(expanded, vars[0])) {
                Expr* var = vars[0];
                Expr* clist = internal_coefficientlist((Expr*[]){expr_copy(expanded), expr_copy(var)}, 2);
                if (clist && clist->type == EXPR_FUNCTION &&
                    clist->data.function.head->type == EXPR_SYMBOL &&
                    clist->data.function.head->data.symbol.name == SYM_List) {
                    bool all_zero = true;
                    for (size_t i = 0; i < clist->data.function.arg_count; i++) {
                        if (!is_zero_poly_depth(clist->data.function.args[i], depth + 1)) {
                            all_zero = false;
                            break;
                        }
                    }
                    if (all_zero) res = true;
                }
                if (clist) expr_free(clist);
            }
        }
        for (size_t i = 0; i < v_count; i++) expr_free(vars[i]);
        free(vars);
    }
    expr_free(expanded);
    return res;
}

/*
 * Public zero-polynomial predicate. Dispatches to the FLINT-backed
 * flint_mpoly_is_zero (packed fmpq_mpoly arithmetic — linear-ish where the
 * classical CoefficientList recursion fans out multiplicatively on
 * multi-generator inputs). flint_mpoly_is_zero uses the IDENTICAL generator set
 * (poly.c collect_variables), so its verdict is bit-for-bit the classical one;
 * it returns -1 only when FLINT cannot model a generator/coefficient, in which
 * case we fall back to the classical is_zero_poly_depth (which decides the same
 * verdict, just slower). Without FLINT the accelerator is a -1 stub and this is
 * exactly the classical path.
 *
 * Setting MATHILDA_ZEROTEST_DIFF in the environment turns on a differential
 * self-check: BOTH paths run on every call and any disagreement aborts the
 * process with the offending expression. This is the primary correctness gate
 * for the accelerator (run the whole suite + fuzzer under it); it is off by
 * default and adds no cost to normal runs.
 */
bool is_zero_poly(Expr* e) {
    int f = flint_mpoly_is_zero(e);

    static int diff_mode = -1;
    if (diff_mode < 0)
        diff_mode = getenv("MATHILDA_ZEROTEST_DIFF") ? 1 : 0;

    if (diff_mode) {
        bool classical = is_zero_poly_depth(e, 0);
        if (f >= 0 && ((f == 1) != classical)) {
            char* s = expr_to_string(e);
            fprintf(stderr,
                    "\n*** is_zero_poly DISAGREEMENT: flint=%d classical=%d\n"
                    "    expr: %s\n",
                    f, (int)classical, s ? s : "<null>");
            free(s);
            fflush(stderr);
            abort();
        }
        return classical;   /* trust the reference implementation while auditing */
    }

    if (f >= 0) return f == 1;
    return is_zero_poly_depth(e, 0);
}

static bool is_negative(Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER && e->data.integer < 0) return true;
    if (e->type == EXPR_REAL && e->data.real < 0.0) return true;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        if (e->data.function.head->data.symbol.name == SYM_Times && e->data.function.arg_count > 0) {
            return is_negative(e->data.function.args[0]);
        }
        if (e->data.function.head->data.symbol.name == SYM_Rational && e->data.function.arg_count == 2) {
            return is_negative(e->data.function.args[0]);
        }
    }
    return false;
}

/* Non-negative integer content of `e`, in GMP: |n| for an integer (int64 or
 * BigInt), the gcd of the parts of a Complex, the product over a Times, the
 * gcd over a Plus, and 1 for anything else.  It was int64, so a BigInt
 * counted as 1 and a product of contents could overflow: PolynomialLCM
 * [7*10^18 x, 13 y] came back with a negative wrapped coefficient and
 * PolynomialLCM[10^30 x, 3 x] dropped the 10^30. */
static void get_int_content(const Expr* e, mpz_t out) {
    if (!e) { mpz_set_ui(out, 1); return; }
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) {
        expr_set_mpz(e, out);   /* out is initialised: the arms below reuse it */
        mpz_abs(out, out);
        return;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        size_t n = e->data.function.arg_count;
        if (h == SYM_Complex && n == 2) {
            mpz_t t; mpz_init(t);
            get_int_content(e->data.function.args[0], out);
            get_int_content(e->data.function.args[1], t);
            mpz_gcd(out, out, t);
            mpz_clear(t);
            return;
        }
        if (h == SYM_Times) {
            mpz_t t; mpz_init(t);
            mpz_set_ui(out, 1);
            for (size_t i = 0; i < n; i++) {
                get_int_content(e->data.function.args[i], t);
                mpz_mul(out, out, t);
            }
            mpz_clear(t);
            return;
        }
        /* Plus content: GCD of summand contents.  Without this, the numG
         * accumulation in builtin_polynomialgcd treats the entire Plus as
         * a single non-numeric base with content 1, so e.g.
         *   PolynomialGCD[4, 4 + 4 x]
         * returned 1 instead of 4 -- and Cancel[4/(4+4x)] failed to
         * reduce. */
        if (h == SYM_Plus) {
            mpz_t t; mpz_init(t);
            mpz_set_ui(out, 0);                     /* gcd identity */
            for (size_t i = 0; i < n; i++) {
                get_int_content(e->data.function.args[i], t);
                mpz_gcd(out, out, t);
                if (mpz_cmp_ui(out, 1) == 0) break; /* cannot shrink further */
            }
            mpz_clear(t);
            if (mpz_sgn(out) == 0) mpz_set_ui(out, 1);
            return;
        }
    }
    mpz_set_ui(out, 1);
}

/* gcd (lcm when `want_lcm`) of the integer contents of a and b, as an
 * Integer; 1 when it would be 0. */
static Expr* number_content_combine(Expr* a, Expr* b, int want_lcm) {
    mpz_t ca, cb;
    mpz_init(ca); mpz_init(cb);
    get_int_content(a, ca);
    get_int_content(b, cb);
    if (want_lcm) mpz_lcm(ca, ca, cb); else mpz_gcd(ca, ca, cb);
    if (mpz_sgn(ca) == 0) mpz_set_ui(ca, 1);
    Expr* r = expr_bigint_normalize(expr_new_bigint_from_mpz(ca));
    mpz_clear(ca); mpz_clear(cb);
    return r;
}

static Expr* my_number_gcd(Expr* a, Expr* b) {
    return number_content_combine(a, b, 0);
}

/* Degree of `e` as a polynomial in `var`. Walks the expression tree   */
/* once; returns 0 for constants, max-of-summands for Plus, sum-of-    */
/* factors for Times, and the integer exponent for `var^k`.            */
/* Exact on EXPANDED input. On unexpanded input a Power[p, k] with a    */
/* nonnegative integer k counts k * deg(p), so the answer is an upper   */
/* bound (exact unless a Plus cancels its leading terms). It used to    */
/* count such a power as degree 0, and an unexpanded cubic              */
/* (81 + (z-13)^2)(z-1) then reported degree 1. Integrate`LinearRadicals*/
/* took it for a linear radicand and returned a wrong pseudo-elliptic   */
/* answer (v0.6190). Callers that need the exact degree must still pass */
/* expr_expand(e).                                                      */
int get_degree_poly(Expr* e, Expr* var) {
    if (!e) return 0;
    if (expr_eq(e, var)) return 1;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* head = e->data.function.head->data.symbol.name;
        if (head == SYM_Power && e->data.function.arg_count == 2) {
            Expr* k = e->data.function.args[1];
            if (expr_eq(e->data.function.args[0], var)) {
                if (k->type == EXPR_INTEGER) {
                    /* saturate: an int64 exponent past int (x^(2^40)) wrapped */
                    int64_t kk = k->data.integer;
                    return kk > INT32_MAX ? INT32_MAX : kk < INT32_MIN ? INT32_MIN : (int)kk;
                }
            } else if (k->type == EXPR_INTEGER && k->data.integer > 0 &&
                       k->data.integer <= 1000000) {
                int64_t d = (int64_t)k->data.integer *
                            get_degree_poly(e->data.function.args[0], var);
                return d > INT32_MAX ? INT32_MAX : (int)d;
            }
        } else if (head == SYM_Plus) {
            int max_deg = 0;
            for (size_t i = 0; i < e->data.function.arg_count; i++) {
                int d = get_degree_poly(e->data.function.args[i], var);
                if (d > max_deg) max_deg = d;
            }
            return max_deg;
        } else if (head == SYM_Times) {
            int64_t sum_deg = 0;              /* int64: no overflow of int terms */
            for (size_t i = 0; i < e->data.function.arg_count; i++) {
                sum_deg += get_degree_poly(e->data.function.args[i], var);
                if (sum_deg > INT32_MAX) sum_deg = INT32_MAX;
                if (sum_deg < INT32_MIN) sum_deg = INT32_MIN;
            }
            return (int)sum_deg;
        }
    }
    return 0;
}

/* Public coefficient extractor used across the polynomial code and    */
/* by external modules (facpoly.c, parfrac.c, simp.c, ...). The fast   */
/* path expands once and walks the result; the slow path defers to     */
/* the full Coefficient[] builtin via evaluate() so that compound      */
/* monomial targets (`x*y`, `Sin[x]^2`, ...) keep working.             */
Expr* get_coeff(Expr* e, Expr* var, int d) {
    if (var_is_atomic(var)) {
        Expr* expanded = expr_expand(e);
        if (expanded) {
            Expr* result = get_coeff_expanded(expanded, var, d);
            expr_free(expanded);
            return result;
        }
    }
    Expr* call = expr_new_function(expr_new_symbol(SYM_Coefficient),
                                   (Expr*[]){expr_copy(e), expr_copy(var), expr_new_integer(d)}, 3);
    Expr* res = evaluate(call);
    expr_free(call);
    return res;
}

/* True iff e is rational-like (Integer, BigInt, Rational[n,d]) or
 * Complex[r, i] with both components rational-like. Field elements of
 * Q or Q[i] qualify; algebraic non-field atoms like Sqrt[2] do not. */
/* A bare AlgebraicNumber[theta, coeffs] -- a canonical constant of ONE number
 * field, which Power[., -1] inverts exactly.  Deliberately not recursive and
 * not matched through Times/Plus: only a lone field constant is a unit here. */
static bool head_is_algebraicnumber(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_AlgebraicNumber
        && e->data.function.arg_count >= 1;
}

static bool is_rational_or_gaussian(const Expr* e) {
    if (!e) return false;
    if (is_rational_like((Expr*)e)) return true;
    if (e->type == EXPR_FUNCTION &&
        e->data.function.head &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Complex &&
        e->data.function.arg_count == 2) {
        return is_rational_like(e->data.function.args[0]) &&
               is_rational_like(e->data.function.args[1]);
    }
    return false;
}

#ifdef USE_FLINT
/* ---- Root objects as polynomial indeterminates ----
 *
 * A Root object is a number-field constant the evaluator never reduces
 * (Root[1 + #1 + #1^4 &, 1]^4 stays a fourth power), so wherever the classical
 * polynomial code meets one -- collect_variables does not enrol it -- it is in
 * effect computing in Q[r][x] with r an opaque indeterminate.  The RootLift
 * helpers make that ring explicit for FLINT: each distinct Root becomes a fresh
 * symbol, the computation runs over Q[syms, x], and the answer is mapped back.
 * Anything proved there is true in K = Q(r) as well (substitution is a ring
 * homomorphism); only relations of the minimal polynomial are invisible, which
 * can cost a cancellation but never invents one. */
typedef struct { Expr** atoms; Expr** syms; size_t n, cap; } RootLift;

static void root_lift_collect(RootLift* L, const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Root) {
        /* a Root's own interior (its Slot polynomial) is not entered */
        for (size_t i = 0; i < L->n; i++) if (expr_eq(L->atoms[i], (Expr*)e)) return;
        if (L->n == L->cap) {
            L->cap = L->cap ? L->cap * 2 : 4;
            L->atoms = realloc(L->atoms, sizeof(Expr*) * L->cap);
        }
        L->atoms[L->n++] = expr_copy((Expr*)e);
        return;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        root_lift_collect(L, e->data.function.args[i]);
}

/* Collect the Root objects of polys[0..np) and give each a fresh symbol (one
 * occurring in none of them).  L->n == 0 when there are none. */
static void root_lift_init(RootLift* L, Expr* const* polys, size_t np) {
    memset(L, 0, sizeof *L);
    for (size_t i = 0; i < np; i++) root_lift_collect(L, polys[i]);
    if (L->n == 0) return;
    L->syms = malloc(sizeof(Expr*) * L->n);
    char buf[48];
    int k = 0;
    for (size_t i = 0; i < L->n; i++) {
        bool clash;
        do {
            snprintf(buf, sizeof(buf), "$pc_rootgen%d$", k++);
            clash = false;
            for (size_t j = 0; j < np && !clash; j++)
                clash = walk_has_symbol_name(polys[j], buf);
        } while (clash);
        L->syms[i] = expr_new_symbol(buf);
    }
}

static void root_lift_clear(RootLift* L) {
    for (size_t i = 0; i < L->n; i++) { expr_free(L->atoms[i]); expr_free(L->syms[i]); }
    free(L->atoms); free(L->syms);
    memset(L, 0, sizeof *L);
}

/* Structural replace of from[i] by to[i] (no evaluation). */
static Expr* root_lift_subst(const Expr* e, Expr* const* from, Expr* const* to, size_t n) {
    for (size_t i = 0; i < n; i++) if (expr_eq((Expr*)e, from[i])) return expr_copy(to[i]);
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t m = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (m ? m : 1));
    for (size_t i = 0; i < m; i++) a[i] = root_lift_subst(e->data.function.args[i], from, to, n);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, m);
    free(a);
    return r;
}

/* e with Root -> symbol (forward) or symbol -> Root (back), expanded and
 * canonicalised (expr_expand alone can hand back an unevaluated Times[1, t]). */
static Expr* root_lift_map(const RootLift* L, const Expr* e, bool forward) {
    Expr* s = forward ? root_lift_subst(e, L->atoms, L->syms, L->n)
                      : root_lift_subst(e, L->syms, L->atoms, L->n);
    Expr* r = eval_and_free(expr_expand(s));
    expr_free(s);
    return r;
}

/* Does `e` mention any of the lift's symbols? */
static bool root_lift_mentions(const RootLift* L, Expr* e) {
    for (size_t i = 0; i < L->n; i++)
        if (walk_has_symbol_name(e, L->syms[i]->data.symbol.name)) return true;
    return false;
}

/* A / B computed exactly in Q[roots], or NULL (B carries no Root, B does not
 * divide A there, or a coefficient FLINT does not model).  The base case of
 * exact_poly_div below refuses every divisor that is not a rational/Gaussian
 * unit or an AlgebraicNumber, Root-carrying ones included, so Together/Cancel
 * could not divide d^2 by d for d = 1 + t + 4 r^3 + 4 t r^3: the leading
 * coefficients (1 + 4 r^3)^2 / (1 + 4 r^3) never divided.  Here the quotient
 * is COMPUTED (and certified by fmpq_mpoly_divides), not asserted, so the
 * symbolic-radical blow-up that refusal guards against cannot follow. */
static Expr* root_exact_div(Expr* A, Expr* B) {
    RootLift L;
    root_lift_init(&L, (Expr*[]){ A, B }, 2);
    Expr* out = NULL;
    if (L.n > 0) {
        Expr* Bs = root_lift_map(&L, B, true);
        if (root_lift_mentions(&L, Bs)) {
            Expr* As = root_lift_map(&L, A, true);
            Expr* q = flint_multivariate_divexact(As, Bs);
            if (q) { out = root_lift_map(&L, q, false); expr_free(q); }
            expr_free(As);
        }
        expr_free(Bs);
    }
    root_lift_clear(&L);
    return out;
}
#endif

/* Every radical in `e` is a rational power of a RATIONAL base (Sqrt[2],
 * 3^(2/3), (1/2)^(1/2)): no nested radical such as Sqrt[3/4 - 1/Sqrt[2]].  The
 * evaluator's product rules respell a nested radical (q^3 -> Sqrt[(..)/Sqrt[2]]
 * forms), so an inverse built from its powers would bring new atoms into the
 * basis the caller is working in; only flat radicals are handled. */
static bool radicals_unnested(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type != EXPR_INTEGER &&
        e->data.function.args[1]->type != EXPR_BIGINT)
        return is_rational_like(e->data.function.args[0]);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!radicals_unnested(e->data.function.args[i])) return false;
    return true;
}

#ifdef USE_FLINT
/* Does `e` mention a Root or AlgebraicNumber atom anywhere?  Those have their
 * own exact divisors (root_exact_div; the AlgebraicNumber unit test), and their
 * powers do not reduce structurally, so the radical inverse below would only
 * fail its certificate on them. */
static bool expr_has_root_or_algnum(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        (e->data.function.head->data.symbol.name == SYM_Root ||
         e->data.function.head->data.symbol.name == SYM_AlgebraicNumber))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (expr_has_root_or_algnum(e->data.function.args[i])) return true;
    return false;
}

/* The exact inverse of a NUMERIC algebraic constant B written in radicals
 * (Sqrt[2], 2^(1/3), 1 + Sqrt[2], I Sqrt[3] - 1, ...), as an expanded radical
 * expression -- or NULL to decline.
 *
 * With m(x) = c0 + c1 x + ... + cn x^n the minimal polynomial of B (c0 != 0,
 * since B != 0 and m is irreducible),
 *     1/B = -(c1 + c2 B + ... + cn B^(n-1)) / c0,
 * evaluated by Horner and expanded, so the radical arithmetic folds it into the
 * same canonical radical basis the polynomial code already works in
 * (1/(1 + Sqrt[2]) -> -1 + Sqrt[2]).  The candidate is CERTIFIED before it is
 * returned: B * Binv must expand to exactly 1.  Anything the radical arithmetic
 * does not fold structurally (a basis it cannot canonicalise) fails that check
 * and declines, so the caller never receives an asserted-but-unperformed
 * quotient -- the hazard that keeps a symbolic radical out of the unit test.
 *
 * Gated on a constant algebraic B (no free symbol: flint_qqbar_is_constant_
 * algebraic), carrying a numeric radical (expr_has_field_constant), with no
 * Root/AlgebraicNumber atom and no nested radical (radicals_unnested, on B
 * and on the inverse), and a minimal polynomial of degree <= 16. */
#define EPD_RADICAL_INV_MAX_DEG 16
static Expr* exact_radical_inverse(const Expr* B) {
    if (!expr_has_field_constant(B) || expr_has_root_or_algnum(B)) return NULL;
    if (!radicals_unnested(B)) return NULL;
    if (!flint_qqbar_is_constant_algebraic(B)) return NULL;
    Expr* mp = flint_qqbar_gen_minpoly_coeffs(B);
    if (!mp) return NULL;
    size_t len = mp->data.function.arg_count;           /* n + 1 coefficients */
    Expr* binv = NULL;
    if (len >= 2 && len - 1 <= EPD_RADICAL_INV_MAX_DEG &&
        !is_zero_poly(mp->data.function.args[0])) {
        Expr** c = mp->data.function.args;
        /* Horner: P = cn; P = P*B + ck for k = n-1 .. 1. */
        Expr* P = expr_copy(c[len - 1]);
        for (size_t k = len - 2; k >= 1; k--) {
            Expr* t = internal_times((Expr*[]){P, expr_copy((Expr*)B)}, 2);
            Expr* s = internal_plus((Expr*[]){t, expr_copy(c[k])}, 2);
            P = eval_and_free(expr_expand(s));
            expr_free(s);
        }
        Expr* scale = internal_times((Expr*[]){expr_new_integer(-1),
                          internal_power((Expr*[]){expr_copy(c[0]), expr_new_integer(-1)}, 2)}, 2);
        Expr* raw = internal_times((Expr*[]){scale, P}, 2);
        binv = eval_and_free(expr_expand(raw));
        expr_free(raw);
        /* Certificate: B * binv == 1 structurally, after expansion. */
        Expr* prod = internal_times((Expr*[]){expr_copy((Expr*)B), expr_copy(binv)}, 2);
        Expr* one = eval_and_free(expr_expand(prod));
        expr_free(prod);
        bool ok = one->type == EXPR_INTEGER && one->data.integer == 1 &&
                  radicals_unnested(binv);
        expr_free(one);
        if (!ok) { expr_free(binv); binv = NULL; }
    }
    expr_free(mp);
    return binv;
}
#endif

/* > 0 while the numeric-radical unit is off: inside the division of a
 * polynomial that carries a nested radical, a Together/Cancel of one, or the
 * linear-algebra divider (each below).
 * The base case of exact_poly_div and gcd_strip_radical_unit then keep their
 * old behaviour.  Registered with the TimeConstrained
 * unwind (poly_init). */
static int g_epd_radical_unit_off = 0;

/* The same gate for a whole Together / Cancel: their recursion multiplies
 * denominators back together through the evaluator, which respells a nested
 * radical in the product (4 Sqrt[2] (x - Sqrt[3/4 - 1/Sqrt[2]]) comes back in
 * Sqrt[(-4 + 3 Sqrt[2])/Sqrt[2]]), so while the expression being combined
 * carries one, the numeric-radical unit stays off and they keep their old
 * behaviour.  Returns the bump to hand back to exact_poly_div_nested_release. */
int exact_poly_div_nested_enter(const Expr* e) {
    int bump = radicals_unnested(e) ? 0 : 1;
    g_epd_radical_unit_off += bump;
    return bump;
}
void exact_poly_div_nested_release(int bump) { g_epd_radical_unit_off -= bump; }

/* The exact linear-algebra divider (src/linalg/util.c) keeps the old base case:
 * its entries are field elements already, a constant quotient is written
 * num/den there, and the rationalised inverse 1/(a + b Sqrt[d]) =
 * (a - b Sqrt[d])/(a^2 - d b^2) cancels catastrophically under machine N
 * whenever a + b Sqrt[d] is large (an exact SVD's vectors lost 3 digits). */
void exact_poly_div_radical_units_suspend(void) { g_epd_radical_unit_off++; }
void exact_poly_div_radical_units_resume(void)  { g_epd_radical_unit_off--; }

/* Returns Q such that A = B * Q exactly (in K[vars]); otherwise NULL. */
/* Used by `poly_gcd_internal` to extract primitive parts and to stage */
/* GCD candidate division. The base case (var_count == 0) reduces to   */
/* exact integer / rational division -- everything else recurses on    */
/* the leading-coefficient ring.                                       */
Expr* exact_poly_div(Expr* A, Expr* B, Expr** vars, size_t var_count) {
    if (expr_eq(A, B)) return expr_new_integer(1);
    if (var_count == 0) {
        if (is_zero_poly(B)) return NULL;

        /* B is the multiplicative identity: A/1 = A. Always exact for
         * any A, including non-field atoms like Sqrt[2]. */
        if (B->type == EXPR_INTEGER && B->data.integer == 1) {
            return expr_copy(A);
        }
        /* A is zero: 0/B = 0 always (B != 0 already checked). */
        if (A->type == EXPR_INTEGER && A->data.integer == 0) {
            return expr_new_integer(0);
        }

        if (A->type == EXPR_BIGINT && B->type == EXPR_BIGINT) {
            mpz_t a, b, r, rem;
            expr_to_mpz(A, a);
            expr_to_mpz(B, b);
            mpz_init(r);
            mpz_init(rem);
            mpz_tdiv_qr(r, rem, a, b);
            bool exact = (mpz_cmp_ui(rem, 0) == 0);
            mpz_clear(a); mpz_clear(b); mpz_clear(rem);
            if (exact) {
                Expr* res = expr_bigint_normalize(expr_new_bigint_from_mpz(r));
                mpz_clear(r);
                return res;
            }
            mpz_clear(r);
            // Fall through to rational quotient
        }

        /* Division by a nonzero rational (or Gaussian-rational) scalar is
         * exact in ANY Q(i)-algebra: such a B is a unit of the coefficient
         * field, so A/B = A·B^{-1} lands back in the working ring for EVERY
         * A — a plain rational, but also an algebraic atom like Sqrt[2] or a
         * whole Q[Sqrt2, Sqrt3, ...] coefficient. (B != 0 is guaranteed by
         * the is_zero_poly check above.) Keying on the DIVISOR is what lets a
         * non-monic divisor whose lower coefficients are algebraic divide
         * exactly, e.g. (4x^2-5)/(2x+Sqrt[5]): the leading-coefficient
         * recursion lands here to divide -2 Sqrt[5] by the rational 2.
         *
         * The converse — a NON-field divisor B (Sqrt[2], a symbolic radical,
         * ...) — is where a symbolic Times[A, 1/B] would be unsound: it
         * claims an exact division that need not exist in the polynomial ring
         * Q[Sqrt2, ...], and propagating it into the GCD/LCM machinery
         * triggers the multivariate Euclidean coefficient explosion (case-13
         * Together hang). Such a B is not rational_or_gaussian, so it still
         * returns NULL below. */
        /* An AlgebraicNumber divisor is a unit too, and for the same reason.
         * The paragraph above rules out a SYMBOLIC radical, where Times[A, 1/B]
         * would merely assert an exact division in Q[Sqrt2, ...] without
         * performing one -- B stays an opaque atom, the claim propagates into
         * the GCD machinery, and the multivariate Euclidean blow-up follows.
         * An AlgebraicNumber is the opposite: it is a canonical element of a
         * single number field with exact inversion already implemented, so the
         * quotient is COMPUTED rather than asserted --
         *     1/AlgebraicNumber[Sqrt[2], {0, 1}] -> AlgebraicNumber[Sqrt[2], {0, 1/2}]
         *     a (1/a) -> 1
         * -- and nothing opaque escapes.
         *
         * Rejecting it was what made Together DECLINE over a real quadratic
         * field: `Together[x (1/(1 + Sqrt[2] t) + 1/(1 - t))]` returned its own
         * argument uncombined, where the identical shape over Q or over Q(i)
         * combines, because Complex[q, q] passed this test and the number-field
         * constant did not.  Downstream that is not a cosmetic difference: the
         * special-function integrator's Can is a ZERO TEST, and an expression it
         * cannot combine is an expression it cannot decide, so the remainder
         * grows instead of cancelling (corpus #110: 81 -> 163 -> 703 -> 879
         * leaves, then the time budget).  It is also exactly why the sibling
         * case whose places lie over +-I was always fast. */
        if (is_rational_or_gaussian(B) || head_is_algebraicnumber(B)) {
            return internal_times((Expr*[]){expr_copy(A), internal_power((Expr*[]){expr_copy(B), expr_new_integer(-1)}, 2)}, 2);
        }
#ifdef USE_FLINT
        /* A NUMERIC radical divisor (Sqrt[2], 1 + Sqrt[2], 2^(1/3)) is a unit
         * of the number field it generates, exactly like the AlgebraicNumber
         * above -- what kept it out of the unit test is only that
         * Times[A, 1/B] would ASSERT the division with 1/(1 + Sqrt[2]) left
         * opaque.  exact_radical_inverse instead COMPUTES 1/B in the radical
         * basis (from B's minimal polynomial) and certifies B * (1/B) == 1, so
         * the quotient is a performed one.  A symbolic radical (Sqrt[a]) has a
         * free symbol and is not constant algebraic: it still declines.
         *
         * Refusing it left Together uncombined whenever two denominators share
         * a factor up to such a unit -- Sqrt[2] + 2 u = Sqrt[2] (1 + Sqrt[2] u):
         *     Together[b/(Sqrt[2] + 2 u) + a/(1 + Sqrt[2] u)]
         * PolynomialLCM is Sqrt[2] + 2 u, and the strict quotient
         * (Sqrt[2] + 2 u)/(1 + Sqrt[2] u) divides leading coefficients 2/Sqrt[2]:
         * this base case with B = Sqrt[2]. */
        /* Not inside the division of a polynomial carrying a nested radical
         * (g_epd_radical_unit_off): the radical products of the steps that follow
         * respell it (Sqrt[2] Sqrt[3/4 - 1/Sqrt[2]] -> Sqrt[(..)/Sqrt[2]]), so
         * the quotient would leave the caller's basis -- see radicals_unnested. */
        if (g_epd_radical_unit_off == 0 && radicals_unnested(A)) {
            Expr* binv = exact_radical_inverse(B);
            if (binv) {
                Expr* q = internal_times((Expr*[]){expr_copy(A), binv}, 2);
                Expr* qe = eval_and_free(expr_expand(q));
                expr_free(q);
                return qe;
            }
        }
        /* A Root-carrying divisor: divide exactly in Q[roots], computed and
         * certified (see root_exact_div). */
        return root_exact_div(A, B);
#else
        return NULL;
#endif
    }
    
    Expr* x = vars[var_count - 1];
    Expr* expandedA = expr_expand(A);
    Expr* expandedB = expr_expand(B);
    int degA = get_degree_poly(expandedA, x);
    int degB = get_degree_poly(expandedB, x);
    
    if (degA < degB || is_zero_poly(expandedB)) {
        expr_free(expandedA); expr_free(expandedB); return NULL;
    }
    int nested_bump = (!radicals_unnested(expandedA) || !radicals_unnested(expandedB)) ? 1 : 0;
    g_epd_radical_unit_off += nested_bump;
    
    Expr* Q = expr_new_integer(0);
    Expr* R = expandedA;
    /* expandedA / expandedB are already expanded; skip the redundant      */
    /* expr_expand inside get_coeff by calling the direct helper.          */
    Expr* lcB = get_coeff_expanded(expandedB, x, degB);

    /* Termination guard, identical in spirit to pseudo_rem's below. A genuine
     * exact division strictly decreases deg(R) in x every step (the leading term
     * cancels). Over algebraically-dependent generators (e.g. a Root[...] object
     * mis-treated as an independent variable, or Sqrt[u] alongside u) the leading
     * term never truly cancels -- get_coeff_expanded leaves a nonzero-looking
     * artifact -- so degR stalls and this loop spins forever re-running
     * together/cancel/expand on an ever-growing R. Break when degR fails to
     * strictly decrease; R is then non-zero and control falls to the
     * "not exactly divisible" return below (NULL), which every caller handles.
     * Inert for well-formed input (degR always strictly decreases there). */
    int prev_degR = -1;   /* -1 = no previous iteration yet */
    while (true) {
        int degR = get_degree_poly(R, x);

        if (degR < degB || is_zero_poly(R)) break;

        if (prev_degR >= 0 && degR >= prev_degR) break;
        prev_degR = degR;

        Expr* lcR = get_coeff_expanded(R, x, degR);
        int d = degR - degB;

        Expr* q_coeff = exact_poly_div(lcR, lcB, vars, var_count - 1);
        if (!q_coeff) {
            expr_free(lcR); break;
        }
        /* If the quotient coefficient is a pure integer/bigint, the      */
        /* subtraction below cannot introduce new fractions and we can    */
        /* skip the costly together()+cancel() unification.                */
        bool q_coeff_pure = (q_coeff->type == EXPR_INTEGER || q_coeff->type == EXPR_BIGINT);

        Expr* x_pow = internal_power((Expr*[]){expr_copy(x), expr_new_integer(d)}, 2);
        Expr* term = internal_times((Expr*[]){q_coeff, x_pow}, 2);

        Expr* new_Q = internal_plus((Expr*[]){expr_copy(Q), expr_copy(term)}, 2);
        expr_free(Q);
        Q = new_Q;

        Expr* term_B = internal_times((Expr*[]){term, expr_copy(expandedB)}, 2);
        Expr* neg_term_B = internal_times((Expr*[]){expr_new_integer(-1), term_B}, 2);
        Expr* diff = internal_plus((Expr*[]){expr_copy(R), neg_term_B}, 2);
        Expr* new_R;
        if (q_coeff_pure) {
            new_R = expr_expand(diff);
            expr_free(diff);
        } else {
            Expr* together = internal_together((Expr*[]){diff}, 1);
            Expr* cancelled = internal_cancel((Expr*[]){together}, 1);
            new_R = expr_expand(cancelled);
            expr_free(cancelled);
        }

        expr_free(R);
        R = new_R;
        expr_free(lcR);
    }
    expr_free(lcB);
    expr_free(expandedB);
    g_epd_radical_unit_off -= nested_bump;
    
    if (!is_zero_poly(R)) {
        expr_free(R); expr_free(Q); return NULL;
    }
    expr_free(R);
    return Q;
}

/* Subresultant-style pseudo-remainder used by the multivariate GCD     */
/* loop. Computes lc(B)^k * A mod B in the polynomial ring without     */
/* needing leading-coefficient division, so it stays inside the        */
/* coefficient ring (no rationals introduced) and works over symbolic  */
/* coefficients.                                                       */
static Expr* pseudo_rem(Expr* A, Expr* B, Expr* x) {
    Expr* R = expr_expand(A);
    Expr* expandedB = expr_expand(B);
    int degB = get_degree_poly(expandedB, x);
    /* expandedB is already expanded -- direct fast path is safe. */
    Expr* lcB = get_coeff_expanded(expandedB, x, degB);

    /* Termination guard. A well-formed pseudo-division step strictly
     * decreases the degree of R in the main variable x (the leading term
     * cancels). If it ever fails to strictly decrease, the input is not a
     * genuine polynomial in x over this generator set -- e.g. Factor over
     * algebraically-dependent radical generators such as Sqrt[u] and u,
     * where get_coeff_expanded cannot extract a true leading coefficient so
     * the leading term never cancels. In that case the classic loop spins
     * forever, re-expanding an ever-growing R (the Simplify[(x+Sqrt[u])
     * u^(-1/2)] hang). We break instead and hand the non-reduced R back: the
     * caller poly_gcd_internal has its own size/iteration budget and
     * terminates, so Factor returns the input unfactored. The guard is inert
     * for every well-formed input (degR always strictly decreases there). */
    int prev_degR = -1;   /* -1 = no previous iteration yet */
    while (true) {
        int degR = get_degree_poly(R, x);

        if (degR < degB || is_zero_poly(R)) break;

        if (prev_degR >= 0 && degR >= prev_degR) break;
        prev_degR = degR;

        Expr* lcR = get_coeff_expanded(R, x, degR);
        int d = degR - degB;
        
        Expr* t1 = internal_times((Expr*[]){expr_copy(lcB), R}, 2);
        Expr* x_pow = internal_power((Expr*[]){expr_copy(x), expr_new_integer(d)}, 2);
        Expr* t2 = internal_times((Expr*[]){lcR, x_pow, expr_copy(expandedB)}, 3);
        Expr* neg_t2 = internal_times((Expr*[]){expr_new_integer(-1), t2}, 2);
        Expr* diff = internal_plus((Expr*[]){t1, neg_t2}, 2);
        
        R = expr_expand(diff);
        expr_free(diff);
    }
    expr_free(lcB);
    expr_free(expandedB);
    return R;
}

/* True when every coefficient of `e` in the symbol x is a numeric quantity
 * (rationals, radicals, I, Root objects, Pi, ...: no free parameter), i.e. `e`
 * is built by Plus / Times / Power from x and x-free numeric quantities. */
static bool poly_coeffs_numeric(const Expr* e, const Expr* x) {
    if (expr_eq(e, x)) return true;
    if (e->type == EXPR_FUNCTION && (head_is(e, SYM_Plus) || head_is(e, SYM_Times) ||
                                     head_is(e, SYM_Power)) &&
        !rfq_free_of(e, x)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!poly_coeffs_numeric(e->data.function.args[i], x)) return false;
        return true;
    }
    return rfq_free_of(e, x) && expr_is_numeric_quantity(e);
}

/* Univariate polynomial long division of `p` by `q` in K[x] (K is the */
/* field generated by the symbolic coefficients). Writes the quotient  */
/* and remainder via the out parameters; both are NULL on failure      */
/* (e.g. divisor is zero). Used as the building block for both         */
/* PolynomialQuotient[] and PolynomialRemainder[].                     */
static void poly_div_rem(Expr* p, Expr* q, Expr* x, Expr** out_Q, Expr** out_R) {
    Expr* expandedA = expr_expand(p);
    Expr* expandedB = expr_expand(q);
    int degB = get_degree_poly(expandedB, x);

    if (is_zero_poly(expandedB)) {
        *out_Q = NULL;
        *out_R = NULL;
        expr_free(expandedA);
        expr_free(expandedB);
        return;
    }

    if (degB == 0) {
        Expr* invB = internal_power((Expr*[]){expr_copy(expandedB), expr_new_integer(-1)}, 2);
        *out_Q = internal_expand((Expr*[]){internal_times((Expr*[]){expr_copy(expandedA), invB}, 2)}, 1);
        *out_R = expr_new_integer(0);
        expr_free(expandedA);
        expr_free(expandedB);
        return;
    }

    Expr* Q = expr_new_integer(0);
    Expr* R = expandedA;
    /* Fast path: expandedB is already expanded -- skip the duplicate    */
    /* expr_expand inside get_coeff.                                     */
    Expr* lcB = get_coeff_expanded(expandedB, x, degB);

    /* A rational leading coefficient over constant algebraic coefficients
     * (rationals, radicals, I, Root objects -- no parameter): see the
     * coefficient-wise step below.  `field` decides exactly whether a
     * coefficient is zero, in the number field the coefficients' atoms
     * generate. */
    FlintAlgField* field = NULL;
    if (is_rational_like(lcB) && poly_coeffs_numeric(expandedA, x) &&
        poly_coeffs_numeric(expandedB, x)) {
        int degA = get_degree_poly(expandedA, x);
        if (degA >= degB) {
            size_t nc = (size_t)degA + (size_t)degB + 2;
            Expr** cs = malloc(sizeof(Expr*) * nc);
            size_t m = 0;
            for (int k = 0; k <= degA; k++) cs[m++] = get_coeff_expanded(expandedA, x, k);
            for (int k = 0; k <= degB; k++) cs[m++] = get_coeff_expanded(expandedB, x, k);
            field = flint_qqbar_alg_field_new(cs, m);
            for (size_t i = 0; i < m; i++) expr_free(cs[i]);
            free(cs);
        }
    }
    bool numeric_division = field != NULL;

    while (true) {
        int degR = get_degree_poly(R, x);
        if (degR < degB || is_zero_poly(R)) break;

        Expr* lcR = get_coeff_expanded(R, x, degR);
        int d = degR - degB;

        /* Compute the next quotient coefficient = lcR / lcB.             */
        /* `q_coeff_pure` tracks whether the coefficient is a pure        */
        /* integer / bigint -- in that case the subtraction step cannot   */
        /* introduce new fractions and we can skip the expensive          */
        /* together()+cancel() unification of denominators.                */
        Expr* q_coeff;
        bool q_coeff_pure = false;
        if (expr_eq(lcR, lcB)) {
            q_coeff = expr_new_integer(1);
            q_coeff_pure = true;
        } else if (lcR->type == EXPR_BIGINT && lcB->type == EXPR_BIGINT) {
            mpz_t a, b, r, rem;
            expr_to_mpz(lcR, a);
            expr_to_mpz(lcB, b);
            mpz_init(r);
            mpz_init(rem);
            mpz_tdiv_qr(r, rem, a, b);
            bool exact = (mpz_cmp_ui(rem, 0) == 0);
            mpz_clear(a); mpz_clear(b); mpz_clear(rem);
            if (exact) {
                q_coeff = expr_bigint_normalize(expr_new_bigint_from_mpz(r));
                mpz_clear(r);
                q_coeff_pure = true;
            } else {
                mpz_clear(r);
                Expr* lcB_inv = internal_power((Expr*[]){expr_copy(lcB), expr_new_integer(-1)}, 2);
                q_coeff = internal_times((Expr*[]){expr_copy(lcR), lcB_inv}, 2);
            }
        } else {
            Expr* lcB_inv = internal_power((Expr*[]){expr_copy(lcB), expr_new_integer(-1)}, 2);
            q_coeff = internal_times((Expr*[]){expr_copy(lcR), lcB_inv}, 2);
        }
        expr_free(lcR);

        Expr* x_pow = internal_power((Expr*[]){expr_copy(x), expr_new_integer(d)}, 2);
        Expr* term = internal_times((Expr*[]){expr_copy(q_coeff), x_pow}, 2);

        Expr* new_Q = internal_plus((Expr*[]){expr_copy(Q), expr_copy(term)}, 2);
        expr_free(Q);
        Q = new_Q;

        Expr* new_R;
        if (q_coeff_pure) {
            /* No new rational structure introduced; expand alone is      */
            /* enough to combine like terms.                              */
            Expr* term_B = internal_times((Expr*[]){term, expr_copy(expandedB)}, 2);
            Expr* neg_term_B = internal_times((Expr*[]){expr_new_integer(-1), term_B}, 2);
            Expr* diff = internal_plus((Expr*[]){expr_copy(R), neg_term_B}, 2);
            new_R = expr_expand(diff);
            expr_free(diff);
        } else {
            /* Symbolic / rational q_coeff: subtract COEFFICIENT-WISE in x.
             * The whole-polynomial Together/Cancel path is blind to
             * algebraic relations among nested radicals (e.g. the identity
             * Sqrt[6] = Sqrt[2] Sqrt[3] over a tower Q(Sqrt[2], Sqrt[3])),
             * so it can leave the leading coefficient lcR - q_coeff*lcB as
             * a nonzero-*looking* artifact even though it is 0 -- degR then
             * never drops and this loop spins forever.
             *
             * Instead build new_R = sum_{k<degR} (coeff_k(R) - q_coeff *
             * coeff_{k-d}(B)) x^k, simplifying each coefficient on its own
             * (where the radical relation *does* cancel), and drop the x^degR
             * term outright: it equals lcR - q_coeff*lcB = 0 by construction.
             * This guarantees a strict degree decrease each iteration. */
            expr_free(term);
            Expr* acc = expr_new_integer(0);
            for (int k = 0; k < degR; k++) {
                Expr* rc = get_coeff_expanded(R, x, k);
                Expr* contrib;
                int bk = k - d;
                if (bk >= 0 && bk <= degB) {
                    Expr* bc = get_coeff_expanded(expandedB, x, bk);
                    Expr* qb = internal_times((Expr*[]){expr_copy(q_coeff), bc}, 2);
                    Expr* negqb = internal_times((Expr*[]){expr_new_integer(-1), qb}, 2);
                    contrib = internal_plus((Expr*[]){rc, negqb}, 2);
                } else {
                    contrib = rc;
                }
                Expr* cc = NULL;
                if (numeric_division) {
                    /* q_coeff = lcR / lcB with lcB rational introduces no new
                     * denominator, so combining like terms is all the update
                     * needs; the strict degree drop comes from discarding the
                     * x^degR term, and a coefficient that is zero is found by
                     * the exact field test.  Together + Cancel of an algebraic
                     * CONSTANT is no zero test for a Root object (nothing
                     * reduces Root[..]^3) and multiplies the denominators out:
                     * with Root-rational coefficients each coefficient doubled
                     * in size at each step, and a degree-6 monic division
                     * (LeafCount 2724) did not finish in 60 s.  A coefficient
                     * this step does not touch is kept as it is; one the field
                     * cannot read takes the Together + Cancel step. */
                    Expr* ec = (bk >= 0 && bk <= degB) ? expr_expand(contrib) : expr_copy(contrib);
                    int z = is_zero_poly(ec) ? 1 : flint_qqbar_alg_field_is_zero(field, ec);
                    if (z >= 0) {
                        expr_free(contrib);
                        if (z == 1) { expr_free(ec); ec = expr_new_integer(0); }
                        cc = ec;
                    } else expr_free(ec);
                }
                if (!cc) {
                    /* Simplify this single coefficient so radical relations cancel. */
                    Expr* tg = internal_together((Expr*[]){contrib}, 1);
                    cc = internal_cancel((Expr*[]){tg}, 1);
                }
                if (!is_zero_poly(cc)) {
                    Expr* xk = internal_power((Expr*[]){expr_copy(x), expr_new_integer(k)}, 2);
                    Expr* term_k = internal_times((Expr*[]){cc, xk}, 2);
                    /* internal_plus takes ownership of acc; do not free it. */
                    acc = internal_plus((Expr*[]){acc, term_k}, 2);
                } else {
                    expr_free(cc);
                }
            }
            new_R = expr_expand(acc);
            expr_free(acc);
        }

        expr_free(q_coeff);
        expr_free(R);
        R = new_R;
    }
    expr_free(lcB);
    expr_free(expandedB);
    flint_qqbar_alg_field_free(field);

    *out_Q = Q;
    *out_R = R;
}

/* PolynomialQuotient[a, b, x, Extension -> α] /                        */
/* PolynomialRemainder[a, b, x, Extension -> α].                        */
/*                                                                      */
/* Lifts `a` and `b` into Q(α)[x] via qa_expr_to_qaupoly and runs       */
/* qaupoly_divrem.  Returns the quotient (which==0) or remainder        */
/* (which==1) rendered back as a Mathilda Expr, or NULL if the lift      */
/* fails (caller falls back to the standard Q-treats-α-as-opaque path). */
/*                                                                      */
/* Without this path, PolynomialQuotient[(x - Sqrt[2])(x + Sqrt[2]), …] */
/* runs poly_div_rem with multivariate Q[Sqrt[2], x] coefficients,      */
/* whose Together+Cancel reconciliation step inside the inner loop is   */
/* exponentially slow on hard inputs (the slow path that previously     */
/* stalled together_recursive_ext).                                      */
static Expr* polynomialdivrem_with_extension(Expr* p, Expr* q, Expr* x,
                                             const Expr* alpha, int which) {
    if (!alpha) return NULL;
    if (x->type != EXPR_SYMBOL) return NULL;

    Expr* alpha_render = NULL;
    QAExt* ext = qa_resolve_extension(alpha, &alpha_render);
    if (!ext) return NULL;

    QAUPoly* pp = qa_expr_to_qaupoly(p, x, alpha_render, ext);
    QAUPoly* qq = pp ? qa_expr_to_qaupoly(q, x, alpha_render, ext) : NULL;

    Expr* result = NULL;
    if (pp && qq && !qaupoly_is_zero(qq)) {
        QAUPoly* Q = NULL;
        QAUPoly* R = NULL;
        if (qaupoly_divrem(pp, qq, &Q, &R)) {
            QAUPoly* out = (which == 0) ? Q : R;
            if (qaupoly_is_zero(out)) {
                result = expr_new_integer(0);
            } else {
                result = qaupoly_to_expr_alpha(out, x->data.symbol.name,
                                               alpha_render);
            }
        }
        if (Q) qaupoly_free(Q);
        if (R) qaupoly_free(R);
    }

    if (pp) qaupoly_free(pp);
    if (qq) qaupoly_free(qq);
    if (alpha_render) expr_free(alpha_render);
    qaext_free(ext);
    return result;
}

#ifdef USE_FLINT
static int64_t poly_max_int_exponent(const Expr* e);   /* fwd: high-degree FLINT gate */
#endif

/* The registered defaults of the polynomial-division and GCD family
 * (options_builtin.c): spelled out, or written with :>, they must read as no
 * option at all.  The parsers below were written for Modulus -> p and
 * Extension -> a, so PolynomialGCD[p, q, Modulus -> 0] declined and
 * PolynomialGCD[p, q, Modulus :> 0] took the rule for a third polynomial (and
 * answered 1).  POLY_NORMALIZE_OPTIONS drops a default and rewrites :> as ->
 * before any of them runs (options.h, options_call_normalized). */
static const OptDefault POLY_OPT_DEFAULTS[] = {
    { "Extension", "None" }, { "Modulus", "0" },
};
static const OptDefault POLY_XGCD_OPT_DEFAULTS[] = { { "Modulus", "0" } };
#define POLY_NORMALIZE_OPTIONS(self, tab)                                           \
    do {                                                                            \
        bool handled_;                                                              \
        Expr* norm_ = options_call_normalized(res, self, tab,                       \
                                              sizeof(tab) / sizeof((tab)[0]),       \
                                              &handled_);                           \
        if (handled_) return norm_;                                                 \
    } while (0)

/* If the last argument of `res` is `Modulus -> m`, return m (borrowed, owned by
 * res) and set *base_argc to the number of leading non-option arguments; else
 * return NULL and leave *base_argc = arg_count. */
static Expr* poly_modulus_option(Expr* res, size_t* base_argc) {
    size_t n = res->data.function.arg_count;
    *base_argc = n;
    if (n == 0) return NULL;
    Expr* last = res->data.function.args[n - 1];
    if (last->type == EXPR_FUNCTION && last->data.function.head->type == EXPR_SYMBOL
        && last->data.function.head->data.symbol.name == SYM_Rule
        && last->data.function.arg_count == 2
        && last->data.function.args[0]->type == EXPR_SYMBOL
        && last->data.function.args[0]->data.symbol.name == SYM_Modulus) {
        *base_argc = n - 1;
        return last->data.function.args[1];
    }
    return NULL;
}

/* Classical F_p polynomial division fallback (used when FLINT is absent or the
 * modulus is not a word-size prime): reduce p and q modulo m, divide over Q,
 * then reduce quotient and remainder modulo m. Sound because polynomial
 * division introduces denominators only from lc(q), which is a unit modulo a
 * prime m (and, more generally, whenever gcd(lc(q mod m), m) = 1 -- the
 * rational-aware PolynomialMod then reduces every coefficient to an integer).
 * Returns {Q, R} (owned) or NULL. */
static Expr* poly_divrem_mod_classical(Expr* p, Expr* q, Expr* x, Expr* m) {
    Expr* pm = internal_polynomialmod((Expr*[]){expr_copy(p), expr_copy(m)}, 2);
    Expr* qm = internal_polynomialmod((Expr*[]){expr_copy(q), expr_copy(m)}, 2);
    if (is_zero_poly(qm)) { expr_free(pm); expr_free(qm); return NULL; }
    /* Division by q over Z/m needs lc(q) to be a unit there: modulo a
     * composite m a leading coefficient sharing a factor with m (2 x + 1
     * modulo 4) has no inverse, and dividing over Q would hand back
     * fractions that mean nothing modulo m (audit PolynomialQuotient#4). */
    {
        Expr* cl = internal_coefficientlist((Expr*[]){expr_copy(qm), expr_copy(x)}, 2);
        bool unit = false;
        if (cl && head_is(cl, SYM_List) && cl->data.function.arg_count > 0) {
            Expr* lc = cl->data.function.args[cl->data.function.arg_count - 1];
            if (expr_is_integer_like(lc)) {
                mpz_t a, b;
                mpz_inits(a, b, NULL);
                expr_to_mpz(lc, a);
                expr_to_mpz(m, b);
                mpz_gcd(a, a, b);
                unit = mpz_cmp_ui(a, 1) == 0;
                mpz_clears(a, b, NULL);
            }
        }
        if (cl) expr_free(cl);
        if (!unit) { expr_free(pm); expr_free(qm); return NULL; }
    }
    Expr *Q = NULL, *R = NULL;
    poly_div_rem(pm, qm, x, &Q, &R);
    expr_free(pm); expr_free(qm);
    if (!Q || !R) { if (Q) expr_free(Q); if (R) expr_free(R); return NULL; }
    Expr* Qm = internal_polynomialmod((Expr*[]){Q, expr_copy(m)}, 2);  /* consumes Q */
    Expr* Rm = internal_polynomialmod((Expr*[]){R, expr_copy(m)}, 2);  /* consumes R */
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){Qm, Rm}, 2);
}

/* Modular quotient/remainder dispatcher for PolynomialQuotient/Remainder/
 * QuotientRemainder under `Modulus -> m`. `which`: 0 -> {Q,R}, 1 -> Q, 2 -> R.
 * Tries the FLINT nmod_poly fast path (word-size prime m) then the classical
 * fallback. Returns the requested result (owned) or NULL to stay unevaluated. */
static Expr* poly_divrem_modulus(Expr* p, Expr* q, Expr* x, Expr* m, int which) {
    /* PolynomialQuotientRemainder#3: a bigint modulus goes to the classical
     * path (the FLINT nmod fast path is word-size only). */
    bool big = m->type == EXPR_BIGINT && mpz_cmp_ui(m->data.bigint, 1) > 0;
    if (!big && (m->type != EXPR_INTEGER || m->data.integer < 2)) return NULL;
    if (!big) {
        unsigned long pp = (unsigned long)m->data.integer;
        Expr* fr = flint_nmod_poly_divrem(p, q, x, pp, which);   /* NULL unless word-size prime */
        if (fr) return fr;
    }
    Expr* dr = poly_divrem_mod_classical(p, q, x, m);
    if (!dr) return NULL;
    if (which == 0) return dr;                               /* {Q, R} */
    Expr* out = expr_copy(dr->data.function.args[which - 1]); /* which==1 -> Q, 2 -> R */
    expr_free(dr);
    return out;
}

/* Evaluate head[args...] (the args are consumed). */
static Expr* pq_ev(const char* head, Expr** args, size_t n) {
    return eval_and_free(expr_new_function(expr_new_symbol(head), args, n));
}

/* Sum_k Expand[Together[c_k]] x^k for e a polynomial in x: each coefficient
 * over one common denominator, distributed -- the form the reference gives a
 * rational-dividend quotient and remainder in.  Consumes e. */
static Expr* pq_tidy_coeffs(Expr* e, Expr* x) {
    Expr* cl = pq_ev("CoefficientList", (Expr*[]){ e, expr_copy(x) }, 2);
    if (!head_is(cl, SYM_List)) return cl;            /* not expected: as is */
    size_t n = cl->data.function.arg_count;
    Expr** terms = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t k = 0; k < n; k++) {
        Expr* c = pq_ev("Together", (Expr*[]){ expr_copy(cl->data.function.args[k]) }, 1);
        c = pq_ev("Expand", (Expr*[]){ c }, 1);
        terms[k] = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
            c, expr_new_function(expr_new_symbol(SYM_Power),
                                 (Expr*[]){ expr_copy(x), expr_new_integer((int64_t)k) }, 2) }, 2);
    }
    expr_free(cl);
    Expr* out = pq_ev("Plus", terms, n);
    free(terms);
    return out;
}

/* Division of a RATIONAL function by a polynomial (issue #154).  The
 * reference extends PolynomialQuotient / PolynomialRemainder from p in K[x]
 * to p = N/Q in K(x): the remainder is the residue of p modulo d,
 *     R = N Q^-1 mod d,   deg R < deg d,
 * and the quotient is (p - R)/d, a rational function with denominator Q --
 * so p == quotient d + remainder still holds, with a polynomial remainder.
 * The reference (wolframscript, 2026-12-14):
 *     PolynomialQuotient[(x^5 + 1)/x, x^2 + 1, x]  ->  (1 - x + x^3)/x
 *     PolynomialRemainder[(x^5 + 1)/x, x^2 + 1, x] ->  1 - x
 *     PolynomialQuotient[1/(x + 2), x^2 + 1, x]    ->  1/(5 (2 + x))
 * Rubi divides (d + e x)^m Pq by a quadratic with m < 0 this way (rule
 * 1.2.1.7, guarded by c d^2 - b d e + a e^2 != 0, i.e. a unit Q).
 *
 * When Q and d share a factor g = gcd(Q, d) = s Q + t d, Q has no inverse
 * modulo d; the reference then reduces modulo d/g instead,
 *     R = (N s mod d/g) / g,   quotient = (p - R)/d,
 * a remainder that is rational too (reference: PolynomialQuotientRemainder of
 * 1/(x (x + 1)) by x (x + 2) is {1/(x (x + x^2)), -1/x}; of (x + 3)/(x + y)
 * by x^2 + x y it is {(x + y)^-2, 3/(x + y)}; 1/x by x gives {x^-2, 0}).  The
 * result is independent of the cofactor s chosen (s is fixed modulo d/g) and
 * of the scale of g.
 *
 * Fires only when N, Q and d are polynomials in the symbol x with exact
 * coefficients (an inexact one is PolynomialQuotient::poly in the reference
 * too).  `which`: 0 -> {quot, rem}, 1 -> quot, 2 -> rem.  Returns NULL to
 * decline. */
static Expr* polydiv_rational_dividend(Expr* p, Expr* d, Expr* x, int which) {
    if (x->type != EXPR_SYMBOL) return NULL;
    Expr* xv[1] = { x };
    if (is_polynomial(p, xv, 1) || !is_polynomial(d, xv, 1)) return NULL;
    if (is_zero_poly(d)) return NULL;                       /* division by 0 */
    if (internal_contains_inexact(p) || internal_contains_inexact(d)) return NULL;

    Expr* T = pq_ev("Together", (Expr*[]){ expr_copy(p) }, 1);
    Expr* N = pq_ev("Numerator", (Expr*[]){ expr_copy(T) }, 1);
    Expr* Q = pq_ev("Denominator", (Expr*[]){ T }, 1);
    Expr* result = NULL;
    Expr* eg = NULL;
    if (!is_polynomial(N, xv, 1) || !is_polynomial(Q, xv, 1) ||
        !contains_any_symbol_from(Q, x))
        goto done;

    /* s Q + t d == g with g free of x: Q^-1 = s/g modulo d. */
    eg = pq_ev("PolynomialExtendedGCD", (Expr*[]){ expr_copy(Q), expr_copy(d), expr_copy(x) }, 3);
    if (!head_is(eg, SYM_List) || eg->data.function.arg_count != 2) goto done;
    Expr* g = eg->data.function.args[0];
    Expr* st = eg->data.function.args[1];
    if (!head_is(st, SYM_List) || st->data.function.arg_count != 2) goto done;
    if (is_zero_poly(g)) goto done;
    Expr* s = st->data.function.args[0];

    if (contains_any_symbol_from(g, x)) {
        /* Shared factor: reduce modulo d/g (see the head comment). */
        Expr* d1 = pq_ev("PolynomialQuotient", (Expr*[]){ expr_copy(d), expr_copy(g), expr_copy(x) }, 3);
        if (!is_polynomial(d1, xv, 1)) { expr_free(d1); goto done; }
        Expr* Ns = pq_ev("Expand", (Expr*[]){ pq_ev("Times", (Expr*[]){ expr_copy(N), expr_copy(s) }, 2) }, 1);
        Expr* Rpp = pq_ev("PolynomialRemainder", (Expr*[]){ Ns, d1, expr_copy(x) }, 3);
        if (!is_polynomial(Rpp, xv, 1)) { expr_free(Rpp); goto done; }
        Expr* rem = pq_ev("Times", (Expr*[]){ pq_tidy_coeffs(Rpp, x),
            pq_ev("Power", (Expr*[]){ expr_copy(g), expr_new_integer(-1) }, 2) }, 2);
        Expr* quot = NULL;
        if (which != 2) {
            Expr* diff = pq_ev("Plus", (Expr*[]){ expr_copy(p),
                pq_ev("Times", (Expr*[]){ expr_new_integer(-1), expr_copy(rem) }, 2) }, 2);
            quot = pq_ev("Together", (Expr*[]){ pq_ev("Times", (Expr*[]){ diff,
                pq_ev("Power", (Expr*[]){ expr_copy(d), expr_new_integer(-1) }, 2) }, 2) }, 1);
        }
        if (which == 0)
            result = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ quot, rem }, 2);
        else if (which == 1) { result = quot; expr_free(rem); }
        else result = rem;
        goto done;
    }

    /* R' = N s mod d, so R = R'/g; and g N - R' Q is divisible by d. */
    Expr* Ns = pq_ev("Expand", (Expr*[]){ pq_ev("Times", (Expr*[]){ expr_copy(N), expr_copy(s) }, 2) }, 1);
    Expr* Rp = pq_ev("PolynomialRemainder", (Expr*[]){ Ns, expr_copy(d), expr_copy(x) }, 3);
    if (!is_polynomial(Rp, xv, 1)) { expr_free(Rp); goto done; }
    Expr* num = pq_ev("Expand", (Expr*[]){ pq_ev("Plus", (Expr*[]){
        pq_ev("Times", (Expr*[]){ expr_copy(g), expr_copy(N) }, 2),
        pq_ev("Times", (Expr*[]){ expr_new_integer(-1), expr_copy(Rp), expr_copy(Q) }, 3) }, 2) }, 1);
    Expr* Ap = pq_ev("PolynomialQuotient", (Expr*[]){ num, expr_copy(d), expr_copy(x) }, 3);
    if (!is_polynomial(Ap, xv, 1)) { expr_free(Rp); expr_free(Ap); goto done; }

    Expr* ginv = pq_ev("Power", (Expr*[]){ expr_copy(g), expr_new_integer(-1) }, 2);
    Expr* quot = NULL;
    Expr* rem = NULL;
    if (which != 2) {
        Expr* A = pq_tidy_coeffs(pq_ev("Times", (Expr*[]){ Ap, expr_copy(ginv) }, 2), x);
        quot = pq_ev("Times", (Expr*[]){ A, pq_ev("Power", (Expr*[]){ expr_copy(Q), expr_new_integer(-1) }, 2) }, 2);
    } else {
        expr_free(Ap);
    }
    if (which != 1)
        rem = pq_tidy_coeffs(pq_ev("Times", (Expr*[]){ Rp, expr_copy(ginv) }, 2), x);
    else
        expr_free(Rp);
    expr_free(ginv);
    if (which == 0)
        result = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ quot, rem }, 2);
    else
        result = (which == 1) ? quot : rem;

done:
    if (eg) expr_free(eg);
    expr_free(N);
    expr_free(Q);
    return result;
}

/* The rational-dividend arm for a plain 3-argument call (no Modulus /
 * Extension option); NULL otherwise or when it declines. */
static Expr* polydiv_rational_dispatch(Expr* res, int which) {
    if (res->data.function.arg_count != 3) return NULL;
    return polydiv_rational_dividend(res->data.function.args[0],
                                     res->data.function.args[1],
                                     res->data.function.args[2], which);
}

/* PolynomialQuotient[p, q, x] divides polynomials in x: a dividend or
 * divisor that is not one (x^2.5, 1/x + x^2, Sqrt[x], a List) is
 * PolynomialQuotient::poly and the call stays unevaluated, rather than having
 * its non-polynomial terms dropped (audit PolynomialQuotient#1-#3). */
static bool polyquot_args_polynomial(Expr* res) {
    /* User-level calls only: the summation and integration engines divide
     * expressions with opaque or radical coefficients in x (n^(3/2)
     * EulerPhi[n]^3, ...) through PolynomialQuotient and rely on reading
     * them as coefficients. */
    if (eval_builtin_depth() > 1) return true;
    Expr* x = res->data.function.args[2];
    if (x->type != EXPR_SYMBOL) return true;          /* a compound variable: as before */
    for (int k = 0; k < 2; k++) {
        Expr* e = res->data.function.args[k];
        if (!is_polynomial(e, &x, 1)) {
            char* es = expr_to_string(e);
            mth_message("PolynomialQuotient", "poly", "%s is not a polynomial.", es ? es : "");
            free(es);
            return false;
        }
    }
    return true;
}

Expr* builtin_polynomialquotient(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    POLY_NORMALIZE_OPTIONS(builtin_polynomialquotient, POLY_OPT_DEFAULTS);
    { Expr* rq = polydiv_rational_dispatch(res, 1); if (rq) return rq; }
    if (!polyquot_args_polynomial(res)) return NULL;

    /* Modulus -> m: quotient over F_p (A3). */
    {
        size_t base_argc;
        Expr* m = poly_modulus_option(res, &base_argc);
        if (m && base_argc == 3)
            return poly_divrem_modulus(res->data.function.args[0],
                                       res->data.function.args[1],
                                       res->data.function.args[2], m, 1);
    }

    /* Strip a trailing Extension -> α option, if any.  When the user
     * passed `Extension -> Automatic`, run extension_autodetect on the
     * two polynomial arguments (single-generator only — tier-1). */
    size_t poly_argc = res->data.function.arg_count;
    bool auto_flag = false;
    const Expr* alpha = extract_extension_option_full(res, &poly_argc, &auto_flag);
    if (poly_argc != 3) return NULL;

    Expr* p = res->data.function.args[0];
    Expr* q = res->data.function.args[1];
    Expr* x = res->data.function.args[2];

    Expr* alpha_auto = NULL;
    QATower* auto_tower = NULL;
    if (!alpha && auto_flag) {
        Expr* gen_args[2] = { p, q };
        auto_tower = extension_autodetect_args(gen_args, 2);
        if (auto_tower && auto_tower->n == 1) {
            alpha_auto = expr_copy(auto_tower->alpha_renders[0]);
            alpha = alpha_auto;
        }
    }

    if (alpha) {
        Expr* ext_result = polynomialdivrem_with_extension(p, q, x, alpha, 0);
        if (ext_result) {
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return ext_result;
        }
        /* Fall through to non-extension path on lift failure (e.g.
         * coefficients outside Q(α), unrecognised α, multivariate). */
        if (alpha_auto) { expr_free(alpha_auto); alpha_auto = NULL; }
        if (auto_tower) { qa_tower_free(auto_tower); auto_tower = NULL; }
    }

    if (!alpha) {                       /* dense univariate Q[x] on FLINT */
        Expr* dq = poly_dense_q_divrem(p, q, x, 1);
        if (dq) return dq;
    }
#ifdef USE_FLINT
    if (!alpha) {                       /* Q[x, y..], leading coefficient in x rational */
        Expr* mq = flint_multivariate_divrem_monic_lead(p, q, x, 1);
        if (mq) {
            if (auto_tower) qa_tower_free(auto_tower);
            return mq;
        }
    }
#endif
#ifdef USE_FLINT
    /* Parametric radical field Q(t..)(sqrt k): divide via gr_poly over
     * fmpz_mpoly_q (the classical poly_div_rem over radical rational-function
     * coefficients is slow — the integrator's partial-fraction step). */
    {
        Expr* dr = flint_parametric_field_divrem(p, q, x);
        if (dr && dr->type == EXPR_FUNCTION && dr->data.function.arg_count == 2) {
            Expr* quotient = expr_copy(dr->data.function.args[0]);
            expr_free(dr);
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return quotient;
        }
        if (dr) expr_free(dr);
    }
    /* Plain rational Q[x..]: EXACT division via FLINT for dense, high-degree
     * quotients (e.g. (x+2)^202 / (x+2)^102 during Risch integration), where the
     * classical pseudo-division below is seconds-slow with big coefficients.
     * Gated on high degree so ordinary low-degree quotients keep the classical
     * output form; only fires when q divides p exactly (the integrator's case). */
    if (poly_max_int_exponent(p) >= 32 || poly_max_int_exponent(q) >= 32) {
        Expr* fq = flint_multivariate_divexact(p, q);
        if (fq) {
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return fq;
        }
    }
#endif

    Expr *Q, *R;
    poly_div_rem(p, q, x, &Q, &R);
    if (!Q) return NULL;
    expr_free(R);
    Expr* expanded_Q = expr_expand(Q);
    expr_free(Q);
    return expanded_Q;
}

Expr* builtin_polynomialremainder(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    POLY_NORMALIZE_OPTIONS(builtin_polynomialremainder, POLY_OPT_DEFAULTS);
    { Expr* rr = polydiv_rational_dispatch(res, 2); if (rr) return rr; }

    /* Modulus -> m: remainder over F_p (A3). */
    {
        size_t base_argc;
        Expr* m = poly_modulus_option(res, &base_argc);
        if (m && base_argc == 3)
            return poly_divrem_modulus(res->data.function.args[0],
                                       res->data.function.args[1],
                                       res->data.function.args[2], m, 2);
    }

    /* Strip a trailing Extension -> α option, if any. */
    size_t poly_argc = res->data.function.arg_count;
    bool auto_flag = false;
    const Expr* alpha = extract_extension_option_full(res, &poly_argc, &auto_flag);
    if (poly_argc != 3) return NULL;

    Expr* p = res->data.function.args[0];
    Expr* q = res->data.function.args[1];
    Expr* x = res->data.function.args[2];

    Expr* alpha_auto = NULL;
    QATower* auto_tower = NULL;
    if (!alpha && auto_flag) {
        Expr* gen_args[2] = { p, q };
        auto_tower = extension_autodetect_args(gen_args, 2);
        if (auto_tower && auto_tower->n == 1) {
            alpha_auto = expr_copy(auto_tower->alpha_renders[0]);
            alpha = alpha_auto;
        }
    }

    if (alpha) {
        Expr* ext_result = polynomialdivrem_with_extension(p, q, x, alpha, 1);
        if (ext_result) {
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return ext_result;
        }
        if (alpha_auto) { expr_free(alpha_auto); alpha_auto = NULL; }
        if (auto_tower) { qa_tower_free(auto_tower); auto_tower = NULL; }
    }

    if (!alpha) {                       /* dense univariate Q[x] on FLINT */
        Expr* dr = poly_dense_q_divrem(p, q, x, 2);
        if (dr) return dr;
    }
#ifdef USE_FLINT
    if (!alpha) {                       /* Q[x, y..], leading coefficient in x rational */
        Expr* mq = flint_multivariate_divrem_monic_lead(p, q, x, 2);
        if (mq) {
            if (auto_tower) qa_tower_free(auto_tower);
            return mq;
        }
    }
#endif
#ifdef USE_FLINT
    {
        Expr* dr = flint_parametric_field_divrem(p, q, x);
        if (dr && dr->type == EXPR_FUNCTION && dr->data.function.arg_count == 2) {
            Expr* remainder = expr_copy(dr->data.function.args[1]);
            expr_free(dr);
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return remainder;
        }
        if (dr) expr_free(dr);
    }
    /* Plain rational Q[x..]: for dense, high-degree inputs the classical
     * pseudo-remainder below is seconds-slow (e.g. (x+2)^202 mod (x+2)^102
     * during Risch integration).  When FLINT proves q | p exactly, the
     * remainder is 0 — the integrator's case; otherwise fall through. */
    if (poly_max_int_exponent(p) >= 32 || poly_max_int_exponent(q) >= 32) {
        Expr* fq = flint_multivariate_divexact(p, q);
        if (fq) {                                  /* exact division => remainder 0 */
            expr_free(fq);
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return expr_new_integer(0);
        }
    }
#endif

    Expr *Q, *R;
    poly_div_rem(p, q, x, &Q, &R);
    if (!R) return NULL;
    expr_free(Q);
    return R;
}

/* PolynomialQuotientRemainder[p, q, x] returns {Q, R} such that          */
/* p == Q*q + R with deg(R) < deg(q).  Two-output companion to            */
/* PolynomialQuotient / PolynomialRemainder; required by the              */
/* BronsteinRational pipeline (ExtendedEuclidean).                         */
Expr* builtin_polynomialquotientremainder(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    POLY_NORMALIZE_OPTIONS(builtin_polynomialquotientremainder, POLY_OPT_DEFAULTS);
    { Expr* rqr = polydiv_rational_dispatch(res, 0); if (rqr) return rqr; }

    /* Modulus -> m: {quotient, remainder} over F_p (A3). */
    {
        size_t base_argc;
        Expr* m = poly_modulus_option(res, &base_argc);
        if (m && base_argc == 3)
            return poly_divrem_modulus(res->data.function.args[0],
                                       res->data.function.args[1],
                                       res->data.function.args[2], m, 0);
    }

    size_t poly_argc = res->data.function.arg_count;
    bool auto_flag = false;
    const Expr* alpha = extract_extension_option_full(res, &poly_argc, &auto_flag);
    if (poly_argc != 3) return NULL;

    Expr* p = res->data.function.args[0];
    Expr* q = res->data.function.args[1];
    Expr* x = res->data.function.args[2];

    Expr* alpha_auto = NULL;
    QATower* auto_tower = NULL;
    if (!alpha && auto_flag) {
        Expr* gen_args[2] = { p, q };
        auto_tower = extension_autodetect_args(gen_args, 2);
        if (auto_tower && auto_tower->n == 1) {
            alpha_auto = expr_copy(auto_tower->alpha_renders[0]);
            alpha = alpha_auto;
        }
    }

    if (alpha) {
        /* For the extension path we run the divrem twice -- the slow        */
        /* path keeps the implementation simple and still avoids the         */
        /* multivariate stall that the no-Extension path would trigger.     */
        Expr* qext = polynomialdivrem_with_extension(p, q, x, alpha, 0);
        Expr* rext = polynomialdivrem_with_extension(p, q, x, alpha, 1);
        if (qext && rext) {
            Expr* list = expr_new_function(expr_new_symbol(SYM_List),
                                           (Expr*[]){qext, rext}, 2);
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return list;
        }
        if (qext) expr_free(qext);
        if (rext) expr_free(rext);
        if (alpha_auto) { expr_free(alpha_auto); alpha_auto = NULL; }
        if (auto_tower) { qa_tower_free(auto_tower); auto_tower = NULL; }
        /* Fall through to plain path on lift failure. */
    }

    if (!alpha) {                       /* dense univariate Q[x] on FLINT */
        Expr* dqr = poly_dense_q_divrem(p, q, x, 0);
        if (dqr) return dqr;
    }
#ifdef USE_FLINT
    if (!alpha) {                       /* Q[x, y..], leading coefficient in x rational */
        Expr* mq = flint_multivariate_divrem_monic_lead(p, q, x, 0);
        if (mq) {
            if (auto_tower) qa_tower_free(auto_tower);
            return mq;
        }
    }
#endif

    /* PolynomialQuotientRemainder#1: terms of p that are not polynomial in x
     * (1/x, Sqrt[x]) were silently dropped by the division, breaking
     * p == Q q + R.  Divide the polynomial part and carry the rest into the
     * remainder unchanged, as a term like x^2.5 already was; a divisor that is
     * not a polynomial in x leaves the call unevaluated. */
    Expr* p_rest = NULL;
    Expr* p_poly_owned = NULL;
    {
        Expr* xv[1] = { x };
        Expr* qe = expr_expand(q);
        bool q_ok = is_polynomial(qe, xv, 1);
        expr_free(qe);
        if (!q_ok) return NULL;
        Expr* pe = expr_expand(p);
        if (!is_polynomial(pe, xv, 1)) {
            bool sum = head_is(pe, SYM_Plus);
            size_t nt = sum ? pe->data.function.arg_count : 1;
            Expr** pa = malloc(sizeof(Expr*) * (nt ? nt : 1));
            Expr** na = malloc(sizeof(Expr*) * (nt ? nt : 1));
            size_t npa = 0, nna = 0;
            for (size_t i = 0; i < nt; i++) {
                Expr* t = sum ? pe->data.function.args[i] : pe;
                if (is_polynomial(t, xv, 1)) pa[npa++] = expr_copy(t);
                else na[nna++] = expr_copy(t);
            }
            p_poly_owned = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), pa, npa));
            p_rest = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), na, nna));
            free(pa); free(na);
            p = p_poly_owned;
        }
        expr_free(pe);
    }

    Expr *Q, *R;
    poly_div_rem(p, q, x, &Q, &R);
    if (p_poly_owned) expr_free(p_poly_owned);
    if (!Q || !R) {
        if (Q) expr_free(Q);
        if (R) expr_free(R);
        if (p_rest) expr_free(p_rest);
        return NULL;
    }
    if (p_rest)
        R = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                                            (Expr*[]){ R, p_rest }, 2));
    Expr* expanded_Q = expr_expand(Q);
    expr_free(Q);
    Expr* list = expr_new_function(expr_new_symbol(SYM_List),
                                   (Expr*[]){expanded_Q, R}, 2);
    return list;
}

/* SubresultantPolynomialRemainders[a, b, x] returns the polynomial-       */
/* remainder chain {a, b, R_2, R_3, ...} in K(coeffs)[x], iterating         */
/* pseudo-remainder until a constant or zero remainder is reached.          */
/*                                                                          */
/* Note: this is *not* the Lazard-scaled subresultant chain.  For the      */
/* BronsteinRational / Lazard-Rioboo-Trager use case the algorithm only     */
/* consumes (i) the degree of each chain element in x and (ii) the         */
/* primitive part (in the auxiliary variable t) of each element.  Both      */
/* properties are invariant under content scaling, so the simpler          */
/* pseudo-rem chain is a correct substrate without the Lazard arithmetic.  */
Expr* builtin_subresultantpolynomialremainders(Expr* res) {
    { Expr* mr = subres_modulus_apply(res, builtin_subresultantpolynomialremainders, true); if (mr) return mr; }
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;

    Expr* A = res->data.function.args[0];
    Expr* B = res->data.function.args[1];
    Expr* x = res->data.function.args[2];

    if (x->type != EXPR_SYMBOL) return NULL;

    /* Both arguments must be polynomials in x: x^2 + 1/x or a list gave a
     * meaningless chain (audit SubresultantPolynomialRemainders#1). */
    for (int k = 0; k < 2; k++) {
        Expr* q = eval_and_free(expr_new_function(expr_new_symbol(SYM_PolynomialQ),
                      (Expr*[]){ expr_copy(k ? B : A), expr_copy(x) }, 2));
        bool poly = q && q->type == EXPR_SYMBOL && q->data.symbol.name == SYM_True;
        if (q) expr_free(q);
        if (!poly) {
            char* ps = expr_to_string(k ? B : A);
            mth_message("SubresultantPolynomialRemainders", "npoly",
                        "%s is not a polynomial.", ps ? ps : "?");
            free(ps);
            return NULL;
        }
    }

    Expr* a0 = expr_expand(A);
    Expr* b0 = expr_expand(B);

    /* Ensure deg(a0) >= deg(b0) per the standard chain orientation.
     * Mathematica's SubresultantPolynomialRemainders documents that the
     * first argument has higher degree; if not, swap so the chain
     * starts properly. */
    int dA = get_degree_poly(a0, x);
    int dB = get_degree_poly(b0, x);
    if (dA < dB) {
        Expr* t = a0; a0 = b0; b0 = t;
    }

    size_t cap = 8, n = 0;
    Expr** chain = (Expr**)malloc(sizeof(Expr*) * cap);
    chain[n++] = a0;
    chain[n++] = b0;

    while (true) {
        Expr* prev = chain[n - 2];
        Expr* cur  = chain[n - 1];
        if (is_zero_poly(cur)) break;
        int dcur = get_degree_poly(cur, x);
        if (dcur <= 0) break;
        Expr* r = pseudo_rem(prev, cur, x);
        if (is_zero_poly(r)) { expr_free(r); break; }
        /* A valid subresultant chain has strictly-decreasing degree in x. If
         * pseudo_rem handed back a non-reducing remainder (a degenerate input
         * such as a "polynomial" over dependent radical generators, where its
         * own termination guard tripped), stop with the chain built so far
         * rather than spin this loop. Inert for every well-formed input. */
        if (get_degree_poly(r, x) >= dcur) { expr_free(r); break; }
        if (n >= cap) { cap *= 2; chain = (Expr**)realloc(chain, sizeof(Expr*) * cap); }
        chain[n++] = r;
    }

    Expr* list = expr_new_function(expr_new_symbol(SYM_List), chain, n);
    free(chain);
    return list;
}

Expr* poly_gcd_internal(Expr* A, Expr* B, Expr** vars, size_t var_count);

/* The polynomial content -- the GCD of A's coefficients with respect  */
/* to the highest-indexed variable in `vars`. Bulk-extracts every       */
/* coefficient in a single pass over the expanded terms (much faster    */
/* than asking get_coeff for each degree, which would re-walk the       */
/* whole polynomial each time).                                         */
Expr* poly_content(Expr* A, Expr** vars, size_t var_count) {
    if (var_count == 0) return expr_copy(A);
    Expr* x = vars[var_count - 1];
    Expr* expandedA = expr_expand(A);
    int degA = get_degree_poly(expandedA, x);

    Expr** coeffs = NULL;
    bool bulk = (degA >= 0) && get_all_coeffs_expanded(expandedA, x, degA, &coeffs);

    Expr* g = expr_new_integer(0);
    for (int i = 0; i <= degA; i++) {
        Expr* c = bulk ? coeffs[i] : get_coeff_expanded(expandedA, x, i);
        if (!is_zero_poly(c)) {
            if (is_zero_poly(g)) {
                expr_free(g);
                g = c;
            } else {
                Expr* new_g = poly_gcd_internal(g, c, vars, var_count - 1);
                expr_free(g);
                expr_free(c);
                g = new_g;
            }
        } else {
            expr_free(c);
        }
    }
    free(coeffs);
    expr_free(expandedA);
    if (is_zero_poly(g)) {
        expr_free(g); return expr_new_integer(0);
    }
    return g;
}

/* Integer content of an EXPANDED polynomial, computed in GMP: the gcd of
 * the integer coefficients of its terms.  Writes 0 to `out` (meaning "do
 * not normalise") when some term carries a non-integer numeric coefficient
 * (rational, complex, real), since its content is then not an integer.
 * Used by poly_gcd_internal: the generic content path (poly_content) reads
 * integer content through a machine-integer helper that reports 1 for any
 * coefficient beyond 64 bits, so without this the pseudo-remainder chain
 * kept its entire integer content and the answer's coefficients exploded. */
static void gcd_integer_content(const Expr* P, mpz_t out) {
    mpz_set_ui(out, 0);
    size_t n = 1;
    const Expr* const* terms = &P;
    if (P->type == EXPR_FUNCTION && P->data.function.head->type == EXPR_SYMBOL &&
        P->data.function.head->data.symbol.name == SYM_Plus) {
        n = P->data.function.arg_count;
        terms = (const Expr* const*)P->data.function.args;
    }
    mpz_t c; mpz_init(c);
    for (size_t i = 0; i < n; i++) {
        const Expr* t = terms[i];
        const Expr* num = NULL;
        if (t->type == EXPR_INTEGER || t->type == EXPR_BIGINT) num = t;
        else if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
                 t->data.function.head->data.symbol.name == SYM_Times &&
                 t->data.function.arg_count > 0) {
            const Expr* a0 = t->data.function.args[0];
            if (a0->type == EXPR_INTEGER || a0->type == EXPR_BIGINT) num = a0;
            else if (a0->type == EXPR_REAL || is_rational_like((Expr*)a0) ||
                     (a0->type == EXPR_FUNCTION && a0->data.function.head->type == EXPR_SYMBOL &&
                      a0->data.function.head->data.symbol.name == SYM_Complex)) {
                mpz_set_ui(out, 0); mpz_clear(c); return;     /* non-integer coefficient */
            }
        } else if (t->type == EXPR_REAL || is_rational_like((Expr*)t) ||
                   (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
                    t->data.function.head->data.symbol.name == SYM_Complex)) {
            mpz_set_ui(out, 0); mpz_clear(c); return;
        }
        if (num) { expr_to_mpz(num, c); mpz_gcd(out, out, c); }
        else mpz_set_ui(out, 1);                              /* coefficient 1 */
        if (mpz_cmp_ui(out, 1) == 0) break;
    }
    mpz_clear(c);
}

/* P (expanded) divided by its GMP integer content; a fresh expression.
 * P itself (copied) when the content is 0 or 1. */
static Expr* gcd_strip_integer_content(Expr* P) {
    mpz_t g; mpz_init(g);
    gcd_integer_content(P, g);
    Expr* r;
    if (mpz_cmp_ui(g, 1) <= 0) {
        r = expr_copy(P);
    } else {
        int64_t gv;
        Expr* ge = expr_mpz_get_int64(g, &gv) ? expr_new_integer(gv)
                                              : expr_new_bigint_from_mpz(g);
        Expr* inv = internal_power((Expr*[]){ge, expr_new_integer(-1)}, 2);
        Expr* t = internal_times((Expr*[]){inv, expr_copy(P)}, 2);
        r = expr_expand(t);
        expr_free(t);
    }
    mpz_clear(g);
    return r;
}

#ifdef USE_FLINT
/* ---- Root coefficients: the content of a univariate gcd ----
 *
 * With Root coefficients (see RootLift above) the univariate PRS below runs
 * over the fraction field Q(r)[x], so its answer is right only up to a
 * CONTENT in Q[r], which get_int_content (integer content only) never strips;
 * yet every consumer of the answer -- PolynomialLCM's A B / g, Together's and
 * Cancel's exact divide-back -- divides in Q[r][x]:
 *
 *     gcd((1 + t)^2, (1 + 4 r^3)(1 + t))  came back as  (1 + 4 r^3)(1 + t).
 *
 * In K = Q(r) that is a right gcd (1 + 4 r^3 is a unit), but in Q[r][x] it
 * does not divide (1 + t)^2, so the LCM came back as (1 + t)^2, the strict
 * divide-back in together_recursive failed, and Together left
 * 1/(1 + 2 t + t^2) + 1/(1 + t + 4 r^3 + 4 t r^3) uncombined (gap G-core-6).
 *
 * gcd_root_content_fix re-associates U to the gcd in Q[r][x] itself, by Gauss's
 * lemma gcd(cont A, cont B) * pp(U), the contents taken over Q[r] (FLINT).
 * That is still an associate of U over K (each content divides a nonzero
 * leading coefficient, so its image in K is nonzero): nothing changes for a
 * consumer working over K. */

/* The content over Q[syms] of P (expanded, polynomial in x): the FLINT gcd of
 * its x-coefficients, up to a rational factor -- 1 as soon as a coefficient is
 * free of the syms (the integer content is the caller's business).  NULL when
 * FLINT declines a coefficient. */
static Expr* root_content(const RootLift* L, Expr* P, Expr* x) {
    int d = get_degree_poly(P, x);
    Expr* c = NULL;
    for (int k = 0; k <= d; k++) {
        Expr* ck = get_coeff(P, x, k);
        if (is_zero_poly(ck)) { expr_free(ck); continue; }
        if (!root_lift_mentions(L, ck)) {
            expr_free(ck);
            if (c) expr_free(c);
            return expr_new_integer(1);
        }
        if (!c) { c = ck; continue; }
        Expr* g = flint_multivariate_gcd_normalized(c, ck);
        expr_free(c); expr_free(ck);
        if (!g) return NULL;
        c = g;
    }
    return c;
}

/* U (the PRS answer for gcd(A, B), univariate in x, integer content already
 * stripped) re-associated to the gcd in Q[roots][x] -- see the note above.  A
 * fresh expression; U itself (copied) when no Root content is involved or any
 * step declines. */
static Expr* gcd_root_content_fix(Expr* U, Expr* A, Expr* B, Expr* x) {
    RootLift L;
    root_lift_init(&L, (Expr*[]){ A, B, U }, 3);
    if (L.n == 0) { root_lift_clear(&L); return expr_copy(U); }
    Expr* out = NULL;
    Expr* Us = root_lift_map(&L, U, true);
    Expr* As = root_lift_map(&L, A, true);
    Expr* Bs = root_lift_map(&L, B, true);
    Expr* cU = get_degree_poly(Us, x) >= 1 ? root_content(&L, Us, x) : NULL;
    Expr* cA = cU ? root_content(&L, As, x) : NULL;
    Expr* cB = cA ? root_content(&L, Bs, x) : NULL;
    Expr* cG = cB ? flint_multivariate_gcd_normalized(cA, cB) : NULL;
    if (cG) {
        /* the integer content is contGCD's, multiplied in by the caller */
        Expr* cGp = gcd_strip_integer_content(cG);
        expr_free(cG);
        cG = cGp;
    }
    /* only when a Root content is actually involved: otherwise U stands */
    if (cG && (root_lift_mentions(&L, cU) || root_lift_mentions(&L, cG))) {
        Expr* V = flint_multivariate_divexact(Us, cU);       /* pp(U) */
        if (V) {
            Expr* W = internal_times((Expr*[]){ cG, V }, 2);
            cG = NULL;                                       /* consumed */
            out = root_lift_map(&L, W, false);
            expr_free(W);
        }
    }
    if (cG) expr_free(cG);
    if (cU) expr_free(cU);
    if (cA) expr_free(cA);
    if (cB) expr_free(cB);
    expr_free(Us); expr_free(As); expr_free(Bs);
    root_lift_clear(&L);
    return out ? out : expr_copy(U);
}
#endif

#ifdef USE_FLINT
/* U (a PRS gcd, expanded, polynomial in x) with a spurious radical unit
 * removed.  Over K = Q(Sqrt[2], ...) the PRS determines the gcd only up to a
 * unit of K that integer content stripping cannot see, so a gcd that is really
 * in Q[vars] can come back as (1 - Sqrt[2]) (1 + u).  Harmless while the
 * coefficient-ring division refused numeric radicals (the divide-back just
 * failed); once exact_poly_div performs it, that unit would be carried into
 * every LCM and Together denominator built from the gcd.  If dividing U by its
 * leading or its trailing x-coefficient -- a numeric algebraic constant,
 * inverted exactly by exact_radical_inverse -- leaves no algebraic constant
 * at all, the rescaled polynomial is returned; if both ends are non-rational
 * constants, U is rescaled to trailing coefficient 1.  Either way the result is
 * an associate of U over K, so nothing changes for a consumer working over K.
 * Otherwise (an end is rational, or not a constant) U is kept as is.  Always a
 * fresh expression. */
static Expr* gcd_strip_radical_unit(Expr* U, Expr* x) {
    int deg = get_degree_poly(U, x);
    if (deg < 0) return expr_copy(U);
    int lo = 0;
    for (; lo < deg; lo++) {
        Expr* c = get_coeff(U, x, lo);
        bool z = is_zero_poly(c);
        expr_free(c);
        if (!z) break;
    }
    /* binv[0] = 1/lc, binv[1] = 1/tc, each NULL unless that coefficient is a
     * non-rational numeric algebraic constant. */
    Expr* binv[2] = { NULL, NULL };
    int degs[2] = { deg, lo };
    for (int k = 0; k < 2; k++) {
        Expr* c = get_coeff(U, x, degs[k]);
        binv[k] = exact_radical_inverse(c);
        expr_free(c);
    }
    Expr* out = NULL;
    for (int k = 0; k < 2 && !out; k++) {
        if (!binv[k]) continue;
        Expr* t = internal_times((Expr*[]){ expr_copy(U), expr_copy(binv[k]) }, 2);
        Expr* V = eval_and_free(expr_expand(t));
        expr_free(t);
        if (!expr_has_field_constant(V)) out = V;
        else expr_free(V);
    }
    /* Neither end rational: the unit is certainly not the input's, so pin the
     * associate with constant (lowest) coefficient 1 -- the "1 + Sqrt[2] u"
     * spelling the denominators are written in -- rather than carry
     * (3 - 2 Sqrt[2]) (1 + Sqrt[2] u). */
    if (!out && binv[0] && binv[1]) {
        Expr* t = internal_times((Expr*[]){ expr_copy(U), expr_copy(binv[1]) }, 2);
        out = eval_and_free(expr_expand(t));
        expr_free(t);
    }
    if (binv[0]) expr_free(binv[0]);
    if (binv[1]) expr_free(binv[1]);
    return out ? out : expr_copy(U);
}
#endif

/* Recursive multivariate gcd(A, B). `vars[k-1]` is the main variable; */
/* coefficient gcds in K[vars[0..k-2]] are obtained by recursive       */
/* descent. Outline:                                                   */
/*    A = cont(A) * pp(A)                                              */
/*    B = cont(B) * pp(B)                                              */
/*    g_cont = gcd(cont(A), cont(B))           (one variable smaller)  */
/*    g_pp   = result of pseudo-remainder reduction on pp(A), pp(B)    */
/*    return g_cont * g_pp                                             */
/* The leading coefficient is then sign-normalised so the result has   */
/* a positive lead.                                                    */
Expr* poly_gcd_internal(Expr* A, Expr* B, Expr** vars, size_t var_count) {
    if (is_zero_poly(A)) return expr_expand(B);
    if (is_zero_poly(B)) return expr_expand(A);

    if (var_count == 0) {
        return my_number_gcd(A, B);
    }

#ifdef USE_FLINT
    /* FLINT fmpq_mpoly_gcd fast path for genuine rational-coefficient inputs.
     * The classical pseudo-remainder sequence below carries int64/bignum
     * coefficients whose pseudo-division growth overflows or trips the size
     * budget on dense, large-coefficient polynomials (e.g. the expanded
     * (x+2)^40 that Together/Cancel produce during Risch integration), silently
     * returning only the content GCD.  FLINT computes the exact GCD with no
     * such blow-up.  It declines (NULL) for parametric / algebraic coefficient
     * rings it does not model, falling through to the classical path — and the
     * caller's structural base-product-list pass already handles factored
     * inputs before reaching here, so this only intercepts the expanded case.
     * Both paths return expr_expand'd, positive-leading-coefficient output. */
    {
        Expr* fg = flint_multivariate_gcd_normalized(A, B);
        if (fg) return fg;
    }
    /* Number-field coefficients (radicals, Root objects, AlgebraicNumber): the
     * PRS below computes its content with get_int_content, which is INTEGER
     * content — a coefficient in K contributes 1, so both operands stay
     * non-primitive over K and the first pseudo-remainder lc(B)*A - lc(A)*B
     * vanishes identically whenever they share a factor and agree in degree.
     * The loop then returns the SECOND OPERAND, which is not a common divisor
     * (MATHILDA_DIVERGENCES A26).  flint_field_gcd is the certified answer; it
     * declines instantly when no algebraic constant is present, so a plain
     * rational input pays only the scan.  Placed here rather than only in
     * builtin_polynomialgcd so Factor, SquareFreeQ, FactorTerms and
     * PolynomialLCM — which call poly_gcd_internal directly — are covered too. */
    {
        Expr* fg = flint_field_gcd(A, B);
        if (fg) return fg;
    }
#endif

    /* Univariate over Z: the GMP subresultant gcd (zupoly_gcd) is exact,
     * primitive up to the gcd of the integer contents, and has positive
     * leading coefficient -- the same normal form as the PRS below, without
     * its coefficient growth. */
    if (var_count == 1) {
        ZUPoly* za = expr_to_zupoly(A, vars[0]);
        ZUPoly* zb = za ? expr_to_zupoly(B, vars[0]) : NULL;
        if (za && zb) {
            ZUPoly* zg = zupoly_gcd(za, zb);
            Expr* r = zupoly_to_expr(zg, vars[0]);
            zupoly_free(za); zupoly_free(zb); zupoly_free(zg);
            Expr* re = expr_expand(r);
            expr_free(r);
            return re;
        }
        if (za) zupoly_free(za);
        if (zb) zupoly_free(zb);
    }

    /* Whether the PRS below needs its answer checked before it is trusted: see
     * the post-check at the end of this function. */
    bool verify_result = (var_count > 1 &&
                          (expr_has_field_constant(A) || expr_has_field_constant(B)));

    Expr* x = vars[var_count - 1];

    Expr* contA = poly_content(A, vars, var_count);
    Expr* ppA = exact_poly_div(A, contA, vars, var_count);
    if (!ppA) ppA = expr_expand(A);

    Expr* contB = poly_content(B, vars, var_count);
    Expr* ppB = exact_poly_div(B, contB, vars, var_count);
    if (!ppB) ppB = expr_expand(B);

    Expr* contGCD = poly_gcd_internal(contA, contB, vars, var_count - 1);
    expr_free(contA); expr_free(contB);

    Expr* U = ppA;
    Expr* V = ppB;

    if (get_degree_poly(U, x) < get_degree_poly(V, x)) {
        Expr* tmp = U; U = V; V = tmp;
    }

    /* Size budget: pseudo-remainder coefficients in the multivariate
     * Euclidean step can grow exponentially when the coefficient ring
     * has many algebraic generators (e.g. Q[a, Sqrt[3], Sqrt[5], ...]
     * coming from a multi-radical denominator). Bail out when an
     * intermediate U or V exceeds the budget — returning the trivial
     * GCD `contGCD` (the content GCD of the inputs) is sound: the GCD
     * is always a divisor of the true GCD, and missing a cancellation
     * is a correctness-preserving pessimism. The subresultant PRS path
     * uses the same shape — see `size_budget` at poly.c:3340. */
    int64_t input_size = subres_leaf_count(A) + subres_leaf_count(B);
    /* Size budget: pseudo-remainder coefficients in the multivariate
     * Euclidean step can grow exponentially when the coefficient ring
     * carries algebraic generators (Sqrt[2], Sqrt[3], ... pseudo-vars
     * coming from multi-radical denominators). Bail out when an
     * intermediate U or V exceeds the budget — returning the trivial
     * GCD `contGCD` is sound: a smaller-than-true GCD is always a
     * valid divisor, and missing a cancellation is correctness-
     * preserving pessimism. The Plus combine in cancel_recursive
     * detects an inexact quotient via cancel_exact_div_strict (added
     * for the same case-13 hang) and falls back cleanly when the GCD
     * was only the content rather than the full polynomial GCD.
     *
     * Budget shape: max(input_size, 2000). The 2000 floor keeps the
     * common univariate cases (degree-100 polynomials with hundreds
     * of leaves) well within budget. The 1× input_size cap on larger
     * inputs catches multi-radical coefficient explosions early — the
     * subres-PRS path has the same shape for the same reason
     * (poly.c:3340). */
    int64_t size_budget = input_size;
    if (size_budget < 2000) size_budget = 2000;
    bool budget_blown = false;
    int iter_count = 0;

    while (!is_zero_poly(V)) {
        int64_t lU = subres_leaf_count(U);
        int64_t lV = subres_leaf_count(V);
        if (lU > size_budget || lV > size_budget) {
            budget_blown = true;
            break;
        }
        /* Hard iteration cap: even when sizes look bounded, a degenerate
         * pseudo-remainder sequence can spin for many iterations on
         * multivariate inputs whose `is_zero_poly` check is itself O(n²)
         * in coefficient-list extraction. 50 iterations is well above
         * any well-formed univariate / bivariate Euclidean run. */
        if (iter_count > 50) {
            budget_blown = true;
            break;
        }
        iter_count++;
        Expr* R = pseudo_rem(U, V, x);
        expr_free(U);
        U = V;
        if (is_zero_poly(R)) {
            expr_free(R);
            V = NULL;
            break;
        }
        Expr* contR = poly_content(R, vars, var_count);
        V = exact_poly_div(R, contR, vars, var_count);
        if (!V) V = expr_copy(R);
        expr_free(R); expr_free(contR);
        /* poly_content misses integer content beyond 64 bits: strip it in GMP. */
        {
            Expr* Vs = gcd_strip_integer_content(V);
            expr_free(V);
            V = Vs;
        }
    }
    if (V) expr_free(V);

    /* On budget exhaustion the classical pseudo-remainder sequence hit
     * coefficient explosion (a known weakness on dense, large-coefficient
     * inputs, e.g. the expanded (x+2)^40 that Together/Cancel produce during
     * Risch integration).  Rather than return the content GCD alone — a valid
     * divisor, but a wrong result that silently under-reduces Cancel — delegate
     * to FLINT's fmpq_mpoly_gcd, which has no such explosion.  Falls back to
     * the content GCD only when FLINT is unavailable or declines (parametric /
     * algebraic coefficient rings it does not model). */
    if (budget_blown) {
        expr_free(U);
#ifdef USE_FLINT
        Expr* fg = flint_multivariate_gcd_normalized(A, B);
        if (fg) { expr_free(contGCD); return fg; }
#endif
        return expr_expand(contGCD);
    }

#ifdef USE_FLINT
    /* Univariate with Root coefficients: the PRS answer is right over Q(r)[x]
     * only up to a Q[r]-content; re-associate it to the gcd in Q[r][x], which
     * is what the consumers divide in (see gcd_root_content_fix). */
    if (var_count == 1 && (expr_has_field_constant(A) || expr_has_field_constant(B))) {
        Expr* Uf = gcd_root_content_fix(U, A, B, x);
        expr_free(U);
        U = Uf;
    }
#endif

#ifdef USE_FLINT
    /* A gcd that lies in Q[vars] but came out of the PRS scaled by a radical
     * unit ((1 - Sqrt[2]) (1 + u)): rescale it back (see gcd_strip_radical_unit). */
    if (g_epd_radical_unit_off == 0 && expr_has_field_constant(U) && radicals_unnested(U)) {
        Expr* Ur = gcd_strip_radical_unit(U, x);
        expr_free(U);
        U = Ur;
    }
#endif

    // Normalize U to have positive leading coefficient
    Expr* lc = get_coeff(U, x, get_degree_poly(U, x));
    if (is_negative(lc)) {
        Expr* negU = internal_times((Expr*[]){expr_new_integer(-1), expr_copy(U)}, 2);
        expr_free(U);
        U = expr_expand(negU);
        expr_free(negU);
    }
    expr_free(lc);
    /* The answer is contGCD times the PRIMITIVE part of the last remainder:
     * strip any integer content the remainder chain left behind. */
    {
        Expr* Us = gcd_strip_integer_content(U);
        expr_free(U);
        U = Us;
    }

    Expr* res = internal_times((Expr*[]){expr_copy(contGCD), expr_copy(U)}, 2);
    expr_free(contGCD); expr_free(U);
    Expr* expanded_res = expr_expand(res);
    expr_free(res);

    /* Safety net for everything flint_field_gcd declined — a build without
     * FLINT, a generator qqbar does not model, or an input that never
     * certified.  With K-coefficients in more than one variable this loop can
     * return a NON-DIVISOR (see the note at the FLINT fast path above: the
     * K-content is never stripped, so the first pseudo-remainder vanishes
     * identically and the loop hands back an operand).  That is a WRONG answer,
     * strictly worse than a weak one, so the result is checked and replaced by
     * 1 when it fails — always a valid common divisor, and what Mathematica
     * returns for such inputs under its default Extension -> None.
     *
     * Checked rather than pre-empted: the PRS is still RIGHT for most inputs
     * that merely happen to carry an algebraic constant, and refusing them all
     * up front cost a DSolve case whose answer runs through Q(Sqrt[17]).
     * Univariate is never checked — with a single variable the un-stripped
     * K-content only scales the answer, so the PRS lands on the true gcd — and
     * neither is Q(i), whose content get_int_content does strip. */
    if (verify_result && !is_zero_poly(expanded_res)) {
        Expr* qa = exact_poly_div(A, expanded_res, vars, var_count);
        Expr* qb = qa ? exact_poly_div(B, expanded_res, vars, var_count) : NULL;
        if (qa) expr_free(qa);
        if (qb) expr_free(qb);
        if (!qa || !qb) {
            expr_free(expanded_res);
            return expr_new_integer(1);
        }
    }
    return expanded_res;
}

/* Extension-aware polynomial GCD: lift each input to QAUPoly[x] over Q(α)
 * and fold via qaupoly_gcd.  Inputs must be univariate in the same
 * variable (after the alpha-render symbols are excluded).  Returns NULL
 * on any structural failure — the caller is expected to fall back to the
 * standard (over-Q) GCD path or to leave the call unevaluated.
 *
 * Multi-arg form folds left-to-right: gcd(a, b, c) = gcd(gcd(a, b), c).
 */
static Expr* polynomialgcd_with_extension(Expr** argv, size_t argc,
                                          const Expr* alpha) {
    if (argc < 1 || !alpha) return NULL;

    Expr* alpha_render = NULL;
    QAExt* ext = qa_resolve_extension(alpha, &alpha_render);
    if (!ext) return NULL;

    /* Determine the polynomial variable.  Collect free symbols across
     * every input, drop the alpha-render symbol(s), require exactly one
     * remaining variable. */
    size_t vc = 0, vcap = 8;
    Expr** vars = malloc(sizeof(Expr*) * vcap);
    for (size_t i = 0; i < argc; i++) {
        collect_variables(argv[i], &vars, &vc, &vcap);
    }

    Expr* poly_var = NULL;
    size_t live = 0;
    for (size_t i = 0; i < vc; i++) {
        if (alpha_render && expr_eq(vars[i], alpha_render)) continue;
        poly_var = vars[i];
        live++;
    }

    if (live > 1) {
        /* Multivariate: not supported on the extension path. */
        for (size_t i = 0; i < vc; i++) expr_free(vars[i]);
        free(vars);
        if (alpha_render) expr_free(alpha_render);
        qaext_free(ext);
        return NULL;
    }

    /* live == 0 means every input is a constant (in Q(α)).  Treat as a
     * "GCD of constants"; we delegate to the standard path. */
    if (live == 0) {
        for (size_t i = 0; i < vc; i++) expr_free(vars[i]);
        free(vars);
        if (alpha_render) expr_free(alpha_render);
        qaext_free(ext);
        return NULL;
    }

    /* Lift each input. */
    QAUPoly** ps = malloc(sizeof(QAUPoly*) * argc);
    for (size_t i = 0; i < argc; i++) ps[i] = NULL;
    bool ok = true;
    for (size_t i = 0; i < argc; i++) {
        ps[i] = qa_expr_to_qaupoly(argv[i], poly_var, alpha_render, ext);
        if (!ps[i]) { ok = false; break; }
    }

    Expr* result = NULL;
    if (ok) {
        QAUPoly* g = qaupoly_copy(ps[0]);
        for (size_t i = 1; i < argc && g; i++) {
            QAUPoly* next = qaupoly_gcd(g, ps[i]);
            qaupoly_free(g);
            g = next;
        }
        if (g && !qaupoly_is_zero(g)) {
            result = qaupoly_to_expr_alpha(g, poly_var->data.symbol.name,
                                           alpha_render);
        }
        if (g) qaupoly_free(g);
    }

    for (size_t i = 0; i < argc; i++) {
        if (ps[i]) qaupoly_free(ps[i]);
    }
    free(ps);
    for (size_t i = 0; i < vc; i++) expr_free(vars[i]);
    free(vars);
    if (alpha_render) expr_free(alpha_render);
    qaext_free(ext);

    return result;
}

/* Build a fresh function-call Expr with `head_sym` as the head and the
 * given args (deep-copied).  Used by the extension-stripping wrappers
 * that need to dispatch to the standard (no-option) builtin path with a
 * shorter argument list. */
static Expr* expr_rebuild_call(const Expr* original, Expr** args,
                               size_t argc) {
    Expr** new_args = malloc(sizeof(Expr*) * argc);
    for (size_t i = 0; i < argc; i++) new_args[i] = expr_copy(args[i]);
    Expr* call = expr_new_function(
        expr_copy(original->data.function.head), new_args, argc);
    free(new_args);
    return call;
}

/* PolynomialGCD[p1, p2, ...]                                          */
/*                                                                     */
/* Pre-processes the inputs by extracting:                              */
/*   - the integer content (numeric gcd of all literal coefficients);   */
/*   - any factors that appear with positive integer exponent in every  */
/*     argument (handles `Sqrt[x]`-style irrational generators);        */
/* Then defers to `poly_gcd_internal` for the symbolic remainder.       */
/* The final result is `numG * common_factors * symbolic_gcd`.          */
/*                                                                     */
/* Largest integer Power-exponent anywhere in `e` (0 if none).  A cheap
 * structural proxy for "this polynomial is high enough degree that the
 * classical int64 pseudo-remainder GCD path risks coefficient overflow"
 * — catches both the factored (x+2)^102 and its expanded x^102 term. */
#ifdef USE_FLINT   /* only the FLINT high-degree gate above calls this */
static int64_t poly_max_int_exponent(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    int64_t best = 0;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2
        && e->data.function.args[1]->type == EXPR_INTEGER) {
        int64_t v = e->data.function.args[1]->data.integer;
        if (v > best) best = v;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        int64_t v = poly_max_int_exponent(e->data.function.args[i]);
        if (v > best) best = v;
    }
    int64_t hv = poly_max_int_exponent(e->data.function.head);
    if (hv > best) best = hv;
    return best;
}
#endif

/* True iff `e` carries no bare symbol — a numeric constant (integer, bigint,
 * rational, real).  Used to tell a genuine variable-carrying rational-function
 * denominator (which we clear) from a numeric constant (a rational-number
 * coefficient the standard path already handles). */
static bool pg_is_constant(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL) return false;
    if (e->type == EXPR_FUNCTION) {
        if (!pg_is_constant(e->data.function.head)) return false;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!pg_is_constant(e->data.function.args[i])) return false;
    }
    return true;
}

/* Cheap syntactic pre-scan: does `e` contain a negative integer power
 * (i.e. a division)?  A plain expanded polynomial has none, so the hot
 * PolynomialGCD path pays only this tree walk and skips the Together clearing. */
static bool pg_has_negpow(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2) {
        const Expr* ex = e->data.function.args[1];
        if (ex->type == EXPR_INTEGER && ex->data.integer < 0) return true;
    }
    if (pg_has_negpow(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pg_has_negpow(e->data.function.args[i])) return true;
    return false;
}

/* Generalized-variable abstraction for the classical PolynomialGCD path.
 *
 * collect_variables recurses into the base of a rational power, so the
 * variables of Sqrt[2] Sqrt[a] are {a} and Sqrt[a] = a^(1/2) is then "not a
 * polynomial in a": the classical path declined, leaving
 * PolynomialGCD[1, Sqrt[2] Sqrt[a]] (and Sqrt[a] Sqrt[b], Sqrt[a] Log[b], ...)
 * unevaluated.  Every caller that treats the result as a polynomial then
 * computes with an unevaluated PolynomialGCD head -- the base-field Risch DE
 * did, read the garbage as "no solution", and certified the elementary
 * Cos[x] Sin[x] Cosh[a x] (-1)^(3/4) Sqrt[Pi]/(Sqrt[2] Sqrt[a]) as
 * non-elementary.
 *
 * The reference reads such a subexpression as a generalized variable, as
 * Variables does for Log[b].  pg_abstract replaces every maximal
 * non-polynomial subexpression that depends on a variable (a non-integer power
 * of a non-numeric base, or any other head than Plus/Times/integer Power) by a
 * fresh symbol, so the arguments become genuine polynomials.  Sound for any
 * use of the GCD: substituting the atoms back is a ring homomorphism, so the
 * gcd computed over the abstracted ring maps to a common divisor of the
 * originals (an algebraic relation between atoms, a = Sqrt[a]^2, is merely not
 * exploited -- the result can be smaller than the field gcd, never wrong). */
typedef struct { Expr** atom; Expr** sym; size_t n, cap; } PgAbs;

/* Re-entry depth of pg_gcd_generalized; registered with
 * tc_register_unwind_counter in poly_init so a TimeConstrained unwind through
 * the nested gcd cannot leave it raised. */
static int g_pg_gen_depth = 0;

static bool pg_depends(Expr* e, Expr** vars, size_t nv) {
    for (size_t i = 0; i < nv; i++)
        if (contains_any_symbol_from(e, vars[i])) return true;
    return false;
}

/* A non-integer power anywhere in e ((-3)^(1/3), Sqrt[2], (-1)^(2/3) ...). */
static bool pg_has_frac_power(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2
        && e->data.function.args[1]->type != EXPR_INTEGER) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pg_has_frac_power(e->data.function.args[i])) return true;
    return false;
}

static Expr* pg_abstract(Expr* e, Expr** vars, size_t nv, PgAbs* A) {
    /* On this (already non-polynomial) path an x-free RADICAL constant is
     * abstracted too, not left as a coefficient: kept, it sends the abstracted gcd
     * to the number-field engine over Q((-3)^(1/3), (-1)^(2/3), 2^(1/3), ...) --
     * a high-degree field -- where the pre-abstraction path declined at once.  An
     * IVP fit in DSolve (§2.2.29-2867, (x^2 + 3 x) y' == y^3 + 2 y, y[1] == 1) went
     * from 0.04 s to 12.9 s inside that field gcd.  Same soundness argument:
     * substitution is a ring homomorphism, so the result is still a common divisor. */
    if (!pg_depends(e, vars, nv) && !pg_has_frac_power(e)) return expr_copy(e);
    for (size_t i = 0; i < nv; i++) if (expr_eq(e, vars[i])) return expr_copy(e);
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        bool structural = (h == SYM_Plus || h == SYM_Times);
        if (h == SYM_Power && e->data.function.arg_count == 2
            && e->data.function.args[1]->type == EXPR_INTEGER) structural = true;
        if (structural) {
            size_t n = e->data.function.arg_count;
            Expr** a = malloc(n * sizeof(Expr*));
            for (size_t i = 0; i < n; i++)
                a[i] = (h == SYM_Power && i == 1) ? expr_copy(e->data.function.args[i])
                                                 : pg_abstract(e->data.function.args[i], vars, nv, A);
            Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
            free(a);
            return r;
        }
    }
    for (size_t i = 0; i < A->n; i++)
        if (expr_eq(A->atom[i], e)) return expr_copy(A->sym[i]);
    if (A->n == A->cap) {
        A->cap = A->cap ? 2 * A->cap : 4;
        A->atom = realloc(A->atom, A->cap * sizeof(Expr*));
        A->sym  = realloc(A->sym,  A->cap * sizeof(Expr*));
    }
    char name[64];
    snprintf(name, sizeof name, "PolynomialGCD`Private`k$%zu", A->n + 1);
    A->atom[A->n] = expr_copy(e);
    A->sym[A->n]  = expr_new_symbol(name);
    return expr_copy(A->sym[A->n++]);
}

/* gcd of the (non-polynomial) `rems` with their generalized variables
 * abstracted; NULL when there is nothing to abstract or the abstracted gcd
 * itself declines. */
static Expr* pg_gcd_generalized(Expr* head, Expr** rems, size_t count,
                                Expr** vars, size_t nv) {
    /* One level only.  The abstracted arguments are polynomials, but the
     * engines on the way down may rewrite them (ExpSplit generators for a
     * symbolic power z^n, the Together numerator, ...) into a shape the
     * classical path again calls non-polynomial; abstracting that a second time
     * recursed without bound (simp_sf_airy: PolynomialGCD[z^n, k$1 Gamma[3/2+n]]).
     * A nested request declines instead -- the pre-abstraction behaviour. */
    if (g_pg_gen_depth > 0) return NULL;
    if (getenv("MATHILDA_NO_PG_GENERALIZED")) return NULL;   /* A/B killswitch */
    PgAbs A = { NULL, NULL, 0, 0 };
    Expr** ab = malloc(count * sizeof(Expr*));
    for (size_t i = 0; i < count; i++) ab[i] = pg_abstract(rems[i], vars, nv, &A);
    Expr* r = NULL;
    if (A.n > 0) {
        Expr* call = expr_new_function(expr_copy(head), ab, count);   /* adopts ab[i] */
        g_pg_gen_depth++;
        Expr* g = builtin_polynomialgcd(call);
        g_pg_gen_depth--;
        expr_free(call);
        if (g) {
            Expr** rules = malloc(A.n * sizeof(Expr*));
            for (size_t i = 0; i < A.n; i++)
                rules[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                    (Expr*[]){ expr_copy(A.sym[i]), expr_copy(A.atom[i]) }, 2);
            Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rules, A.n);
            free(rules);
            r = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                                                (Expr*[]){ g, rl }, 2));
            /* A numeric factor of the gcd is a unit (Sqrt[2] now comes back as an
             * abstracted atom): drop it, as the polynomial path does. */
            Expr* unitstrip = parse_expression(
                "Function[{PolynomialGCD`Private`g}, If[NumericQ[PolynomialGCD`Private`g], 1, "
                "If[Head[PolynomialGCD`Private`g] === Times, "
                "Select[PolynomialGCD`Private`g, !NumericQ[#] &], PolynomialGCD`Private`g]]]");
            if (unitstrip) r = eval_and_free(expr_new_function(unitstrip, (Expr*[]){ r }, 1));
        }
    } else {
        for (size_t i = 0; i < count; i++) expr_free(ab[i]);
    }
    free(ab);
    for (size_t i = 0; i < A.n; i++) { expr_free(A.atom[i]); expr_free(A.sym[i]); }
    free(A.atom); free(A.sym);
    return r;
}

/* Option `Extension -> α`: factor over Q(α) using the QAUPoly         */
/* machinery (see polynomialgcd_with_extension above).  `Extension ->   */
/* None` is accepted and treated as the default (no extension).         */
/* `Extension -> Automatic` triggers `extension_autodetect_args` and    */
/* routes through the single-generator α-path when one is found.        */
/* PolynomialGCD of exact rational numbers, one at least a Rational: the gcd
 * of the numerators over the lcm of the denominators, as for the numerical
 * content of a polynomial (PolynomialGCD[3/2, 9/4] is 3/4, as
 * PolynomialGCD[3/2 x, 9/4 x] is 3 x/4; audit PolynomialGCD#2). NULL when an
 * argument is anything else. */
static Expr* polygcd_rationals(Expr* res) {
    size_t n = res->data.function.arg_count;
    bool any_rational = false;
    for (size_t i = 0; i < n; i++) {
        Expr* a = res->data.function.args[i];
        if (head_is(a, SYM_Rational)) any_rational = true;
        else if (!expr_is_integer_like(a)) return NULL;
    }
    if (!any_rational) return NULL;
    /* Read-only views of each part (expr_mpz_borrow), released per argument:
     * expr_to_mpz INITIALISES its target, so re-reading into the same mpz on
     * every pass leaked the previous argument's limbs (12 GMP blocks per
     * Integrate[1/(1 + x Sqrt[1 + x^2 + x^4]), x], through LinearSolve). */
    mpz_t g, l;
    mpz_inits(g, l, NULL);
    mpz_set_ui(l, 1);
    for (size_t i = 0; i < n; i++) {
        Expr* a = res->data.function.args[i];
        const Expr* ne = head_is(a, SYM_Rational) ? a->data.function.args[0] : a;
        mpz_t ns;
        mpz_srcptr nv = expr_mpz_borrow(ne, ns);
        mpz_gcd(g, g, nv);
        expr_mpz_release(ne, ns);
        if (head_is(a, SYM_Rational)) {
            const Expr* de = a->data.function.args[1];
            mpz_t ds;
            mpz_srcptr dv = expr_mpz_borrow(de, ds);
            mpz_lcm(l, l, dv);
            expr_mpz_release(de, ds);
        }
    }
    Expr* r = make_rational_mpz(g, l);
    mpz_clears(g, l, NULL);
    return r;
}

/* PolynomialGCD / PolynomialLCM over symbolic-exponent generators: x^(2a)
 * is (x^a)^2, as Factor and Cancel already read it (expsplit.c), so
 * PolynomialLCM[x^a - 1, x^(2a) - 1] is -1 + x^(2a) and PolynomialLCM[x^a,
 * x^(2a)] is x^(2a) -- the opaque reading took x^a and x^(2a) for unrelated
 * kernels and returned a common multiple that was not least (audit
 * PolynomialLCM#3).  Only the option-free call; NULL when no argument carries
 * such a power. */
static Expr* poly_gcdlcm_over_exponent_generators(Expr* res, const char* head) {
    size_t n = res->data.function.arg_count;
    if (n < 2) return NULL;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = res->data.function.args[i];
        if (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL &&
            (a->data.function.head->data.symbol.name == SYM_Rule ||
             a->data.function.head->data.symbol.name == SYM_RuleDelayed))
            return NULL;
    }
    Expr** ca = malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) ca[i] = expr_copy(res->data.function.args[i]);
    Expr* all = expr_new_function(expr_new_symbol(SYM_List), ca, n);
    free(ca);
    ExpSplitTab st = {0};
    Expr* split = expsplit_abstract(all, &st);
    expr_free(all);
    if (!split) { expsplit_free(&st); return NULL; }
    Expr* out = NULL;
    if (split->type == EXPR_FUNCTION && split->data.function.arg_count == n) {
        Expr** fa = malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) fa[i] = expr_copy(split->data.function.args[i]);
        Expr* f = eval_and_free(expr_new_function(expr_new_symbol(head), fa, n));
        free(fa);
        if (f && !(f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
                   f->data.function.head->data.symbol.name == head))
            out = expsplit_restore(f, &st);
        else if (f) expr_free(f);
    }
    expr_free(split);
    expsplit_free(&st);
    return out;
}

Expr* builtin_polynomialgcd(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    POLY_NORMALIZE_OPTIONS(builtin_polynomialgcd, POLY_OPT_DEFAULTS);
    { Expr* q = polygcd_rationals(res); if (q) return q; }
    { Expr* g = poly_gcdlcm_over_exponent_generators(res, SYM_PolynomialGCD); if (g) return g; }

    /* Modulus -> p asks for the GCD in F_p[x], and it was being IGNORED: the
     * option fell through as an unrecognised trailing Rule and the answer came
     * back over Q.  So
     *
     *     PolynomialGCD[x^2 + 1, x + 2, Modulus -> 5]      gave 1
     *
     * where over GF(5) x^2 + 1 = (x + 2)(x + 3) and the gcd is x + 2 -- a
     * silent wrong answer, not a decline.  The capability was already there and
     * already correct one head over: PolynomialExtendedGCD with the same option
     * answers {2 + x, {0, 1}} through FLINT's nmod_poly.  Route to exactly that
     * and keep the gcd, folding pairwise for more than two arguments (the GCD
     * is associative, and each fold is again monic in F_p[x]).
     *
     * When the fast path declines -- a non-word-size or composite modulus, more
     * than one variable, USE_FLINT=0 -- the whole call declines (NULL, head left
     * unevaluated) rather than silently answering over Q, which is the one
     * outcome that must not come back. */
    {
        size_t base_argc = 0;
        Expr* mod_p = poly_modulus_option(res, &base_argc);
        if (mod_p) {
            if (base_argc == 0) return NULL;
            /* Any number of variables and arguments, over GF(p) on nmod_mpoly
             * (ratfun_gcd.inc); the univariate fold below is its fallback. */
            if (base_argc >= 2 && mod_p->type == EXPR_INTEGER && mod_p->data.integer >= 2) {
                Expr* g = ratfun_polynomial_gcd(res->data.function.args, base_argc,
                                                (uint64_t)mod_p->data.integer);
                if (g) return g;
            }
            /* the GCD variable, inferred from the operands as Variables[] does */
            Expr** vars = NULL; size_t nv = 0, cap = 0;
            for (size_t i = 0; i < base_argc; i++)
                collect_variables(res->data.function.args[i], &vars, &nv, &cap);
            Expr* x = (nv == 1) ? expr_copy(vars[0]) : NULL;
            for (size_t i = 0; i < nv; i++) expr_free(vars[i]);
            free(vars);
            if (!x) return NULL;                     /* not univariate: decline */

            Expr* g = expr_copy(res->data.function.args[0]);
            for (size_t i = 1; i < base_argc && g; i++) {
                Expr* xg = flint_nmod_poly_xgcd(g, res->data.function.args[i], x,
                                                (mod_p->type == EXPR_INTEGER &&
                                                 mod_p->data.integer >= 2)
                                                ? (unsigned long)mod_p->data.integer : 0);
                expr_free(g);
                g = NULL;
                if (xg) {
                    if (xg->type == EXPR_FUNCTION && xg->data.function.arg_count >= 1)
                        g = expr_copy(xg->data.function.args[0]);
                    expr_free(xg);
                }
            }
            expr_free(x);
            if (base_argc == 1 && g) {               /* one argument: itself, mod p */
                Expr* r = internal_polynomialmod((Expr*[]){ g, expr_copy(mod_p) }, 2);
                return r;
            }
            return g;                                 /* NULL => decline */
        }
    }

    /* Rational-function arguments: a polynomial in the GCD variable whose
     * COEFFICIENTS are rational functions of the other variables — e.g.
     * (2 t^2 - 1)/x, produced by the recursive Risch tower field integrator
     * (Cancel/Together/HermiteReduce over C(x)(t)) — is outside the classical
     * decompose_to_bp domain and formerly returned NULL (unevaluated), silently
     * breaking the tower Risch DE (RISCH_AUDIT_A4.md).  A denominator is a UNIT in
     * the fraction field, so clearing it leaves the polynomial GCD unchanged:
     * replace each rational-function argument by Numerator[Together[arg]] and
     * recurse through the standard, FLINT-accelerated polynomial path.  Gated by a
     * cheap negative-power pre-scan so plain-polynomial calls are unaffected, and
     * idempotent (a genuine polynomial's Together-numerator is itself). */
    {
        size_t n = res->data.function.arg_count;
        bool need = false;
        for (size_t i = 0; i < n; i++)
            if (pg_has_negpow(res->data.function.args[i])) { need = true; break; }
        if (need) {
            Expr** cleared = malloc(n * sizeof(Expr*));
            bool any_rat = false;
            for (size_t i = 0; i < n; i++) {
                Expr* arg = res->data.function.args[i];
                /* leave a trailing option (Extension -> a, a Rule) untouched */
                if (arg->type == EXPR_FUNCTION
                    && arg->data.function.head->type == EXPR_SYMBOL
                    && arg->data.function.head->data.symbol.name == SYM_Rule) {
                    cleared[i] = expr_copy(arg);
                    continue;
                }
                Expr* tg = eval_and_free(expr_new_function(expr_new_symbol(SYM_Together),
                    (Expr*[]){ expr_copy(arg) }, 1));
                Expr* den = tg ? eval_and_free(expr_new_function(expr_new_symbol(SYM_Denominator),
                    (Expr*[]){ expr_copy(tg) }, 1)) : NULL;
                if (tg && den && !pg_is_constant(den)) {
                    cleared[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Numerator),
                        (Expr*[]){ tg }, 1));           /* consumes tg */
                    any_rat = true;
                } else {
                    cleared[i] = expr_copy(arg);
                    if (tg) expr_free(tg);
                }
                if (den) expr_free(den);
            }
            if (any_rat) {
                Expr* call = expr_new_function(expr_copy(res->data.function.head), cleared, n);
                free(cleared);                         /* element ownership moved into call */
                Expr* r = builtin_polynomialgcd(call);
                expr_free(call);
                return r;
            }
            for (size_t i = 0; i < n; i++) expr_free(cleared[i]);
            free(cleared);
        }
    }

    /* Strip a trailing Extension -> α option, if any.  Extension ->
     * Automatic triggers extension_autodetect_args and routes through
     * the single-generator α-path when a single generator is found. */
    size_t poly_argc = res->data.function.arg_count;
    bool auto_flag = false;
    const Expr* alpha = extract_extension_option_full(res, &poly_argc, &auto_flag);
    Expr* alpha_auto = NULL;
    QATower* auto_tower = NULL;
    if (!alpha && auto_flag && poly_argc >= 1) {
        auto_tower = extension_autodetect_args(res->data.function.args,
                                               poly_argc);
        if (auto_tower && auto_tower->n == 1) {
            alpha_auto = expr_copy(auto_tower->alpha_renders[0]);
            alpha = alpha_auto;
        }
    }

    /* Every arity over Q[vars, kernels] in one FLINT context: one conversion
     * per argument, the gcd folded natively, the answer rendered certified
     * (ratfun_gcd.inc).  It declines algebraic and inexact coefficients, which
     * the engines below take. */
    if (!alpha && !auto_flag && poly_argc == res->data.function.arg_count && poly_argc >= 2) {
        Expr* g = ratfun_polynomial_gcd(res->data.function.args, poly_argc, 0);
        if (g) {
            if (auto_tower) qa_tower_free(auto_tower);
            return g;
        }
    }

#ifdef USE_FLINT
    /* Algebraic-extension engine (FLINT): the two-argument GCD over a coefficient
     * ring carrying radicals / roots of unity / a radical tower, which the
     * classical Euclidean path under-reduces. The field is detected from the
     * operands themselves, so this fires for the bare `PolynomialGCD[a, b]` that
     * Cancel/Together issue, as well as with a trailing Extension option. Plain
     * Q[x] and parametric inputs return NULL here and fall through. */
    if (poly_argc == 2) {
        Expr* fg = flint_extension_gcd(res->data.function.args[0],
                                       res->data.function.args[1]);
        if (fg) {
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return fg;
        }
        /* Everything above is univariate (gr_poly over an antic nf_t).  The
         * MULTIVARIATE number-field GCD — and every AlgebraicNumber-spelled one,
         * which those detectors reject outright — is this one.  It must come
         * before the Phase C/D tower paths below: Phase D computes the
         * Q[gamma, x, y]-GCD rather than the Q(gamma)[x, y]-GCD (its own comment
         * says so at qafactor.c:2798), which is right only while the cofactors
         * carry no algebraic constants and silently returns 1 when they do. */
        {
            /* _any: flint_extension_gcd above has declined, so a univariate
             * input with independent atoms (Q(I, Sqrt[3])) is ours too */
            Expr* fgf = flint_field_gcd_any(res->data.function.args[0],
                                            res->data.function.args[1]);
            if (fgf) {
                if (alpha_auto) expr_free(alpha_auto);
                if (auto_tower) qa_tower_free(auto_tower);
                return fgf;
            }
        }
        /* Plain rational Q[x_1..x_n] GCD via FLINT fmpq_mpoly_gcd — the exact,
         * fast primitive, used unconditionally for every rational input (no degree
         * gate).  The classical pseudo-remainder / content path below carries int64
         * coefficients that overflow on dense, large-coefficient polynomials (the
         * expanded (x+2)^40 and 40(x+2)^39 that Together/Cancel and the Risch
         * integrator produce), silently returning only the content GCD (=1); FLINT
         * never does.  It declines (NULL) only for parametric / algebraic rings,
         * falling through to the classical structural path (which still handles
         * factored inputs without expanding). */
        if (!alpha && !auto_flag) {
            Expr* fg2 = flint_multivariate_gcd_normalized(
                res->data.function.args[0], res->data.function.args[1]);
            if (fg2) {
                if (alpha_auto) expr_free(alpha_auto);
                if (auto_tower) qa_tower_free(auto_tower);
                return fg2;
            }
        }
    }
#endif

    if (poly_argc != res->data.function.arg_count) {
        if (poly_argc == 0) {
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return NULL;
        }
        if (alpha) {
            Expr* ext_result = polynomialgcd_with_extension(
                res->data.function.args, poly_argc, alpha);
            if (ext_result) {
                if (alpha_auto) expr_free(alpha_auto);
                if (auto_tower) qa_tower_free(auto_tower);
                return ext_result;
            }
            /* Fall through on failure (multivariate, etc.). */
        }
        if (auto_tower && auto_tower->n >= 2
            && !internal_args_contain_inexact(res)) {
            /* Phase C univariate. */
            Expr* tower_result = qa_polynomialgcd_with_tower(
                res->data.function.args, poly_argc, auto_tower);
            if (tower_result) {
                if (alpha_auto) expr_free(alpha_auto);
                qa_tower_free(auto_tower);
                return tower_result;
            }
        }
        if (auto_tower && !internal_args_contain_inexact(res)) {
            /* Phase D multivariate fallback (covers both n=1
             * multivariate single-α and n>=2 multivariate multi-α). */
            Expr* tower_result = qa_polynomialgcd_with_tower_multivar(
                res->data.function.args, poly_argc, auto_tower);
            if (tower_result) {
                if (alpha_auto) expr_free(alpha_auto);
                qa_tower_free(auto_tower);
                return tower_result;
            }
        }
        if (alpha_auto) { expr_free(alpha_auto); alpha_auto = NULL; }
        if (auto_tower) { qa_tower_free(auto_tower); auto_tower = NULL; }
        Expr* trimmed = expr_rebuild_call(res, res->data.function.args,
                                          poly_argc);
        /* Under Extension -> Automatic, normalise a non-integer numeric content
         * factor so the GCD is monic in the polynomial variables (e.g.
         * PolynomialGCD[x - 1.5, x^2 - 2.25] -> -1.5 + x, not -0.75 + 0.5 x).
         * only_noninteger = true preserves the integer-domain primitive-part
         * convention for pure integer inputs. */
        Expr* result;
        if (auto_flag && internal_args_contain_inexact(trimmed)) {
            /* Inexact input: rationalise, take the exact GCD, make it monic in
             * the exact domain, then numericalise — so the leading coefficient
             * stays exact (x, not 1.0 x). */
            size_t na = trimmed->data.function.arg_count;
            Expr** ra = (na > 0) ? (Expr**)malloc(sizeof(Expr*) * na) : NULL;
            for (size_t i = 0; i < na; i++)
                ra[i] = internal_force_rationalize(trimmed->data.function.args[i]);
            Expr* rclone = expr_new_function(
                expr_copy(trimmed->data.function.head), ra, na);
            free(ra);
            Expr* exact = builtin_polynomialgcd(rclone);
            expr_free(rclone);
            if (exact) {
                exact = qa_make_poly_numerically_monic(exact, true);
                result = numericalize(exact, numeric_machine_spec());
                expr_free(exact);
            } else {
                result = builtin_polynomialgcd(trimmed);
            }
        } else {
            result = builtin_polynomialgcd(trimmed);
            if (result && auto_flag)
                result = qa_make_poly_numerically_monic(result, true);
        }
        expr_free(trimmed);
        return result;
    }
    /* No options were stripped, but auto-detect may still have produced
     * an α to try.  When the standard path is about to run, give the
     * extension path a chance first. */
    if (alpha) {
        Expr* ext_result = polynomialgcd_with_extension(
            res->data.function.args, poly_argc, alpha);
        if (ext_result) {
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return ext_result;
        }
    }
    if (auto_tower && auto_tower->n >= 2
        && !internal_args_contain_inexact(res)) {
        /* Phase C univariate. */
        Expr* tower_result = qa_polynomialgcd_with_tower(
            res->data.function.args, poly_argc, auto_tower);
        if (tower_result) {
            if (alpha_auto) expr_free(alpha_auto);
            qa_tower_free(auto_tower);
            return tower_result;
        }
    }
    if (auto_tower && !internal_args_contain_inexact(res)) {
        /* Phase D multivariate fallback. */
        Expr* tower_result = qa_polynomialgcd_with_tower_multivar(
            res->data.function.args, poly_argc, auto_tower);
        if (tower_result) {
            if (alpha_auto) expr_free(alpha_auto);
            qa_tower_free(auto_tower);
            return tower_result;
        }
    }
    {
        if (alpha_auto) expr_free(alpha_auto);
        if (auto_tower) qa_tower_free(auto_tower);
    }

    /* Inexact coefficients (e.g. PolynomialGCD[x^2 - 1.0, x - 1.0]) cannot
     * be reasoned about by the rational-arithmetic GCD machinery below.
     * Force-rationalise the inputs, run the exact algorithm, and
     * numericalise the result so the caller observes inexact-in /
     * inexact-out semantics. */
    if (internal_args_contain_inexact_coefficient(res)) {
        return internal_rationalize_then_numericalize_algebraic(res, builtin_polynomialgcd,
                                                               internal_inexact_rescale_drop);
    }

    size_t count = res->data.function.arg_count;
    if (count == 0) return NULL;
    BPList* bps = malloc(sizeof(BPList) * count);
    for (size_t i = 0; i < count; i++) {
        bp_init(&bps[i]);
        decompose_to_bp(res->data.function.args[i], &bps[i]);
    }

    Expr* numG = expr_new_integer(0);
    for (size_t i = 0; i < count; i++) {
        Expr* num_i = expr_new_integer(1);
        for (size_t j = 0; j < bps[i].count; j++) {
            if (bps[i].data[j].exp->type == EXPR_INTEGER && bps[i].data[j].exp->data.integer == 1) {
                if (is_number(bps[i].data[j].base)) {
                    Expr* next = internal_times((Expr*[]){num_i, expr_copy(bps[i].data[j].base)}, 2);
                    num_i = next;
                    expr_free(bps[i].data[j].exp);
                    bps[i].data[j].exp = expr_new_integer(0);
                } else if (bps[i].data[j].base->type == EXPR_FUNCTION
                    && bps[i].data[j].base->data.function.head->type == EXPR_SYMBOL
                    && bps[i].data[j].base->data.function.head->data.symbol.name == SYM_Plus) {
                    /* Plus base has no Times-factor numeric coefficient
                     * to peel off, but it can carry an integer content
                     * (the GCD of its summand coefficients).  Extract
                     * that content into num_i and replace the base with
                     * its primitive part so the downstream
                     * poly_gcd_internal does not also extract the same
                     * content via its g_cont path -- otherwise the
                     * combined result would multiply numG by the same
                     * factor twice.  Without this branch,
                     *   PolynomialGCD[4, 4 + 4 x]   returned 1
                     * (and Cancel[4/(4 + 4 x)] failed to reduce). */
                    mpz_t cz; mpz_init(cz);
                    get_int_content(bps[i].data[j].base, cz);
                    Expr* c = mpz_cmp_ui(cz, 1) > 0
                        ? expr_bigint_normalize(expr_new_bigint_from_mpz(cz)) : NULL;
                    mpz_clear(cz);
                    if (c) {
                        Expr* base = bps[i].data[j].base;
                        size_t n = base->data.function.arg_count;
                        Expr** new_args = malloc(sizeof(Expr*) * n);
                        for (size_t k = 0; k < n; k++) {
                            new_args[k] = eval_and_free(internal_divide(
                                (Expr*[]){expr_copy(base->data.function.args[k]),
                                          expr_copy(c)}, 2));
                        }
                        Expr* prim = eval_and_free(expr_new_function(
                            expr_copy(base->data.function.head),
                            new_args, n));
                        free(new_args);
                        Expr* next = internal_times(
                            (Expr*[]){num_i, c}, 2);
                        num_i = next;
                        expr_free(bps[i].data[j].base);
                        bps[i].data[j].base = prim;
                    }
                }
            }
        }
        if (i == 0) {
            expr_free(numG);
            numG = num_i;
        } else {
            Expr* next = my_number_gcd(numG, num_i);
            expr_free(numG);
            expr_free(num_i);
            numG = next;
        }
    }
    
    Expr** common_args = malloc(sizeof(Expr*) * bps[0].count);
    size_t common_count = 0;
    
    for (size_t i = 0; i < bps[0].count; i++) {
        Expr* base = bps[0].data[i].base;
        if (bps[0].data[i].exp->type != EXPR_INTEGER || bps[0].data[i].exp->data.integer == 0) continue;
        
        int64_t min_exp = bps[0].data[i].exp->data.integer;
        bool in_all = true;
        for (size_t k = 1; k < count; k++) {
            bool found = false;
            for (size_t j = 0; j < bps[k].count; j++) {
                if (expr_eq(bps[k].data[j].base, base) && bps[k].data[j].exp->type == EXPR_INTEGER) {
                    found = true;
                    if (bps[k].data[j].exp->data.integer < min_exp) {
                        min_exp = bps[k].data[j].exp->data.integer;
                    }
                    break;
                }
            }
            if (!found) { in_all = false; break; }
        }
        
        if (in_all && min_exp > 0) {
            if (min_exp == 1) {
                common_args[common_count++] = expr_copy(base);
            } else {
                common_args[common_count++] = internal_power((Expr*[]){expr_copy(base), expr_new_integer(min_exp)}, 2);
            }
            for (size_t k = 0; k < count; k++) {
                for (size_t j = 0; j < bps[k].count; j++) {
                    if (expr_eq(bps[k].data[j].base, base)) {
                        int64_t v = bps[k].data[j].exp->data.integer - min_exp;
                        expr_free(bps[k].data[j].exp);
                        bps[k].data[j].exp = expr_new_integer(v);
                        break;
                    }
                }
            }
        }
    }

    Expr** rems = malloc(sizeof(Expr*) * count);
    for (size_t i = 0; i < count; i++) {
        rems[i] = rebuild_from_bp(&bps[i]);
        bp_free(&bps[i]);
    }
    free(bps);

    size_t v_count = 0, v_cap = 16;
    Expr** vars = malloc(sizeof(Expr*) * v_cap);
    for (size_t i = 0; i < count; i++) {
        collect_variables(rems[i], &vars, &v_count, &v_cap);
    }
    if (v_count > 0) qsort(vars, v_count, sizeof(Expr*), compare_expr_ptrs);


    // Check if arguments are polynomials
    bool all_poly = true;
    for (size_t i = 0; i < count; i++) {
        if (!is_polynomial(rems[i], vars, v_count)) {
            all_poly = false;
            break;
        }
    }
    /* A generalized variable (Sqrt[a], Log[b], ...) makes an argument "not a
     * polynomial" in the collected variables: take the gcd with those atoms
     * abstracted to fresh symbols (pg_gcd_generalized) instead of declining. */
    Expr* gen_gcd = NULL;
    if (!all_poly)
        gen_gcd = pg_gcd_generalized(res->data.function.head, rems, count, vars, v_count);
    if (!all_poly && !gen_gcd) {
        for (size_t i = 0; i < count; i++) expr_free(rems[i]);
        free(rems);
        for (size_t i = 0; i < v_count; i++) expr_free(vars[i]);
        free(vars);
        expr_free(numG);
        for (size_t i = 0; i < common_count; i++) expr_free(common_args[i]);
        free(common_args);
        return NULL;
    }

    /* Multivariate explosion guard. The recursive content/pseudo-remainder
     * GCD below is exponential in the number of generators: poly_content
     * recurses one variable smaller for *every* coefficient, and each
     * exact_poly_div / is_zero_poly re-expands and re-extracts coefficient
     * lists. With >= 3 generators and large operands this dominates whole
     * Simplify runs (e.g. TrigReduce of a derivative in Tanh[x/2]/Sech[x/2]
     * builds a rational over {Sinh[x/2], Cosh[x/2], Cosh[x], ...} and the
     * final Together spent ~18s here for a result Simplify then discards).
     *
     * Skipping the polynomial GCD and keeping only the numeric/monomial
     * content (numG * common_args) is sound: that content is always a
     * divisor of the true GCD, so Cancel under-reduces rather than reduces
     * incorrectly -- the same correctness-preserving pessimism the
     * pseudo-remainder size_budget in poly_gcd_internal already relies on
     * (poly.c:1865) and the subresultant-PRS size budget (poly.c:3340).
     * The leaf budget is generous: genuine small multivariate GCDs (a few
     * generators, < ~200 leaves) run as before. */
    bool multivar_gcd_skipped = false;
    if (v_count >= 3) {
        int64_t total_leaves = 0;
        for (size_t i = 0; i < count; i++) total_leaves += subres_leaf_count(rems[i]);
        if (total_leaves > 200) multivar_gcd_skipped = true;
    }

    Expr* cur_gcd;
    if (gen_gcd) {
        cur_gcd = gen_gcd;
    } else if (multivar_gcd_skipped) {
        cur_gcd = expr_new_integer(1);
    } else {
        cur_gcd = expr_copy(rems[0]);
        for (size_t i = 1; i < count; i++) {
            Expr* next_gcd = poly_gcd_internal(cur_gcd, rems[i], vars, v_count);
            expr_free(cur_gcd);
            cur_gcd = next_gcd;
        }
    }
    
    size_t final_count = 0;
    if (!(numG->type == EXPR_INTEGER && numG->data.integer == 1)) final_count++;
    final_count += common_count;
    if (!(cur_gcd->type == EXPR_INTEGER && cur_gcd->data.integer == 1)) final_count++;
    
    if (final_count == 0) {
        free(common_args);
        for(size_t i=0; i<v_count; i++) expr_free(vars[i]);
        free(vars);
        expr_free(numG);
        { for(size_t i=0; i<count; i++) expr_free(rems[i]); free(rems); }
        /* cur_gcd is the Integer 1 (final_count == 0 implies it). Reuse
         * it instead of allocating a fresh one — saves a malloc/free pair
         * and, more importantly, drops the reference we would otherwise
         * leak. */
        return cur_gcd;
    }
    
    Expr** final_args = malloc(sizeof(Expr*) * final_count);
    size_t idx = 0;
    if (!(numG->type == EXPR_INTEGER && numG->data.integer == 1)) final_args[idx++] = numG;
    else expr_free(numG);
    for (size_t i = 0; i < common_count; i++) final_args[idx++] = common_args[i];
    if (!(cur_gcd->type == EXPR_INTEGER && cur_gcd->data.integer == 1)) final_args[idx++] = cur_gcd;
    else expr_free(cur_gcd);
    
    Expr* result;
    if (idx == 1) result = final_args[0];
    else result = internal_times(final_args, idx);
    
    free(common_args); 
    for (size_t i = 0; i < v_count; i++) expr_free(vars[i]);
    free(vars);
    { for(size_t i=0; i<count; i++) expr_free(rems[i]); free(rems); }
    free(final_args);
    return result;
}

static Expr* my_number_lcm(Expr* a, Expr* b) {
    return number_content_combine(a, b, 1);
}

/* PolynomialLCM[p1, p2, ...]                                          */
/*                                                                     */
/* Same flavour as PolynomialGCD: split off integer LCM and the        */
/* maximum-exponent symbolic factors that appear across all inputs,    */
/* then combine the polynomial parts via lcm(a,b) = a*b / gcd(a,b).    */
/* The final result also folds in the largest negative exponents of    */
/* any denominator generators, matching Mathematica's handling of      */
/* rational expressions.                                                */
/* Extension-aware polynomial LCM via QAUPoly: lcm(a, b) = a*b / gcd(a, b).
 * Multi-arg form folds left-to-right. */
static Expr* polynomiallcm_with_extension(Expr** argv, size_t argc,
                                          const Expr* alpha) {
    if (argc < 1 || !alpha) return NULL;

    Expr* alpha_render = NULL;
    QAExt* ext = qa_resolve_extension(alpha, &alpha_render);
    if (!ext) return NULL;

    size_t vc = 0, vcap = 8;
    Expr** vars = malloc(sizeof(Expr*) * vcap);
    for (size_t i = 0; i < argc; i++) {
        collect_variables(argv[i], &vars, &vc, &vcap);
    }
    Expr* poly_var = NULL;
    size_t live = 0;
    for (size_t i = 0; i < vc; i++) {
        if (alpha_render && expr_eq(vars[i], alpha_render)) continue;
        poly_var = vars[i];
        live++;
    }
    if (live != 1) {
        for (size_t i = 0; i < vc; i++) expr_free(vars[i]);
        free(vars);
        if (alpha_render) expr_free(alpha_render);
        qaext_free(ext);
        return NULL;
    }

    QAUPoly** ps = malloc(sizeof(QAUPoly*) * argc);
    for (size_t i = 0; i < argc; i++) ps[i] = NULL;
    bool ok = true;
    for (size_t i = 0; i < argc; i++) {
        ps[i] = qa_expr_to_qaupoly(argv[i], poly_var, alpha_render, ext);
        if (!ps[i]) { ok = false; break; }
    }

    Expr* result = NULL;
    if (ok) {
        QAUPoly* L = qaupoly_copy(ps[0]);
        for (size_t i = 1; i < argc && L; i++) {
            QAUPoly* g = qaupoly_gcd(L, ps[i]);
            QAUPoly* prod = qaupoly_mul(L, ps[i]);
            QAUPoly *q = NULL, *r = NULL;
            if (g && qaupoly_divrem(prod, g, &q, &r)) {
                qaupoly_free(L);
                L = q;
                qaupoly_free(r);
            } else {
                /* Should not happen — gcd divides product exactly. */
                if (q) qaupoly_free(q);
                if (r) qaupoly_free(r);
                qaupoly_free(L);
                L = NULL;
            }
            if (g) qaupoly_free(g);
            qaupoly_free(prod);
        }
        if (L && !qaupoly_is_zero(L)) {
            QAUPoly* monic = qaupoly_make_monic(L);
            if (monic) {
                result = qaupoly_to_expr_alpha(monic, poly_var->data.symbol.name,
                                               alpha_render);
                qaupoly_free(monic);
            }
        }
        if (L) qaupoly_free(L);
    }

    for (size_t i = 0; i < argc; i++) if (ps[i]) qaupoly_free(ps[i]);
    free(ps);
    for (size_t i = 0; i < vc; i++) expr_free(vars[i]);
    free(vars);
    if (alpha_render) expr_free(alpha_render);
    qaext_free(ext);
    return result;
}

/* A plain polynomial: numbers and symbols under Plus, Times and Power with a
 * non-negative integer exponent (the numerator or denominator of a Together). */
static bool lcm_plain_polynomial(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return e->type != EXPR_STRING;
    if (e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Rational || h == SYM_Complex) return true;
    if (h == SYM_Power)
        return e->data.function.arg_count == 2
            && e->data.function.args[1]->type == EXPR_INTEGER
            && e->data.function.args[1]->data.integer >= 0
            && lcm_plain_polynomial(e->data.function.args[0]);
    if (h != SYM_Plus && h != SYM_Times) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!lcm_plain_polynomial(e->data.function.args[i])) return false;
    return true;
}

/* PolynomialLCM of rational functions whose denominators hold symbols
 * (b/a + x^3, a coefficient rational in a parameter): with p_i = n_i/d_i
 * after Together, the LCM is LCM(n_i)/GCD(d_i) -- the convention of the
 * reference system (PolynomialLCM[1, b/a + x^3] = b + a x^3, and
 * PolynomialLCM[b/a + x, b/a + x] = (b + a x)/a).  NULL when every
 * denominator is a number (the paths below handle those) or a numerator or
 * denominator is not a plain polynomial.  Before this, such a call stayed
 * unevaluated, and ParallelMixedTower's linear solve over Q(a, b) read the
 * unevaluated LCM as a nonzero residual ("solution does not verify"). */
static bool lcm_has_symbolic_denominator(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2
        && e->data.function.args[1]->type == EXPR_INTEGER
        && e->data.function.args[1]->data.integer < 0
        && !is_number(e->data.function.args[0])) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (lcm_has_symbolic_denominator(e->data.function.args[i])) return true;
    return false;
}

static Expr* polynomiallcm_symbolic_denominators(Expr** args, size_t n) {
    bool any = false;
    for (size_t i = 0; i < n && !any; i++) any = lcm_has_symbolic_denominator(args[i]);
    if (!any) return NULL;
    Expr** nums = calloc(n, sizeof(Expr*));
    Expr** dens = calloc(n, sizeof(Expr*));
    bool symbolic = false, plain = true;
    for (size_t i = 0; i < n; i++) {
        Expr* t = internal_together((Expr*[]){ expr_copy(args[i]) }, 1);
        dens[i] = internal_denominator((Expr*[]){ expr_copy(t) }, 1);
        nums[i] = internal_numerator((Expr*[]){ t }, 1);
        if (!is_number(dens[i])) symbolic = true;
        if (!lcm_plain_polynomial(nums[i]) || !lcm_plain_polynomial(dens[i])) plain = false;
    }
    Expr* result = NULL;
    if (symbolic && plain) {
        Expr* l = internal_polynomiallcm(nums, n);           /* consumes nums[i] */
        Expr* g = internal_polynomialgcd(dens, n);           /* consumes dens[i] */
        result = internal_times((Expr*[]){ l, internal_power((Expr*[]){ g, expr_new_integer(-1) }, 2) }, 2);
    } else {
        for (size_t i = 0; i < n; i++) { expr_free(nums[i]); expr_free(dens[i]); }
    }
    free(nums);
    free(dens);
    return result;
}

static Expr* polynomiallcm_core(Expr* res);

/* PolynomialLCM with a fractional power of a non-numeric base, or another
 * opaque kernel, in a coefficient (-3 + 2 Sqrt[c] w, the Euler parameter of a
 * conic over Q(a, b, c)): every path above declines it, since collect_variables
 * reads Sqrt[c] as the variable c.  The kernel is an indeterminate of its own,
 * as PolynomialGCD and Factor treat it: map each kernel to a fresh symbol
 * (poly_kernels_to_symbols, one map over all the arguments), take the LCM
 * there, and map back.  Independence can only miss a common factor, never
 * invent one.  NULL when there is no kernel or the mapped call declines too.
 * Before this the call stayed unevaluated, and ParallelMixedTower's prime
 * loop over Q(params)(Sqrt[c])(w) stalled on the unevaluated head. */
static Expr* polynomiallcm_kernels(Expr* res, size_t n) {
    Expr** cp = malloc(sizeof(Expr*) * n);
    for (size_t i = 0; i < n; i++) cp[i] = expr_copy(res->data.function.args[i]);
    Expr* lst = expr_new_function(expr_new_symbol(SYM_List), cp, n);
    free(cp);
    PolyKernelMap map;
    Expr* fwd = poly_kernels_to_symbols(lst, &map);
    expr_free(lst);
    if (!fwd) return NULL;
    Expr* call = expr_new_function(expr_new_symbol(SYM_PolynomialLCM),
                                   fwd->data.function.args, fwd->data.function.arg_count);
    fwd->data.function.arg_count = 0;               /* args adopted by call */
    expr_free(fwd);
    Expr* l = polynomiallcm_core(call);
    if (!l) l = polynomiallcm_symbolic_denominators(call->data.function.args,
                                                    call->data.function.arg_count);
    expr_free(call);
    Expr* out = NULL;
    if (l) {
        out = eval_and_free(poly_symbols_to_kernels(l, &map));
        expr_free(l);
    }
    poly_kernel_map_free(&map);
    return out;
}

Expr* builtin_polynomiallcm(Expr* res) {
    if (res->type == EXPR_FUNCTION) {
        POLY_NORMALIZE_OPTIONS(builtin_polynomiallcm, POLY_OPT_DEFAULTS);
        Expr* g = poly_gcdlcm_over_exponent_generators(res, SYM_PolynomialLCM);
        if (g) return g;
    }
    Expr* r = polynomiallcm_core(res);
    if (r) return r;
    /* every path declined: coefficients rational in a parameter (no options) */
    size_t n = res->type == EXPR_FUNCTION ? res->data.function.arg_count : 0;
    for (size_t i = 0; i < n; i++)
        if (res->data.function.args[i]->type == EXPR_FUNCTION
            && res->data.function.args[i]->data.function.head->type == EXPR_SYMBOL
            && (res->data.function.args[i]->data.function.head->data.symbol.name == SYM_Rule
                || res->data.function.args[i]->data.function.head->data.symbol.name == SYM_RuleDelayed))
            return NULL;
    if (n < 2 || internal_args_contain_inexact(res)) return NULL;
    r = polynomiallcm_symbolic_denominators(res->data.function.args, n);
    if (r) return r;
    return polynomiallcm_kernels(res, n);
}

static Expr* polynomiallcm_core(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;

    /* Modulus -> p: the LCM over GF(p) (ratfun_gcd.inc).  When that declines
     * the call stays unevaluated: the classical path below does not know the
     * option and multiplied the Rule into the answer as a factor. */
    {
        size_t base_argc = 0;
        Expr* mod_p = poly_modulus_option(res, &base_argc);
        if (mod_p) {
            if (base_argc == 0 || mod_p->type != EXPR_INTEGER || mod_p->data.integer < 2)
                return NULL;
            if (base_argc == 1)
                return internal_polynomialmod((Expr*[]){ expr_copy(res->data.function.args[0]),
                                                         expr_copy(mod_p) }, 2);
            return ratfun_polynomial_lcm(res->data.function.args, base_argc,
                                         (uint64_t)mod_p->data.integer);
        }
    }

    /* Strip a trailing Extension -> α option.  Extension -> Automatic
     * triggers extension_autodetect_args on the polynomial arguments. */
    size_t poly_argc = res->data.function.arg_count;
    bool auto_flag = false;
    const Expr* alpha = extract_extension_option_full(res, &poly_argc, &auto_flag);
    Expr* alpha_auto = NULL;
    QATower* auto_tower = NULL;
    if (!alpha && auto_flag && poly_argc >= 1) {
        auto_tower = extension_autodetect_args(res->data.function.args,
                                               poly_argc);
        if (auto_tower && auto_tower->n == 1) {
            alpha_auto = expr_copy(auto_tower->alpha_renders[0]);
            alpha = alpha_auto;
        }
    }
    /* Every arity over Q[vars, kernels] in one FLINT context, the classical
     * fold's shape kept (ratfun_gcd.inc); algebraic and inexact coefficients
     * go on to the paths below. */
    if (!alpha && !auto_flag && poly_argc == res->data.function.arg_count && poly_argc >= 2) {
        Expr* l = ratfun_polynomial_lcm(res->data.function.args, poly_argc, 0);
        if (l) {
            if (auto_tower) qa_tower_free(auto_tower);
            return l;
        }
    }
    if (poly_argc != res->data.function.arg_count) {
        if (poly_argc == 0) {
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return NULL;
        }
        if (alpha) {
            Expr* ext_result = polynomiallcm_with_extension(
                res->data.function.args, poly_argc, alpha);
            if (ext_result) {
                if (alpha_auto) expr_free(alpha_auto);
                if (auto_tower) qa_tower_free(auto_tower);
                return ext_result;
            }
        }
        if (auto_tower && auto_tower->n >= 2
            && !internal_args_contain_inexact(res)) {
            /* Phase C: multi-α univariate. */
            Expr* tower_result = qa_polynomiallcm_with_tower(
                res->data.function.args, poly_argc, auto_tower);
            if (tower_result) {
                if (alpha_auto) expr_free(alpha_auto);
                qa_tower_free(auto_tower);
                return tower_result;
            }
        }
        if (auto_tower && !internal_args_contain_inexact(res)) {
            /* Phase D: multivariate tower fallback (covers both n=1
             * multivariate single-α and n>=2 multivariate multi-α). */
            Expr* tower_result = qa_polynomiallcm_with_tower_multivar(
                res->data.function.args, poly_argc, auto_tower);
            if (tower_result) {
                if (alpha_auto) expr_free(alpha_auto);
                qa_tower_free(auto_tower);
                return tower_result;
            }
        }
        if (alpha_auto) { expr_free(alpha_auto); alpha_auto = NULL; }
        if (auto_tower) { qa_tower_free(auto_tower); auto_tower = NULL; }
        Expr* trimmed = expr_rebuild_call(res, res->data.function.args,
                                          poly_argc);
        Expr* result = builtin_polynomiallcm(trimmed);
        expr_free(trimmed);
        return result;
    }
    /* No options stripped but auto-detect may still have produced an α. */
    if (alpha) {
        Expr* ext_result = polynomiallcm_with_extension(
            res->data.function.args, poly_argc, alpha);
        if (ext_result) {
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return ext_result;
        }
    }
    if (auto_tower && auto_tower->n >= 2
        && !internal_args_contain_inexact(res)) {
        /* Phase C univariate. */
        Expr* tower_result = qa_polynomiallcm_with_tower(
            res->data.function.args, poly_argc, auto_tower);
        if (tower_result) {
            if (alpha_auto) expr_free(alpha_auto);
            qa_tower_free(auto_tower);
            return tower_result;
        }
    }
    if (auto_tower && !internal_args_contain_inexact(res)) {
        /* Phase D multivariate fallback. */
        Expr* tower_result = qa_polynomiallcm_with_tower_multivar(
            res->data.function.args, poly_argc, auto_tower);
        if (tower_result) {
            if (alpha_auto) expr_free(alpha_auto);
            qa_tower_free(auto_tower);
            return tower_result;
        }
    }
    {
        if (alpha_auto) expr_free(alpha_auto);
        if (auto_tower) qa_tower_free(auto_tower);
    }

    /* Force-rationalise inexact coefficients so the exact LCM algorithm
     * applies; numericalise the final result. See builtin_polynomialgcd
     * above for the rationale. */
    if (internal_args_contain_inexact(res)) {
        return internal_rationalize_then_numericalize_algebraic(res, builtin_polynomiallcm,
                                                               internal_inexact_rescale_drop);
    }

    size_t count = res->data.function.arg_count;
    if (count == 0) return NULL;
    BPList* bps = malloc(sizeof(BPList) * count);
    for (size_t i = 0; i < count; i++) {
        bp_init(&bps[i]);
        decompose_to_bp(res->data.function.args[i], &bps[i]);
    }

    Expr* numL = expr_new_integer(1);
    for (size_t i = 0; i < count; i++) {
        Expr* num_i = expr_new_integer(1);
        for (size_t j = 0; j < bps[i].count; j++) {
            if (bps[i].data[j].exp->type == EXPR_INTEGER && bps[i].data[j].exp->data.integer == 1) {
                if (is_number(bps[i].data[j].base)) {
                    Expr* next = internal_times((Expr*[]){num_i, expr_copy(bps[i].data[j].base)}, 2);
                    num_i = next;
                    expr_free(bps[i].data[j].exp);
                    bps[i].data[j].exp = expr_new_integer(0);
                }
            }
        }
        if (i == 0) {
            expr_free(numL);
            numL = num_i;
        } else {
            Expr* next = my_number_lcm(numL, num_i);
            expr_free(numL);
            expr_free(num_i);
            numL = next;
        }
    }
    
    Expr** common_args = malloc(sizeof(Expr*) * 1024);
    size_t common_count = 0;
    size_t common_cap = 1024;
    
    for (size_t i = 0; i < bps[0].count; i++) {
        Expr* base = bps[0].data[i].base;
        if (bps[0].data[i].exp->type != EXPR_INTEGER || bps[0].data[i].exp->data.integer <= 0) continue;
        
        int64_t min_exp = bps[0].data[i].exp->data.integer;
        bool in_all = true;
        for (size_t k = 1; k < count; k++) {
            bool found = false;
            for (size_t j = 0; j < bps[k].count; j++) {
                if (expr_eq(bps[k].data[j].base, base) && bps[k].data[j].exp->type == EXPR_INTEGER) {
                    found = true;
                    if (bps[k].data[j].exp->data.integer < min_exp) {
                        min_exp = bps[k].data[j].exp->data.integer;
                    }
                    break;
                }
            }
            if (!found) { in_all = false; break; }
        }
        
        if (in_all && min_exp > 0) {
            if (common_count == common_cap) { common_cap *= 2; common_args = realloc(common_args, sizeof(Expr*) * common_cap); }
            if (min_exp == 1) {
                common_args[common_count++] = expr_copy(base);
            } else {
                common_args[common_count++] = internal_power((Expr*[]){expr_copy(base), expr_new_integer(min_exp)}, 2);
            }
            for (size_t k = 0; k < count; k++) {
                for (size_t j = 0; j < bps[k].count; j++) {
                    if (expr_eq(bps[k].data[j].base, base)) {
                        int64_t v = bps[k].data[j].exp->data.integer - min_exp;
                        expr_free(bps[k].data[j].exp);
                        bps[k].data[j].exp = expr_new_integer(v);
                        break;
                    }
                }
            }
        }
    }

    // Handle denominators (negative exponents)
    Expr** den_bases = malloc(sizeof(Expr*) * 1024);
    size_t den_bases_count = 0;
    size_t den_bases_cap = 1024;
    
    for (size_t i = 0; i < count; i++) {
        for (size_t j = 0; j < bps[i].count; j++) {
            if (bps[i].data[j].exp->type != EXPR_INTEGER || bps[i].data[j].exp->data.integer >= 0) continue;
            Expr* base = bps[i].data[j].base;
            bool found = false;
            for (size_t k = 0; k < den_bases_count; k++) {
                if (expr_eq(den_bases[k], base)) { found = true; break; }
            }
            if (!found) {
                if (den_bases_count == den_bases_cap) { den_bases_cap *= 2; den_bases = realloc(den_bases, sizeof(Expr*) * den_bases_cap); }
                den_bases[den_bases_count++] = expr_copy(base);
            }
        }
    }
    
    for (size_t i = 0; i < den_bases_count; i++) {
        Expr* base = den_bases[i];
        int64_t max_exp = -INT64_MAX; 
        for (size_t k = 0; k < count; k++) {
            int64_t e = 0;
            for (size_t j = 0; j < bps[k].count; j++) {
                if (expr_eq(bps[k].data[j].base, base) && bps[k].data[j].exp->type == EXPR_INTEGER) {
                    e = bps[k].data[j].exp->data.integer;
                    break;
                }
            }
            if (e > max_exp) max_exp = e;
        }
        
        if (max_exp < 0) {
            if (common_count == common_cap) { common_cap *= 2; common_args = realloc(common_args, sizeof(Expr*) * common_cap); }
            if (max_exp == -1) {
                common_args[common_count++] = internal_power((Expr*[]){expr_copy(base), expr_new_integer(-1)}, 2);
            } else {
                common_args[common_count++] = internal_power((Expr*[]){expr_copy(base), expr_new_integer(max_exp)}, 2);
            }
        }
        
        for (size_t k = 0; k < count; k++) {
            for (size_t j = 0; j < bps[k].count; j++) {
                if (expr_eq(bps[k].data[j].base, base)) {
                    expr_free(bps[k].data[j].exp);
                    bps[k].data[j].exp = expr_new_integer(0);
                    break;
                }
            }
        }
    }

    for (size_t i = 0; i < den_bases_count; i++) expr_free(den_bases[i]);
    free(den_bases);

    Expr** rems = malloc(sizeof(Expr*) * count);
    for (size_t i = 0; i < count; i++) {
        rems[i] = rebuild_from_bp(&bps[i]);
        bp_free(&bps[i]);
    }
    free(bps);
    
    size_t v_count = 0, v_cap = 16;
    Expr** vars = malloc(sizeof(Expr*) * v_cap);
    for (size_t i = 0; i < count; i++) {
        collect_variables(rems[i], &vars, &v_count, &v_cap);
    }
    if (v_count > 0) qsort(vars, v_count, sizeof(Expr*), compare_expr_ptrs);

    /* If any input is not a polynomial in the collected variables (e.g.   */
    /* contains rational/symbolic exponents like y^(1/3)), bail out and    */
    /* leave the expression unevaluated -- otherwise poly_gcd_internal /   */
    /* exact_poly_div will loop forever on non-polynomial inputs.          */
    bool all_poly = true;
    for (size_t i = 0; i < count; i++) {
        if (!is_polynomial(rems[i], vars, v_count)) { all_poly = false; break; }
    }
    if (!all_poly) {
        for (size_t i = 0; i < count; i++) expr_free(rems[i]);
        free(rems);
        for (size_t i = 0; i < v_count; i++) expr_free(vars[i]);
        free(vars);
        expr_free(numL);
        for (size_t i = 0; i < common_count; i++) expr_free(common_args[i]);
        free(common_args);
        return NULL;
    }

    Expr* cur_lcm = expr_copy(rems[0]);
    for (size_t i = 1; i < count; i++) {
        Expr* cur_gcd = poly_gcd_internal(cur_lcm, rems[i], vars, v_count);
        Expr* next_lcm;
        if (cur_gcd->type == EXPR_INTEGER && cur_gcd->data.integer == 1) {
            next_lcm = internal_times((Expr*[]){expr_copy(cur_lcm), expr_copy(rems[i])}, 2);
        } else {
            Expr* Q1 = exact_poly_div(cur_lcm, cur_gcd, vars, v_count);
            Expr* Q2 = exact_poly_div(rems[i], cur_gcd, vars, v_count);
            if (!Q1) Q1 = expr_copy(cur_lcm); 
            if (!Q2) Q2 = expr_copy(rems[i]); 
            
            int c1 = (Q1->type == EXPR_FUNCTION && Q1->data.function.head->type == EXPR_SYMBOL && Q1->data.function.head->data.symbol.name == SYM_Plus) ? Q1->data.function.arg_count : 1;
            int c2 = (Q2->type == EXPR_FUNCTION && Q2->data.function.head->type == EXPR_SYMBOL && Q2->data.function.head->data.symbol.name == SYM_Plus) ? Q2->data.function.arg_count : 1;
            
            if (c1 <= c2) {
                next_lcm = internal_times((Expr*[]){Q1, expr_copy(rems[i])}, 2);
                expr_free(Q2);
            } else {
                next_lcm = internal_times((Expr*[]){expr_copy(cur_lcm), Q2}, 2);
                expr_free(Q1);
            }
        }
        expr_free(cur_gcd);
        expr_free(cur_lcm); 
        cur_lcm = next_lcm;
    }
    
    size_t final_count = 0;
    if (!(numL->type == EXPR_INTEGER && numL->data.integer == 1)) final_count++;
    final_count += common_count;
    if (!(cur_lcm->type == EXPR_INTEGER && cur_lcm->data.integer == 1)) final_count++;
    
    if (final_count == 0) {
        free(common_args);
        for(size_t i=0; i<v_count; i++) expr_free(vars[i]);
        free(vars);
        expr_free(numL);
        { for(size_t i=0; i<count; i++) expr_free(rems[i]); free(rems); }
        /* cur_lcm is the Integer 1 (final_count == 0 implies it). Reuse
         * it instead of allocating a fresh one and leaking the existing. */
        return cur_lcm;
    }
    
    Expr** final_args = malloc(sizeof(Expr*) * final_count);
    size_t idx = 0;
    if (!(numL->type == EXPR_INTEGER && numL->data.integer == 1)) final_args[idx++] = numL;
    else expr_free(numL);
    for (size_t i = 0; i < common_count; i++) final_args[idx++] = common_args[i];
    if (!(cur_lcm->type == EXPR_INTEGER && cur_lcm->data.integer == 1)) final_args[idx++] = cur_lcm;
    else expr_free(cur_lcm);
    
    Expr* result;
    if (idx == 1) result = final_args[0];
    else result = internal_times(final_args, idx);
    
    free(common_args); 
    for (size_t i = 0; i < v_count; i++) expr_free(vars[i]);
    free(vars);
    { for(size_t i=0; i<count; i++) expr_free(rems[i]); free(rems); }
    free(final_args);
    return result;
}


static bool is_threadable_head(Expr* head) {
    if (head->type != EXPR_SYMBOL) return false;
    const char* s = head->data.symbol.name;
    return s == SYM_List || s == SYM_Equal || s == SYM_Unequal ||
           s == SYM_Less || s == SYM_LessEqual || s == SYM_Greater ||
           s == SYM_GreaterEqual || s == SYM_Inequality ||
           s == SYM_And || s == SYM_Or ||
           s == SYM_Not || s == SYM_SameQ || s == SYM_UnsameQ;
}

typedef struct {
    Expr* base;
    Expr* exp;
    Expr** coeffs;
    size_t coeff_count;
    size_t coeff_cap;
} CollectGroup;

/* Compute the residual BP list = `term_bp` minus k copies of every
 * factor in `var_bp`. Caller pre-validated that get_k(term_bp,
 * var_bp) == k, so each var_bp factor is present in term_bp with
 * sufficient exponent. Returns a fresh BPList with the leftover
 * factors. Uses integer-exp arithmetic; non-integer exponents are
 * preserved unchanged when their structural copy matches (those would
 * have produced k==1 from get_k anyway). */
static void bp_compute_residual(BPList* term_bp, BPList* var_bp,
                                int64_t k, BPList* out) {
    bp_init(out);
    /* Build a "consumed exponent per term_bp index" map. */
    int64_t* consumed = calloc(term_bp->count, sizeof(int64_t));
    for (size_t vi = 0; vi < var_bp->count; vi++) {
        Expr* vb = var_bp->data[vi].base;
        Expr* ve = var_bp->data[vi].exp;
        for (size_t tj = 0; tj < term_bp->count; tj++) {
            if (expr_eq(vb, term_bp->data[tj].base)) {
                if (ve->type == EXPR_INTEGER) {
                    consumed[tj] += k * ve->data.integer;
                } else {
                    /* Non-integer var exp: get_k returned 1, exponent
                     * matches structurally — consume the whole. */
                    consumed[tj] = -1; /* sentinel: drop entirely */
                }
                break;
            }
        }
    }
    for (size_t tj = 0; tj < term_bp->count; tj++) {
        Expr* tb = term_bp->data[tj].base;
        Expr* te = term_bp->data[tj].exp;
        if (consumed[tj] == -1) continue;  /* dropped */
        if (te->type == EXPR_INTEGER && consumed[tj] > 0) {
            int64_t rem = te->data.integer - consumed[tj];
            if (rem == 0) continue;
            Expr* re = expr_new_integer(rem);
            bp_add(out, tb, re);
            expr_free(re);
        } else {
            bp_add(out, tb, te);
        }
    }
    free(consumed);
}

/* Gather every power of the key's base `b` in a term's BP list into ONE
 * entry (b, total exponent): decompose_to_bp leaves x^n as the opaque base
 * x^n and splits x^(n + 1) into x and x^n, so the key x never met its
 * symbolic power (audit Collect#1/#2: a x^n + b x^n was not collected, and
 * a x^(n+1) + b x^(n+1) came back as x (a x^n + b x^n)).  A no-op for a term
 * with at most one plain power of b. */
/* An entry (b^e)^k that IS b^(e k): b^e with a symbolic exponent e (a
 * numeric one decompose_to_bp has already split off), raised to an integer
 * k.  (x^(4/3))^(-3/4) is not x^-1 off the positive axis, so a fractional k
 * keeps the entry opaque. */
static bool bp_power_of_base(const Expr* tb, const Expr* k, const Expr* b) {
    return head_is((Expr*)tb, SYM_Power) && tb->data.function.arg_count == 2 &&
           expr_eq(tb->data.function.args[0], (Expr*)b) && k->type == EXPR_INTEGER &&
           !expr_is_numeric_quantity(tb->data.function.args[1]);
}

static void bp_merge_base_powers(BPList* l, Expr* b) {
    size_t hits = 0;
    bool opaque = false;
    for (size_t j = 0; j < l->count; j++) {
        Expr* tb = l->data[j].base;
        if (expr_eq(tb, b)) hits++;
        else if (bp_power_of_base(tb, l->data[j].exp, b)) { hits++; opaque = true; }
    }
    if (hits == 0 || (hits == 1 && !opaque)) return;
    Expr* total = NULL;
    BPList rest;
    bp_init(&rest);
    for (size_t j = 0; j < l->count; j++) {
        Expr* tb = l->data[j].base;
        Expr* tx = l->data[j].exp;
        Expr* e = NULL;
        if (expr_eq(tb, b)) e = expr_copy(tx);
        else if (bp_power_of_base(tb, tx, b))
            e = internal_times((Expr*[]){ expr_copy(tb->data.function.args[1]), expr_copy(tx) }, 2);
        if (!e) { bp_add(&rest, tb, tx); continue; }
        total = total ? internal_plus((Expr*[]){ total, e }, 2) : e;
    }
    bp_add(&rest, b, total);
    expr_free(total);
    bp_free(l);
    *l = rest;
}

static Expr* collect_internal(Expr* expr, Expr** vars, size_t num_vars, size_t var_idx, Expr* h) {
    if (expr->type == EXPR_FUNCTION && is_threadable_head(expr->data.function.head)) {
        bool is_ineq = (expr->data.function.head->type == EXPR_SYMBOL
                        && expr->data.function.head->data.symbol.name == SYM_Inequality);
        size_t count = expr->data.function.arg_count;
        Expr** new_args = malloc(sizeof(Expr*) * count);
        for (size_t i = 0; i < count; i++) {
            if (is_ineq && (i & 1u) == 1)
                new_args[i] = expr_copy(expr->data.function.args[i]);
            else
                new_args[i] = collect_internal(expr->data.function.args[i], vars, num_vars, var_idx, h);
        }
        /* expr_new_function copies the args array (not its elements). */
        Expr* threaded = expr_new_function(expr_copy(expr->data.function.head), new_args, count);
        free(new_args);
        return eval_and_free(threaded);
    }

    if (var_idx == num_vars) {
        if (h) {
            /* The user's h runs at the caller's builtin depth, as threading
             * does (alg_thread_call): Collect[e, v, Together] answers with
             * the user-level factored Together ((a b)/(x0 (1 + x0)), not
             * (a b)/(x0 + x0^2)), as in the reference (FeynCalc Solve3). */
            int* depth = eval_builtin_depth_counter();
            int saved = *depth;
            if (*depth > 0) (*depth)--;
            Expr* r = eval_and_free(expr_new_function(expr_copy(h), (Expr*[]){expr_copy(expr)}, 1));
            *depth = saved;
            return r;
        }
        return expr_copy(expr);
    }

    Expr* var = vars[var_idx];

    /* Plus keys must be treated as opaque atoms: expanding the input
     * with respect to a Plus pattern would distribute it across Times
     * factors and destroy the Plus subterm we are trying to collect
     * on. Skip expansion in that case. Times / atomic / Power keys
     * still benefit from expansion to surface the var^k structure.
     *
     * MMA's `Collect[a (c+s) + b (c+s), c+s]` returns `(a+b)(c+s)`,
     * not the distributed `a c + a s + b c + b s`. */
    bool key_is_plus = (var->type == EXPR_FUNCTION
                        && var->data.function.head
                        && var->data.function.head->type == EXPR_SYMBOL
                        && var->data.function.head->data.symbol.name == SYM_Plus);

    Expr* expanded = key_is_plus ? expr_copy(expr) : expr_expand_patt(expr, var);
    if (!expanded) return expr_copy(expr);

    size_t term_count = 1;
    Expr** terms = &expanded;
    if (expanded->type == EXPR_FUNCTION && expanded->data.function.head->type == EXPR_SYMBOL && expanded->data.function.head->data.symbol.name == SYM_Plus) {
        term_count = expanded->data.function.arg_count;
        terms = expanded->data.function.args;
    }

    /* Decompose the key. Two paths:
     *
     * 1. Single-base key (var_bp.count == 1) -- atoms `x`, powers
     *    `Power[x, e]`, Plus keys `Plus[c, s]`. Group each term by
     *    `term_exp / var_exp`, the rational/symbolic exponent at which
     *    the key's base appears in the term. This handles non-integer
     *    exponents like `Sqrt[x] = x^(1/2)` correctly.
     *
     * 2. Multi-factor key (var_bp.count > 1) -- Times monomials
     *    `x*y*z`, etc. Use `get_k` to find the integer multiplicity at
     *    which `var` divides the term. For these keys, fractional
     *    "k" doesn't have a coherent meaning (you can't have half a
     *    `x*y`), so the integer-only ratio is what matches MMA's
     *    behaviour. */
    BPList var_bp;
    bp_init(&var_bp);
    decompose_to_bp(var, &var_bp);

    typedef struct { Expr* k_expr; int64_t k_int; bool int_form; Expr** coeffs; size_t cc, ccap; } CGrp;
    size_t gcap = 8, gcount = 0;
    CGrp* groups = malloc(sizeof(CGrp) * gcap);

    bool single_base = (var_bp.count == 1);
    Expr* sb_base = single_base ? var_bp.data[0].base : NULL;
    Expr* sb_exp  = single_base ? var_bp.data[0].exp  : NULL;

    for (size_t i = 0; i < term_count; i++) {
        Expr* term = terms[i];
        BPList term_bp;
        bp_init(&term_bp);
        decompose_to_bp(term, &term_bp);

        if (single_base && !head_is(sb_base, SYM_Power) && !expr_is_integer_like(sb_base))
            bp_merge_base_powers(&term_bp, sb_base);

        Expr* k_expr = NULL;       /* group key for single_base path */
        int64_t k_int = 0;          /* group key for multi-factor path */
        bool int_form = !single_base;
        Expr* coeff = NULL;

        if (single_base) {
            int matched_idx = -1;
            for (size_t j = 0; j < term_bp.count; j++) {
                /* An integer literal to an integer power is a numeric
                 * coefficient, never a power of the key: the `2` in
                 * Collect[2 x + 2 y, Sqrt[2]] is not Sqrt[2]^2 (it stays
                 * 2 x + 2 y). Genuine radicals (exponent 1/2, ...) still
                 * match. */
                if (expr_is_integer_like(term_bp.data[j].base)
                    && term_bp.data[j].exp->type == EXPR_INTEGER)
                    continue;
                if (expr_eq(sb_base, term_bp.data[j].base)) {
                    matched_idx = (int)j;
                    break;
                }
            }
            /* Power-of-power fallback: Collect target is `Power[B, e_t]`
             * (an atomic Power decomposition because e_t is symbolic /
             * Times) and a term factor is some other power of the same
             * primitive base B. Compute k such that the term factor
             * equals (target)^k by exponent ratio: e_term_eff / e_t.
             *
             * Examples handled here that the expr_eq match cannot:
             *   target x^c, term factor x^(2c)              -> k = 2
             *   target Power[x, c], term factor Power[x, 3c] -> k = 3
             *   target x^(c+1), term factor x^(2c+2)         -> k = 2
             *
             * Only matches positive integer ratios (matches the integer-
             * integer sb_exp branch's semantics). */
            int pop_match_k_int = 0;
            if (matched_idx == -1 &&
                sb_base->type == EXPR_FUNCTION &&
                sb_base->data.function.head->type == EXPR_SYMBOL &&
                sb_base->data.function.head->data.symbol.name == SYM_Power &&
                sb_base->data.function.arg_count == 2) {
                Expr* B   = sb_base->data.function.args[0];
                Expr* e_t = sb_base->data.function.args[1];
                for (size_t j = 0; j < term_bp.count; j++) {
                    Expr* tb = term_bp.data[j].base;
                    Expr* tx = term_bp.data[j].exp;
                    /* Effective B-exponent contributed by this entry. */
                    Expr* e_term_eff = NULL;
                    /* (B^a)^tx is B^(a tx) only for an integer tx: on the
                     * principal branch Sqrt[E^(2 x)] is E^x only where
                     * -Pi/2 < Im[x] <= Pi/2 (it is -E^x at x = 2 I), so
                     * a fractional tx keeps the entry opaque, as in
                     * bp_power_of_base.  Collect[E^x + Sqrt[E^(2 x)], E^x]
                     * was 2 E^x, and Simplify then proved
                     * Sqrt[E^(2 x)] - E^x == 0. */
                    if (expr_eq(B, tb)) {
                        e_term_eff = expr_copy(tx);
                    } else if (tb->type == EXPR_FUNCTION &&
                               tb->data.function.head->type == EXPR_SYMBOL &&
                               tb->data.function.head->data.symbol.name == SYM_Power &&
                               tb->data.function.arg_count == 2 &&
                               tx->type == EXPR_INTEGER &&
                               expr_eq(B, tb->data.function.args[0])) {
                        e_term_eff = internal_times((Expr*[]){
                            expr_copy(tb->data.function.args[1]),
                            expr_copy(tx) }, 2);
                    }
                    if (!e_term_eff) continue;

                    Expr* inv_e_t = internal_power((Expr*[]){
                        expr_copy(e_t), expr_new_integer(-1) }, 2);
                    Expr* k_cand = internal_times((Expr*[]){
                        e_term_eff, inv_e_t }, 2);
                    if (k_cand->type == EXPR_INTEGER && k_cand->data.integer >= 1) {
                        matched_idx = (int)j;
                        pop_match_k_int = (int)k_cand->data.integer;
                    }
                    expr_free(k_cand);
                    if (matched_idx != -1) break;
                }
            }
            /* A real exponent keeps x^2.5 whole in the decomposition (base
             * x^2.5, exponent 1): with the key x, such a factor is the key to
             * that power, so a x^2.5 + b x^2.5 collects to (a + b) x^2.5
             * (audit Collect#3). */
            Expr* real_k = NULL;
            if (matched_idx == -1 && sb_exp->type == EXPR_INTEGER && sb_exp->data.integer == 1) {
                for (size_t j = 0; j < term_bp.count; j++) {
                    Expr* tb = term_bp.data[j].base;
                    Expr* tx = term_bp.data[j].exp;
                    if (head_is(tb, SYM_Power) && tb->data.function.arg_count == 2 &&
                        tb->data.function.args[1]->type == EXPR_REAL &&
                        expr_eq(tb->data.function.args[0], sb_base) &&
                        tx->type == EXPR_INTEGER && tx->data.integer == 1) {
                        matched_idx = (int)j;
                        real_k = tb->data.function.args[1];
                        break;
                    }
                }
            }
            if (real_k) {
                k_expr = expr_copy(real_k);
                BPList rest;
                bp_init(&rest);
                for (size_t j = 0; j < term_bp.count; j++) {
                    if ((int)j == matched_idx) continue;
                    bp_add(&rest, term_bp.data[j].base, term_bp.data[j].exp);
                }
                coeff = rebuild_from_bp(&rest);
                bp_free(&rest);
            } else if (matched_idx == -1) {
                k_expr = expr_new_integer(0);
                coeff = rebuild_from_bp(&term_bp);
            } else if (pop_match_k_int > 0) {
                /* Power-of-power match: k_expr is the positive integer k.
                 * Coefficient drops the matched entry (the only B-bearing
                 * entry; we matched against a single term factor). */
                k_expr = expr_new_integer(pop_match_k_int);
                BPList rest;
                bp_init(&rest);
                for (size_t j = 0; j < term_bp.count; j++) {
                    if ((int)j == matched_idx) continue;
                    bp_add(&rest, term_bp.data[j].base, term_bp.data[j].exp);
                }
                coeff = rebuild_from_bp(&rest);
                bp_free(&rest);
            } else {
                Expr* term_exp = term_bp.data[matched_idx].exp;
                /* k = term_exp / var_exp. */
                if (sb_exp->type == EXPR_INTEGER && sb_exp->data.integer == 1) {
                    k_expr = expr_copy(term_exp);
                } else if (sb_exp->type == EXPR_INTEGER && term_exp->type == EXPR_INTEGER) {
                    int64_t a = term_exp->data.integer;
                    int64_t b = sb_exp->data.integer;
                    if (b != 0 && a % b == 0) {
                        k_expr = expr_new_integer(a / b);
                    } else {
                        /* Non-integer ratio with Power key -> no clean
                         * fit; treat as no-match. */
                        k_expr = expr_new_integer(0);
                    }
                } else {
                    /* Symbolic / rational exponents: build the literal
                     * ratio so equal terms collect (group key compared
                     * by expr_eq). */
                    Expr* inv_var = internal_power((Expr*[]){expr_copy(sb_exp), expr_new_integer(-1)}, 2);
                    k_expr = internal_times((Expr*[]){expr_copy(term_exp), inv_var}, 2);
                }
                /* Coefficient: term without the matched BP entry. */
                bool zero_k = (k_expr->type == EXPR_INTEGER && k_expr->data.integer == 0);
                if (zero_k) {
                    coeff = rebuild_from_bp(&term_bp);
                } else {
                    /* Drop the matched entry. */
                    BPList rest;
                    bp_init(&rest);
                    for (size_t j = 0; j < term_bp.count; j++) {
                        if ((int)j == matched_idx) continue;
                        bp_add(&rest, term_bp.data[j].base, term_bp.data[j].exp);
                    }
                    coeff = rebuild_from_bp(&rest);
                    bp_free(&rest);
                }
            }
        } else {
            k_int = get_k(&term_bp, &var_bp);
            if (k_int == 0) {
                coeff = rebuild_from_bp(&term_bp);
            } else {
                BPList res_bp;
                bp_compute_residual(&term_bp, &var_bp, k_int, &res_bp);
                coeff = rebuild_from_bp(&res_bp);
                bp_free(&res_bp);
            }
        }
        bp_free(&term_bp);

        /* Find or create group with matching k. */
        int found = -1;
        for (size_t j = 0; j < gcount; j++) {
            if (int_form != groups[j].int_form) continue;
            if (int_form) {
                if (groups[j].k_int == k_int) { found = (int)j; break; }
            } else {
                if (expr_eq(k_expr, groups[j].k_expr)) { found = (int)j; break; }
            }
        }
        if (found == -1) {
            if (gcount == gcap) { gcap *= 2; groups = realloc(groups, sizeof(CGrp) * gcap); }
            groups[gcount].int_form = int_form;
            groups[gcount].k_int = k_int;
            groups[gcount].k_expr = single_base ? k_expr : NULL;
            groups[gcount].cc = 0;
            groups[gcount].ccap = 4;
            groups[gcount].coeffs = malloc(sizeof(Expr*) * 4);
            found = (int)gcount++;
        } else {
            if (single_base && k_expr) expr_free(k_expr);
        }
        if (groups[found].cc == groups[found].ccap) {
            groups[found].ccap *= 2;
            groups[found].coeffs = realloc(groups[found].coeffs, sizeof(Expr*) * groups[found].ccap);
        }
        groups[found].coeffs[groups[found].cc++] = coeff;
    }

    Expr** final_terms = malloc(sizeof(Expr*) * gcount);
    size_t final_count = 0;
    for (size_t i = 0; i < gcount; i++) {
        Expr* coeff_sum;
        if (groups[i].cc == 1) {
            coeff_sum = expr_copy(groups[i].coeffs[0]);
        } else {
            Expr** ca = malloc(sizeof(Expr*) * groups[i].cc);
            for (size_t j = 0; j < groups[i].cc; j++) ca[j] = expr_copy(groups[i].coeffs[j]);
            coeff_sum = internal_plus(ca, groups[i].cc);
            free(ca);
        }

        Expr* collected_coeff = collect_internal(coeff_sum, vars, num_vars, var_idx + 1, h);
        expr_free(coeff_sum);

        Expr* term;
        bool zero_group;
        if (groups[i].int_form) {
            zero_group = (groups[i].k_int == 0);
        } else {
            zero_group = (groups[i].k_expr->type == EXPR_INTEGER && groups[i].k_expr->data.integer == 0);
        }
        if (zero_group) {
            term = collected_coeff;
        } else {
            Expr* var_pow;
            if (groups[i].int_form) {
                var_pow = (groups[i].k_int == 1)
                    ? expr_copy(var)
                    : internal_power((Expr*[]){expr_copy(var), expr_new_integer(groups[i].k_int)}, 2);
            } else {
                /* Single-base key: rebuild Power[base, k_expr] (or
                 * just `base` when k_expr = 1). */
                bool k_is_one = (groups[i].k_expr->type == EXPR_INTEGER
                                 && groups[i].k_expr->data.integer == 1);
                if (k_is_one) {
                    /* var = base^var_exp; with k=1 this is just var. */
                    var_pow = expr_copy(var);
                } else {
                    /* k_expr is the multiplicity of `var` in the term:
                     * term contains var^k_expr. Build Power[var, k_expr]
                     * (NOT Power[sb_base, k_expr]) so the exponent on
                     * the actual collect target is faithful. The
                     * evaluator then folds Power[Power[x, e], k] to
                     * Power[x, e*k] automatically. */
                    var_pow = internal_power((Expr*[]){expr_copy(var), expr_copy(groups[i].k_expr)}, 2);
                }
            }
            term = internal_times((Expr*[]){collected_coeff, var_pow}, 2);
        }
        final_terms[final_count++] = term;

        if (!groups[i].int_form && groups[i].k_expr) expr_free(groups[i].k_expr);
        for (size_t j = 0; j < groups[i].cc; j++) expr_free(groups[i].coeffs[j]);
        free(groups[i].coeffs);
    }
    free(groups);
    bp_free(&var_bp);

    Expr* result;
    if (final_count == 0) result = expr_new_integer(0);
    else if (final_count == 1) result = final_terms[0];
    else result = internal_plus(final_terms, final_count);

    free(final_terms);
    expr_free(expanded);
    return result;
}

/* True when a Collect variable spec contains a pattern construct
 * (`Power[_, 1/2]`, `f[_]`, `x^_`, `f[n_] /; n > 0`, `p | q`, ...). */
static bool collect_var_is_pattern(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* hd = e->data.function.head;
    if (hd && hd->type == EXPR_SYMBOL) {
        const char* s = hd->data.symbol.name;
        if (s == SYM_Blank || s == SYM_BlankSequence || s == SYM_BlankNullSequence
            || s == SYM_Pattern || s == SYM_Optional || s == SYM_Repeated
            || s == SYM_RepeatedNull || s == SYM_PatternTest || s == SYM_Condition
            || s == SYM_Alternatives || s == SYM_Except || SYM_IS_HOLDPATTERN(s))
            return true;
    } else if (collect_var_is_pattern(hd)) {
        return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (collect_var_is_pattern(e->data.function.args[i])) return true;
    return false;
}

/* Append to `out` (deduplicated, as copies) every subexpression of `e` at
 * levels 1..Infinity -- heads excluded, as in Cases -- that matches `patt`.
 * Matched subexpressions are still descended into, so
 * Sqrt[1 + Sqrt[x]] contributes both radicals. */
static void collect_pattern_matches(Expr* e, Expr* patt,
                                    Expr*** out, size_t* n, size_t* cap) {
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* sub = e->data.function.args[i];
        MatchEnv* env = env_new();
        bool hit = match(sub, patt, env);
        env_free(env);
        if (hit) {
            bool dup = false;
            for (size_t j = 0; j < *n && !dup; j++) dup = expr_eq((*out)[j], sub);
            if (!dup) {
                if (*n == *cap) { *cap = *cap ? *cap * 2 : 8; *out = realloc(*out, sizeof(Expr*) * *cap); }
                (*out)[(*n)++] = expr_copy(sub);
            }
        }
        collect_pattern_matches(sub, patt, out, n, cap);
    }
}

static int collect_cmp_expr(const void* a, const void* b) {
    return expr_compare(*(Expr* const*)a, *(Expr* const*)b);
}

Expr* builtin_collect(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2 || res->data.function.arg_count > 3) return NULL;
    Expr* expr = res->data.function.args[0];
    Expr* vars_expr = res->data.function.args[1];
    Expr* h = (res->data.function.arg_count == 3) ? res->data.function.args[2] : NULL;

    size_t num_vars = 1;
    Expr** vars = &vars_expr;

    if (vars_expr->type == EXPR_FUNCTION && vars_expr->data.function.head->type == EXPR_SYMBOL && vars_expr->data.function.head->data.symbol.name == SYM_List) {
        num_vars = vars_expr->data.function.arg_count;
        vars = vars_expr->data.function.args;
    }

    bool any_pattern = false;
    for (size_t i = 0; i < num_vars && !any_pattern; i++)
        any_pattern = collect_var_is_pattern(vars[i]);
    if (!any_pattern) return collect_internal(expr, vars, num_vars, 0, h);

    /* Pattern variables: every distinct subexpression of `expr` matching the
     * pattern becomes a collection variable of its own, in canonical order,
     * spliced in where the pattern stood (Collect[e, {f[_], x}] collects in
     * the f[...] matches first, then x). No match leaves no variable, so
     * Collect[c + d, f[_], h] is h[c + d]. */
    Expr** ev = NULL;
    size_t en = 0, ecap = 0;
    for (size_t i = 0; i < num_vars; i++) {
        Expr** m = NULL;
        size_t mn = 0, mcap = 0;
        if (collect_var_is_pattern(vars[i])) {
            collect_pattern_matches(expr, vars[i], &m, &mn, &mcap);
            if (mn > 1) qsort(m, mn, sizeof(Expr*), collect_cmp_expr);
        } else {
            m = malloc(sizeof(Expr*));
            m[0] = expr_copy(vars[i]);
            mn = 1;
        }
        for (size_t j = 0; j < mn; j++) {
            bool dup = false;
            for (size_t k = 0; k < en && !dup; k++) dup = expr_eq(ev[k], m[j]);
            if (dup) { expr_free(m[j]); continue; }
            if (en == ecap) { ecap = ecap ? ecap * 2 : 8; ev = realloc(ev, sizeof(Expr*) * ecap); }
            ev[en++] = m[j];
        }
        free(m);
    }

    Expr* result = collect_internal(expr, ev, en, 0, h);
    for (size_t i = 0; i < en; i++) expr_free(ev[i]);
    free(ev);
    return result;
}

/* Recursive worker for CoefficientList[expr, {v1, v2, ...}]. Builds a  */
/* nested list whose shape mirrors the variable order. Uses the bulk    */
/* coefficient-extraction helper so each level walks `expanded` once    */
/* instead of (degree+1) times.                                         */
static Expr* coeff_list_rec(Expr* expr, const PolyVars* vars, int* max_degrees, size_t num_vars, size_t var_idx) {
    if (var_idx == num_vars) return expr_copy(expr);
    bool vown;
    Expr* var = pv_get(vars, var_idx, &vown);     /* read on demand */
    int d = max_degrees[var_idx];
    Expr* expanded = expr_expand(expr);
    if (!expanded) { ll_elem_done(var, vown); return expr_copy(expr); }

    Expr** coeffs = NULL;
    bool bulk = get_all_coeffs_expanded(expanded, var, d, &coeffs);

    Expr** args = malloc(sizeof(Expr*) * (d + 1));
    for (int i = 0; i <= d; i++) {
        Expr* c = bulk ? coeffs[i] : get_coeff_expanded(expanded, var, i);
        args[i] = coeff_list_rec(c, vars, max_degrees, num_vars, var_idx + 1);
        expr_free(c);
    }
    free(coeffs);
    expr_free(expanded);
    ll_elem_done(var, vown);

    Expr* list = expr_new_function(expr_new_symbol(SYM_List), args, d + 1);
    free(args);
    return list;
}

/* Does `var` occur in `e` at polynomial level -- e itself, or inside a Plus,
 * a Times or the base of a Power (not inside an opaque Sin[x], E^x, f[x],
 * which CoefficientList keeps as coefficients)? */
static bool cl_poly_occurs(const Expr* e, const Expr* var) {
    if (expr_eq((Expr*)e, (Expr*)var)) return true;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Power && e->data.function.arg_count == 2)
        return cl_poly_occurs(e->data.function.args[0], var);
    if (h != SYM_Plus && h != SYM_Times) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (cl_poly_occurs(e->data.function.args[i], var)) return true;
    return false;
}

/* Is the expanded `e` not a polynomial in `var`: does var appear at
 * polynomial level under a power that is not a non-negative integer (1/x,
 * x^n, Sqrt[x], x^2., 1/(1 + x))? The coefficient walkers read only integer
 * powers, so such a term was silently dropped -- CoefficientList[1/x + x, x]
 * was {0, 1}. */
static bool cl_not_polynomial(const Expr* e, const Expr* var) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* k = e->data.function.args[1];
        if (!cl_poly_occurs(b, var)) return false;
        if (!(k->type == EXPR_INTEGER && k->data.integer >= 0)) return true;
        return cl_not_polynomial(b, var);
    }
    if (h != SYM_Plus && h != SYM_Times) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (cl_not_polynomial(e->data.function.args[i], var)) return true;
    return false;
}

/* The longest List at each of the first `depth` levels of `e`, folded into
 * maxlen[0..depth). */
static void cl_max_dims(const Expr* e, size_t level, size_t depth, int64_t* maxlen) {
    if (level >= depth || !head_is((Expr*)e, SYM_List)) return;
    int64_t n = (int64_t)e->data.function.arg_count;
    if (n > maxlen[level]) maxlen[level] = n;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        cl_max_dims(e->data.function.args[i], level + 1, depth, maxlen);
}

/* CoefficientList[{p1, p2, ...}, vars]: the coefficient array of each pi,
 * all padded with 0 to one common shape (audit CoefficientList#2: the list
 * was taken as a single coefficient). */
static Expr* coefficientlist_of_list(Expr* polys, Expr* vars_expr) {
    size_t n = polys->data.function.arg_count;
    size_t depth = head_is(vars_expr, SYM_List) ? vars_expr->data.function.arg_count : 1;
    if (depth == 0) return NULL;
    Expr** rs = malloc(sizeof(Expr*) * (n ? n : 1));
    int64_t* maxlen = calloc(depth, sizeof(int64_t));
    bool ok = true;
    size_t got = 0;
    for (; got < n && ok; got++) {
        Expr* a[2] = { expr_copy(polys->data.function.args[got]), expr_copy(vars_expr) };
        rs[got] = eval_and_free(expr_new_function(expr_new_symbol(SYM_CoefficientList), a, 2));
        if (!rs[got] || !head_is(rs[got], SYM_List)) { ok = false; got++; break; }
        cl_max_dims(rs[got], 0, depth, maxlen);
    }
    Expr* out = NULL;
    if (ok) {
        Expr** dims = malloc(sizeof(Expr*) * depth);
        for (size_t d = 0; d < depth; d++) dims[d] = expr_new_integer(maxlen[d] > 0 ? maxlen[d] : 1);
        Expr* dl = expr_new_function(expr_new_symbol(SYM_List), dims, depth);
        free(dims);
        Expr** padded = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++) {
            Expr* a[2] = { rs[i], expr_copy(dl) };
            rs[i] = NULL;
            padded[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_PadRight), a, 2));
        }
        expr_free(dl);
        out = expr_new_function(expr_new_symbol(SYM_List), padded, n);
        free(padded);
    }
    for (size_t i = 0; i < got; i++) if (rs[i]) expr_free(rs[i]);
    free(rs); free(maxlen);
    return out;
}

/* e with every integer power (b^k)^q of the power variable b^k written T^q
 * (T a fresh symbol).  *rest is set when b still occurs elsewhere (x^3 in
 * the variable x^2). */
static Expr* cl_subst_power_var(const Expr* e, const Expr* b, const Expr* k, const Expr* T, bool* rest) {
    if (expr_eq((Expr*)e, (Expr*)b)) { *rest = true; return expr_copy((Expr*)e); }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    int64_t q;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2 &&
        expr_eq(e->data.function.args[0], (Expr*)b) &&
        power_var_multiple(e->data.function.args[1], k, &q))
        return q == 1 ? expr_copy((Expr*)T)
                      : expr_new_function(expr_new_symbol(SYM_Power),
                                          (Expr*[]){ expr_copy((Expr*)T), expr_new_integer(q) }, 2);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = cl_subst_power_var(e->data.function.args[i], b, k, T, rest);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return out;
}

/* CoefficientList[p, vars] with power variables b^k among vars: the
 * coefficients of p as a polynomial in b^k, as in the reference
 * (CoefficientList[e + g x^2 + i x^4 + k x^6, x^2] is {e, g, i, k};
 * CoefficientList[x^2 + y x^4, {x^2, y}] is {{0, 0}, {1, 0}, {0, 1}}).  Rubi's
 * PolyQ[u, x^v] reads it.  Each power variable becomes a fresh symbol; NULL
 * when there is none, or when some b occurs other than in such powers (the
 * general path then answers). */
static Expr* coefficientlist_power_var(Expr* p, Expr* vars) {
    bool list = head_is(vars, SYM_List);
    size_t n = list ? vars->data.function.arg_count : 1;
    Expr** vs = list ? vars->data.function.args : &vars;
    bool any = false;
    for (size_t i = 0; i < n; i++)
        if (head_is(vs[i], SYM_Power) && vs[i]->data.function.arg_count == 2 &&
            !(vs[i]->data.function.args[1]->type == EXPR_INTEGER &&
              vs[i]->data.function.args[1]->data.integer == 1)) any = true;
    if (!any || n == 0) return NULL;
    Expr** nv = malloc(sizeof(Expr*) * n);
    Expr* sub = expr_copy(p);
    bool ok = true;
    for (size_t i = 0; i < n; i++) {
        if (!(head_is(vs[i], SYM_Power) && vs[i]->data.function.arg_count == 2)) {
            nv[i] = expr_copy(vs[i]);
            continue;
        }
        char name[80];
        snprintf(name, sizeof name, "System`Private`$CoefficientListPowerVariable%u", (unsigned)i);
        nv[i] = expr_new_symbol(name);
        Expr* b = vs[i]->data.function.args[0];
        bool rest = false;
        Expr* next = eval_and_free(cl_subst_power_var(sub, b, vs[i]->data.function.args[1], nv[i], &rest));
        expr_free(sub);
        sub = next;
        if (rest || contains_any_symbol_from(sub, b)) ok = false;
    }
    Expr* out = NULL;
    if (ok) {
        Expr* nvl = list ? expr_new_function(expr_new_symbol(SYM_List), nv, n) : nv[0];
        out = eval_and_free(expr_new_function(expr_new_symbol(SYM_CoefficientList),
                                              (Expr*[]){ sub, expr_copy(nvl) }, 2));
        sub = NULL;
        bool clean = head_is(out, SYM_List);
        for (size_t i = 0; clean && i < n; i++)
            if (nv[i]->type == EXPR_SYMBOL && contains_any_symbol_from(out, nv[i])) clean = false;
        if (!clean) { expr_free(out); out = NULL; }
        expr_free(nvl);   /* owns nv[] when list; nv[0] otherwise */
    } else {
        for (size_t i = 0; i < n; i++) expr_free(nv[i]);
    }
    if (sub) expr_free(sub);
    free(nv);
    return out;
}

Expr* builtin_coefficientlist(Expr* res) {
    /* CoefficientList[poly, vars, dims]: the coefficient array padded with
     * zeros, or truncated, to dims -- PadRight of the two-argument answer
     * (audit CoefficientList#3). */
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 3) {
        Expr* dims = res->data.function.args[2];
        bool ok = dims->type == EXPR_INTEGER && dims->data.integer >= 0;
        if (head_is(dims, SYM_List)) {
            ok = dims->data.function.arg_count > 0;
            for (size_t i = 0; ok && i < dims->data.function.arg_count; i++)
                ok = dims->data.function.args[i]->type == EXPR_INTEGER &&
                     dims->data.function.args[i]->data.integer >= 0;
        }
        if (!ok) return NULL;
        Expr* ca[2] = { expr_copy(res->data.function.args[0]), expr_copy(res->data.function.args[1]) };
        Expr* cl = eval_and_free(expr_new_function(expr_new_symbol(SYM_CoefficientList), ca, 2));
        if (!head_is(cl, SYM_List)) { expr_free(cl); return NULL; }
        Expr* pa[2] = { cl, expr_copy(dims) };
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_PadRight), pa, 2));
    }
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* expr = res->data.function.args[0];
    Expr* vars_expr = res->data.function.args[1];

    if (head_is(expr, SYM_List)) return coefficientlist_of_list(expr, vars_expr);

    if (expr->type == EXPR_INTEGER && expr->data.integer == 0) {
        return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    }

    { Expr* pv = coefficientlist_power_var(expr, vars_expr); if (pv) return pv; }

    PolyVars V = { &vars_expr, NULL, 1, false };
    if (vars_expr->type == EXPR_LINKEDLIST) {
        /* a LinkedList of variables, read from its slots one at a time */
        V.arr = NULL;
        V.vl = vars_expr->data.llist;
        V.n = (size_t)ll_length(V.vl);
        if (V.n == 0) return expr_copy(expr);
    } else if (vars_expr->type == EXPR_FUNCTION && vars_expr->data.function.head->type == EXPR_SYMBOL && vars_expr->data.function.head->data.symbol.name == SYM_List) {
        V.n = vars_expr->data.function.arg_count;
        V.arr = vars_expr->data.function.args;
        if (V.n == 0) return expr_copy(expr);
    }
    size_t num_vars = V.n;

    Expr* expanded = expr_expand(expr);
    if (!expanded) return expr_copy(expr);

    /* Not a polynomial in the variables: CoefficientList::poly, unevaluated
     * (a list that omits the offending terms would be a wrong answer). */
    for (size_t i = 0; i < num_vars; i++) {
        bool o;
        Expr* v = pv_get(&V, i, &o);
        bool bad = cl_not_polynomial(expanded, v);
        ll_elem_done(v, o);
        if (bad) {
            char* s = expr_to_string_outputform(expr);
            mth_message("CoefficientList", "poly", "%s is not a polynomial.", s ? s : "");
            free(s);
            expr_free(expanded);
            return NULL;
        }
    }

    int* max_degrees = malloc(sizeof(int) * num_vars);
    for (size_t i = 0; i < num_vars; i++) {
        bool o;
        Expr* v = pv_get(&V, i, &o);
        int d = get_degree_poly(expanded, v);
        ll_elem_done(v, o);
        max_degrees[i] = (d < 0) ? 0 : d;
        /* get_degree_poly saturates at INT_MAX: the true degree is past what a
         * dense coefficient list can index (x^2982076586042450 arose inside
         * Integrate's subresultant zero test, issue #172), and d + 1 would
         * overflow the allocation below.  Leave the call unevaluated. */
        if (max_degrees[i] == INT_MAX) {
            free(max_degrees);
            expr_free(expanded);
            return NULL;
        }
    }

    Expr* result = coeff_list_rec(expanded, &V, max_degrees, num_vars, 0);
    free(max_degrees);
    expr_free(expanded);
    return result;
}

/* Functional decomposition of a univariate polynomial:                */
/* given f(x), find polynomials g, h with f = g(h(x)) and deg(h) >= 2. */
/* The recursive driver applies two reductions:                        */
/*   - Common-degree shortcut: if every nonzero monomial has degree    */
/*     divisible by `d`, substitute y = x^d.                            */
/*   - Trial composition: for each divisor s of n=deg(f), build the    */
/*     candidate inner polynomial of degree s using the expansion of   */
/*     a_n * (x^s)^r and check whether the outer polynomial divides    */
/*     evenly (matches the standard "Kozen-Landau" decomposition).     */
static Expr* decompose_recursive(Expr* f, Expr* x) {
    Expr* expanded = expr_expand(f);
    int n = get_degree_poly(expanded, x);
    if (n < 2) {
        Expr* res = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){expr_copy(expanded)}, 1);
        expr_free(expanded);
        return res;
    }

    /* Compute the gcd `d` of all i for which the i-th coefficient is     */
    /* non-zero. If d > 1, every term has degree divisible by d and we    */
    /* can substitute y = x^d to obtain a smaller polynomial.             */
    Expr** all_coeffs = NULL;
    bool have_bulk = get_all_coeffs_expanded(expanded, x, n, &all_coeffs);

    int d = 0;
    for (int i = 1; i <= n; i++) {
        Expr* c = have_bulk ? all_coeffs[i] : get_coeff_expanded(expanded, x, i);
        if (!is_zero_poly(c)) {
            if (d == 0) d = i;
            else {
                int64_t tmp_d = gcd(d, i);
                d = (int)tmp_d;
            }
        }
        if (!have_bulk) expr_free(c);
    }

    if (d > 1) {
        Expr* H = internal_power((Expr*[]){expr_copy(x), expr_new_integer(d)}, 2);

        Expr** g_args = malloc(sizeof(Expr*) * (n/d + 1));
        int g_count = 0;
        for (int i = 0; i <= n; i += d) {
            Expr* c = have_bulk ? expr_copy(all_coeffs[i]) : get_coeff_expanded(expanded, x, i);
            if (!is_zero_poly(c)) {
                if (i == 0) {
                    g_args[g_count++] = c;
                } else if (i == d) {
                    Expr* t = internal_times((Expr*[]){c, expr_copy(x)}, 2);
                    g_args[g_count++] = t;
                } else {
                    Expr* xp = internal_power((Expr*[]){expr_copy(x), expr_new_integer(i/d)}, 2);
                    Expr* t = internal_times((Expr*[]){c, xp}, 2);
                    g_args[g_count++] = t;
                }
            } else {
                expr_free(c);
            }
        }
        Expr* g;
        if (g_count == 0) g = expr_new_integer(0);
        else if (g_count == 1) g = g_args[0];
        else g = internal_plus(g_args, g_count);
        free(g_args);

        if (have_bulk) {
            for (int i = 0; i <= n; i++) expr_free(all_coeffs[i]);
            free(all_coeffs);
        }
        expr_free(expanded);

        if (expr_eq(g, x)) {
            expr_free(g);
            return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){H}, 1);
        }

        Expr* Lg = decompose_recursive(g, x);
        expr_free(g);
        
        size_t Lg_count = Lg->data.function.arg_count;
        Expr** L_args = malloc(sizeof(Expr*) * (Lg_count + 1));
        for (size_t i = 0; i < Lg_count; i++) L_args[i] = expr_copy(Lg->data.function.args[i]);
        L_args[Lg_count] = H;
        
        Expr* res = expr_new_function(expr_new_symbol(SYM_List), L_args, Lg_count + 1);
        free(L_args);
        expr_free(Lg);
        return res;
    }

    Expr* a_n = have_bulk ? expr_copy(all_coeffs[n]) : get_coeff_expanded(expanded, x, n);
    if (have_bulk) {
        for (int i = 0; i <= n; i++) expr_free(all_coeffs[i]);
        free(all_coeffs);
        all_coeffs = NULL;
        have_bulk = false;
    }
    for (int s = 2; s < n; s++) {
        if (n % s != 0) continue;
        int r = n / s;
        
        Expr* H = internal_power((Expr*[]){expr_copy(x), expr_new_integer(s)}, 2);
        
        bool valid = true;
        for (int k = 1; k < s; k++) {
            Expr* temp_E = internal_power((Expr*[]){expr_copy(H), expr_new_integer(r)}, 2);
            Expr* E = expr_expand(temp_E);
            expr_free(temp_E);
            Expr* C = get_coeff(E, x, n - k);
            expr_free(E);
            
            Expr* a_nk = get_coeff(expanded, x, n - k);
            
            Expr* temp_num = internal_plus((Expr*[]){a_nk, internal_times((Expr*[]){expr_new_integer(-1), expr_copy(a_n), C}, 3)}, 2);
            Expr* num = expr_expand(temp_num);
            expr_free(temp_num);
            
            Expr* temp_den = internal_times((Expr*[]){expr_new_integer(r), expr_copy(a_n)}, 2);
            Expr* den = expr_expand(temp_den);
            expr_free(temp_den);
            
            size_t v_count = 0, v_cap = 16;
            Expr** vars = malloc(sizeof(Expr*) * v_cap);
            collect_variables(num, &vars, &v_count, &v_cap);
            collect_variables(den, &vars, &v_count, &v_cap);
            if (v_count > 0) qsort(vars, v_count, sizeof(Expr*), compare_expr_ptrs);
            
            size_t vx_count = 0;
            Expr** vars_nox = malloc(sizeof(Expr*) * v_count);
            for (size_t i = 0; i < v_count; i++) {
                if (!expr_eq(vars[i], x)) vars_nox[vx_count++] = vars[i];
            }
            
            Expr* c_sk = exact_poly_div(num, den, vars_nox, vx_count);
            
            for (size_t i = 0; i < v_count; i++) expr_free(vars[i]);
            free(vars);
            free(vars_nox);
            expr_free(num);
            expr_free(den);
            
            if (!c_sk) {
                valid = false;
                break;
            }
            
            Expr* term;
            if (s - k == 1) {
                term = internal_times((Expr*[]){c_sk, expr_copy(x)}, 2);
            } else {
                Expr* xp = internal_power((Expr*[]){expr_copy(x), expr_new_integer(s - k)}, 2);
                term = internal_times((Expr*[]){c_sk, xp}, 2);
            }
            Expr* temp_H = internal_plus((Expr*[]){H, term}, 2);
            Expr* next_H = expr_expand(temp_H);
            expr_free(temp_H);
            H = next_H;
        }
        
        if (valid) {
            Expr* Q = expr_copy(expanded);
            Expr** g_terms = malloc(sizeof(Expr*) * (r + 1));
            int g_count = 0;
            for (int i = 0; i <= r; i++) {
                Expr *new_Q, *Rem;
                poly_div_rem(Q, H, x, &new_Q, &Rem);
                expr_free(Q);
                Q = new_Q;
                if (get_degree_poly(Rem, x) > 0) {
                    expr_free(Rem);
                    valid = false;
                    break;
                }
                g_terms[g_count++] = Rem;
            }
            
            if (valid && is_zero_poly(Q)) {
                expr_free(Q);
                
                Expr** g_args = malloc(sizeof(Expr*) * g_count);
                int actual_g_count = 0;
                for (int i = 0; i < g_count; i++) {
                    if (!is_zero_poly(g_terms[i])) {
                        if (i == 0) {
                            g_args[actual_g_count++] = expr_copy(g_terms[i]);
                        } else if (i == 1) {
                            g_args[actual_g_count++] = internal_times((Expr*[]){expr_copy(g_terms[i]), expr_copy(x)}, 2);
                        } else {
                            Expr* xp = internal_power((Expr*[]){expr_copy(x), expr_new_integer(i)}, 2);
                            g_args[actual_g_count++] = internal_times((Expr*[]){expr_copy(g_terms[i]), xp}, 2);
                        }
                    }
                    expr_free(g_terms[i]);
                }
                free(g_terms);
                
                Expr* g;
                if (actual_g_count == 0) g = expr_new_integer(0);
                else if (actual_g_count == 1) g = g_args[0];
                else g = internal_plus(g_args, actual_g_count);
                free(g_args);
                
                Expr* Lg = decompose_recursive(g, x);
                Expr* Lh = decompose_recursive(H, x);
                expr_free(g);
                expr_free(H);
                expr_free(expanded);
                expr_free(a_n);
                
                size_t c1 = Lg->data.function.arg_count;
                size_t c2 = Lh->data.function.arg_count;
                Expr** final_args = malloc(sizeof(Expr*) * (c1 + c2));
                for (size_t i = 0; i < c1; i++) final_args[i] = expr_copy(Lg->data.function.args[i]);
                for (size_t i = 0; i < c2; i++) final_args[c1 + i] = expr_copy(Lh->data.function.args[i]);
                
                Expr* res = expr_new_function(expr_new_symbol(SYM_List), final_args, c1 + c2);
                free(final_args);
                expr_free(Lg);
                expr_free(Lh);
                return res;
            } else {
                for (int i = 0; i < g_count; i++) expr_free(g_terms[i]);
                free(g_terms);
                expr_free(Q);
            }
        }
        expr_free(H);
    }
    expr_free(a_n);
    
    Expr* res = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){expr_copy(expanded)}, 1);
    expr_free(expanded);
    return res;
}

/* outer(inner(x)), expanded. */
static Expr* decompose_compose(const Expr* outer, const Expr* inner, Expr* x) {
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
                                   (Expr*[]){ expr_copy(x), expr_copy((Expr*)inner) }, 2);
    Expr* sub = expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                                  (Expr*[]){ expr_copy((Expr*)outer), rule }, 2);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand), &sub, 1));
}

/* Normalise a decomposition list {g1, ..., gk} (g1(g2(...gk(x)))) into the
 * reference's form: every component of degree at least 2.
 *   - a pure power x^d of composite degree is itself split, one prime at a
 *     time (x^4 -> x^2, x^2; x^6 -> x^2, x^3);
 *   - a linear component is absorbed into a neighbour -- the one outside it,
 *     or, when it is outermost, the one inside -- since it adds nothing to the
 *     composition (1 + x composed with x^2 is the single 1 + x^2).
 * Takes ownership of `L`; returns the normalised list. */
static Expr* decompose_normalize(Expr* L, Expr* x) {
    size_t n = L->data.function.arg_count;
    size_t cap = n * 8 + 8, m = 0;
    Expr** v = malloc(cap * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        Expr* g = L->data.function.args[i];
        int64_t d = 0;
        if (g->type == EXPR_FUNCTION && g->data.function.head->type == EXPR_SYMBOL &&
            g->data.function.head->data.symbol.name == SYM_Power && g->data.function.arg_count == 2 &&
            expr_eq(g->data.function.args[0], x) && g->data.function.args[1]->type == EXPR_INTEGER)
            d = g->data.function.args[1]->data.integer;
        if (d >= 4 && d <= 1000000) {
            for (int64_t p = 2; d > 1; ) {
                if (d % p == 0) {
                    if (m == cap) { cap *= 2; v = realloc(v, cap * sizeof(Expr*)); }
                    v[m++] = internal_power((Expr*[]){ expr_copy(x), expr_new_integer(p) }, 2);
                    d /= p;
                } else {
                    p++;
                }
            }
        } else {
            if (m == cap) { cap *= 2; v = realloc(v, cap * sizeof(Expr*)); }
            v[m++] = expr_copy(g);
        }
    }
    expr_free(L);
    for (bool again = true; again && m > 1; ) {
        again = false;
        for (size_t i = 0; i < m; i++) {
            Expr* lin = expr_expand(v[i]);
            int deg = get_degree_poly(lin, x);
            expr_free(lin);
            if (deg > 1) continue;
            Expr* merged = i > 0 ? decompose_compose(v[i - 1], v[i], x)
                                 : decompose_compose(v[i], v[i + 1], x);
            if (!merged) continue;
            size_t keep = i > 0 ? i - 1 : 0;   /* the slot that takes the merge */
            expr_free(v[keep]);
            expr_free(v[keep + 1]);
            v[keep] = merged;
            for (size_t j = keep + 1; j + 1 < m; j++) v[j] = v[j + 1];
            m--;
            again = true;
            break;
        }
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), v, m);
    free(v);
    return out;
}

Expr* builtin_decompose(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    Expr* poly = res->data.function.args[0];
    Expr* x = res->data.function.args[1];
    
    Expr* pq = internal_polynomialq((Expr*[]){expr_copy(poly), expr_copy(x)}, 2);
    bool is_poly = (pq->type == EXPR_SYMBOL && pq->data.symbol.name == SYM_True);
    expr_free(pq);
    
    if (!is_poly) {
        return NULL;
    }
    
    Expr* L = decompose_recursive(poly, x);
    if (!L || L->type != EXPR_FUNCTION) return L;
    return decompose_normalize(L, x);
}

/* Recursive Horner-form construction:                                  */
/*   p(x) = c_0 + c_1 x + ... + c_n x^n                                 */
/*       => c_0 + x (c_1 + x (c_2 + ... + x c_n))                      */
/* For multivariate inputs, recurses into each coefficient using the   */
/* tail of the variable list.                                          */
static Expr* horner_form_rec_v(Expr* expr, const PolyVars* vars, size_t k, Expr* v);
/* The variables vars[k..) read one at a time (an array or a LinkedList). */
static Expr* horner_form_rec(Expr* expr, const PolyVars* vars, size_t k) {
    if (k >= vars->n) return expr_copy(expr);
    bool own;
    Expr* v = pv_get(vars, k, &own);
    Expr* r = horner_form_rec_v(expr, vars, k, v);
    ll_elem_done(v, own);
    return r;
}

static Expr* horner_form_rec_v(Expr* expr, const PolyVars* vars, size_t k, Expr* v) {
    
    Expr* expanded = expr_expand(expr);
    
    Expr* pq = internal_polynomialq((Expr*[]){expr_copy(expanded), expr_copy(v)}, 2);
    bool is_poly = (pq->type == EXPR_SYMBOL && pq->data.symbol.name == SYM_True);
    expr_free(pq);
    
    if (!is_poly) {
        expr_free(expanded);
        return NULL;
    }
    
    Expr* cl = eval_and_free(expr_new_function(expr_new_symbol(SYM_CoefficientList), (Expr*[]){expr_copy(expanded), expr_copy(v)}, 2));
    expr_free(expanded);
    
    if (!cl || cl->type != EXPR_FUNCTION || cl->data.function.head->data.symbol.name != SYM_List) {
        if (cl) expr_free(cl);
        return NULL;
    }
    
    size_t count = cl->data.function.arg_count;
    if (count == 0) {
        expr_free(cl);
        return expr_new_integer(0);
    }
    
    Expr* H = horner_form_rec(cl->data.function.args[count - 1], vars, k + 1);
    if (!H) {
        expr_free(cl);
        return NULL;
    }
    
    for (int i = (int)count - 2; i >= 0; i--) {
        Expr* c_i = horner_form_rec(cl->data.function.args[i], vars, k + 1);
        if (!c_i) {
            expr_free(cl);
            expr_free(H);
            return NULL;
        }
        
        bool h_zero = is_zero_poly(H);
        
        if (h_zero) {
            expr_free(H);
            H = c_i;
        } else {
            Expr* t = internal_times((Expr*[]){expr_copy(v), H}, 2);
            bool c_zero = is_zero_poly(c_i);
            if (c_zero) {
                expr_free(c_i);
                H = t;
            } else {
                H = internal_plus((Expr*[]){c_i, t}, 2);
            }
        }
    }
    
    expr_free(cl);
    return H;
}

Expr* builtin_hornerform(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1 || res->data.function.arg_count > 3) return NULL;

    Expr* expr = res->data.function.args[0];

    /* A List (or LinkedList) of polynomials: each element in Horner form, in
     * the same container.  Read as one polynomial, PolynomialQ accepted the
     * list and CoefficientList threaded over it, so HornerForm[{1.5, -2.}, x]
     * came back as a coefficient-list polynomial. */
    int64_t seq_n = (expr->type == EXPR_LINKEDLIST || head_is(expr, SYM_List)) ? ll_seq_length(expr) : -1;
    if (seq_n >= 0) {
        size_t argc = res->data.function.arg_count;
        Expr** out = malloc(sizeof(Expr*) * (size_t)(seq_n ? seq_n : 1));
        for (int64_t i = 0; i < seq_n; i++) {
            Expr** a = malloc(sizeof(Expr*) * argc);
            a[0] = ll_seq_element(expr, i);
            for (size_t j = 1; j < argc; j++) a[j] = expr_copy(res->data.function.args[j]);
            out[i] = eval_and_free(expr_new_function(expr_new_symbol("HornerForm"), a, argc));
            free(a);
        }
        Expr* r;
        if (expr->type == EXPR_LINKEDLIST) {
            LinkedList* ll = ll_new();
            for (int64_t i = 0; i < seq_n; i++) ll_push_back(ll, out[i]);
            r = expr_new_linkedlist(ll);
        } else {
            r = expr_new_function(expr_new_symbol(SYM_List), out, (size_t)seq_n);
        }
        free(out);
        return r;
    }

    Expr* num = NULL;
    Expr* den = NULL;
    
    if (expr->type == EXPR_FUNCTION && expr->data.function.head->type == EXPR_SYMBOL && expr->data.function.head->data.symbol.name == SYM_Times) {
        size_t n_cap = 16, n_count = 0;
        size_t d_cap = 16, d_count = 0;
        Expr** n_args = malloc(sizeof(Expr*) * n_cap);
        Expr** d_args = malloc(sizeof(Expr*) * d_cap);
        
        for (size_t i = 0; i < expr->data.function.arg_count; i++) {
            Expr* arg = expr->data.function.args[i];
            if (arg->type == EXPR_FUNCTION && arg->data.function.head->type == EXPR_SYMBOL && arg->data.function.head->data.symbol.name == SYM_Power && arg->data.function.arg_count == 2) {
                Expr* exp = arg->data.function.args[1];
                if ((exp->type == EXPR_INTEGER && exp->data.integer < 0) || 
                    (exp->type == EXPR_FUNCTION && exp->data.function.head->type == EXPR_SYMBOL && exp->data.function.head->data.symbol.name == SYM_Rational && exp->data.function.args[0]->data.integer < 0)) {
                    if (d_count == d_cap) { d_cap *= 2; d_args = realloc(d_args, sizeof(Expr*) * d_cap); }
                    if (exp->type == EXPR_INTEGER) {
                        if (exp->data.integer == -1) {
                            d_args[d_count++] = expr_copy(arg->data.function.args[0]);
                        } else {
                            d_args[d_count++] = internal_power((Expr*[]){expr_copy(arg->data.function.args[0]), expr_new_integer(-exp->data.integer)}, 2);
                        }
                    } else { 
                        Expr* new_rat = eval_and_free(expr_new_function(expr_new_symbol(SYM_Rational), (Expr*[]){expr_new_integer(-exp->data.function.args[0]->data.integer), expr_copy(exp->data.function.args[1])}, 2));
                        d_args[d_count++] = internal_power((Expr*[]){expr_copy(arg->data.function.args[0]), new_rat}, 2);
                    }
                    continue;
                }
            }
            if (n_count == n_cap) { n_cap *= 2; n_args = realloc(n_args, sizeof(Expr*) * n_cap); }
            n_args[n_count++] = expr_copy(arg);
        }
        
        if (n_count == 0) num = expr_new_integer(1);
        else if (n_count == 1) num = n_args[0];
        else num = internal_times(n_args, n_count);
        
        if (d_count == 0) den = expr_new_integer(1);
        else if (d_count == 1) den = d_args[0];
        else den = internal_times(d_args, d_count);
        
        free(n_args); free(d_args);
    } else if (expr->type == EXPR_FUNCTION && expr->data.function.head->type == EXPR_SYMBOL && expr->data.function.head->data.symbol.name == SYM_Power && expr->data.function.arg_count == 2) {
        Expr* exp = expr->data.function.args[1];
        if (exp->type == EXPR_INTEGER && exp->data.integer < 0) {
            num = expr_new_integer(1);
            if (exp->data.integer == -1) {
                den = expr_copy(expr->data.function.args[0]);
            } else {
                den = internal_power((Expr*[]){expr_copy(expr->data.function.args[0]), expr_new_integer(-exp->data.integer)}, 2);
            }
        } else {
            num = expr_copy(expr);
            den = expr_new_integer(1);
        }
    } else {
        num = expr_copy(expr);
        den = expr_new_integer(1);
    }

    Expr* vars1_expr = NULL;
    Expr* vars2_expr = NULL;
    
    if (res->data.function.arg_count == 1) {
        vars1_expr = eval_and_free(expr_new_function(expr_new_symbol(SYM_Variables), (Expr*[]){expr_copy(num)}, 1));
        vars2_expr = eval_and_free(expr_new_function(expr_new_symbol(SYM_Variables), (Expr*[]){expr_copy(den)}, 1));
    } else if (res->data.function.arg_count == 2) {
        vars1_expr = expr_copy(res->data.function.args[1]);
        vars2_expr = expr_copy(res->data.function.args[1]);
    } else if (res->data.function.arg_count == 3) {
        vars1_expr = expr_copy(res->data.function.args[1]);
        vars2_expr = expr_copy(res->data.function.args[2]);
    }
    
    if (vars1_expr && vars1_expr->type != EXPR_LINKEDLIST && (vars1_expr->type != EXPR_FUNCTION || vars1_expr->data.function.head->type != EXPR_SYMBOL || vars1_expr->data.function.head->data.symbol.name != SYM_List)) {
        vars1_expr = eval_and_free(expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){vars1_expr}, 1));
    }
    if (vars2_expr && vars2_expr->type != EXPR_LINKEDLIST && (vars2_expr->type != EXPR_FUNCTION || vars2_expr->data.function.head->type != EXPR_SYMBOL || vars2_expr->data.function.head->data.symbol.name != SYM_List)) {
        vars2_expr = eval_and_free(expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){vars2_expr}, 1));
    }
    
    /* the variables of a List, or of a LinkedList read one slot at a time */
    PolyVars v1 = { NULL, NULL, 0, false }, v2 = { NULL, NULL, 0, false };
    PolyVars* vv[2] = { &v1, &v2 };
    Expr* ve[2] = { vars1_expr, vars2_expr };
    for (int t = 0; t < 2; t++) {
        if (!ve[t]) continue;
        if (ve[t]->type == EXPR_LINKEDLIST) {
            vv[t]->vl = ve[t]->data.llist;
            vv[t]->n = (size_t)ll_length(vv[t]->vl);
        } else {
            vv[t]->arr = ve[t]->data.function.args;
            vv[t]->n = ve[t]->data.function.arg_count;
        }
    }
    
    Expr* h_num = horner_form_rec(num, &v1, 0);
    if (!h_num) {
        /* through the funnel, so Quiet silences it and Check sees it
         * (audit HornerForm#1: it was printed to stdout) */
        char* s = expr_to_string(expr);
        mth_message("HornerForm", "poly", "%s is not a polynomial.", s ? s : "");
        free(s);
                if (vars1_expr) expr_free(vars1_expr);
        if (vars2_expr) expr_free(vars2_expr);
        expr_free(num);
        expr_free(den);
        /* NULL, not a copy of the call: a returned copy is evaluated again,
         * which said the message twice (audit HornerForm#2) */
        return NULL;
    }
    
    Expr* h_den = NULL;
    if (den->type == EXPR_INTEGER && den->data.integer == 1) {
        h_den = expr_copy(den);
    } else {
        h_den = horner_form_rec(den, &v2, 0);
        if (!h_den) {
            /* through the funnel, so Quiet silences it and Check sees it
             * (audit HornerForm#1: it was printed to stdout) */
            char* s = expr_to_string(expr);
            mth_message("HornerForm", "poly", "%s is not a polynomial.", s ? s : "");
            free(s);
                        if (vars1_expr) expr_free(vars1_expr);
            if (vars2_expr) expr_free(vars2_expr);
            expr_free(num);
            expr_free(den);
            expr_free(h_num);
            return NULL;
        }
    }
    
    Expr* result = NULL;
    if (h_den->type == EXPR_INTEGER && h_den->data.integer == 1) {
        result = h_num;
        expr_free(h_den);
    } else {
        Expr* inv_den = internal_power((Expr*[]){h_den, expr_new_integer(-1)}, 2);
        result = internal_times((Expr*[]){h_num, inv_den}, 2);
    }
    
        if (vars1_expr) expr_free(vars1_expr);
    if (vars2_expr) expr_free(vars2_expr);
    expr_free(num);
    expr_free(den);
    
    return result;
}

/* ------------------------------------------------------------------ */
/* Bronstein-style subresultant PRS for Resultant.                    */
/*   See "SubResultant" in Bronstein, Symbolic Integration I, p.24.   */
/*                                                                    */
/* This computes Resultant(A, B, x) without ever forming the          */
/* (n+m)x(n+m) Sylvester matrix.  The chain works in D[x] (D the      */
/* coefficient ring), making only O(min(n, m)) calls to a pseudo-     */
/* remainder, with a single *scalar* exact division per chain step    */
/* (R / β_i, β_i ∈ D, not D[x]).  In contrast, the Sylvester+Det path */
/* needs O(n^3) exact divisions of polynomial coefficients in Bareiss */
/* elimination, which collapses to O(n!) Laplace expansion when any   */
/* one of those divisions cannot be certified — most commonly over    */
/* algebraic-number coefficient rings like Q(α).                       */
/* ------------------------------------------------------------------ */

/* Local leaf-count helper for size-based bailout in the chain.       */
static int64_t subres_leaf_count(Expr* e) {
    if (!e) return 0;
    if (e->type != EXPR_FUNCTION) return 1;
    int64_t c = 1;  /* count the head */
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        c += subres_leaf_count(e->data.function.args[i]);
    }
    return c;
}

/* True if `e` contains any subterm Power[X, Rational[a, b]] with b > 1, */
/* i.e. an algebraic number (Sqrt[N], cube roots, etc.).  Pseudo-       */
/* remainder over D = Q(α)[t] generates Power[base, k/2] forms (e.g.    */
/* Sqrt[3]^3 → 3^(3/2)) that don't combine with Times[base, Sqrt[base]] */
/* via Plus alone, so the chain bloats geometrically.  We detect this   */
/* up front and let the Sylvester+Det path handle it instead.            */
bool subres_has_algebraic(Expr* e) {
    if (!e) return false;
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2) {
        Expr* exp = e->data.function.args[1];
        if (exp->type == EXPR_FUNCTION &&
            exp->data.function.head->type == EXPR_SYMBOL &&
            exp->data.function.head->data.symbol.name == SYM_Rational &&
            exp->data.function.arg_count == 2) {
            Expr* den = exp->data.function.args[1];
            if (den->type == EXPR_INTEGER && den->data.integer != 1) {
                return true;
            }
            if (den->type == EXPR_BIGINT) return true;
        }
    }
    if (e->data.function.head &&
        subres_has_algebraic(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (subres_has_algebraic(e->data.function.args[i])) return true;
    }
    return false;
}

/* Standard pseudo-remainder: returns lc(B)^(deg(A) - deg(B) + 1) * A */
/* mod B in D[x], assuming deg(A) >= deg(B).  Distinguished from the  */
/* looser pseudo_rem above (which multiplies by the minimum power of  */
/* lc(B) needed to drive the remainder below deg(B)) — Bronstein's    */
/* chain identities require the full d+1 power so that division by    */
/* β_i is exact in D.                                                  */
Expr* pseudo_rem_standard(Expr* A, Expr* B, Expr* x) {
    Expr* expandedB = expr_expand(B);
    int dB = get_degree_poly(expandedB, x);
    Expr* expandedA = expr_expand(A);
    int dA = get_degree_poly(expandedA, x);

    if (is_zero_poly(expandedB) || dA < dB) {
        expr_free(expandedB);
        return expandedA;
    }

    Expr* lcB = get_coeff_expanded(expandedB, x, dB);
    int expected_iters = dA - dB + 1;
    int iters = 0;
    Expr* R = expandedA;

    /* Termination guard -- mirror pseudo_rem / exact_poly_div. A well-formed  */
    /* pseudo-division step strictly decreases the degree of R in x (the       */
    /* leading term cancels). If it ever fails to strictly decrease, the       */
    /* generators are algebraically dependent (e.g. Sqrt[u] and u), so         */
    /* get_coeff_expanded cannot extract a true leading coefficient, the       */
    /* leading term never cancels, and the classic loop spins forever          */
    /* re-expanding an ever-growing R. Break and hand the non-reduced R back:   */
    /* the Resultant / Subresultant callers budget-check the degree between     */
    /* calls and reject a non-decreasing result. Inert for well-formed inputs.  */
    int prev_degR = -1;   /* -1 = no previous iteration yet */
    bool stalled = false;

    while (true) {
        int degR = get_degree_poly(R, x);
        if (degR < dB || is_zero_poly(R)) break;

        if (prev_degR >= 0 && degR >= prev_degR) { stalled = true; break; }
        prev_degR = degR;

        Expr* lcR = get_coeff_expanded(R, x, degR);
        int d = degR - dB;

        Expr* t1 = internal_times((Expr*[]){expr_copy(lcB), R}, 2);
        Expr* x_pow = internal_power(
            (Expr*[]){expr_copy(x), expr_new_integer(d)}, 2);
        Expr* t2 = internal_times(
            (Expr*[]){lcR, x_pow, expr_copy(expandedB)}, 3);
        Expr* neg_t2 = internal_times(
            (Expr*[]){expr_new_integer(-1), t2}, 2);
        Expr* diff = internal_plus((Expr*[]){t1, neg_t2}, 2);

        R = expr_expand(diff);
        expr_free(diff);
        iters++;
    }

    /* Pad with extra lc(B) multiplications when an iteration step      */
    /* dropped the remainder degree by more than 1 (so we exited early).*/
    /* Skip the padding on a stall break: R is non-reduced there and    */
    /* padding would mis-scale it; the caller discards it regardless.   */
    if (!stalled && iters < expected_iters) {
        Expr* pad_pow = internal_power(
            (Expr*[]){expr_copy(lcB),
                      expr_new_integer(expected_iters - iters)}, 2);
        Expr* padded = internal_times((Expr*[]){R, pad_pow}, 2);
        R = expr_expand(padded);
        expr_free(padded);
    }

    expr_free(lcB);
    expr_free(expandedB);
    return R;
}

/* Coefficient-wise division of `poly` (a polynomial in `var`) by the */
/* scalar `denom`.  Builds the result by extracting coefficients,      */
/* dividing each by denom, and rebuilding.  Cancel handles rational   */
/* simplification.  Returns a fresh expression; the caller frees it.  */
Expr* poly_divide_by_scalar(Expr* poly, Expr* denom, Expr* var) {
    if (is_zero_poly(poly)) return expr_new_integer(0);

    Expr* expanded = expr_expand(poly);
    int d = get_degree_poly(expanded, var);
    if (d < 0 || is_zero_poly(expanded)) {
        expr_free(expanded);
        return expr_new_integer(0);
    }

    Expr* inv_denom = internal_power(
        (Expr*[]){expr_copy(denom), expr_new_integer(-1)}, 2);

    Expr** coeffs = NULL;
    bool bulk = get_all_coeffs_expanded(expanded, var, d, &coeffs);

    Expr** terms = malloc(sizeof(Expr*) * (d + 1));
    int term_count = 0;
    for (int i = 0; i <= d; i++) {
        Expr* c = bulk ? coeffs[i] : get_coeff_expanded(expanded, var, i);
        if (is_zero_poly(c)) {
            expr_free(c);
            continue;
        }
        Expr* prod = internal_times((Expr*[]){c, expr_copy(inv_denom)}, 2);
        Expr* simp = internal_cancel((Expr*[]){prod}, 1);
        if (i == 0) {
            terms[term_count++] = simp;
        } else if (i == 1) {
            terms[term_count++] = internal_times(
                (Expr*[]){simp, expr_copy(var)}, 2);
        } else {
            Expr* xp = internal_power(
                (Expr*[]){expr_copy(var), expr_new_integer(i)}, 2);
            terms[term_count++] = internal_times(
                (Expr*[]){simp, xp}, 2);
        }
    }
    free(coeffs);
    expr_free(inv_denom);
    expr_free(expanded);

    Expr* sum;
    if (term_count == 0) {
        free(terms);
        return expr_new_integer(0);
    }
    if (term_count == 1) {
        sum = terms[0];
    } else {
        sum = internal_plus(terms, term_count);
    }
    free(terms);
    Expr* result = expr_expand(sum);
    expr_free(sum);
    return result;
}

/* Bronstein subresultant Resultant.  Returns NULL on hard failure so */
/* the caller can fall back to the Sylvester+Det path.  Both inputs   */
/* are required to have positive degree in `var` — degenerate cases   */
/* (constant inputs) are handled by resultant_internal before calling */
/* this.                                                               */
static Expr* resultant_subresultant(Expr* P, Expr* Q, Expr* var) {
    /* Skip Bronstein for inputs with algebraic numbers (Sqrt[N], cube     */
    /* roots, etc.).  Pseudo-remainder over Q(α)[t][x] generates           */
    /* Power[α, k/m] forms that our Plus doesn't combine with the          */
    /* equivalent Times[α^q, Sqrt[α]] forms, leading to geometric chain    */
    /* bloat.  Sylvester+Det is more reliable here even at O(n!) Laplace.  */
    if (subres_has_algebraic(P) || subres_has_algebraic(Q)) {
        return NULL;
    }

    int dP = get_degree_poly(P, var);
    int dQ = get_degree_poly(Q, var);

    /* Order chain so deg(R_0) >= deg(R_1).  Theorem 1.4.1: swapping  */
    /* arguments multiplies the resultant by (-1)^(deg(P)*deg(Q)).    */
    int swap_sign = 1;
    Expr *A_init, *B_init;
    int dA_init, dB_init;
    if (dP >= dQ) {
        A_init = expr_expand(P);
        B_init = expr_expand(Q);
        dA_init = dP; dB_init = dQ;
    } else {
        A_init = expr_expand(Q);
        B_init = expr_expand(P);
        dA_init = dQ; dB_init = dP;
        if ((dP & 1) && (dQ & 1)) swap_sign = -1;
    }

    /* Chain storage. */
    size_t cap = 8;
    Expr** R_chain = (Expr**)malloc(sizeof(Expr*) * cap);
    int*   degs    = (int*)  malloc(sizeof(int)   * cap);
    Expr** lcs     = (Expr**)malloc(sizeof(Expr*) * cap);
    Expr** betas   = (Expr**)malloc(sizeof(Expr*) * cap);
    for (size_t t = 0; t < cap; t++) {
        R_chain[t] = NULL; lcs[t] = NULL; betas[t] = NULL; degs[t] = -1;
    }

    R_chain[0] = A_init;
    R_chain[1] = B_init;
    degs[0] = dA_init;
    degs[1] = dB_init;
    lcs[0] = NULL;  /* never read */
    lcs[1] = get_coeff_expanded(B_init, var, dB_init);

    int delta = dA_init - dB_init;          /* δ_1 */
    Expr* gamma = expr_new_integer(-1);     /* γ_1 */
    /* β_1 = (-1)^(δ_1 + 1). */
    betas[1] = ((delta + 1) & 1)
                ? expr_new_integer(-1)
                : expr_new_integer(1);

    int prev_delta = delta;
    int i = 1;
    Expr* result = NULL;
    bool failed = false;

    /* Size budget: if a chain element exceeds this threshold relative to */
    /* the inputs, the cancellation in poly_divide_by_scalar isn't       */
    /* keeping pace (typically Q(α)[t] coefficient rings where           */
    /* internal_cancel can't fully reduce algebraic-number denominators). */
    /* Bail out so resultant_internal falls back to Sylvester+Det.        */
    int64_t input_size = subres_leaf_count(A_init) + subres_leaf_count(B_init);
    int64_t size_budget = input_size * 30;
    if (size_budget < 5000) size_budget = 5000;

    while (!is_zero_poly(R_chain[i])) {
        /* Pre-check: bail before doing the next (potentially expensive) */
        /* pseudo-remainder if the current chain head is already bloated. */
        if (subres_leaf_count(R_chain[i]) > size_budget) {
            failed = true;
            break;
        }

        Expr* pprem_val = pseudo_rem_standard(R_chain[i-1], R_chain[i], var);
        if (!pprem_val) { failed = true; break; }

        Expr* R_next = poly_divide_by_scalar(pprem_val, betas[i], var);
        expr_free(pprem_val);
        if (!R_next) { failed = true; break; }

        if (subres_leaf_count(R_next) > size_budget) {
            expr_free(R_next);
            failed = true;
            break;
        }

        /* Grow arrays if needed (need slot i+2 reachable below). */
        if ((size_t)(i + 2) >= cap) {
            size_t new_cap = cap * 2;
            R_chain = realloc(R_chain, sizeof(Expr*) * new_cap);
            degs    = realloc(degs,    sizeof(int)   * new_cap);
            lcs     = realloc(lcs,     sizeof(Expr*) * new_cap);
            betas   = realloc(betas,   sizeof(Expr*) * new_cap);
            for (size_t t = cap; t < new_cap; t++) {
                R_chain[t] = NULL; lcs[t] = NULL;
                betas[t] = NULL; degs[t] = -1;
            }
            cap = new_cap;
        }

        R_chain[i+1] = R_next;
        if (is_zero_poly(R_next)) {
            i = i + 1;
            break;
        }
        degs[i+1] = get_degree_poly(R_next, var);
        lcs[i+1] = get_coeff_expanded(R_next, var, degs[i+1]);

        /* Advance index, then update γ_i, δ_i, β_i. */
        i = i + 1;

        /* γ_i = (-r_{i-1})^(δ_{i-1}) · γ_{i-1}^(1 - δ_{i-1}) */
        Expr* neg_r = internal_times(
            (Expr*[]){expr_new_integer(-1), expr_copy(lcs[i-1])}, 2);
        Expr* term1 = internal_power(
            (Expr*[]){neg_r, expr_new_integer(prev_delta)}, 2);
        Expr* term2 = internal_power(
            (Expr*[]){expr_copy(gamma), expr_new_integer(1 - prev_delta)}, 2);
        Expr* gamma_new = internal_times((Expr*[]){term1, term2}, 2);
        Expr* gamma_simp = internal_cancel((Expr*[]){gamma_new}, 1);
        Expr* gamma_expanded = expr_expand(gamma_simp);
        expr_free(gamma_simp);
        expr_free(gamma);
        gamma = gamma_expanded;

        /* δ_i = deg(R_{i-1}) - deg(R_i). */
        int new_delta = degs[i-1] - degs[i];
        prev_delta = new_delta;

        /* β_i = -r_{i-1} · γ_i^(δ_i). */
        Expr* gamma_pow = internal_power(
            (Expr*[]){expr_copy(gamma), expr_new_integer(new_delta)}, 2);
        Expr* beta_new = internal_times(
            (Expr*[]){expr_new_integer(-1),
                      expr_copy(lcs[i-1]), gamma_pow}, 3);
        Expr* beta_simp = internal_cancel((Expr*[]){beta_new}, 1);
        betas[i] = expr_expand(beta_simp);
        expr_free(beta_simp);
    }

    int k = i - 1;

    if (!failed) {
        if (k == 0) {
            /* Should not occur for positive-degree inputs. */
            failed = true;
        } else if (degs[k] > 0) {
            /* Common factor of positive degree -> resultant is 0. */
            result = expr_new_integer(0);
        } else if (degs[k-1] == 1) {
            /* Fast path: resultant = R_k (a non-zero constant). */
            result = expr_copy(R_chain[k]);
        } else {
            /* General case: result = s · c · R_k^deg(R_{k-1}). */
            int s = 1;
            Expr* c = expr_new_integer(1);
            for (int j = 1; j <= k - 1; j++) {
                if ((degs[j-1] & 1) && (degs[j] & 1)) s = -s;
                int delta_j = degs[j-1] - degs[j];
                int exp_ratio = degs[j];
                int exp_rj = degs[j-1] - degs[j+1];

                Expr* rj_1pdj = internal_power(
                    (Expr*[]){expr_copy(lcs[j]),
                              expr_new_integer(1 + delta_j)}, 2);
                Expr* inv_rj_1pdj = internal_power(
                    (Expr*[]){rj_1pdj, expr_new_integer(-1)}, 2);
                Expr* ratio = internal_times(
                    (Expr*[]){expr_copy(betas[j]), inv_rj_1pdj}, 2);
                Expr* ratio_pow = internal_power(
                    (Expr*[]){ratio, expr_new_integer(exp_ratio)}, 2);
                Expr* rj_pow_2 = internal_power(
                    (Expr*[]){expr_copy(lcs[j]),
                              expr_new_integer(exp_rj)}, 2);
                Expr* incr = internal_times(
                    (Expr*[]){c, ratio_pow, rj_pow_2}, 3);
                Expr* simp = internal_cancel((Expr*[]){incr}, 1);
                c = expr_expand(simp);
                expr_free(simp);
            }

            Expr* Rk_pow = internal_power(
                (Expr*[]){expr_copy(R_chain[k]),
                          expr_new_integer(degs[k-1])}, 2);
            Expr* sc = (s == 1)
                ? c
                : internal_times((Expr*[]){expr_new_integer(-1), c}, 2);
            Expr* unsigned_res = internal_times((Expr*[]){sc, Rk_pow}, 2);
            result = expr_expand(unsigned_res);
            expr_free(unsigned_res);
        }
        if (result && swap_sign == -1) {
            Expr* neg = internal_times(
                (Expr*[]){expr_new_integer(-1), result}, 2);
            result = expr_expand(neg);
            expr_free(neg);
        }
    }

    /* Cleanup chain storage. */
    for (size_t t = 0; t < cap; t++) {
        if (R_chain[t]) expr_free(R_chain[t]);
        if (lcs[t])     expr_free(lcs[t]);
        if (betas[t])   expr_free(betas[t]);
    }
    free(R_chain);
    free(degs);
    free(lcs);
    free(betas);
    expr_free(gamma);

    return result;
}

/* Resultant of P, Q in `var`. We exploit two algebraic identities for */
/* a fast path before falling back to the Sylvester matrix:            */
/*   Res(P1*P2, Q) = Res(P1,Q) * Res(P2,Q)                              */
/*   Res(P^k, Q)   = Res(P,Q)^k                                         */
/* The general case prefers Bronstein's subresultant PRS                */
/* (resultant_subresultant) and falls back to constructing the          */
/* (n+m)x(n+m) Sylvester matrix and                                     */
/* takes its determinant (delegated to the linalg module).             */
static Expr* resultant_internal(Expr* P, Expr* Q, Expr* var) {
    if (P->type == EXPR_FUNCTION && P->data.function.head->type == EXPR_SYMBOL) {
        if (P->data.function.head->data.symbol.name == SYM_Times) {
            size_t count = P->data.function.arg_count;
            Expr** args = malloc(sizeof(Expr*) * count);
            for (size_t i = 0; i < count; i++) {
                args[i] = resultant_internal(P->data.function.args[i], Q, var);
            }
            Expr* res = internal_times(args, count);
            free(args);
            return res;
        } else if (P->data.function.head->data.symbol.name == SYM_Power && P->data.function.arg_count == 2) {
            Expr* r = resultant_internal(P->data.function.args[0], Q, var);
            return internal_power((Expr*[]){r, expr_copy(P->data.function.args[1])}, 2);
        }
    }
    
    if (Q->type == EXPR_FUNCTION && Q->data.function.head->type == EXPR_SYMBOL) {
        if (Q->data.function.head->data.symbol.name == SYM_Times) {
            size_t count = Q->data.function.arg_count;
            Expr** args = malloc(sizeof(Expr*) * count);
            for (size_t i = 0; i < count; i++) {
                args[i] = resultant_internal(P, Q->data.function.args[i], var);
            }
            Expr* res = internal_times(args, count);
            free(args);
            return res;
        } else if (Q->data.function.head->data.symbol.name == SYM_Power && Q->data.function.arg_count == 2) {
            Expr* r = resultant_internal(P, Q->data.function.args[0], var);
            return internal_power((Expr*[]){r, expr_copy(Q->data.function.args[1])}, 2);
        }
    }
    
    Expr* exp_P = expr_expand(P);
    Expr* exp_Q = expr_expand(Q);
    int n = get_degree_poly(exp_P, var);
    int m = get_degree_poly(exp_Q, var);
    
    if (n == 0 && m == 0) {
        expr_free(exp_P); expr_free(exp_Q);
        return expr_new_integer(1);
    }
    if (n == 0) {
        Expr* r = internal_power((Expr*[]){expr_copy(exp_P), expr_new_integer(m)}, 2);
        expr_free(exp_P); expr_free(exp_Q);
        return r;
    }
    if (m == 0) {
        Expr* r = internal_power((Expr*[]){expr_copy(exp_Q), expr_new_integer(n)}, 2);
        expr_free(exp_P); expr_free(exp_Q);
        return r;
    }

    /* Try Bronstein's subresultant PRS first.  Returns NULL for inputs  */
    /* with algebraic-number coefficients (Sqrt[N], etc.) so Sylvester+  */
    /* Det handles those, and on size-budget exhaustion in pathological  */
    /* cases.                                                             */
    {
        Expr* sub = resultant_subresultant(exp_P, exp_Q, var);
        if (sub) {
            expr_free(exp_P); expr_free(exp_Q);
            return sub;
        }
    }

    /* Both inputs are already expanded -- one bulk pass per polynomial   */
    /* gives us all coefficients in O(terms), instead of O(deg * terms)   */
    /* across (deg+1) separate get_coeff queries.                          */
    Expr** p_all = NULL;
    Expr** p_coeffs = malloc(sizeof(Expr*) * (n + 1));
    if (get_all_coeffs_expanded(exp_P, var, n, &p_all)) {
        for (int i = 0; i <= n; i++) p_coeffs[i] = p_all[n - i];
        free(p_all);
    } else {
        for (int i = 0; i <= n; i++) p_coeffs[i] = get_coeff_expanded(exp_P, var, n - i);
    }

    Expr** q_all = NULL;
    Expr** q_coeffs = malloc(sizeof(Expr*) * (m + 1));
    if (get_all_coeffs_expanded(exp_Q, var, m, &q_all)) {
        for (int i = 0; i <= m; i++) q_coeffs[i] = q_all[m - i];
        free(q_all);
    } else {
        for (int i = 0; i <= m; i++) q_coeffs[i] = get_coeff_expanded(exp_Q, var, m - i);
    }
    
    int dim = n + m;
    Expr** rows = malloc(sizeof(Expr*) * dim);
    for (int i = 0; i < m; i++) {
        Expr** row_elems = malloc(sizeof(Expr*) * dim);
        for (int j = 0; j < dim; j++) {
            if (j >= i && j - i <= n) row_elems[j] = expr_copy(p_coeffs[j - i]);
            else row_elems[j] = expr_new_integer(0);
        }
        rows[i] = expr_new_function(expr_new_symbol(SYM_List), row_elems, dim);
        free(row_elems);
    }
    
    for (int i = 0; i < n; i++) {
        Expr** row_elems = malloc(sizeof(Expr*) * dim);
        for (int j = 0; j < dim; j++) {
            if (j >= i && j - i <= m) row_elems[j] = expr_copy(q_coeffs[j - i]);
            else row_elems[j] = expr_new_integer(0);
        }
        rows[m + i] = expr_new_function(expr_new_symbol(SYM_List), row_elems, dim);
        free(row_elems);
    }
    
    Expr* matrix = expr_new_function(expr_new_symbol(SYM_List), rows, dim);
    free(rows);
    
    Expr* det_call = expr_new_function(expr_new_symbol(SYM_Det), (Expr*[]){matrix}, 1);
    Expr* evaluated_det = evaluate(det_call);
    expr_free(det_call);
    
    Expr* result = expr_expand(evaluated_det);
    expr_free(evaluated_det);
    
    for (int i = 0; i <= n; i++) expr_free(p_coeffs[i]);
    free(p_coeffs);
    for (int i = 0; i <= m; i++) expr_free(q_coeffs[i]);
    free(q_coeffs);
    expr_free(exp_P); expr_free(exp_Q);
    
    return result;
}

/* True when e has a factor Power[b, negative] with b not a number: a
 * denominator that depends on a symbol. */
static bool resultant_has_symbolic_denominator(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* k = e->data.function.args[1];
        bool neg = (k->type == EXPR_INTEGER && k->data.integer < 0);
        bool numb = (b->type == EXPR_INTEGER || b->type == EXPR_BIGINT || b->type == EXPR_REAL ||
                     (b->type == EXPR_FUNCTION && b->data.function.head->type == EXPR_SYMBOL &&
                      (b->data.function.head->data.symbol.name == SYM_Rational ||
                       b->data.function.head->data.symbol.name == SYM_Complex)));
        if (neg && !numb) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (resultant_has_symbolic_denominator(e->data.function.args[i])) return true;
    return false;
}

Expr* builtin_resultant(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    {   /* a default spelled out, or an option written with :> (options.h) */
        static const OptDefault defaults[] = { { "Method", "Automatic" }, { "Modulus", "0" } };
        POLY_NORMALIZE_OPTIONS(builtin_resultant, defaults);
    }
    /* Resultant[p, q, x, Modulus -> m]: the resultant is a polynomial in the
     * coefficients with integer coefficients, so reducing it modulo m is the
     * resultant over Z/m (audit Resultant#2).  Method -> Automatic is the
     * default and accepted. */
    if (res->data.function.arg_count > 3) {
        Expr* mod = NULL;
        for (size_t i = 3; i < res->data.function.arg_count; i++) {
            Expr* o = res->data.function.args[i];
            if (!(head_is(o, SYM_Rule) && o->data.function.arg_count == 2 &&
                  o->data.function.args[0]->type == EXPR_SYMBOL)) return NULL;
            const char* nm = o->data.function.args[0]->data.symbol.name;
            Expr* v = o->data.function.args[1];
            if (nm == SYM_Modulus) {
                if (v->type == EXPR_INTEGER && v->data.integer == 0) mod = NULL;
                else if (expr_is_integer_like(v) &&
                         !(v->type == EXPR_INTEGER && v->data.integer < 0) &&
                         !(v->type == EXPR_BIGINT && mpz_sgn(v->data.bigint) < 0)) mod = v;
                else return NULL;
            } else if (nm == SYM_Method) {
                if (!(v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic)) return NULL;
            } else {
                return NULL;
            }
        }
        Expr* a[3] = { expr_copy(res->data.function.args[0]), expr_copy(res->data.function.args[1]),
                       expr_copy(res->data.function.args[2]) };
        Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Resultant), a, 3));
        if (!r || head_is(r, SYM_Resultant)) { if (r) expr_free(r); return NULL; }
        if (!mod) return r;
        return internal_polynomialmod((Expr*[]){ r, expr_copy(mod) }, 2);
    }
    if (res->data.function.arg_count != 3) return NULL;
    
    Expr* p1 = res->data.function.args[0];
    Expr* p2 = res->data.function.args[1];
    Expr* var = res->data.function.args[2];
    
    Expr* pq1 = internal_polynomialq((Expr*[]){expr_copy(p1), expr_copy(var)}, 2);
    bool is_poly1 = (pq1->type == EXPR_SYMBOL && pq1->data.symbol.name == SYM_True);
    expr_free(pq1);
    
    Expr* pq2 = internal_polynomialq((Expr*[]){expr_copy(p2), expr_copy(var)}, 2);
    bool is_poly2 = (pq2->type == EXPR_SYMBOL && pq2->data.symbol.name == SYM_True);
    expr_free(pq2);
    
    if (!is_poly1 || !is_poly2) {
        return NULL;
    }
    /* The zero polynomial has every root: its resultant with anything --
     * zero included -- is 0 (audit Resultant#1: Resultant[0, 0, x] was 1). */
    if (is_zero_poly(p1) || is_zero_poly(p2)) return expr_new_integer(0);

#ifdef USE_FLINT
    /* Parametric radical field Q(t..)(sqrt k): the classical symbolic
     * subresultant PRS blows up on the radical coefficients (this is what makes
     * Rothstein-Trager's Res_x(A - t D', D) over Q(a,b,k)(sqrt k) hang). FLINT
     * computes it fast via the sqrt(k) -> S collapse. */
    {
        Expr* fr = flint_parametric_sqrt_resultant(p1, p2, var);
        if (fr) return fr;
    }
    /* Plain Q[x_1..x_n] resultant: eliminate `var` via FLINT's
     * fmpq_mpoly_resultant. The classical subresultant PRS
     * (resultant_internal) is correct but its coefficients blow up on
     * higher-degree / multivariate inputs. FLINT's convention matches WL's
     * (verified across asymmetric-degree, non-monic and sign-sensitive
     * cases). Returns NULL — falling through to the PRS — when a coefficient
     * is not rational-polynomial in the remaining symbols. */
    if (!internal_args_contain_inexact(res)) {
        Expr* fr = flint_polynomial_resultant(p1, p2, var);
        if (fr) return fr;
    }
#endif

    /* The resultant of two polynomials is a polynomial in the remaining
     * symbols.  The PRS / Sylvester fallback can return it as an uncancelled
     * fraction when the coefficients are Gaussian rationals (a sum of terms
     * over 32 + 64 x + 32 x^2: Res_Z of x^2 - 1 + (4 - 4 I)(1 + x) Z^2 and a
     * Gaussian quartic), and a caller dividing it as a polynomial then never
     * terminated (Trager's logDerivativeNF, gap G-adv-t2).  Cancel it. */
    Expr* r = resultant_internal(p1, p2, var);
    if (r && resultant_has_symbolic_denominator(r)) {
        Expr* t = internal_together((Expr*[]){ r }, 1);
        r = internal_expand((Expr*[]){ t }, 1);
    }
    return r;
}

/* d/dvar of a univariate polynomial in already-expanded form. The     */
/* coefficient ring is left untouched -- we just multiply each c_i by  */
/* its exponent. Used by the discriminant routine.                     */
static Expr* poly_derivative(Expr* exp_p, Expr* var) {
    int n = get_degree_poly(exp_p, var);
    if (n <= 0) return expr_new_integer(0);

    Expr** coeffs = NULL;
    bool bulk = get_all_coeffs_expanded(exp_p, var, n, &coeffs);

    Expr** args = malloc(sizeof(Expr*) * n);
    int count = 0;
    for (int i = 1; i <= n; i++) {
        Expr* c = bulk ? coeffs[i] : get_coeff_expanded(exp_p, var, i);
        if (!is_zero_poly(c)) {
            Expr* t1 = internal_times((Expr*[]){expr_new_integer(i), c}, 2);
            if (i == 1) {
                args[count++] = t1;
            } else if (i == 2) {
                Expr* t2 = internal_times((Expr*[]){t1, expr_copy(var)}, 2);
                args[count++] = t2;
            } else {
                Expr* xp = internal_power((Expr*[]){expr_copy(var), expr_new_integer(i-1)}, 2);
                Expr* t2 = internal_times((Expr*[]){t1, xp}, 2);
                args[count++] = t2;
            }
        } else {
            expr_free(c);
        }
    }
    if (bulk) {
        /* coeffs[0] is the constant term — we never consumed it; free it.
         * coeffs[1..n] were either consumed into `args` or freed above via
         * `c` when zero. The container itself must also be freed. */
        expr_free(coeffs[0]);
        free(coeffs);
    }
    if (count == 0) {
        free(args);
        return expr_new_integer(0);
    } else if (count == 1) {
        Expr* res = args[0];
        free(args);
        return res;
    } else {
        Expr* res = internal_plus(args, count);
        free(args);
        return res;
    }
}

/* Discriminant[p, x] = (-1)^(n*(n-1)/2) / a_n * Resultant(p, p', x).   */
/* The sign and 1/a_n factor are applied after the resultant call.     */
Expr* builtin_discriminant(Expr* res) {
    /* Discriminant[poly, x, Modulus -> p]: the discriminant over GF(p) is a
     * polynomial in the coefficients, so it is the integer discriminant of the
     * reduced polynomial, reduced mod p (audit Discriminant#1). Modulus -> 0
     * is the default. */
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 3) {
        Expr* o = res->data.function.args[2];
        if (!(head_is(o, SYM_Rule) || head_is(o, SYM_RuleDelayed)) || o->data.function.arg_count != 2 ||
            o->data.function.args[0]->type != EXPR_SYMBOL ||
            o->data.function.args[0]->data.symbol.name != SYM_Modulus)
            return NULL;
        Expr* p = o->data.function.args[1];
        if (!expr_is_integer_like(p)) return NULL;
        Expr* da[2] = { expr_copy(res->data.function.args[0]), expr_copy(res->data.function.args[1]) };
        if (p->type == EXPR_INTEGER && p->data.integer == 0)
            return expr_new_function(expr_new_symbol(SYM_Discriminant), da, 2);
        Expr* pm[2] = { da[0], expr_copy(p) };
        da[0] = expr_new_function(expr_new_symbol(SYM_PolynomialMod), pm, 2);
        Expr* d = eval_and_free(expr_new_function(expr_new_symbol(SYM_Discriminant), da, 2));
        if (head_is(d, SYM_Discriminant)) { expr_free(d); return NULL; }
        Expr* rm[2] = { d, expr_copy(p) };
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_PolynomialMod), rm, 2));
    }
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    
    Expr* poly = res->data.function.args[0];
    Expr* var = res->data.function.args[1];
    
    Expr* pq = internal_polynomialq((Expr*[]){expr_copy(poly), expr_copy(var)}, 2);
    bool is_poly = (pq->type == EXPR_SYMBOL && pq->data.symbol.name == SYM_True);
    expr_free(pq);
    
    if (!is_poly) return NULL;
    
    Expr* exp_poly = expr_expand(poly);
    if (!exp_poly) { return NULL; }
    int n = get_degree_poly(exp_poly, var);
    
    if (n < 0) {
        expr_free(exp_poly);
        return NULL;
    }
    if (n == 0 || n == 1) {
        /* Discriminant of a constant or linear polynomial is 1 by convention
         * (the resultant Res(p, p') is the empty product). Matches Mathematica:
         * Discriminant[z, z] == 1, Discriminant[2 z + 3, z] == 1. */
        expr_free(exp_poly);
        return expr_new_integer(1);
    }
    
    Expr* a_n = get_coeff(exp_poly, var, n);
    Expr* deriv = poly_derivative(exp_poly, var);
    if (!deriv) { expr_free(exp_poly); expr_free(a_n); return NULL; }
    Expr* res_val = resultant_internal(exp_poly, deriv, var);
    if (!res_val) { expr_free(exp_poly); expr_free(a_n); expr_free(deriv); return NULL; }
    expr_free(deriv);
    expr_free(exp_poly);
    
    int64_t sign_pow = (int64_t)n * (n - 1) / 2;
    int64_t sign = (sign_pow % 2 != 0) ? -1 : 1;
    
    Expr* num = internal_times((Expr*[]){expr_new_integer(sign), res_val}, 2);
    Expr* den = internal_power((Expr*[]){a_n, expr_new_integer(-1)}, 2);
    
    Expr* final_res = internal_times((Expr*[]){num, den}, 2);
    Expr* ret = expr_expand(final_res);
    expr_free(final_res);
    
    return ret;
}

static Expr* apply_floor_to_coeffs(Expr* e) {
    if (!e) return NULL;
    if (e->type == EXPR_INTEGER) return expr_copy(e);
    if (e->type == EXPR_REAL) return expr_new_integer((int64_t)floor(e->data.real));
    if (e->type == EXPR_FUNCTION && e->data.function.head->data.symbol.name == SYM_Rational) {
        int64_t n = e->data.function.args[0]->data.integer;
        int64_t d = e->data.function.args[1]->data.integer;
        int64_t q = n / d;
        int64_t r = n % d;
        if (r != 0 && ((n < 0) ^ (d < 0))) q -= 1;
        return expr_new_integer(q);
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->data.symbol.name == SYM_Plus) {
        Expr** args = malloc(sizeof(Expr*) * e->data.function.arg_count);
        for(size_t i=0; i<e->data.function.arg_count; i++) args[i] = apply_floor_to_coeffs(e->data.function.args[i]);
        Expr* res = eval_and_free(expr_new_function(expr_copy(e->data.function.head), args, e->data.function.arg_count));
        free(args); return res;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->data.symbol.name == SYM_Times) {
        Expr** args = malloc(sizeof(Expr*) * e->data.function.arg_count);
        for(size_t i=0; i<e->data.function.arg_count; i++) {
            if (i == 0) args[i] = apply_floor_to_coeffs(e->data.function.args[i]); 
            else args[i] = expr_copy(e->data.function.args[i]);
        }
        Expr* res = eval_and_free(expr_new_function(expr_copy(e->data.function.head), args, e->data.function.arg_count));
        free(args); return res;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->data.symbol.name == SYM_Complex) {
        Expr* re = apply_floor_to_coeffs(e->data.function.args[0]);
        Expr* im = apply_floor_to_coeffs(e->data.function.args[1]);
        Expr* res = eval_and_free(expr_new_function(expr_new_symbol(SYM_Complex), (Expr*[]){re, im}, 2));
        return res;
    }
    return expr_copy(e);
}

static Expr* integer_poly_div(Expr* A, Expr* B, Expr** vars, size_t var_count) {
    Expr* q = exact_poly_div(A, B, vars, var_count);
    if (q) {
        Expr* f = apply_floor_to_coeffs(q);
        expr_free(q);
        if (is_zero_poly(f)) {
            expr_free(f); return NULL;
        }
        return f;
    }
    return NULL;
}

/* The modulus of the integer-coefficient reduction is a positive Integer or
 * BigInt Expr `m` (borrowed). A machine modulus keeps the int64 fast path; a
 * BigInt one -- PolynomialMod[10^25 x + 3, 10^20 + 3] -- goes through Mod /
 * PowerMod. (It used to be machine-only: a BigInt modulus fell into the
 * polynomial-divisor path, found no variable in m, and returned poly as it
 * stood.) */
static bool mod_is_one(const Expr* m) {
    return m->type == EXPR_INTEGER && m->data.integer == 1;
}

/* Reduce a rational num/den modulo m to an Integer in [0, m). Returns NULL
 * when den has no inverse mod m (gcd(den,m)!=1), in which case the caller
 * leaves the term unchanged -- the reference cannot embed such a coefficient
 * in Z/mZ either. Borrows num, den and m. */
static Expr* rational_mod_int(const Expr* num, const Expr* den, const Expr* m) {
    Expr* pm_args[3] = { expr_copy((Expr*)den),
                         expr_new_integer(-1),
                         expr_copy((Expr*)m) };
    Expr* inv = internal_powermod(pm_args, 3);      /* consumes pm_args */
    if (!inv || (inv->type != EXPR_INTEGER && inv->type != EXPR_BIGINT)) {
        if (inv) expr_free(inv);                    /* no modular inverse */
        return NULL;
    }
    Expr* t_args[2] = { expr_copy((Expr*)num), inv };   /* inv -> internal_times */
    Expr* prod = internal_times(t_args, 2);             /* consumes t_args */
    Expr* m_args[2] = { prod, expr_copy((Expr*)m) };
    return internal_mod(m_args, 2);                     /* Mod[num*inv, m] in [0,m) */
}

/* Reduce a scalar coefficient -- Integer, BigInt, Rational, or a Complex whose
 * parts are such -- modulo m into [0, m) (each part of a Complex separately).
 * Returns NULL if `c` is not such a coefficient, or if a denominator is not
 * invertible mod m.
 *
 * The Complex case used to read both parts' `data.integer` unchecked: for a
 * Rational part (an EXPR_FUNCTION) that union member is the bits of a heap
 * pointer, so PolynomialMod[3/2 + 3 I, 5] returned a real part that changed
 * from run to run with the allocator's addresses. Each part is now reduced as
 * a coefficient in its own right: 3/2 = 3 * 2^-1 = 3 * 3 = 4 (mod 5). */
static Expr* coeff_mod_int(const Expr* c, const Expr* m) {
    if (c->type == EXPR_INTEGER && m->type == EXPR_INTEGER) {
        int64_t m_val = m->data.integer;
        int64_t v = c->data.integer % m_val;
        if (v < 0) v += m_val;
        return expr_new_integer(v);
    }
    if (c->type == EXPR_INTEGER || c->type == EXPR_BIGINT) {
        Expr* m_args[2] = { expr_copy((Expr*)c), expr_copy((Expr*)m) };
        return internal_mod(m_args, 2);             /* Mod[c, m] -> [0,m) */
    }
    if (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL
        && c->data.function.head->data.symbol.name == SYM_Rational
        && c->data.function.arg_count == 2) {
        return rational_mod_int(c->data.function.args[0],
                                c->data.function.args[1], m);
    }
    if (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL
        && c->data.function.head->data.symbol.name == SYM_Complex
        && c->data.function.arg_count == 2) {
        Expr* re = coeff_mod_int(c->data.function.args[0], m);
        if (!re) return NULL;
        Expr* im = coeff_mod_int(c->data.function.args[1], m);
        if (!im) { expr_free(re); return NULL; }
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Complex),
                                               (Expr*[]){re, im}, 2));
    }
    return NULL;
}

/* Reduce one expanded polynomial term modulo m. Never returns NULL: a term
 * whose coefficient cannot be embedded in Z/mZ is returned unchanged. */
static Expr* poly_term_mod_int(const Expr* term, const Expr* m) {
    /* Bare scalar coefficient (constant term), Gaussian ones included. */
    Expr* c = coeff_mod_int(term, m);
    if (c) return c;
    /* Coefficient * monomial: reduce the leading factor if it is a coefficient. */
    if (term->type == EXPR_FUNCTION && term->data.function.head->type == EXPR_SYMBOL
        && term->data.function.head->data.symbol.name == SYM_Times
        && term->data.function.arg_count >= 1) {
        Expr* rc = coeff_mod_int(term->data.function.args[0], m);
        if (rc) {
            size_t n = term->data.function.arg_count;
            Expr** t_args = malloc(sizeof(Expr*) * n);
            t_args[0] = rc;
            for (size_t j = 1; j < n; j++)
                t_args[j] = expr_copy(term->data.function.args[j]);
            Expr* r = internal_times(t_args, n);
            free(t_args);
            return r;
        }
    }
    /* Anything else (e.g. a bare monomial): multiply by (1 mod m). */
    if (!mod_is_one(m)) return expr_copy((Expr*)term);
    return internal_times((Expr*[]){expr_new_integer(0), expr_copy((Expr*)term)}, 2);
}

/* Reduce `poly` modulo a single divisor `m`. If `m` is an integer,    */
/* every numeric coefficient is reduced into [0, |m|). Otherwise `m`   */
/* is treated as a polynomial in its highest-indexed variable; we      */
/* repeatedly subtract scaled copies of `m` to kill any term whose     */
/* main-variable degree is at least deg(m) -- the polynomial analogue  */
/* of integer modular reduction.                                       */
/* LCM of the denominators of the rational numbers in a polynomial `e`
 * (Power exponents skipped), accumulated into `acc`. */
static void pm_den_lcm(const Expr* e, mpz_t acc) {
    if (!e || e->type != EXPR_FUNCTION) return;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Rational &&
        e->data.function.arg_count == 2) {
        mpz_t d; mpz_init(d);
        expr_to_mpz(e->data.function.args[1], d);
        mpz_abs(d, d);
        mpz_lcm(acc, acc, d);
        mpz_clear(d);
        return;
    }
    bool is_pow = h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Power;
    size_t n = is_pow ? 1 : e->data.function.arg_count;
    for (size_t i = 0; i < n && i < e->data.function.arg_count; i++)
        pm_den_lcm(e->data.function.args[i], acc);
}

/* True when every rational number in `e` becomes an integer times `D`. */
static bool pm_integral_after_scale(const Expr* e, const mpz_t D) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Rational &&
        e->data.function.arg_count == 2) {
        mpz_t d; mpz_init(d);
        expr_to_mpz(e->data.function.args[1], d);
        bool ok = mpz_divisible_p(D, d) != 0;
        mpz_clear(d);
        return ok;
    }
    bool is_pow = h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Power;
    size_t n = is_pow ? 1 : e->data.function.arg_count;
    for (size_t i = 0; i < n && i < e->data.function.arg_count; i++)
        if (!pm_integral_after_scale(e->data.function.args[i], D)) return false;
    return true;
}

/* PolynomialMod never divides (the reference's contract: "unlike
 * PolynomialRemainder, PolynomialMod never performs divisions"): a reduction
 * step subtracts q x^k m with q the quotient of the term's coefficient by m's
 * leading coefficient when that needs no new denominator -- every rational in
 * q integral against the denominators the coefficient already had -- and
 * otherwise q's integer part toward zero.  So PolynomialMod[x^3, 2x - 1] is
 * x^3 and PolynomialMod[2x^2 + 1, 2x + 1] is 1 - x (audit PolynomialMod#4:
 * they were 1/8 and 3/2, remainders over Q). */
/* Each numeric coefficient of polynomial e replaced by its integer part
 * toward zero (IntegerPart), evaluated; a coefficient that is not a rational
 * number gives NULL. */
static Expr* pm_trunc_coeffs(const Expr* e) {
    if (!e) return NULL;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return expr_copy((Expr*)e);
    if (e->type == EXPR_SYMBOL) return expr_copy((Expr*)e);
    if (e->type != EXPR_FUNCTION) return NULL;
    const char* h = e->data.function.head->type == EXPR_SYMBOL ? e->data.function.head->data.symbol.name : NULL;
    if (h == SYM_Rational)
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_IntegerPart),
                                               (Expr*[]){ expr_copy((Expr*)e) }, 1));
    if (h == SYM_Power) return expr_copy((Expr*)e);       /* a monomial factor */
    if (h == SYM_Plus || h == SYM_Times) {
        size_t n = e->data.function.arg_count;
        Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++) {
            const Expr* f = e->data.function.args[i];
            /* in a product only the numeric factor is a coefficient */
            bool numeric = f->type == EXPR_INTEGER || f->type == EXPR_BIGINT ||
                (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
                 f->data.function.head->data.symbol.name == SYM_Rational);
            a[i] = (h == SYM_Times && !numeric) ? expr_copy((Expr*)f) : pm_trunc_coeffs(f);
            if (!a[i]) { for (size_t j = 0; j < i; j++) expr_free(a[j]); free(a); return NULL; }
        }
        Expr* out = eval_and_free(expr_new_function(expr_copy(e->data.function.head), a, n));
        free(a);
        return out;
    }
    return NULL;
}

static bool pm_quotient_division_free(const Expr* q, const Expr* term_coeff) {
    mpz_t D; mpz_init_set_ui(D, 1);
    pm_den_lcm(term_coeff, D);
    bool ok = pm_integral_after_scale(q, D);
    mpz_clear(D);
    return ok;
}

static Expr* polynomial_mod_single(Expr* poly, Expr* m, bool use_integer_div) {
    if (m->type == EXPR_INTEGER || m->type == EXPR_BIGINT) {
        /* |m|; INT64_MIN's magnitude is a BigInt. */
        Expr* m_abs;
        if (m->type == EXPR_INTEGER) {
            int64_t m_val = m->data.integer;
            if (m_val == 0) return expr_copy(poly);
            m_abs = m_val > 0 ? expr_copy(m)
                  : (m_val == INT64_MIN ? internal_abs((Expr*[]){expr_copy(m)}, 1)
                                        : expr_new_integer(-m_val));
        } else {
            m_abs = internal_abs((Expr*[]){expr_copy(m)}, 1);
        }

        Expr* expanded = expr_expand(poly);
        Expr* res;
        if (expanded->type == EXPR_FUNCTION && expanded->data.function.head->data.symbol.name == SYM_Plus) {
            Expr** args = malloc(sizeof(Expr*) * expanded->data.function.arg_count);
            for(size_t i=0; i<expanded->data.function.arg_count; i++) {
                args[i] = poly_term_mod_int(expanded->data.function.args[i], m_abs);
            }
            res = internal_plus(args, expanded->data.function.arg_count);
            free(args);
        } else {
            res = poly_term_mod_int(expanded, m_abs);
        }
        expr_free(expanded);
        expr_free(m_abs);
        return res;
    }
    
    size_t v_count = 0, v_cap = 16;
    Expr** vars = malloc(sizeof(Expr*) * v_cap);
    
    Expr* t_list = eval_and_free(expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){expr_copy(poly), expr_copy(m)}, 2));
    collect_variables(t_list, &vars, &v_count, &v_cap);
    expr_free(t_list);
    
    if (v_count == 0) {
        free(vars);
        return expr_copy(poly);
    }
    qsort(vars, v_count, sizeof(Expr*), compare_expr_ptrs);
    
    size_t m_v_count = 0, m_v_cap = 16;
    Expr** m_vars = malloc(sizeof(Expr*) * m_v_cap);
    collect_variables(m, &m_vars, &m_v_count, &m_v_cap);
    qsort(m_vars, m_v_count, sizeof(Expr*), compare_expr_ptrs);
    
    if (m_v_count == 0) {
        free(vars); free(m_vars); return expr_copy(poly);
    }
    Expr* main_var = m_vars[0];
    
    Expr** temp_vars = malloc(sizeof(Expr*) * v_count);
    size_t idx = 0;
    for (size_t i = 0; i < v_count; i++) {
        if (expr_compare(vars[i], main_var) != 0) {
            temp_vars[idx++] = vars[i];
        }
    }
    temp_vars[idx++] = main_var;
    
    Expr* exp_m = expr_expand(m);
    int d = get_degree_poly(exp_m, main_var);
    if (d == 0) {
        free(vars); free(m_vars); free(temp_vars); expr_free(exp_m); return expr_copy(poly);
    }
    Expr* lc = get_coeff(exp_m, main_var, d);
    
    Expr* curr_poly = expr_expand(poly);

    /* Termination guard: a well-formed monomial reduction shrinks the        */
    /* polynomial toward its normal form, but over algebraically-dependent    */
    /* generators a step can fail to make progress and re-expand curr_poly    */
    /* without bound (same class as the pseudo_rem / exact_poly_div stalls).   */
    /* Bound both the working size and the iteration count -- generous, so     */
    /* inert for well-formed inputs; trips only on the degenerate non-progress */
    /* case, returning the best-effort partial reduction.                      */
    int64_t size_budget = subres_leaf_count(curr_poly) * 4;
    if (size_budget < 10000) size_budget = 10000;
    size_t iter_guard = 0;

    bool changed = true;
    while (changed) {
        changed = false;
        if (++iter_guard > (size_t)size_budget ||
            subres_leaf_count(curr_poly) > size_budget * 8) break;

        size_t t_count = 0;
        Expr** terms = NULL;
        if (curr_poly->type == EXPR_FUNCTION && curr_poly->data.function.head->data.symbol.name == SYM_Plus) {
            t_count = curr_poly->data.function.arg_count;
            terms = curr_poly->data.function.args;
        } else {
            t_count = 1;
            terms = &curr_poly;
        }
        
        for (size_t i = 0; i < t_count; i++) {
            Expr* term = terms[i];
            int term_deg = get_degree_poly(term, main_var);
            if (term_deg >= d) {
                Expr* term_coeff = get_coeff(term, main_var, term_deg);
                Expr* q = use_integer_div ? integer_poly_div(term_coeff, lc, temp_vars, v_count - 1) : exact_poly_div(term_coeff, lc, temp_vars, v_count - 1);
                if (q && !use_integer_div && !pm_quotient_division_free(q, term_coeff)) {
                    /* No division: the integer part of the quotient (toward
                     * zero), which leaves the smallest leading coefficient --
                     * 3 x^3 mod 2 x^2 - 7 takes x, leaving x^3 + 7 x.  A zero
                     * integer part means the term does not reduce. */
                    Expr* tq = pm_trunc_coeffs(q);
                    expr_free(q);
                    q = NULL;
                    if (tq && !is_zero_poly(tq) && pm_quotient_division_free(tq, term_coeff)) q = tq;
                    else if (tq) expr_free(tq);
                }
                if (q) {
                    Expr* x_pow = (term_deg - d == 0) ? expr_new_integer(1) : ((term_deg - d == 1) ? expr_copy(main_var) : internal_power((Expr*[]){expr_copy(main_var), expr_new_integer(term_deg - d)}, 2));
                    Expr* mult = internal_times((Expr*[]){q, x_pow}, 2);
                    Expr* sub = internal_times((Expr*[]){mult, expr_copy(exp_m)}, 2);
                    Expr* neg_sub = internal_times((Expr*[]){expr_new_integer(-1), sub}, 2);
                    
                    Expr* t_eval = internal_plus((Expr*[]){expr_copy(curr_poly), neg_sub}, 2);
                    Expr* next_poly = expr_expand(t_eval);
                    expr_free(t_eval);
                    expr_free(curr_poly);
                    curr_poly = next_poly;
                    changed = true;
                    expr_free(term_coeff);
                    break;
                }
                expr_free(term_coeff);
            }
        }
    }
    
    expr_free(lc);
    expr_free(exp_m);
    for(size_t i=0; i<v_count; i++) expr_free(vars[i]);
    for(size_t i=0; i<m_v_count; i++) expr_free(m_vars[i]);
    free(vars); free(m_vars); free(temp_vars);
    return curr_poly;
}

Expr* builtin_polynomialmod(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    
    Expr* expr = res->data.function.args[0];
    Expr* m = res->data.function.args[1];
    if (expr->type == EXPR_LINKEDLIST) return ll_map_arg(res, 0);   /* as over a List */
    if (m->type == EXPR_LINKEDLIST) {
        /* A LinkedList of moduli, reduced by in turn as a List of them is. */
        /* each modulus read on demand from its slot */
        const LinkedList* ml = m->data.llist;
        int64_t mn = ll_length(ml);
        Expr* curr = expr_copy(expr);
        bool has_integer = ll_kind(ml) == LL_I64;
        for (int64_t i = 0; i < mn && !has_integer && ll_kind(ml) == LL_BOXED; i++)
            if (ll_peek_boxed(ml, i)->type == EXPR_INTEGER) has_integer = true;
        for (int64_t i = 0; i < mn; i++) {
            bool own;
            Expr* mi = ll_elem_view(ml, i, &own);
            Expr* next = polynomial_mod_single(curr, mi, has_integer);
            ll_elem_done(mi, own);
            expr_free(curr);
            curr = next;
        }
        return curr;
    }
    
    if (expr->type == EXPR_FUNCTION) {
        const char* head = expr->data.function.head->type == EXPR_SYMBOL ? expr->data.function.head->data.symbol.name : "";
        if (head == SYM_List || head == SYM_Equal || head == SYM_Unequal ||
            head == SYM_Less || head == SYM_LessEqual || head == SYM_Greater || 
            head == SYM_GreaterEqual || head == SYM_And || head == SYM_Or || 
            head == SYM_Not) {
            Expr** args = malloc(sizeof(Expr*) * expr->data.function.arg_count);
            for (size_t i = 0; i < expr->data.function.arg_count; i++) {
                Expr* ap_args[] = {expr_copy(expr->data.function.args[i]), expr_copy(m)};
                args[i] = internal_polynomialmod(ap_args, 2);
            }
            Expr* ret = eval_and_free(expr_new_function(expr_copy(expr->data.function.head), args, expr->data.function.arg_count));
            free(args);
            return ret;
        }
    }
    
    if (m->type == EXPR_FUNCTION && m->data.function.head->data.symbol.name == SYM_List) {
        Expr* curr = expr_copy(expr);
        bool has_integer = false;
        for (size_t i = 0; i < m->data.function.arg_count; i++) {
            if (m->data.function.args[i]->type == EXPR_INTEGER || m->data.function.args[i]->type == EXPR_BIGINT) {
                has_integer = true;
                break;
            }
        }
        for (size_t i = 0; i < m->data.function.arg_count; i++) {
            Expr* next = polynomial_mod_single(curr, m->data.function.args[i], has_integer);
            expr_free(curr);
            curr = next;
        }
        return curr;
    }
    
    return polynomial_mod_single(expr, m, false);
}
static bool is_constant_1(Expr* e) {
    if (!e) return false;
    Expr* ev = eval_and_free(expr_copy(e));
    bool res = (ev->type == EXPR_INTEGER && ev->data.integer == 1);
    expr_free(ev);
    return res;
}

static int64_t mod_inverse_int_poly(int64_t a, int64_t m) {
    int64_t m0 = m, t, q;
    int64_t x0 = 0, x1 = 1;
    if (m == 1) return 0;
    while (a > 1) {
        if (m == 0) return 0;
        q = a / m;
        t = m;
        m = a % m, a = t;
        t = x0;
        x0 = x1 - q * x0;
        x1 = t;
    }
    if (x1 < 0) x1 += m0;
    return x1;
}

/* PolynomialExtendedGCD[a, b, x] (optionally Modulus -> p)            */
/*                                                                     */
/* Standard extended Euclidean iteration:                               */
/*   r_{i+1} = r_{i-1} - q_i * r_i                                      */
/*   s_{i+1} = s_{i-1} - q_i * s_i                                      */
/*   t_{i+1} = t_{i-1} - q_i * t_i                                      */
/* On exit, r_0 is the gcd and (s_0, t_0) are the Bezout coefficients. */
/* The result is finally normalised so the gcd is monic in `x`.        */
Expr* builtin_polynomialextendedgcd(Expr* res) {
    if (res->type != EXPR_FUNCTION || (res->data.function.arg_count != 3 && res->data.function.arg_count != 4)) return NULL;
    POLY_NORMALIZE_OPTIONS(builtin_polynomialextendedgcd, POLY_XGCD_OPT_DEFAULTS);
    Expr* A = res->data.function.args[0];
    Expr* B = res->data.function.args[1];
    Expr* x = res->data.function.args[2];
    Expr* mod_p = NULL;
    if (res->data.function.arg_count == 4) {
        Expr* rule = res->data.function.args[3];
        if (rule->type == EXPR_FUNCTION && rule->data.function.head->data.symbol.name == SYM_Rule &&
            rule->data.function.args[0]->type == EXPR_SYMBOL && rule->data.function.args[0]->data.symbol.name == SYM_Modulus) {
            mod_p = rule->data.function.args[1];
        } else {
            return NULL;
        }
    }
    /* The extended gcd is of polynomials in x: a List (the function is not
     * Listable) or any non-polynomial argument leaves the call unevaluated
     * (audit PolynomialExtendedGCD#3: {x^2 - 1, x^2 + x} gave a nonsense
     * {1, {{1/(-1 + x^2), ...}, 0}}). */
    if (x->type == EXPR_SYMBOL && (!is_polynomial(A, &x, 1) || !is_polynomial(B, &x, 1)))
        return NULL;
    /* A number is no variable: PolynomialExtendedGCD[x^2 - 1, x - 1, 3] is
     * General::ivar, unevaluated (audit PolynomialExtendedGCD#6). */
    if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT || x->type == EXPR_REAL ||
        expr_is_number_atom(x)) {
        char* v = expr_to_string(x);
        mth_message("PolynomialExtendedGCD", "ivar", "%s is not a valid variable.", v ? v : "");
        free(v);
        return NULL;
    }
    /* Over Z/m for a composite m there is no Euclidean algorithm (a leading
     * coefficient may be a zero divisor), and the loop below came back with
     * {0, {0, 0}} -- a gcd of 0 for nonzero polynomials (audit
     * PolynomialExtendedGCD#2).  Only a prime modulus is answered. */
    if (mod_p && mod_p->type == EXPR_INTEGER && mod_p->data.integer == 0) mod_p = NULL;
    if (mod_p) {
        /* A Modulus that is not an integer is ::bmod, a composite one ::modp;
         * either way the call stays as it is (audit PolynomialExtendedGCD#4:
         * Modulus -> a was silent). */
        if (!expr_is_integer_like(mod_p)) {
            char* v = expr_to_string(mod_p);
            mth_message("PolynomialExtendedGCD", "bmod", "Modulus %s must be an integer or an "
                        "irreducible univariate polynomial.", v ? v : "");
            free(v);
            return NULL;
        }
        mpz_t mz;
        mpz_init(mz);
        expr_to_mpz(mod_p, mz);
        bool prime = mpz_cmp_ui(mz, 2) >= 0 && mpz_probab_prime_p(mz, 30) > 0;
        mpz_clear(mz);
        if (!prime) return NULL;
    }

#ifdef USE_FLINT
    /* Parametric radical field Q(t..)(sqrt k): the classical Euclidean xgcd
     * over the radical coefficients blows up (the rational integrator's
     * partial-fraction Bézout step). Route through gr_poly over FLINT's
     * rational-function ring fmpz_mpoly_q. Only the 3-arg (no Modulus) form. */
    if (!mod_p) {
        Expr* fx = flint_parametric_field_xgcd(A, B, x);
        if (fx) return fx;
    }
#endif

    /* Modulus -> p over F_p: FLINT nmod_poly xgcd fast path (word-size prime),
     * returning {g, {s, t}} with g monic and s*A + t*B == g (A2 / section C).
     * Falls through to the classical modular Euclidean loop below otherwise
     * (large prime, composite modulus, or USE_FLINT=0). */
    if (mod_p && mod_p->type == EXPR_INTEGER && mod_p->data.integer >= 2) {
        Expr* fx = flint_nmod_poly_xgcd(A, B, x, (unsigned long)mod_p->data.integer);
        if (fx) return fx;
    }

    Expr* r0 = expr_expand(A);
    Expr* r1 = expr_expand(B);
    if (mod_p) {
        Expr* next0 = internal_polynomialmod((Expr*[]){r0, expr_copy(mod_p)}, 2);
        r0 = next0;
        Expr* next1 = internal_polynomialmod((Expr*[]){r1, expr_copy(mod_p)}, 2);
        r1 = next1;
    }

    Expr* s0 = expr_new_integer(1);
    Expr* t0 = expr_new_integer(0);
    Expr* s1 = expr_new_integer(0);
    Expr* t1 = expr_new_integer(1);

    while (!is_zero_poly(r1)) {
        if (get_degree_poly(r1, x) == 0) {
            expr_free(r0); r0 = r1; r1 = expr_new_integer(0);
            expr_free(s0); s0 = s1; s1 = expr_new_integer(0);
            expr_free(t0); t0 = t1; t1 = expr_new_integer(0);
            break;
        }
        Expr *q = NULL, *r2 = NULL;
        poly_div_rem(r0, r1, x, &q, &r2);
        if (!q || !r2) {
            if (q) expr_free(q);
            if (r2) expr_free(r2);
            break;
        }

        // s2 = s0 - q * s1
        Expr* q_s1 = internal_times((Expr*[]){expr_copy(q), expr_copy(s1)}, 2);
        Expr* neg_q_s1 = internal_times((Expr*[]){expr_new_integer(-1), q_s1}, 2);
        Expr* s2 = internal_plus((Expr*[]){expr_copy(s0), neg_q_s1}, 2);

        // t2 = t0 - q * t1
        Expr* q_t1 = internal_times((Expr*[]){expr_copy(q), expr_copy(t1)}, 2);
        Expr* neg_q_t1 = internal_times((Expr*[]){expr_new_integer(-1), q_t1}, 2);
        Expr* t2 = internal_plus((Expr*[]){expr_copy(t0), neg_q_t1}, 2);

        s2 = internal_expand((Expr*[]){s2}, 1);
        t2 = internal_expand((Expr*[]){t2}, 1);
        r2 = internal_expand((Expr*[]){r2}, 1);

        if (!mod_p) {
            s2 = internal_cancel((Expr*[]){internal_together((Expr*[]){s2}, 1)}, 1);
            t2 = internal_cancel((Expr*[]){internal_together((Expr*[]){t2}, 1)}, 1);
            r2 = internal_cancel((Expr*[]){internal_together((Expr*[]){r2}, 1)}, 1);
        } else {
            s2 = internal_polynomialmod((Expr*[]){s2, expr_copy(mod_p)}, 2);
            t2 = internal_polynomialmod((Expr*[]){t2, expr_copy(mod_p)}, 2);
            r2 = internal_polynomialmod((Expr*[]){r2, expr_copy(mod_p)}, 2);
        }

        expr_free(r0); r0 = r1; r1 = r2;
        expr_free(s0); s0 = s1; s1 = s2;
        expr_free(t0); t0 = t1; t1 = t2;
        expr_free(q);
    }
    expr_free(r1);
    expr_free(s1);
    expr_free(t1);

    // Normalize so that GCD is monic
    int deg = get_degree_poly(r0, x);
    if (deg >= 0 && !is_zero_poly(r0)) {
        Expr* lc = get_coeff(r0, x, deg);
        if (!is_constant_1(lc)) {
            Expr* lc_inv;
            if (mod_p) {
                if (lc->type == EXPR_INTEGER && mod_p->type == EXPR_INTEGER) {
                    lc_inv = expr_new_integer(mod_inverse_int_poly(lc->data.integer, mod_p->data.integer));
                } else {
                    lc_inv = internal_power((Expr*[]){expr_copy(lc), expr_new_integer(-1)}, 2);
                    lc_inv = internal_polynomialmod((Expr*[]){lc_inv, expr_copy(mod_p)}, 2);
                }
            } else {
                lc_inv = internal_power((Expr*[]){expr_copy(lc), expr_new_integer(-1)}, 2);
            }

            Expr* nr0 = internal_expand((Expr*[]){internal_times((Expr*[]){expr_copy(r0), expr_copy(lc_inv)}, 2)}, 1);
            Expr* ns0 = internal_expand((Expr*[]){internal_times((Expr*[]){expr_copy(s0), expr_copy(lc_inv)}, 2)}, 1);
            Expr* nt0 = internal_expand((Expr*[]){internal_times((Expr*[]){expr_copy(t0), expr_copy(lc_inv)}, 2)}, 1);
            
            if (!mod_p) {
                nr0 = internal_cancel((Expr*[]){internal_together((Expr*[]){nr0}, 1)}, 1);
                ns0 = internal_cancel((Expr*[]){internal_together((Expr*[]){ns0}, 1)}, 1);
                nt0 = internal_cancel((Expr*[]){internal_together((Expr*[]){nt0}, 1)}, 1);
            } else {
                nr0 = internal_polynomialmod((Expr*[]){nr0, expr_copy(mod_p)}, 2);
                ns0 = internal_polynomialmod((Expr*[]){ns0, expr_copy(mod_p)}, 2);
                nt0 = internal_polynomialmod((Expr*[]){nt0, expr_copy(mod_p)}, 2);
            }

            expr_free(r0); r0 = nr0;
            expr_free(s0); s0 = ns0;
            expr_free(t0); t0 = nt0;
            expr_free(lc_inv);
        }
        expr_free(lc);
    }

    Expr* coef_list = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){s0, t0}, 2);
    Expr* ret = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){r0, coef_list}, 2);
    return ret;
}

void poly_init(void) {
    tc_register_unwind_counter(&g_pg_gen_depth);   /* pg_gcd_generalized re-entry */
    tc_register_unwind_counter(&g_epd_radical_unit_off); /* exact_poly_div nested-radical gate */
    symtab_add_builtin("PolynomialQ", builtin_polynomialq);
    symtab_get_def("PolynomialQ")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Internal`RationalFunctionQ", builtin_rationalfunctionq);
    symtab_get_def("Internal`RationalFunctionQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`RationalFunctionQ",
        "Internal`RationalFunctionQ[expr, vars] gives True if expr is a rational "
        "function of vars (a variable or a list): built from Plus, Times and integer "
        "powers of the variables and of subexpressions free of them.");
    symtab_add_builtin("Variables", builtin_variables);
    symtab_get_def("Variables")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Coefficient", builtin_coefficient);
    symtab_get_def("Coefficient")->attributes |= ATTR_PROTECTED | ATTR_LISTABLE;
    symtab_add_builtin("CoefficientList", builtin_coefficientlist);
    symtab_get_def("CoefficientList")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("PolynomialGCD", builtin_polynomialgcd);
    symtab_get_def("PolynomialGCD")->attributes |= ATTR_PROTECTED | ATTR_LISTABLE;
    symtab_add_builtin("PolynomialLCM", builtin_polynomiallcm);
    symtab_get_def("PolynomialLCM")->attributes |= ATTR_PROTECTED | ATTR_LISTABLE;
    symtab_add_builtin("PolynomialQuotient", builtin_polynomialquotient);
    symtab_get_def("PolynomialQuotient")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("PolynomialRemainder", builtin_polynomialremainder);
    symtab_get_def("PolynomialRemainder")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("PolynomialQuotientRemainder", builtin_polynomialquotientremainder);
    symtab_get_def("PolynomialQuotientRemainder")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("PolynomialQuotientRemainder",
        "PolynomialQuotientRemainder[p, q, x] returns {Quotient, Remainder}\n"
        "such that p == Quotient*q + Remainder, with deg(Remainder) < deg(q)\n"
        "in x. Single-pass companion to PolynomialQuotient/PolynomialRemainder.\n"
        "Accepts an optional Extension -> alpha rule (default None) to perform\n"
        "the division over Q(alpha)[x] rather than the rational coefficient field.");
    symtab_add_builtin("SubresultantPolynomialRemainders", builtin_subresultantpolynomialremainders);
    symtab_get_def("SubresultantPolynomialRemainders")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("SubresultantPolynomialRemainders",
        "SubresultantPolynomialRemainders[a, b, x] gives the polynomial-remainder\n"
        "chain {a, b, R_2, R_3, ...} obtained by iterating pseudo-remainder over\n"
        "K(coeffs)[x] until a constant or zero remainder is reached. Used by the\n"
        "Lazard-Rioboo-Trager rational integration pipeline; the chain is correct\n"
        "modulo content scaling, which downstream consumers strip with primitive[].");
    symtab_add_builtin("PolynomialMod", builtin_polynomialmod);
    symtab_get_def("PolynomialMod")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Collect", builtin_collect);
    symtab_get_def("Collect")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Decompose", builtin_decompose);
    symtab_get_def("Decompose")->attributes |= ATTR_PROTECTED | ATTR_LISTABLE;
    symtab_add_builtin("HornerForm", builtin_hornerform);
    symtab_get_def("HornerForm")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Resultant", builtin_resultant);
    symtab_get_def("Resultant")->attributes |= ATTR_PROTECTED | ATTR_LISTABLE;
    symtab_add_builtin("PolynomialExtendedGCD", builtin_polynomialextendedgcd);
    symtab_get_def("PolynomialExtendedGCD")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Discriminant", builtin_discriminant);
    symtab_get_def("Discriminant")->attributes |= ATTR_PROTECTED | ATTR_LISTABLE;
    subresultants_init();
    subresultantpolynomials_init();
    monomials_init();
    polynomialreduce_init();
}
