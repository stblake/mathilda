#include "rat.h"
#include "common.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "arithmetic.h"
#include "poly.h"
#include "flint_bridge.h"
#include "expand.h"
#include "rationalize.h"
#include "sym_names.h"
#include "numeric.h"
#include "options.h"
#include "qafactor.h"
#include "ratcanon.h"
#include "ratfun.h"
#include "facpoly.h"
#include "core.h"
#include "print.h"
#include "rat_internal.h"
#include "expsplit.h"
#include "algfield.h"
#include "symrad.h"
#include "nfrat.h"
#include "sym_intern.h"
#include <string.h>
#include <stdlib.h>
#include <stdbool.h>
#include <stdio.h>

/* Together's recursive walker.  Cancel and Together both share the
 * algebraic-generator (radical) pass exported from poly.c, but
 * together_recursive is internal because it embeds the Plus-merging
 * logic specific to combining over a common denominator. */
static Expr* together_recursive(Expr* e);

Expr* negate_expr(Expr* e) {
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){expr_new_integer(-1), expr_copy(e)}, 2));
}

bool is_superficially_negative(Expr* e) {
    if (e->type == EXPR_INTEGER) return e->data.integer < 0;
    if (e->type == EXPR_REAL) return e->data.real < 0.0;
    int64_t n, d;
    if (is_rational(e, &n, &d)) return n < 0;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL && e->data.function.head->data.symbol.name == SYM_Times) {
        if (e->data.function.arg_count > 0) {
            Expr* first = e->data.function.args[0];
            if (first->type == EXPR_INTEGER) return first->data.integer < 0;
            if (first->type == EXPR_REAL) return first->data.real < 0.0;
            if (is_rational(first, &n, &d)) return n < 0;
        }
    }
    return false;
}

/* den_has_negative_lead: true when the post-cancellation denominator
 * carries a globally negative sign that should be pushed up into the
 * numerator. PolynomialGCD's sign convention can leave both num and den
 * with negative leading coefficients (e.g. (x-3y)/(x+y) coming back as
 * (-x+3y)/(-x-y)); the leaf-count tiebreak in Simplify then picks the
 * uglier form. We treat two shapes as "negative lead":
 *   1. is_superficially_negative — a literal negative number, or
 *      a Times whose leading factor is negative.
 *   2. A Plus whose every term is superficially negative — i.e. the
 *      whole sum can be factored as -1 * (positive-lead sum).
 * Mixed-sign Plus (e.g. -x + y) is left alone since both orderings are
 * equally complex and either choice is arbitrary. */
static bool den_has_negative_lead(Expr* e) {
    if (!e) return false;
    if (is_superficially_negative(e)) return true;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Plus &&
        e->data.function.arg_count > 0) {
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (!is_superficially_negative(e->data.function.args[i])) return false;
        }
        return true;
    }
    return false;
}

void extract_num_den(Expr* expr, Expr** num_out, Expr** den_out) {
    int64_t n, d;
    if (is_rational(expr, &n, &d)) {
        *num_out = expr_new_integer(n);
        *den_out = expr_new_integer(d);
        return;
    }
    /* Bignum-component Rational: is_rational's int64 path missed it, so
     * Numerator/Denominator previously returned the whole value over 1.  A
     * canonical Rational is already reduced with a positive denominator, so
     * the stored components ARE the numerator and denominator. */
    if (is_rational_like(expr) && expr->type == EXPR_FUNCTION) {
        *num_out = expr_copy(expr->data.function.args[0]);
        *den_out = expr_copy(expr->data.function.args[1]);
        return;
    }

    Expr* re; Expr* im;
    if (is_complex(expr, &re, &im)) {
        /* The common denominator of the two parts.  A part's denominator is
         * its stored Rational denominator (Integer or BigInt alike; a
         * bignum-component part was read as 1 by the int64 path, so
         * Denominator[(10^30 + I)/7^25] was 1 -- audit Denominator#1 /
         * Numerator#1); an inexact or Integer part contributes 1. */
        Expr* rd = (is_rational_like(re) && re->type == EXPR_FUNCTION)
                   ? expr_copy(re->data.function.args[1]) : expr_new_integer(1);
        Expr* id = (is_rational_like(im) && im->type == EXPR_FUNCTION)
                   ? expr_copy(im->data.function.args[1]) : expr_new_integer(1);
        Expr* d_expr = eval_and_free(expr_new_function(expr_new_symbol(SYM_LCM),
                           (Expr*[]){ rd, id }, 2));
        *den_out = d_expr;
        *num_out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){expr_copy(expr), expr_copy(d_expr)}, 2));
        return;
    }

    /* A zero-based power with a symbolic exponent is one atom of the
     * numerator: 0^(1 - a) is not 0^1 / 0^a (arithmetic.h). */
    if (expr_is_zero_base_power(expr)) {
        *num_out = expr_copy(expr);
        *den_out = expr_new_integer(1);
        return;
    }

    if (expr->type == EXPR_FUNCTION && expr->data.function.head->type == EXPR_SYMBOL && (expr->data.function.head->data.symbol.name == SYM_Power || expr->data.function.head->data.symbol.name == SYM_Exp)) {
        bool is_exp = expr->data.function.head->data.symbol.name == SYM_Exp;
        Expr* base = is_exp ? expr_new_symbol(SYM_E) : expr->data.function.args[0];
        Expr* exp = is_exp ? expr->data.function.args[0] : expr->data.function.args[1];

        if (exp->type == EXPR_FUNCTION && exp->data.function.head->type == EXPR_SYMBOL && exp->data.function.head->data.symbol.name == SYM_Plus) {
            size_t count = exp->data.function.arg_count;
            Expr** num_args = malloc(sizeof(Expr*) * count);
            Expr** den_args = malloc(sizeof(Expr*) * count);
            size_t n_c = 0, d_c = 0;
            for (size_t i = 0; i < count; i++) {
                Expr* arg = exp->data.function.args[i];
                if (is_superficially_negative(arg)) {
                    den_args[d_c++] = negate_expr(arg);
                } else {
                    num_args[n_c++] = expr_copy(arg);
                }
            }
            if (n_c == 0) *num_out = expr_new_integer(1);
            else if (n_c == 1) *num_out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){expr_copy(base), num_args[0]}, 2));
            else {
                Expr* p = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), num_args, n_c));
                *num_out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){expr_copy(base), p}, 2));
            }
            if (d_c == 0) *den_out = expr_new_integer(1);
            else if (d_c == 1) *den_out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){expr_copy(base), den_args[0]}, 2));
            else {
                Expr* p = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), den_args, d_c));
                *den_out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){expr_copy(base), p}, 2));
            }
            free(num_args);
            free(den_args);
            if (is_exp) expr_free(base);
            return;
        } else {
            if (is_superficially_negative(exp)) {
                *num_out = expr_new_integer(1);
                *den_out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){expr_copy(base), negate_expr(exp)}, 2));
            } else {
                if (is_exp) {
                    *num_out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){expr_copy(base), expr_copy(exp)}, 2));
                } else {
                    *num_out = expr_copy(expr);
                }
                *den_out = expr_new_integer(1);
            }
            if (is_exp) expr_free(base);
            return;
        }
    }

    if (expr->type == EXPR_FUNCTION && expr->data.function.head->type == EXPR_SYMBOL && expr->data.function.head->data.symbol.name == SYM_Times) {
        size_t count = expr->data.function.arg_count;
        Expr** n_args = malloc(sizeof(Expr*) * count);
        Expr** d_args = malloc(sizeof(Expr*) * count);
        size_t n_c = 0, d_c = 0;
        for (size_t i = 0; i < count; i++) {
            Expr* n_out; Expr* d_out;
            extract_num_den(expr->data.function.args[i], &n_out, &d_out);
            if (!(n_out->type == EXPR_INTEGER && n_out->data.integer == 1)) n_args[n_c++] = n_out;
            else expr_free(n_out);
            if (!(d_out->type == EXPR_INTEGER && d_out->data.integer == 1)) d_args[d_c++] = d_out;
            else expr_free(d_out);
        }
        if (n_c == 0) *num_out = expr_new_integer(1);
        else if (n_c == 1) *num_out = n_args[0];
        else *num_out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), n_args, n_c));

        if (d_c == 0) *den_out = expr_new_integer(1);
        else if (d_c == 1) *den_out = d_args[0];
        else *den_out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), d_args, d_c));

        free(n_args); free(d_args);
        return;
    }

    *num_out = expr_copy(expr);
    *den_out = expr_new_integer(1);
}

static Expr* trig_option_apply(Expr* res, const char* head, Expr* (*fn)(Expr*), bool pyth);

Expr* builtin_numerator(Expr* res) {
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 2) {
        Expr* t = trig_option_apply(res, SYM_Numerator, builtin_numerator, false);
        if (t) return t;
    }
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* n; Expr* d;
    extract_num_den(res->data.function.args[0], &n, &d);
    expr_free(d);
    return n;
}

Expr* builtin_denominator(Expr* res) {
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 2) {
        Expr* t = trig_option_apply(res, SYM_Denominator, builtin_denominator, false);
        if (t) return t;
    }
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* n; Expr* d;
    extract_num_den(res->data.function.args[0], &n, &d);
    expr_free(n);
    return d;
}

#ifdef USE_FLINT
/* Largest integer Power exponent anywhere in `e` (0 if none). Used to gate the
 * FLINT exact-division fast paths below: on dense high-degree polynomials
 * (the Bronstein RDE / high-order Laurent integrands, degree 100+), FLINT's
 * packed fmpq_mpoly_divides is dramatically faster and overflow-free compared
 * to the classical exact_poly_div's dense Expr arithmetic. Low-degree inputs
 * stay on the classical path so their (often factored) output shape and the
 * tests that pin it are undisturbed. */
static int64_t rat_max_int_exponent(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    int64_t best = 0;
    if (e->data.function.head &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2) {
        const Expr* ex = e->data.function.args[1];
        if (ex->type == EXPR_INTEGER && ex->data.integer > best)
            best = ex->data.integer;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        int64_t sub = rat_max_int_exponent(e->data.function.args[i]);
        if (sub > best) best = sub;
    }
    return best;
}
#endif

/* Strict variant of cancel_exact_div: returns NULL when exact_poly_div
 * cannot perform the division in Q[vars] (i.e. the divisor doesn't
 * actually divide the dividend in the working multivariate polynomial
 * ring). Used by together_recursive's Plus combine to detect when the
 * iterative PolynomialLCM produced a result that is only valid in some
 * algebraic-extension ring -- in that case the would-be quotient is a
 * symbolic Times[..., Power[dens[i], -1]] which, if propagated, leaves
 * a Power[Plus[...], -1] inside the combined numerator. The downstream
 * cancel_recursive -> PolynomialGCD path then re-enters multivariate
 * Euclid on a rational expression and explodes (case-13 hang).
 *
 * Soundness: returning NULL is always safe -- the caller falls back to
 * leaving the Plus uncombined, which is correctness-preserving. The
 * later simp_algebraic seed in simp_search handles the algebraic
 * extension properly when the multi-radical structure is amenable. */
static Expr* cancel_exact_div_strict(Expr* num, Expr* den) {
    if (is_zero_poly(num)) return expr_new_integer(0);
    if (den->type == EXPR_INTEGER && den->data.integer == 1) return expr_expand(num);

    Expr* exp_num = expr_expand(num);
    Expr* exp_den = expr_expand(den);

#ifdef USE_FLINT
    /* Dense high-degree fast path: FLINT's fmpq_mpoly_divides settles exact
     * divisibility over Q[vars] in packed form. It returns NULL (out of scope
     * or not exactly divisible) for the same cases the classical path leaves
     * uncancelled, so the strict NULL contract is preserved. */
    if (rat_max_int_exponent(exp_num) >= 32 || rat_max_int_exponent(exp_den) >= 32) {
        Expr* fq = flint_multivariate_divexact(exp_num, exp_den);
        if (fq) {
            expr_free(exp_num);
            expr_free(exp_den);
            return fq;
        }
    }
#endif

    size_t v_count = 0, v_cap = 16;
    Expr** vars = malloc(sizeof(Expr*) * v_cap);
    collect_variables(exp_num, &vars, &v_count, &v_cap);
    collect_variables(exp_den, &vars, &v_count, &v_cap);
    if (v_count > 0) qsort(vars, v_count, sizeof(Expr*), compare_expr_ptrs);

    Expr* res = exact_poly_div(exp_num, exp_den, vars, v_count);
    /* exact_poly_div leaves the quotient recursive in the variables
     * ((a x[1] + a x[2]) x[3] x[4] + ...); the inputs are expanded, and so is
     * the reference's quotient. */
    if (res) { Expr* ex = expr_expand(res); expr_free(res); res = ex; }

    for (size_t i = 0; i < v_count; i++) expr_free(vars[i]);
    free(vars);

    expr_free(exp_num);
    expr_free(exp_den);
    return res;  /* NULL if not exactly divisible */
}

static Expr* cancel_exact_div_wrapper(Expr* num, Expr* den) {
    if (is_zero_poly(num)) return expr_new_integer(0);
    if (den->type == EXPR_INTEGER && den->data.integer == 1) return expr_expand(num);

    Expr* exp_num = expr_expand(num);
    Expr* exp_den = expr_expand(den);

#ifdef USE_FLINT
    /* Dense high-degree fast path: FLINT's fmpq_mpoly_divides performs the
     * exact division in packed form, overflow-free and far faster than the
     * classical exact_poly_div on degree-100+ numerators (the Bronstein RDE /
     * high-order Laurent integrands). Here the divisor is the numerator/
     * denominator GCD, so the division is always exact and FLINT returns the
     * quotient; a NULL (out of scope) simply falls through to the classical
     * path unchanged. */
    if (rat_max_int_exponent(exp_num) >= 32 || rat_max_int_exponent(exp_den) >= 32) {
        Expr* fq = flint_multivariate_divexact(exp_num, exp_den);
        if (fq) {
            expr_free(exp_num);
            expr_free(exp_den);
            return fq;
        }
    }
#endif

    size_t v_count = 0, v_cap = 16;
    Expr** vars = malloc(sizeof(Expr*) * v_cap);
    collect_variables(exp_num, &vars, &v_count, &v_cap);
    collect_variables(exp_den, &vars, &v_count, &v_cap);
    if (v_count > 0) qsort(vars, v_count, sizeof(Expr*), compare_expr_ptrs);

    Expr* res = exact_poly_div(exp_num, exp_den, vars, v_count);
    /* exact_poly_div leaves the quotient recursive in the variables
     * ((a x[1] + a x[2]) x[3] x[4] + ...); the inputs are expanded, and so is
     * the reference's quotient. */
    if (res) { Expr* ex = expr_expand(res); expr_free(res); res = ex; }

    for (size_t i = 0; i < v_count; i++) expr_free(vars[i]);
    free(vars);

#ifdef USE_FLINT
    /* The classical exact_poly_div treats an algebraic generator (Sqrt[k],
     * zeta_n, …) as a free variable and so cannot divide e.g. x^2-2 by x-Sqrt[2]
     * (which needs Sqrt[2]^2 = 2). When it fails, try exact division in the
     * actual extension field; only an exact quotient is returned. */
    if (!res) {
        Expr* fq = flint_extension_divexact(exp_num, exp_den);
        if (fq) {
            expr_free(exp_num);
            expr_free(exp_den);
            return fq;
        }
    }
#endif

    if (res) {
        expr_free(exp_num);
        expr_free(exp_den);
        return res;
    } else {
        Expr* t = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){exp_den, expr_new_integer(-1)}, 2));
        Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){exp_num, t}, 2));
        return r;
    }
}

/* Walk e looking for any Power[X, k] subterm where k is a negative
 * integer (or rational) AND X is itself a compound expression (Plus,
 * Times with non-numeric leaves, etc.) -- i.e. a non-trivial rational
 * sub-expression embedded inside e. Returns true if any is found.
 *
 * Used as a soundness gate before PolynomialGCD: when num or den has
 * such a sub-expression, the inputs aren't pure polynomials in the
 * working ring, and the multivariate GCD can run away (case-13 hang).
 * In that case the caller should leave the input uncancelled. */
static bool has_embedded_rational_subterm(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* exp  = e->data.function.args[1];
        bool neg_exp = false;
        if (exp->type == EXPR_INTEGER && exp->data.integer < 0) neg_exp = true;
        else {
            int64_t pn, qn;
            if (is_rational(exp, &pn, &qn) && pn < 0) neg_exp = true;
        }
        if (neg_exp) {
            /* Numeric base is fine -- represents a rational literal like
             * 1/2 = Power[2,-1]. Compound base means embedded rational. */
            if (base->type == EXPR_FUNCTION) return true;
        }
        /* The exponent is never polynomial structure: y^(1/(a - 1)) is one
         * opaque generator, exactly as y^k is, so a rational function in the
         * exponent embeds nothing.  Recursing into it declined Cancel on
         * (a^2 - 1) y^(1/(a - 1))/(a - 1), which PolynomialGCD reduces. */
        return has_embedded_rational_subterm(base);
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (has_embedded_rational_subterm(e->data.function.args[i])) return true;
    }
    return false;
}

/* Build a flat list of the multiplicative factors of `e`. For Times[a, b, ...]
 * the result is [a, b, ...]; for any other expression it is [e]. Each entry
 * is an expr_copy() of the source factor; the caller owns the entries and
 * the array.
 *
 * Used by the symbolic content extractor below to compute the structural
 * factor multiset of each Plus summand.                                      */
static void rat_factor_list_copy(const Expr* e, Expr*** out, size_t* n_out) {
    if (e->type == EXPR_FUNCTION && e->data.function.head &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Times) {
        size_t n = e->data.function.arg_count;
        Expr** arr = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
        for (size_t i = 0; i < n; i++) arr[i] = expr_copy(e->data.function.args[i]);
        *out = arr;
        *n_out = n;
    } else {
        Expr** arr = malloc(sizeof(Expr*));
        arr[0] = expr_copy((Expr*)e);
        *out = arr;
        *n_out = 1;
    }
}

/* Filter a factor list down to *algebraic-constant atoms* — concretely,
 * Power[integer_literal, rational_non_integer_exponent] such as Sqrt[2],
 * Sqrt[3], CubeRoot[5], 2^(2/3).  These are exactly the factors that the
 * existing my_number_gcd / poly_content path cannot detect (it treats
 * Sqrt[2] as having integer content 1, blinding it to the structural
 * match in the coefficient ring).
 *
 * Everything else is dropped:
 *   - Integer / bigint / real literals → handled by the integer-content
 *     recursion.
 *   - Symbols and Power[symbol, integer] → polynomial-like, the standard
 *     multivariate PolynomialGCD picks these up.
 *   - Compound Power bases (Sqrt[1+x], etc.) → leaving these in would
 *     cause Cancel to rearrange intermediates that the integration
 *     dispatcher pattern-matches against (CRC-corpus DIFF NONZERO
 *     regressions in the Sqrt[(1+x)(2+3x)] family).
 *
 * The narrowness is the point: this pass exists *only* to close the
 * Cancel[Sqrt[2] / (Sqrt[2] + Sqrt[2] x^4)] gap, not to second-guess the
 * downstream polynomial path.                                            */
static void rat_strip_numeric_factors(Expr** arr, size_t* n_io) {
    size_t w = 0;
    for (size_t i = 0; i < *n_io; i++) {
        bool keep = false;
        Expr* f = arr[i];
        if (f->type == EXPR_FUNCTION && f->data.function.head &&
            f->data.function.head->type == EXPR_SYMBOL &&
            f->data.function.head->data.symbol.name == SYM_Power &&
            f->data.function.arg_count == 2) {
            Expr* base = f->data.function.args[0];
            Expr* exp  = f->data.function.args[1];
            bool base_is_literal_int =
                (base->type == EXPR_INTEGER || base->type == EXPR_BIGINT);
            int64_t p, q;
            bool exp_is_non_integer_rational =
                is_rational(exp, &p, &q) && q != 1;
            if (base_is_literal_int && exp_is_non_integer_rational) {
                keep = true;
            }
        }
        if (keep) {
            arr[w++] = f;
        } else {
            expr_free(f);
        }
    }
    *n_io = w;
}

/* Greedy multiset intersection of two factor lists, using expr_eq for
 * structural equality.  Modifies *a_io* in place to hold the intersection
 * (kept entries are the originals from a, unmatched a-entries are freed).
 * Everything in b is freed and *b_io* is set to NULL/0.                   */
static void rat_factor_intersect(Expr*** a_io, size_t* na_io,
                                 Expr*** b_io, size_t* nb_io) {
    Expr** a = *a_io;
    size_t na = *na_io;
    Expr** b = *b_io;
    size_t nb = *nb_io;
    bool* matched_b = nb ? calloc(nb, sizeof(bool)) : NULL;
    size_t w = 0;
    for (size_t i = 0; i < na; i++) {
        bool found = false;
        for (size_t j = 0; j < nb; j++) {
            if (!matched_b[j] && expr_eq(a[i], b[j])) {
                matched_b[j] = true;
                found = true;
                break;
            }
        }
        if (found) {
            a[w++] = a[i];
        } else {
            expr_free(a[i]);
        }
    }
    *na_io = w;
    for (size_t j = 0; j < nb; j++) expr_free(b[j]);
    free(b);
    free(matched_b);
    *b_io = NULL;
    *nb_io = 0;
}

/* Compute the symbolic multiplicative content of `e` — the product of
 * non-numeric factors common to every summand when `e` is a Plus, or the
 * non-numeric factor list of `e` itself when it is not.
 *
 * Examples
 *   Sqrt[2] + Sqrt[2]*x^4          -> Sqrt[2]
 *   Sqrt[2]                        -> Sqrt[2]
 *   2 + 3 x                        -> 1                 (numeric content only)
 *   Sqrt[2] x + Sqrt[2] y          -> Sqrt[2]
 *   Sqrt[2] x + Sqrt[3] y          -> 1                 (no common atom)
 *
 * Numeric content (integer GCD across coefficients) is intentionally NOT
 * extracted here; the existing my_number_gcd / poly_content path handles
 * that branch.  The caller owns the returned expression.                  */
static Expr* rat_symbolic_content(const Expr* e) {
    bool is_plus = (e->type == EXPR_FUNCTION &&
                    e->data.function.head &&
                    e->data.function.head->type == EXPR_SYMBOL &&
                    e->data.function.head->data.symbol.name == SYM_Plus);

    Expr** running = NULL;
    size_t n_running = 0;

    if (!is_plus) {
        rat_factor_list_copy(e, &running, &n_running);
        rat_strip_numeric_factors(running, &n_running);
    } else {
        size_t ns = e->data.function.arg_count;
        if (ns == 0) return expr_new_integer(1);

        rat_factor_list_copy(e->data.function.args[0], &running, &n_running);
        rat_strip_numeric_factors(running, &n_running);

        for (size_t i = 1; i < ns && n_running > 0; i++) {
            Expr** other = NULL;
            size_t n_other = 0;
            rat_factor_list_copy(e->data.function.args[i], &other, &n_other);
            rat_strip_numeric_factors(other, &n_other);
            rat_factor_intersect(&running, &n_running, &other, &n_other);
        }
    }

    if (n_running == 0) {
        free(running);
        return expr_new_integer(1);
    }
    if (n_running == 1) {
        Expr* r = running[0];
        free(running);
        return r;
    }
    /* expr_new_function copies the `running` array (memcpy), adopting the
     * element pointers but not the buffer — free our buffer, as the
     * n_running == 0 / == 1 branches above do. */
    Expr* r = expr_new_function(expr_new_symbol(SYM_Times), running, n_running);
    free(running);
    return r;
}

/* Distribute the divisor through a Plus so each summand is divided
 * independently — this lets the Times-evaluator collapse common factors
 * like Sqrt[2] * Power[Sqrt[2], -1] -> 1 *inside* every summand rather
 * than wrapping the whole Plus in an opaque Power[..., -1] that the
 * downstream PolynomialGCD step cannot see through.  Non-Plus inputs are
 * just multiplied by the inverse.                                         */
static Expr* rat_div_distribute(Expr* e, const Expr* divisor) {
    if (divisor->type == EXPR_INTEGER && divisor->data.integer == 1) {
        return expr_copy(e);
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Plus) {
        size_t n = e->data.function.arg_count;
        Expr** new_args = malloc(sizeof(Expr*) * (n > 0 ? n : 1));
        for (size_t i = 0; i < n; i++) {
            Expr* inv = eval_and_free(expr_new_function(
                expr_new_symbol(SYM_Power),
                (Expr*[]){expr_copy((Expr*)divisor), expr_new_integer(-1)}, 2));
            new_args[i] = eval_and_free(expr_new_function(
                expr_new_symbol(SYM_Times),
                (Expr*[]){expr_copy(e->data.function.args[i]), inv}, 2));
        }
        Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), new_args, n));
        free(new_args);  /* expr_new_function copies the buffer */
        return r;
    }
    Expr* inv = eval_and_free(expr_new_function(
        expr_new_symbol(SYM_Power),
        (Expr*[]){expr_copy((Expr*)divisor), expr_new_integer(-1)}, 2));
    return eval_and_free(expr_new_function(
        expr_new_symbol(SYM_Times),
        (Expr*[]){expr_copy(e), inv}, 2));
}

/* Pre-cancellation pass: factor out symbolic atoms (Sqrt[2], etc.) that
 * appear in every summand of num *and* every summand of den, then divide
 * them out.  Closes the gap left by my_number_gcd, which only sees
 * integer coefficients — without this pass, Cancel[Sqrt[2] /
 * (Sqrt[2] + Sqrt[2] x^4)] is rejected because PolynomialGCD([Sqrt[2]],
 * [Sqrt[2], Sqrt[2] x^4]) returns 1 (the structural Sqrt[2] match in the
 * coefficient ring is invisible to the integer-content recursion).
 *
 * On entry *num and *den are owned by the caller.  On exit, if a non-
 * trivial common factor was extracted, the originals are freed and
 * replaced with their divided forms (and downstream PolynomialGCD runs
 * on the smaller, primitive expressions).                                */
static void rat_strip_symbolic_common(Expr** num_io, Expr** den_io) {
    Expr* num_sym = rat_symbolic_content(*num_io);
    Expr* den_sym = rat_symbolic_content(*den_io);

    Expr** num_factors = NULL;
    size_t num_nf = 0;
    rat_factor_list_copy(num_sym, &num_factors, &num_nf);
    rat_strip_numeric_factors(num_factors, &num_nf);

    Expr** den_factors = NULL;
    size_t den_nf = 0;
    rat_factor_list_copy(den_sym, &den_factors, &den_nf);
    rat_strip_numeric_factors(den_factors, &den_nf);

    rat_factor_intersect(&num_factors, &num_nf, &den_factors, &den_nf);

    expr_free(num_sym);
    expr_free(den_sym);

    if (num_nf == 0) {
        free(num_factors);
        return;
    }

    Expr* common;
    if (num_nf == 1) {
        common = num_factors[0];
        free(num_factors);
    } else {
        /* expr_new_function copies the buffer (adopting the elements); free
         * our `num_factors` buffer as the num_nf == 1 branch does. */
        common = expr_new_function(expr_new_symbol(SYM_Times), num_factors, num_nf);
        free(num_factors);
    }

    Expr* new_num = rat_div_distribute(*num_io, common);
    Expr* new_den = rat_div_distribute(*den_io, common);
    expr_free(common);
    expr_free(*num_io);
    expr_free(*den_io);
    *num_io = new_num;
    *den_io = new_den;
}

/* Counter incremented around cancel_recursive's PolynomialGCD call.
 * Consumed by builtin_times to disable the eps=+1 Sqrt-coefficient
 * canonicalisation while we're inside a PolynomialGCD pass: that pass
 * multiplies polynomial coefficients many times, and canonicalising
 * c * Sqrt[a/b] -> c' * Sqrt[a'/b'] at each multiplication creates
 * moving-target coefficients that PolynomialGCD's Euclidean iteration
 * cannot drive to zero -- producing the QR symbolic hang on the
 * rank-deficient matrices once the Mathematica-style canonicalisation
 * is enabled.  Leaving the form alone inside PolynomialGCD keeps the
 * Euclidean run stable while still applying the canonical form at
 * user-facing evaluation. */
int cancel_recursive_inside_gcd = 0;

/* True when `exp` is a symbolic (variable-bearing) exponent — anything other
 * than a numeric literal (integer / real / rational).  A Power with such an
 * exponent is a transcendental generator, not a polynomial power. */
static bool rat_exp_is_symbolic(Expr* exp) {
    if (!exp) return false;
    if (exp->type == EXPR_INTEGER || exp->type == EXPR_BIGINT ||
        exp->type == EXPR_REAL) return false;
    int64_t p, q;
    if (is_rational(exp, &p, &q)) return false;   /* Rational[a, b] literal */
    return true;
}

/* Structural subexpression test: does `hay` contain `needle`? */
static bool rat_contains_expr(Expr* hay, Expr* needle) {
    if (!hay) return false;
    if (expr_eq(hay, needle)) return true;
    if (hay->type != EXPR_FUNCTION) return false;
    if (rat_contains_expr(hay->data.function.head, needle)) return true;
    for (size_t i = 0; i < hay->data.function.arg_count; i++)
        if (rat_contains_expr(hay->data.function.args[i], needle)) return true;
    return false;
}

/* True when the generic multivariate GCD's variable set for num/den would
 * contain ALGEBRAICALLY-DEPENDENT generators, on which the generic subresultant
 * Euclid cannot make degree progress and loops forever.  Two shapes arise for a
 * transcendental power Power[b, e] with a symbolic exponent e:
 *   (1) its base b is itself another generator (e.g. the atom x^n alongside the
 *       bare variable x, from x^n/(x(1+x^n)) — reached via Integrate[1/(1+x^n)]);
 *   (2) another symbolic power shares its base b with a different exponent
 *       (e.g. x^(n-1) and x^n).
 * FLINT packs genuine Q-polynomials (including the commensurate x^n / x^(2n)
 * generator case) and is tried first, so this gate — checked only when FLINT
 * declined — never rejects a fraction that would actually cancel.  Bailing
 * (leaving it uncancelled) is always correctness-preserving. */
/* True if `e` carries at least one free polynomial variable (a symbol that
 * collect_variables surfaces — not a numeric constant / radical kernel).  Used
 * to confine the nested-radical autodetect exception to pure algebraic-number
 * constants (cheap towers absorbed by Phase-F canonicalise_post), preserving
 * the perf skip for the common variable-bearing nested-radical inputs. */
static bool rat_has_free_variable(const Expr* e) {
    size_t vc = 0, vp = 16;
    Expr** vv = malloc(sizeof(Expr*) * vp);
    collect_variables((Expr*)e, &vv, &vc, &vp);
    for (size_t i = 0; i < vc; i++) expr_free(vv[i]);
    free(vv);
    return vc > 0;
}

static bool rat_has_dependent_power_generators(Expr* num, Expr* den) {
    size_t vc = 0, vp = 16;
    Expr** vv = malloc(sizeof(Expr*) * vp);
    collect_variables(num, &vv, &vc, &vp);
    collect_variables(den, &vv, &vc, &vp);
    bool dep = false;
    for (size_t i = 0; i < vc && !dep; i++) {
        Expr* v = vv[i];
        if (v->type != EXPR_FUNCTION ||
            v->data.function.head->type != EXPR_SYMBOL ||
            v->data.function.head->data.symbol.name != SYM_Power ||
            v->data.function.arg_count != 2 ||
            !rat_exp_is_symbolic(v->data.function.args[1]))
            continue;
        Expr* base = v->data.function.args[0];
        Expr* exp  = v->data.function.args[1];
        for (size_t j = 0; j < vc && !dep; j++) {
            if (j == i) continue;
            Expr* w = vv[j];
            /* (1) base b is (or contains) another generator. */
            if (rat_contains_expr(base, w)) { dep = true; break; }
            /* (2) another symbolic power of the same base, different exponent. */
            if (w->type == EXPR_FUNCTION &&
                w->data.function.head->type == EXPR_SYMBOL &&
                w->data.function.head->data.symbol.name == SYM_Power &&
                w->data.function.arg_count == 2 &&
                rat_exp_is_symbolic(w->data.function.args[1]) &&
                expr_eq(base, w->data.function.args[0]) &&
                !expr_eq(exp, w->data.function.args[1])) { dep = true; break; }
        }
    }
    for (size_t i = 0; i < vc; i++) expr_free(vv[i]);
    free(vv);
    return dep;
}

static bool rat_has_algebraic_atom(const Expr* e);   /* defined below */

/* True iff `v` is a trigonometric / hyperbolic function kernel Cos[u], Sin[u],
 * … whose argument is not constant (so distinct such kernels of a common
 * variable are algebraically DEPENDENT — Cos[2x] = 2 Cos[x]^2 - 1, etc.). */
static bool rat_is_trig_kernel(Expr* v) {
    if (!v || v->type != EXPR_FUNCTION ||
        v->data.function.head->type != EXPR_SYMBOL ||
        v->data.function.arg_count != 1) return false;
    const char* h = v->data.function.head->data.symbol.name;
    static const char* const ks[] = {
        "Sin", "Cos", "Tan", "Cot", "Sec", "Csc",
        "Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch", NULL };
    for (int i = 0; ks[i]; i++) if (strcmp(h, ks[i]) == 0) return true;
    return false;
}

/* True when the classical multivariate GCD would run over TWO OR MORE
 * trigonometric / hyperbolic kernels AND an algebraic constant (i, √d) is
 * present.  Such generators are algebraically dependent (Pythagorean /
 * multiple-angle identities) and the subresultant Euclid over the extension
 * field Q(i, √d) explodes super-exponentially (the rational-trig
 * a Sin[x] + b Cos[x] antiderivative-verification hang).  Bailing — leaving the
 * expression uncombined — is always correctness-preserving: a sum of trig terms
 * over an extension has no genuine common factor to cancel, and the surrounding
 * simplification handles it structurally.  Gated on the algebraic constant so
 * pure-Q trig Together/Cancel (e.g. 1/(1+Cos[x]) + 1/Sin[x], kept in Cos/Cot/Csc
 * form by contract) is untouched. */
static bool rat_has_dependent_trig_algebraic(Expr* num, Expr* den) {
    if (!rat_has_algebraic_atom(num) && !rat_has_algebraic_atom(den)) return false;
    size_t vc = 0, vp = 16;
    Expr** vv = malloc(sizeof(Expr*) * vp);
    collect_variables(num, &vv, &vc, &vp);
    collect_variables(den, &vv, &vc, &vp);
    int trig = 0;
    for (size_t i = 0; i < vc; i++) if (rat_is_trig_kernel(vv[i])) trig++;
    for (size_t i = 0; i < vc; i++) expr_free(vv[i]);
    free(vv);
    return trig >= 2;
}

/* True iff `e` is a pure numeric constant — a number, a recognised numeric
 * constant symbol (Pi, E, I, EulerGamma, ...), or a NumericFunction / Complex /
 * Rational built from such (mirrors core.c's is_numeric_quantity).  A fraction
 * whose numerator AND denominator are both numeric constants carries NO genuine
 * polynomial variable, so the generic multivariate PolynomialGCD below has
 * nothing to cancel — yet on an algebraic-irrational atom FLINT can't pack
 * (e.g. (1 - I Sqrt[3])/2) it treats I and Sqrt[3] as independent generators and
 * spins forever in exact_poly_div.  Detecting the constant case and skipping the
 * GCD is always correctness-preserving (a constant fraction needs no polynomial
 * cancellation) and kills a whole class of Simplify/Together hangs. */
static bool rat_is_numeric_const(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL || e->type == EXPR_BIGINT)
        return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type == EXPR_SYMBOL) {
        const char* n = e->data.symbol.name;
        return n == SYM_Pi || n == SYM_E || n == SYM_I || n == SYM_Infinity ||
               n == SYM_ComplexInfinity || n == SYM_EulerGamma ||
               n == SYM_GoldenRatio || n == SYM_Catalan || n == SYM_Degree ||
               n == SYM_GoldenAngle || n == SYM_Glaisher || n == SYM_Khinchin;
    }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Complex || h == SYM_Rational) return true;
        SymbolDef* def = symtab_get_def(h);
        if (def && (def->attributes & ATTR_NUMERICFUNCTION)) {
            for (size_t i = 0; i < e->data.function.arg_count; i++)
                if (!rat_is_numeric_const(e->data.function.args[i])) return false;
            return true;
        }
    }
    return false;
}

static Expr* cancel_recursive(Expr* e) {
    if (e->type != EXPR_FUNCTION) return expr_copy(e);

    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* head = e->data.function.head->data.symbol.name;
        if (head == SYM_List || head == SYM_Plus ||
            head == SYM_Equal || head == SYM_Less ||
            head == SYM_LessEqual || head == SYM_Greater ||
            head == SYM_GreaterEqual || head == SYM_And ||
            head == SYM_Or || head == SYM_Not) {

            size_t count = e->data.function.arg_count;
            Expr** args = malloc(sizeof(Expr*) * count);
            for (size_t i = 0; i < count; i++) {
                args[i] = cancel_recursive(e->data.function.args[i]);
            }
            Expr* ret = eval_and_free(expr_new_function(expr_copy(e->data.function.head), args, count));
            free(args);
            return ret;
        }
    }

    Expr* num; Expr* den;
    extract_num_den(e, &num, &den);

    if (den->type == EXPR_INTEGER && den->data.integer == 1) {
        expr_free(den);
        return num;
    }

    rat_strip_symbolic_common(&num, &den);

    if (den->type == EXPR_INTEGER && den->data.integer == 1) {
        expr_free(den);
        return num;
    }

    /* Soundness gate: if num or den still carries an embedded rational
     * (a Power[Plus/Times, negative]), this isn't a clean polynomial
     * fraction. PolynomialGCD on it would re-enter multivariate Euclid
     * on a rational input and may explode (case-13/14/20 hang).
     * Leave the input uncancelled -- subsequent Simplify passes
     * (simp_algebraic, etc.) handle the algebraic structure soundly. */
    if (has_embedded_rational_subterm(num) || has_embedded_rational_subterm(den)) {
        expr_free(num);
        expr_free(den);
        return expr_copy(e);
    }

    cancel_recursive_inside_gcd++;
    Expr* g = NULL;
#ifdef USE_FLINT
    /* Fast path: the numerator/denominator here are ordinary polynomials
     * over Q (rational subterms were rejected by the soundness gate above).
     * FLINT's packed fmpq_mpoly GCD is dramatically faster than the generic
     * Expr subresultant Euclid the PolynomialGCD builtin falls back to on
     * multivariate input — the dominant cost of Cancel/Together/Simplify on
     * multi-generator algebraic fractions (e.g. simp_algebraic's Sqrt->g_i
     * substituted polynomials). The result is normalised to the same
     * primitive-integer, positive-leading associate the builtin returns, so
     * the surrounding cancellation and sign logic is unaffected. NULL
     * (non-polynomial / numeric input) falls through to the builtin. */
    g = flint_multivariate_gcd_normalized(num, den);
    if (g) g = eval_and_free(g);
#endif
    /* Soundness gate for the generic PolynomialGCD fallback.  When FLINT
     * declined (g == NULL) the input is not a genuine polynomial over Q that
     * FLINT could pack.  The generic Expr subresultant Euclid then treats each
     * transcendental power Power[b, e] (symbolic exponent) as an independent
     * generator; two incommensurate powers of the SAME base (e.g. x^(n-1) and
     * x^n) are algebraically dependent yet look independent, so get_degree_poly
     * cannot order them, no coefficient reduction makes progress, and the GCD /
     * exact_poly_div loop runs forever (e.g. Cancel[x^(n-1)/(1+x^n)], reached
     * from Integrate[1/(1+x^n), x]).  Leaving the fraction uncancelled is always
     * correctness-preserving, and such fractions do not cancel anyway. */
    if (!g && rat_has_dependent_power_generators(num, den)) {
        cancel_recursive_inside_gcd--;
        expr_free(num);
        expr_free(den);
        return expr_copy(e);
    }
    /* Dependent trig/hyperbolic kernels over an algebraic field Q(i, √d): the
     * classical Euclid explodes (the a Sin[x] + b Cos[x] antiderivative hang).
     * Leave uncombined — correctness-preserving; pure-Q trig is excluded. */
    if (!g && rat_has_dependent_trig_algebraic(num, den)) {
        cancel_recursive_inside_gcd--;
        expr_free(num);
        expr_free(den);
        return expr_copy(e);
    }
    /* Numeric-constant fraction over an algebraic-irrational atom FLINT declined
     * (e.g. (1 - I Sqrt[3])/2): no polynomial variable to cancel, and the generic
     * GCD would spin in exact_poly_div.  Leave uncancelled (already reduced). */
    if (!g && rat_is_numeric_const(num) && rat_is_numeric_const(den)) {
        cancel_recursive_inside_gcd--;
        expr_free(num);
        expr_free(den);
        return expr_copy(e);
    }
    if (!g)
        g = eval_and_free(expr_new_function(expr_new_symbol(SYM_PolynomialGCD), (Expr*[]){expr_copy(num), expr_copy(den)}, 2));
    cancel_recursive_inside_gcd--;

    Expr* new_num = cancel_exact_div_wrapper(num, g);
    Expr* new_den = cancel_exact_div_wrapper(den, g);
    
    if (new_num && new_den && den_has_negative_lead(new_den)) {
        Expr* t1 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){expr_new_integer(-1), new_num}, 2));
        Expr* t2 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){expr_new_integer(-1), new_den}, 2));
        new_num = expr_expand(t1);
        new_den = expr_expand(t2);
        expr_free(t1);
        expr_free(t2);
    }
    
    Expr* res;
    if (new_den && new_den->type == EXPR_INTEGER && new_den->data.integer == 1) {
        res = new_num;
        expr_free(new_den);
    } else if (new_num && new_den) {
        Expr* inv_den = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){new_den, expr_new_integer(-1)}, 2));
        res = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){new_num, inv_den}, 2));
    } else {
        if (new_num) expr_free(new_num);
        if (new_den) expr_free(new_den);
        res = expr_copy(e);
    }
    
    expr_free(g);
    expr_free(num);
    expr_free(den);
    
    return res;
}

/* Forward declarations for the Extension-aware combine path. */
static Expr* cancel_with_extension(const Expr* arg, const Expr* alpha);

/* together_recursive_ext: extension-aware Plus combining over Q(α).
 *
 * Mirrors together_recursive but threads `Extension -> α` through the
 * underlying PolynomialLCM and PolynomialQuotient calls so the inner
 * polynomial arithmetic stays in the Q(α)[x] substrate (qaupoly_*)
 * rather than dropping into the multivariate Q[α, x] subresultant-PRS
 * path, which is exponentially slow on Sqrt[α]-laden coefficients.
 * Re-enabled now that PolynomialQuotient/Remainder accept Extension. */
/* A head that holds any of its arguments (Hold, HoldForm, HoldComplete,
 * HoldPattern, Unevaluated, If, ...). Together never descends into it: the
 * recursion would rebuild and EVALUATE the held part -- HoldForm[iso[1]] came
 * back as HoldForm[value of iso[1]], breaking a package's abbreviation
 * scheme (Isolate / FRH). Held parts are left untouched. */
static bool together_head_holds(const Expr* e) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           (get_attributes(e->data.function.head->data.symbol.name) &
            (ATTR_HOLDALL | ATTR_HOLDFIRST | ATTR_HOLDREST | ATTR_HOLDALLCOMPLETE)) != 0;
}

static Expr* together_recursive_ext(Expr* e, const Expr* alpha) {
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    if (together_head_holds(e)) return expr_copy(e);

    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* head = e->data.function.head->data.symbol.name;

        if (head == SYM_Plus) {
            size_t count = e->data.function.arg_count;
            Expr** terms = malloc(sizeof(Expr*) * count);
            for (size_t i = 0; i < count; i++) {
                terms[i] = together_recursive_ext(e->data.function.args[i], alpha);
            }

            Expr** nums = malloc(sizeof(Expr*) * count);
            Expr** dens = malloc(sizeof(Expr*) * count);
            for (size_t i = 0; i < count; i++) {
                extract_num_den(terms[i], &nums[i], &dens[i]);
            }

            /* Compute LCM of denominators with Extension. */
            Expr* lcm_den = count > 0 ? expr_copy(dens[0]) : expr_new_integer(1);
            for (size_t i = 1; i < count; i++) {
                Expr* lcm_call = expr_new_function(
                    expr_new_symbol(SYM_PolynomialLCM),
                    (Expr*[]){
                        expr_copy(lcm_den),
                        expr_copy(dens[i]),
                        expr_new_function(
                            expr_new_symbol(SYM_Rule),
                            (Expr*[]){
                                expr_new_symbol(SYM_Extension),
                                expr_copy((Expr*)alpha)
                            }, 2)
                    }, 3);
                Expr* new_lcm = evaluate(lcm_call);
                expr_free(lcm_call);
                expr_free(lcm_den);
                lcm_den = new_lcm;
            }

            /* Pick a polynomial variable shared by all denominators (for
             * the PolynomialQuotient calls).  First non-α free symbol,
             * fall back to a sentinel `$Dummy` if everything is constant
             * (in which case the quotient is just lcm_den / dens[i] as
             * a number). */
            Expr* var = NULL;
            {
                size_t vc = 0, vcap = 8;
                Expr** vars = malloc(sizeof(Expr*) * vcap);
                collect_variables(lcm_den, &vars, &vc, &vcap);
                for (size_t i = 0; i < count; i++) {
                    collect_variables(dens[i], &vars, &vc, &vcap);
                }
                for (size_t k = 0; k < vc; k++) {
                    if (alpha && expr_eq(vars[k], (Expr*)alpha)) continue;
                    if (!var) var = expr_copy(vars[k]);
                }
                for (size_t k = 0; k < vc; k++) expr_free(vars[k]);
                free(vars);
                if (!var) var = expr_new_symbol("$Dummy");
            }

            /* Multiply each numerator by lcm_den/dens[i] and sum.
             * Pass Extension -> α to PolynomialQuotient so the division
             * runs in Q(α)[x] (qaupoly_divrem) rather than the slow
             * multivariate Q[α, x] path. */
            Expr** new_nums = malloc(sizeof(Expr*) * count);
            for (size_t i = 0; i < count; i++) {
                Expr* q_call = expr_new_function(
                    expr_new_symbol(SYM_PolynomialQuotient),
                    (Expr*[]){
                        expr_copy(lcm_den),
                        expr_copy(dens[i]),
                        expr_copy(var),
                        expr_new_function(
                            expr_new_symbol(SYM_Rule),
                            (Expr*[]){
                                expr_new_symbol(SYM_Extension),
                                expr_copy((Expr*)alpha)
                            }, 2)
                    }, 4);
                Expr* q = evaluate(q_call);
                expr_free(q_call);
                new_nums[i] = eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Times),
                    (Expr*[]){nums[i], q}, 2));
            }
            expr_free(var);

            Expr* combined_num = eval_and_free(expr_new_function(
                expr_new_symbol(SYM_Plus), new_nums, count));
            Expr* inv_den = eval_and_free(expr_new_function(
                expr_new_symbol(SYM_Power),
                (Expr*[]){expr_copy(lcm_den), expr_new_integer(-1)}, 2));
            Expr* combined = eval_and_free(expr_new_function(
                expr_new_symbol(SYM_Times),
                (Expr*[]){combined_num, inv_den}, 2));

            Expr* result = cancel_with_extension(combined, alpha);
            if (!result) result = combined;
            else expr_free(combined);

            for (size_t i = 0; i < count; i++) {
                expr_free(terms[i]);
                expr_free(dens[i]);
            }
            free(terms);
            free(nums);
            free(dens);
            free(new_nums);
            expr_free(lcm_den);
            return result;
        }

        if (head == SYM_List || head == SYM_Equal || head == SYM_Less ||
            head == SYM_LessEqual || head == SYM_Greater ||
            head == SYM_GreaterEqual || head == SYM_And ||
            head == SYM_Or || head == SYM_Not) {
            size_t count = e->data.function.arg_count;
            Expr** args = malloc(sizeof(Expr*) * count);
            for (size_t i = 0; i < count; i++) {
                args[i] = together_recursive_ext(e->data.function.args[i], alpha);
            }
            Expr* ret = eval_and_free(expr_new_function(
                expr_copy(e->data.function.head), args, count));
            free(args);
            return ret;
        }

        /* Other heads: recurse into args, then cancel-with-extension at
         * this level.  Mirrors together_recursive's catch-all branch. */
        size_t count = e->data.function.arg_count;
        Expr** args = malloc(sizeof(Expr*) * count);
        for (size_t i = 0; i < count; i++) {
            args[i] = together_recursive_ext(e->data.function.args[i], alpha);
        }
        Expr* ret = eval_and_free(expr_new_function(
            expr_copy(e->data.function.head), args, count));
        free(args);
        Expr* cancelled = cancel_with_extension(ret, alpha);
        if (!cancelled) return ret;
        expr_free(ret);
        return cancelled;
    }

    return cancel_with_extension(e, alpha);
}

/* Extension-aware Cancel: split into Numerator / Denominator (which
 * for a single-fraction input gives the polynomial parts directly,
 * and for a Plus expression term-threads structurally), compute
 * g = PolynomialGCD[num, den, Extension -> α] via the standard
 * builtin (which dispatches to qaupoly_gcd through poly.c), divide
 * both sides by g, and reassemble.  Returns NULL on any structural
 * failure (caller falls back to the no-extension path).
 *
 * Combining a sum-of-fractions argument first via Together is *not*
 * done here: that combine step would re-enter cancel_recursive over Q,
 * which on inputs with algebraic-number coefficients is the slow path
 * we are trying to avoid.  Callers (like Together-with-Extension) are
 * expected to pre-combine when they want sum-of-fractions handling. */
static Expr* cancel_with_extension(const Expr* arg, const Expr* alpha) {
    /* num = Numerator[arg], den = Denominator[arg]. */
    Expr* num_call = expr_new_function(
        expr_new_symbol(SYM_Numerator),
        (Expr*[]){expr_copy((Expr*)arg)}, 1);
    Expr* num = evaluate(num_call);
    expr_free(num_call);

    Expr* den_call = expr_new_function(
        expr_new_symbol(SYM_Denominator),
        (Expr*[]){expr_copy((Expr*)arg)}, 1);
    Expr* den = evaluate(den_call);
    expr_free(den_call);

    /* If denominator is 1 there's nothing to cancel. */
    if (den->type == EXPR_INTEGER && den->data.integer == 1) {
        expr_free(den);
        return num;
    }

    /* Strip algebraic-constant atoms (Sqrt[2], Sqrt[3], ...) that appear
     * in every summand of *both* num and den.  Mirrors the prepass in
     * cancel_recursive; without it the Extension path also misses these
     * cases, because PolynomialGCD[Sqrt[2], Sqrt[2] + Sqrt[2] x^4,
     * Extension -> α] still routes through the integer-content recursion
     * for its leading coefficient handling and returns 1.  The strip is
     * an alpha-independent algebraic identity (a/a = 1 in any ring), so
     * it is safe to run regardless of which extension the caller picked. */
    rat_strip_symbolic_common(&num, &den);
    if (den->type == EXPR_INTEGER && den->data.integer == 1) {
        expr_free(den);
        return num;
    }

    /* Expand num and den into genuine polynomials before the GCD.
     *
     * Numerator[arg]/Denominator[arg] frequently return UNEXPANDED products
     * -- e.g. when `arg` is a product of algebraic-coefficient fractions
     * (the cube-root Goursat descent's R(t(z))(1-z)^3 with the order-3
     * Mobius's Q(Sqrt[-3]) fixed points is exactly this shape).  Fed an
     * unexpanded product, PolynomialGCD[.,.,Extension -> alpha] only
     * partially reduces (its qaupoly path needs a coefficient list, so a
     * Times of factors -- especially one whose factors carry inner rational
     * or algebraic denominators -- yields a spuriously low-degree gcd or a
     * bare 1).  Expanding first turns both sides into proper Q(alpha)[x]
     * polynomials, after which the gcd and the two quotient divisions run in
     * the intended substrate.  (Cancel[Together[e, Extension -> Automatic],
     * Extension -> Automatic] previously left such an input unreduced.) */
    {
        Expr* num_call = expr_new_function(
            expr_new_symbol(SYM_Expand), (Expr*[]){ num }, 1);
        num = evaluate(num_call);   /* num_call adopts old num */
        expr_free(num_call);        /* frees the wrapper and the old num */

        Expr* den_call = expr_new_function(
            expr_new_symbol(SYM_Expand), (Expr*[]){ den }, 1);
        den = evaluate(den_call);
        expr_free(den_call);

        if (den->type == EXPR_INTEGER && den->data.integer == 1) {
            expr_free(den);
            return num;
        }
    }

    /* Compute g = PolynomialGCD[num, den, Extension -> alpha]. */
    Expr* gcd_call = expr_new_function(
        expr_new_symbol(SYM_PolynomialGCD),
        (Expr*[]){
            expr_copy(num),
            expr_copy(den),
            expr_new_function(
                expr_new_symbol(SYM_Rule),
                (Expr*[]){
                    expr_new_symbol(SYM_Extension),
                    expr_copy((Expr*)alpha)
                }, 2)
        }, 3);
    Expr* g = evaluate(gcd_call);
    expr_free(gcd_call);

    /* If GCD is trivial (1 or unevaluated), return the input as-is to
     * preserve current behavior. */
    bool trivial = false;
    if (g->type == EXPR_INTEGER && g->data.integer == 1) trivial = true;
    if (head_is(g, SYM_PolynomialGCD)) {
        trivial = true;
    }
    if (trivial) {
        expr_free(g);
        Expr* result = eval_and_free(expr_new_function(
            expr_new_symbol(SYM_Times),
            (Expr*[]){
                num,
                eval_and_free(expr_new_function(
                    expr_new_symbol(SYM_Power),
                    (Expr*[]){den, expr_new_integer(-1)}, 2))
            }, 2));
        return result;
    }

    /* num/g and den/g via PolynomialQuotient.  We auto-detect the variable
     * inside the builtin; here we need to pass it explicitly.  Use the
     * first symbol that appears in the input (excluding alpha-render
     * symbols).  PolynomialQuotient with multivariate inputs threads the
     * division correctly via the existing implementation. */
    /* Pick a polynomial variable from `arg`. */
    Expr* var = NULL;
    {
        size_t vc = 0, vcap = 8;
        Expr** vars = malloc(sizeof(Expr*) * vcap);
        collect_variables((Expr*)arg, &vars, &vc, &vcap);
        for (size_t i = 0; i < vc; i++) {
            if (alpha && expr_eq(vars[i], (Expr*)alpha)) continue;
            if (!var) var = expr_copy(vars[i]);
        }
        for (size_t i = 0; i < vc; i++) expr_free(vars[i]);
        free(vars);
    }
    if (!var) {
        expr_free(num); expr_free(den); expr_free(g);
        return NULL;
    }

    /* Pass Extension -> α so the division runs in Q(α)[x] rather than
     * dropping to the multivariate Q[α, x] path. */
    Expr* ext_rule_a = expr_new_function(
        expr_new_symbol(SYM_Rule),
        (Expr*[]){expr_new_symbol(SYM_Extension), expr_copy((Expr*)alpha)}, 2);
    Expr* new_num_call = expr_new_function(
        expr_new_symbol(SYM_PolynomialQuotient),
        (Expr*[]){num, expr_copy(g), expr_copy(var), ext_rule_a}, 4);
    Expr* new_num = evaluate(new_num_call);
    expr_free(new_num_call);

    Expr* ext_rule_b = expr_new_function(
        expr_new_symbol(SYM_Rule),
        (Expr*[]){expr_new_symbol(SYM_Extension), expr_copy((Expr*)alpha)}, 2);
    Expr* new_den_call = expr_new_function(
        expr_new_symbol(SYM_PolynomialQuotient),
        (Expr*[]){den, g, var, ext_rule_b}, 4);
    Expr* new_den = evaluate(new_den_call);
    expr_free(new_den_call);

    /* Bail when the Q(α)[x] quotient collapses to literal 0.  This is
     * the wrong-answer guard: it happens when the GCD over Q(α)[x] is
     * not a true divisor of `den` in the user's full algebraic-number
     * ring -- e.g. when `den` carries opaque non-α algebraic factors
     * (Sqrt[3], a nested Sqrt[radicand-with-α-inside], ...) that have
     * hidden relations to α the substrate doesn't see.  Building
     * Power[0, -1] here would silently inject ComplexInfinity into the
     * result (Simplify[D[Integrate[a x/(x^3+2), x], x]] reproduces this
     * if the bail is removed).  Returning NULL signals the caller to
     * fall back to the un-cancelled form -- correct-but-unsimplified,
     * which is the contract for cancel_with_extension. */
    if ((new_den->type == EXPR_INTEGER && new_den->data.integer == 0)
        || (new_den->type == EXPR_REAL && new_den->data.real == 0.0)) {
        expr_free(new_num);
        expr_free(new_den);
        return NULL;
    }

    /* Result = new_num / new_den. */
    Expr* inv_den = eval_and_free(expr_new_function(
        expr_new_symbol(SYM_Power),
        (Expr*[]){new_den, expr_new_integer(-1)}, 2));
    Expr* result = eval_and_free(expr_new_function(
        expr_new_symbol(SYM_Times),
        (Expr*[]){new_num, inv_den}, 2));
    return result;
}

/* Extension -> Automatic Cancel via PolynomialGCD + PolynomialQuotient.
 *
 * A robust fallback for the multi-generator tower case.  When the input's
 * splitting field needs several algebraic generators (e.g. Q(I, Sqrt[3]) =
 * Q(zeta_12), the field an order-3 Mobius map's fixed points live in),
 * qa_cancel_with_tower's gamma-substitution can decline (returns NULL) even
 * though PolynomialGCD[num, den, Extension -> Automatic] and
 * PolynomialQuotient[.., Extension -> Automatic] both reduce the input
 * correctly -- those builtins re-run extension_autodetect internally and pick
 * a working primitive element, whereas a single-generator cancel_with_extension
 * over just one of the generators cannot see the cross relations.
 *
 * This helper mirrors cancel_with_extension but threads Extension -> Automatic
 * (not a fixed alpha) through the inner polynomial calls, so it works for any
 * tower.  It expects `arg` to already be a single fraction P(x)/Q(x) (the
 * routing sends Plus inputs through together_recursive_ext first).  Returns the
 * reduced fraction, or NULL when the gcd is trivial / a quotient collapses /
 * no polynomial variable is present (caller falls back to the un-cancelled
 * form).  Borrows arg. */
static Expr* cancel_auto_gcd_quotient(const Expr* arg) {
    /* num = Expand[Numerator[arg]], den = Expand[Denominator[arg]]. */
    Expr* num_call = expr_new_function(expr_new_symbol(SYM_Numerator),
                                       (Expr*[]){expr_copy((Expr*)arg)}, 1);
    Expr* num0 = evaluate(num_call); expr_free(num_call);
    Expr* den_call = expr_new_function(expr_new_symbol(SYM_Denominator),
                                       (Expr*[]){expr_copy((Expr*)arg)}, 1);
    Expr* den0 = evaluate(den_call); expr_free(den_call);

    Expr* nx = expr_new_function(expr_new_symbol(SYM_Expand), (Expr*[]){num0}, 1);
    Expr* num = evaluate(nx); expr_free(nx);
    Expr* dx = expr_new_function(expr_new_symbol(SYM_Expand), (Expr*[]){den0}, 1);
    Expr* den = evaluate(dx); expr_free(dx);

    if (den->type == EXPR_INTEGER && den->data.integer == 1) {
        expr_free(den);
        return num;
    }

    /* Pick a polynomial variable (first non-alpha-render symbol in arg). */
    Expr* var = NULL;
    {
        size_t vc = 0, vcap = 8;
        Expr** vars = malloc(sizeof(Expr*) * vcap);
        collect_variables((Expr*)arg, &vars, &vc, &vcap);
        /* Skip the algebraic-atom render symbols (I, Sqrt[..], Power[c,p/q]);
         * collect_variables only returns bare EXPR_SYMBOLs, and the algebraic
         * atoms surface as Sqrt[]/Power[] functions or the symbol I, so the
         * first plain non-I symbol is the polynomial variable. */
        for (size_t i = 0; i < vc; i++) {
            if (vars[i]->type == EXPR_SYMBOL
                && vars[i]->data.symbol.name == SYM_I) continue;
            if (!var) var = expr_copy(vars[i]);
        }
        for (size_t i = 0; i < vc; i++) expr_free(vars[i]);
        free(vars);
    }
    if (!var) { expr_free(num); expr_free(den); return NULL; }

    /* g = PolynomialGCD[num, den, Extension -> Automatic]. */
    Expr* gcd_call = expr_new_function(expr_new_symbol(SYM_PolynomialGCD),
        (Expr*[]){ expr_copy(num), expr_copy(den),
            expr_new_function(expr_new_symbol(SYM_Rule),
                (Expr*[]){ expr_new_symbol(SYM_Extension),
                           expr_new_symbol(SYM_Automatic) }, 2) }, 3);
    Expr* g = evaluate(gcd_call); expr_free(gcd_call);

    bool trivial = (g->type == EXPR_INTEGER && g->data.integer == 1)
                   || head_is(g, SYM_PolynomialGCD);
    if (trivial) { expr_free(g); expr_free(num); expr_free(den); expr_free(var); return NULL; }

    /* num/g and den/g via PolynomialQuotient[.., Extension -> Automatic]. */
    Expr* nq_call = expr_new_function(expr_new_symbol(SYM_PolynomialQuotient),
        (Expr*[]){ num, expr_copy(g), expr_copy(var),
            expr_new_function(expr_new_symbol(SYM_Rule),
                (Expr*[]){ expr_new_symbol(SYM_Extension),
                           expr_new_symbol(SYM_Automatic) }, 2) }, 4);
    Expr* nq = evaluate(nq_call); expr_free(nq_call);

    Expr* dq_call = expr_new_function(expr_new_symbol(SYM_PolynomialQuotient),
        (Expr*[]){ den, g, expr_copy(var),
            expr_new_function(expr_new_symbol(SYM_Rule),
                (Expr*[]){ expr_new_symbol(SYM_Extension),
                           expr_new_symbol(SYM_Automatic) }, 2) }, 4);
    Expr* dq = evaluate(dq_call); expr_free(dq_call);
    expr_free(var);

    if ((dq->type == EXPR_INTEGER && dq->data.integer == 0)
        || (dq->type == EXPR_REAL && dq->data.real == 0.0)) {
        expr_free(nq); expr_free(dq); return NULL;
    }

    Expr* inv_den = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ dq, expr_new_integer(-1) }, 2));
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ nq, inv_den }, 2));
}

/* Count subnodes of `e` that mention any of `target`'s leaves. Used by
 * pick_best_tower_generator to rank tower generators by how much of
 * the input they "touch". The metric is "subnodes where target appears
 * as a structural sub-expression" — a conservative proxy for how much
 * a single-α Cancel/Together over Q(target) can simplify. */
static int subnode_mentions(const Expr* e, const Expr* target) {
    if (!e) return 0;
    if (expr_eq((Expr*)e, (Expr*)target)) return 1;
    if (e->type != EXPR_FUNCTION) return 0;
    int sum = 0;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        sum += subnode_mentions(e->data.function.args[i], target);
    }
    return sum;
}

/* Layer-3 guided fallback: instead of trying all N tower generators
 * sequentially when qa_cancel_with_tower declines, pick the one that
 * occurs most often in the input. Returns the index of the chosen
 * generator, or -1 if none have any occurrences (in which case the
 * fallback would have produced nothing useful anyway).
 *
 * Rationale: in a tower with n >= 2 generators, the single-α path can
 * only collapse fractions whose denominators are polynomials in THAT
 * α; generators that don't appear in any denominator give no
 * cancellation. Ranking by occurrence count picks the generator most
 * likely to be load-bearing. */
static int pick_best_tower_generator(const Expr* arg, const QATower* t) {
    int best_idx = -1;
    int best_count = 0;
    for (int i = 0; i < t->n; i++) {
        const Expr* gen = t->alpha_renders[i];
        if (!gen) continue;
        int c = subnode_mentions(arg, gen);
        if (c > best_count) {
            best_count = c;
            best_idx = i;
        }
    }
    return best_idx;
}

/* True if `e` contains an algebraic-number atom: I, Sqrt[..], Complex[..], or
 * Power[base, p/q] with a non-integer rational exponent.  Distinguishes an
 * over-an-extension fraction from a plain rational one.
 *
 * Defined unconditionally: it is pure Expr inspection with no FLINT dependency,
 * and it is called from FLINT-independent paths (lines ~740, ~2012). Keeping it
 * inside `#ifdef USE_FLINT` left those calls referencing an undefined static in
 * a USE_FLINT=0 build (the default when FLINT is absent, and what the mobile
 * cross-builds use), breaking the link. */
static bool rat_has_algebraic_atom(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h && h->type == EXPR_SYMBOL) {
        if (h->data.symbol.name == SYM_Sqrt || h->data.symbol.name == SYM_Complex)
            return true;
        if (h->data.symbol.name == SYM_Power && e->data.function.arg_count == 2) {
            int64_t p, q;
            if (is_rational(e->data.function.args[1], &p, &q) && q != 1)
                return true;
        }
    }
    if (rat_has_algebraic_atom(h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rat_has_algebraic_atom(e->data.function.args[i])) return true;
    return false;
}

#ifdef USE_FLINT
/* Cancel a single fraction rigorously over a detected algebraic-extension field
 * (Q(sqrt d), Q(zeta_n), radical tower) using the FLINT engine: g = gcd(num,den)
 * then num/g, den/g by exact division. Returns NULL — deferring to the classical
 * extension path — when no algebraic generator is present, the fraction is
 * already reduced (g = 1), or an exact division does not apply. */
static Expr* flint_gaussian_cancel(const Expr* arg);   /* defined below */
static Expr* rat_gaussian_field(const Expr* arg, const char* head);

static Expr* flint_cancel_fraction(Expr* arg) {
    /* Genuine-algebraic parametric tower Q(params)(alpha_1..alpha_r): reduce the
     * whole expression modulo the generators' minimal-polynomial ideal (cube
     * roots / polynomial radicands / roots of unity — the regime the sqrt-only
     * and constant-radicand paths reject). Returns the integer 0 exactly when
     * the expression is identically zero in the field (the Goursat
     * D[Integrate[f],x]-f identity), else NULL, so this can only ADD the ability
     * to reach 0 rigorously — never worsen an existing reduction. */
    {
        Expr* rz = flint_algebraic_field_normalize(arg);
        if (rz) return rz;
    }
    /* Parametric radical field Q(t..)(sqrt k): normalise the whole rational
     * function via fmpz_mpoly_q. This covers a Plus of fractions (a sum whose
     * Numerator/Denominator does not combine, so the extract-num/den path below
     * bails and drops to the slow QA extension path — the LogToReal A^2+B^2
     * bottleneck). */
    {
        Expr* fn = flint_parametric_field_normalize(arg);
        if (fn) return fn;
    }
    /* General radical tower (cube and higher roots of a symbol/polynomial):
     * combine a Plus of radical fractions over a common denominator with the
     * radicals treated as free kernels (WL-faithful — keeps radicals in the
     * denominator, no rationalisation). Gated to Plus so it never pre-empts the
     * relation-aware single-fraction GCD path below (which does the extra,
     * relation-dependent cancellations like (x^3-k)/(x-k^(1/3))). */
    if (arg->type == EXPR_FUNCTION && arg->data.function.head &&
        arg->data.function.head->type == EXPR_SYMBOL &&
        arg->data.function.head->data.symbol.name == SYM_Plus) {
        Expr* ft = flint_algebraic_field_together(arg);
        if (ft) return ft;
    }
    Expr* num; Expr* den;
    extract_num_den(arg, &num, &den);
    if (den->type == EXPR_INTEGER && den->data.integer == 1) {
        expr_free(num); expr_free(den); return NULL;
    }
    /* Parametric radical Q(t..)(sqrt k): the classical fallback does NOT
     * terminate for a symbolic radicand, so once FLINT engages this field we
     * finish the reduction ourselves even when num, den are already coprime
     * (g == 1). Try it explicitly first so we can distinguish this regime. */
    Expr* pg = flint_parametric_sqrt_gcd(num, den);
    int parametric = (pg != NULL);
    Expr* g;
    if (parametric) {
        g = eval_and_free(pg);
    } else {
        /* Number field / cyclotomic / tower: the classical extension path is
         * fast AND does more (e.g. the roots-of-unity simplification the
         * cube-root Goursat descent relies on). Only take over when there is an
         * actual common factor; hand a coprime pair (g == 1) back to it. */
        g = flint_extension_gcd(num, den);
        if (!g) { expr_free(num); expr_free(den); return NULL; }
        g = eval_and_free(g);   /* the bridge returns a raw tree; normalise it */
    }
    if (g->type == EXPR_INTEGER && g->data.integer == 1) {
        expr_free(g);
        if (!parametric) { expr_free(num); expr_free(den); return NULL; }
        /* Parametric coprime: reduced form is num/den itself; returning NULL
         * would drop into the non-terminating classical path. */
        Expr* inv1 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){den, expr_new_integer(-1)}, 2));
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){num, inv1}, 2));
    }
    Expr* nn = flint_extension_divexact(num, g);
    Expr* nd = flint_extension_divexact(den, g);
    expr_free(g);
    expr_free(num);
    expr_free(den);
    if (!nn || !nd) {
        if (nn) expr_free(nn);
        if (nd) expr_free(nd);
        return NULL;
    }
    if (nd->type == EXPR_INTEGER && nd->data.integer == 1) {
        expr_free(nd);
        return eval_and_free(nn);
    }
    /* Capture whether the divided-out denominator is a numeric constant before
     * it is consumed below. */
    bool nd_numeric = (nd->type == EXPR_INTEGER) || head_is(nd, SYM_Rational);
    Expr* inv = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){nd, expr_new_integer(-1)}, 2));
    Expr* prod = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){nn, inv}, 2));
    /* A numeric denominator (e.g. the unit -1 from a GCD that FLINT normalised
     * monic in its own variable order rather than in x) leaves the result as
     * Times[scalar, Plus[...]], which does not auto-distribute — expand so the
     * sign/scale folds in and the surface form matches the classical path
     * (Sqrt[k] + x, not -(-Sqrt[k] - x)). */
    if (nd_numeric) {
        Expr* out = expr_expand(prod);
        expr_free(prod);
        return out;
    }
    return prod;
}
#endif

/* rat_canon_normalize (src/poly/ratcanon.c) is the primary Together/Cancel path;
 * MATHILDA_RATCANON=off reverts to the pure classical cascade below. Only the
 * FLINT dispatch reads this flag, so it is guarded to match — without FLINT it is
 * dead code and trips -Werror=unused-function on the no-FLINT build. (The stray
 * forward declaration of flint_gaussian_together that used to sit here was
 * redundant: it is defined ahead of its sole caller and needed no prototype.) */
#ifdef USE_FLINT
static bool rat_has_head(const Expr* e, const char* h);

/* MATHILDA_RATFUN=off bypasses the factored engine (src/poly/ratfun.c), for
 * A/B comparison against the older paths. */
static bool ratfun_enabled(void) {
    static int en = -1;
    if (en < 0) {
        const char* e = getenv("MATHILDA_RATFUN");
        en = (e && strcmp(e, "off") == 0) ? 0 : 1;
    }
    return en;
}

static bool rat_canon_enabled(void) {
    static int en = -1;
    if (en < 0) {
        const char* e = getenv("MATHILDA_RATCANON");
        en = (e && strcmp(e, "off") == 0) ? 0 : 1;
    }
    return en;
}
#endif

#ifdef USE_FLINT
/* A polynomial variable that is not a numeric quantity (a symbol, or a kernel
 * such as f[x]; not Pi or EllipticK[1/3]). */
static bool rat_has_symbolic_variable(const Expr* e) {
    size_t vc = 0, vp = 16;
    Expr** vv = malloc(sizeof(Expr*) * vp);
    collect_variables((Expr*)e, &vv, &vc, &vp);
    bool found = false;
    for (size_t i = 0; i < vc; i++) {
        if (!found && !expr_is_numeric_quantity(vv[i])) found = true;
        expr_free(vv[i]);
    }
    free(vv);
    return found;
}

/* A nested constant radical among the coefficients (Sqrt[3/4 - 1/Sqrt[2]],
 * Sqrt[1 + Sqrt[2]]; see algfield.h).  The classical generator model at the
 * end of the cascade cannot read one: its relation has algebraic coefficients
 * and may be reducible, and the gcds over the atoms swell without bound.
 *
 * Under Extension -> Automatic the computation runs over the number field of
 * the coefficients, denesting what denests (rat_nested_field, first in the
 * dispatch).  Otherwise, once every fast path has declined, each such radical
 * is an opaque generator reduced by its own relation (rat_nested_kernels,
 * just before the classical fallback), with no denesting and no
 * rationalisation.  Both return NULL (the cascade continues) when there is no
 * such radical, an explicit Extension -> alpha or another option is given, or
 * the input is inexact. */
static Expr* rat_nested_field(Expr* res, const char* head) {
    size_t argc = res->data.function.arg_count;
    bool auto_flag = false;
    const Expr* alpha = extract_extension_option_full(res, &argc, &auto_flag);
    if (argc != 1 || alpha || !auto_flag || res->data.function.arg_count != 2) return NULL;
    Expr* arg = res->data.function.args[0];
    if (internal_args_contain_inexact(res)) return NULL;
    /* nested radicals, and constant radicals whose one-generator-per-radicand
     * relations are not a field (roots of unity, I with Sqrt[3] and
     * (-1)^(1/3), ...): the generator model below cannot decide a zero of
     * those, the genuine number field can */
    if (!algfield_has_nested_constant_radical(arg) &&
        !algfield_has_dependent_constant_radicals(arg))
        return NULL;
    return algfield_normalize(arg, head);
}

/* Square roots of one polynomial radicand (the Hessian roots of a cubic with
 * a parameter): the canonical form over Q(vars)(Sqrt[b]) (symrad.h), under
 * Extension -> Automatic only.  NULL when the input is not in that regime. */
static Expr* rat_symrad_field(Expr* res, const char* head) {
    size_t argc = res->data.function.arg_count;
    bool auto_flag = false;
    const Expr* alpha = extract_extension_option_full(res, &argc, &auto_flag);
    if (argc != 1 || alpha || !auto_flag || res->data.function.arg_count != 2) return NULL;
    if (internal_args_contain_inexact(res)) return NULL;
    return symrad_normalize(res->data.function.args[0], head);
}

/* Rational functions over the number field of the constant algebraic atoms
 * (I, Sqrt[n], n^(1/k), (-1)^(p/q), Root objects, nested radicals), combined
 * and cancelled natively over K (nfrat.h).  Default and Extension -> Automatic
 * alike: the engine never rationalises a numeric algebraic denominator and
 * never reduces a Root power, so both readings agree.  NULL declines to the
 * paths below.  MATHILDA_NFRAT=off disables it. */
static bool nfrat_enabled(void) {
    static int en = -1;
    if (en < 0) {
        const char* e = getenv("MATHILDA_NFRAT");
        en = (e && strcmp(e, "off") == 0) ? 0 : 1;
    }
    return en;
}

/* Root objects read as independent generators.  Together / Cancel keep a
 * Root[f, k]^m with m >= deg f as written (the reference's
 * Together[1/(x - r) + r^4/x] is (x + x r^4 - r^5)/(x (x - r))); the field
 * engine would reduce it, so it declines such an input, and the paths after it
 * expanded the products of Root powers through the evaluator (a 3268-leaf
 * Together over Q(Root[#^3 - # - 1 &, 1]): 8.5 s and 48983 leaves, the
 * reference 0.08 s).  Here each constant Root atom becomes a fresh symbol, the
 * call is computed by `compute` (the builtin's own dispatch, so the answer
 * keeps the caller's form), and the atoms are put back. */
typedef struct { Expr** from; Expr** to; size_t n, cap; } RatRootMap;

static bool rat_root_collect(const Expr* e, RatRootMap* m) {
    if (e->type != EXPR_FUNCTION) return true;
    if (head_is((Expr*)e, SYM_Root)) {
        for (size_t i = 0; i < m->n; i++) if (expr_eq(m->from[i], (Expr*)e)) return true;
        if (m->n == 16) return false;
        if (m->n == m->cap) {
            m->cap = m->cap ? 2 * m->cap : 4;
            m->from = realloc(m->from, m->cap * sizeof(Expr*));
            m->to = realloc(m->to, m->cap * sizeof(Expr*));
        }
        char name[48];
        snprintf(name, sizeof name, "~MthRootGen%06zu", m->n + 1);   /* sorts after the variables */
        m->from[m->n] = expr_copy((Expr*)e);
        m->to[m->n] = expr_new_symbol(intern_symbol(name));
        m->n++;
        return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!rat_root_collect(e->data.function.args[i], m)) return false;
    return true;
}

static Expr* rat_root_subst(const Expr* e, const RatRootMap* m, bool back) {
    for (size_t i = 0; i < m->n; i++)
        if (expr_eq(back ? m->to[i] : m->from[i], (Expr*)e))
            return expr_copy(back ? m->from[i] : m->to[i]);
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = rat_root_subst(e->data.function.args[i], m, back);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}

/* Cancel's structure (as in nfrat_cancel): a sum term by term, a power of a
 * sum the power of the cancelled sum, any other term with a denominator
 * through `compute`.  Returns a new expression (never NULL). */
static Expr* rat_cancel_structured(const Expr* e, Expr* (*compute)(Expr*)) {
    if (head_is((Expr*)e, SYM_Plus)) {
        size_t n = e->data.function.arg_count;
        Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) a[i] = rat_cancel_structured(e->data.function.args[i], compute);
        Expr* r = expr_new_function(expr_new_symbol(SYM_Plus), a, n);
        free(a);
        return r;
    }
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER && head_is(e->data.function.args[0], SYM_Plus))
        return expr_new_function(expr_new_symbol(SYM_Power),
            (Expr*[]){ rat_cancel_structured(e->data.function.args[0], compute),
                       expr_copy(e->data.function.args[1]) }, 2);
    if (!nfrat_has_denominator(e)) return expr_copy((Expr*)e);
    Expr* call = expr_new_function(expr_new_symbol(SYM_Cancel), (Expr*[]){ expr_copy((Expr*)e) }, 1);
    Expr* r = compute(call);
    expr_free(call);
    return r ? r : expr_copy((Expr*)e);
}

static Expr* rat_root_generators(Expr* res, const char* head, Expr* (*compute)(Expr*)) {
    if (!nfrat_enabled()) return NULL;
    size_t argc = res->data.function.arg_count;
    bool auto_flag = false;
    const Expr* alpha = extract_extension_option_full(res, &argc, &auto_flag);
    if (argc != 1 || alpha) return NULL;
    const Expr* arg = res->data.function.args[0];
    if (!nfrat_has_unreduced_root_power(arg) || internal_args_contain_inexact(res)) return NULL;
    RatRootMap m = { NULL, NULL, 0, 0 };
    Expr* out = NULL;
    if (rat_root_collect(arg, &m) && m.n > 0) {
        Expr* sub = eval_and_free(rat_root_subst(arg, &m, false));
        Expr* r;
        if (head == SYM_Cancel && ratfun_factored_form()) {   /* user level: the reference's structure */
            r = eval_and_free(rat_cancel_structured(sub, compute));
            expr_free(sub);
        } else {
            Expr* call = expr_new_function(expr_new_symbol(head), (Expr*[]){ sub }, 1);
            r = compute(call);
            expr_free(call);
        }
        if (r) {
            out = eval_and_free(rat_root_subst(r, &m, true));
            expr_free(r);
        }
    }
    for (size_t i = 0; i < m.n; i++) { expr_free(m.from[i]); expr_free(m.to[i]); }
    free(m.from); free(m.to);
    return out;
}

static Expr* rat_nfrat(Expr* res, const char* head) {
    if (!nfrat_enabled()) return NULL;
    size_t argc = res->data.function.arg_count;
    bool auto_flag = false;
    const Expr* alpha = extract_extension_option_full(res, &argc, &auto_flag);
    if (argc != 1) return NULL;
    if (res->data.function.arg_count != ((auto_flag || alpha) ? 2u : 1u)) return NULL;
    if (alpha && alpha->type == EXPR_SYMBOL) return NULL;      /* None, ... */
    const Expr* arg = res->data.function.args[0];
    if (internal_args_contain_inexact(res)) return NULL;
    /* Radicals of non-constant radicands next to constant algebraic atoms
     * ((8 + x^3)^(1/3) with 2^(1/3), (-1)^(1/3), Sqrt[3]): each radical is a
     * free kernel over K, as in the reference, and the answer is ONE fraction.
     * Without a constant atom the generator paths below handle the radicals
     * (they also apply the radicals' relations, as before). */
    if (nfrat_has_symbolic_radical(arg)) {
        if (algfield_has_nested_constant_radical(arg)) return NULL;
        /* An identity that vanishes once the radicals' relations are applied
         * (D[Integrate[f], x] - f over a cube-root tower) is 0, as the
         * generator paths below have always answered: the relation-aware zero
         * test comes before the kernel reading, which applies no relation.
         * It is linear in the input but with a large constant (every radical
         * substituted and Expanded), so a very large sum -- a Trager answer's
         * sub-expression inside Simplify's descent -- skips it, as it never
         * reached it before. */
        if (leaf_count_internal((Expr*)arg, true) <= 4000) {
            Expr* rz = flint_algebraic_field_normalize(arg);
            if (rz) return rz;
        }
        return nfrat_radical_kernels(arg, ratfun_factored_form(), alpha, head == SYM_Cancel);
    }
    if (!nfrat_has_algebraic(arg)) return NULL;
    /* Nothing to combine: a denominator-free product or polynomial is left as
     * written (Together[(-1)^(1/3) ((-1)^(2/3) + x)] is its input, as in the
     * reference); rewriting it over the field's basis changed the shape the
     * integrator reads (Integrate[Log[1 + x + x^2]/x, {x, 0, 1}] stopped
     * simplifying to Pi^2/9). */
    if (!nfrat_has_denominator(arg)) return NULL;
    /* A NESTED radical stays with algfield: by default it is an opaque
     * generator (as in the reference), and under Extension -> Automatic
     * algfield writes the answer over a denested radical basis
     * (Sqrt[3/4 - 1/Sqrt[2]] -> 1/Sqrt[2] - 1/2), which the product basis of
     * the input's own atoms here cannot. */
    if (algfield_has_nested_constant_radical(arg)) return NULL;
    int factored = ratfun_factored_form();
    /* an explicit Extension -> alpha / {alpha, ...} joins its generators to
     * the input's (Together over Q(alpha, atoms)) */
    return head == SYM_Cancel ? nfrat_cancel(arg, factored, alpha)
                              : nfrat_together(arg, factored, alpha);
}

static Expr* rat_nested_kernels(const Expr* arg, const char* head,
                                Expr* (*compute)(Expr*)) {
    if (!algfield_has_nested_constant_radical(arg)) return NULL;
    /* With no symbolic variable (only numbers and numeric kernels such as
     * EllipticK[1/2 (7 - 3 Sqrt[5])]) there is nothing to combine but
     * numbers; the numeric-constant guards of the fallback handle that. */
    if (!rat_has_symbolic_variable(arg)) return NULL;
    Expr* plain = expr_new_function(expr_new_symbol(head), (Expr*[]){ expr_copy((Expr*)arg) }, 1);
    Expr* r = algfield_kernel_model(plain, head, compute);
    expr_free(plain);
    return r;
}
#endif

static Expr* builtin_cancel_compute(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;

#ifdef USE_FLINT
    /* Modulus -> p: the whole computation over GF(p).  Modulus -> 0 is the
     * default and is dropped before the rest of the dispatch. */
    {
        mpz_t p; mpz_init(p);
        Expr* stripped = NULL;
        int mr = ratfun_modulus_option(res, SYM_Cancel, p, &stripped);
        Expr* out = NULL;
        if (mr == 1) out = ratfun_cancel_mod(res->data.function.args[0], p);
        mpz_clear(p);
        if (mr != 0) return out;
        if (stripped) {
            out = builtin_cancel_compute(stripped);
            expr_free(stripped);
            return out;
        }
    }
    {
        Expr* nr = rat_nfrat(res, SYM_Cancel);
        if (nr) return nr;
        nr = rat_root_generators(res, SYM_Cancel, builtin_cancel_compute);
        if (nr) return nr;
        nr = rat_nested_field(res, SYM_Cancel);
        if (nr) return nr;
        nr = rat_symrad_field(res, SYM_Cancel);
        if (nr) return nr;
    }
    /* Factored rational-function engine over Q (+ kernels): one conversion into
     * FLINT, the answer with its factors kept.  Declines (NULL) on algebraic
     * constants, radicals, trig, inexact input -- the paths below. */
    if (res->data.function.arg_count == 1 && ratfun_enabled() &&
        !internal_args_contain_inexact(res)) {
        Expr* rf = ratfun_cancel(res->data.function.args[0]);
        if (rf) return rf;
        /* one variable over one number field (Gaussian Complex coefficients or
         * AlgebraicNumber[theta, ..]): natively in K(x), no ReplaceAll round trip */
        if (!rat_has_head(res->data.function.args[0], SYM_AlgebraicNumber)) {
            rf = flint_field_cancel(res->data.function.args[0]);
            if (rf) return rf;
        }
    }
    if (res->data.function.arg_count == 1 && !internal_args_contain_inexact(res)) {
        Expr* gf = rat_gaussian_field(res->data.function.args[0], SYM_Cancel);
        if (gf) return gf;
    }
    /* Phase 2: unified field-structure dispatch first.  One classification, one
     * engine — proven math-equal to the cascade below across the corpus by the
     * shadow harness (MATHILDA_RATCANON=shadow).  Declines (NULL) fall through
     * to the classical cascade unchanged.  Exact inputs only (the classical
     * inexact path rationalises/renumericalises separately). */
    if (rat_canon_enabled() && !internal_args_contain_inexact(res)) {
        size_t rac = res->data.function.arg_count; bool raf = false;
        (void)extract_extension_option_full(res, &rac, &raf);
        if (rac == 1) {
            Expr* rd = rat_canon_normalize(res->data.function.args[0], RCM_CANCEL);
            if (rd) return rd;
        }
    }

    /* Rigorous algebraic-extension cancellation via FLINT, ahead of the QA
     * extension path. Returns NULL for plain-rational / non-extension inputs,
     * which then take the existing code below. */
    if (res->data.function.arg_count == 1) {
        Expr* fc = flint_cancel_fraction(res->data.function.args[0]);
        if (fc) return fc;
        /* Plain rational function over Q (no algebraic generator): reduce the
         * single fraction directly in fmpz_mpoly_q — the same fast path Together
         * uses, but with Cancel's gate (a lone fraction, no denominator under a
         * Plus, since Cancel leaves a sum of fractions uncombined). Far faster
         * than the classical extract/GCD/exact-divide on a high-degree
         * denominator; output form (expanded, reduced num/den) is unchanged. */
        Expr* rc = flint_rational_cancel(res->data.function.args[0]);
        if (rc) return rc;
        /* Q(i) Gaussian rational: the plain-Q path declines on I; reduce over
         * Q[vars, t] with I -> t and map back, avoiding the classical
         * multivariate-GCD blow-up (the trig-rationalization Cancel hang over the
         * complex-coefficient placeholder residual). */
        Expr* gi = flint_gaussian_cancel(res->data.function.args[0]);
        if (gi) return gi;
        /* Number-field rational: AlgebraicNumber[theta,{..}]-coefficient fraction
         * over one field K = Q(theta) (the ParallelMixedTower assembly and
         * incidental-Q(i) DSolve representation).  The plain-Q and Gaussian paths
         * above reject the AlgebraicNumber head; reduce natively over K[gens]
         * (self-certified) instead of falling to the term-by-term evaluator. */
        Expr* fld = flint_field_cancel(res->data.function.args[0]);
        if (fld) return fld;
    }
#endif

    /* Strip a trailing Extension -> α option, if any.  When the user
     * passed `Extension -> Automatic`, run extension_autodetect on the
     * polynomial argument and route through the existing α-path when a
     * single-generator extension is found (tier-1 limitation; towers
     * with n ≥ 2 fall back to the no-extension path). */
    size_t argc = res->data.function.arg_count;
    bool auto_flag = false;
    const Expr* alpha = extract_extension_option_full(res, &argc, &auto_flag);
    if (argc != 1) {
        if (argc == 0) return NULL;
        /* Wrong arg count after stripping options. */
        if (argc != 1) return NULL;
    }
    Expr* arg = res->data.function.args[0];

#ifdef USE_FLINT
    /* Proven reduction first for a single algebraic-coefficient fraction:
     * PolynomialGCD + PolynomialQuotient with Extension -> Automatic reduce it
     * correctly because they each re-detect the whole splitting field, whereas
     * both FLINT's number-field GCD (flint_cancel_fraction below) and the QA
     * tower path can leave such a fraction un-cancelled -- notably when the
     * numerator carries algebraic coefficient denominators like 1/Sqrt[3], the
     * shape the cube-root Goursat descent's Cancel[Together[R(t(z))(1-z)^3,
     * Extension], Extension] produces over Q(I, Sqrt[3]).  Gated on an actual
     * algebraic atom (plain-rational Cancel is untouched) and taken only on a
     * strict leaf-count shrink, so already-reduced inputs fall through to the
     * FLINT normalisation below. */
    if (auto_flag && rat_has_algebraic_atom(arg)) {
        bool is_sum = (arg->type == EXPR_FUNCTION && arg->data.function.head
                       && arg->data.function.head->type == EXPR_SYMBOL
                       && arg->data.function.head->data.symbol.name == SYM_Plus);
        if (!is_sum) {
            Expr* red = cancel_auto_gcd_quotient(arg);
            if (red) {
                int64_t in_sz  = leaf_count_internal((Expr*)arg, true);
                int64_t out_sz = leaf_count_internal(red, true);
                if (out_sz < in_sz) return red;
                expr_free(red);
            }
        }
    }

    /* Also route the Cancel[e, Extension -> ...] form (2-arg, after option
     * stripping) through FLINT — the QA autodetect path below does not detect a
     * symbolic radicand Sqrt[k] (parametric Q(a,b,k)(Sqrt k)) and the multivariate
     * Together/Cancel it falls back to hangs. The 1-arg fast path handled the
     * bare Cancel[e] above; this covers the Extension-carrying calls (e.g. the
     * Goursat descent's canonic = Cancel[Together[e, Ext], Ext]). */
    {
        Expr* fc = flint_cancel_fraction(arg);
        if (fc) return fc;
    }
#endif

    Expr* alpha_auto = NULL;
    QATower* auto_tower = NULL;
    /* Layer-0 input-level prefilter: extension_autodetect itself is
     * expensive on inputs containing nested radicals (the primitive-
     * element compositum construction runs over the whole tower). When
     * a nested radical sits inside a Power[Plus[...], p/q] (q ≥ 2) we
     * can predict from the input alone that the tower path will be
     * rejected — the γ-substitution leaves the outer Power opaque to
     * the no-extension Together (see qa_tower_has_nested_radical doc).
     * Skip the autodetect call entirely and fall straight through to
     * the no-extension path.
     *
     * Exception: a nested radical whose radicand is a pure algebraic-number
     * constant over an integer-base tower (e.g. Sqrt[-1/9/2^(2/3) + 2/9 2^(1/3)]
     * = 1/(2^(1/3) Sqrt[3])) is ABSORBED by extension_autodetect's Phase-F
     * canonicalise_post BEFORE the compositum build, so it is cheap and lets
     * the cancellation fire (Cancel[Sqrt[..] Sqrt[3] 2^(1/3) - 1, Ext -> Auto]
     * -> 0).  Allow the autodetect call for such constant radicands; the
     * qa_tower_has_nested_radical net below still rejects any genuinely-nested
     * tower (e.g. Sqrt[1 + Sqrt[2]]) that survives canonicalisation. */
    if (!alpha && auto_flag &&
        (!expr_has_nested_radical_radicand(arg) ||
         !rat_has_free_variable(arg))) {
        auto_tower = extension_autodetect(arg);
        if (auto_tower && auto_tower->n == 1) {
            alpha_auto = expr_copy(auto_tower->alpha_renders[0]);
            alpha = alpha_auto;
        } else if (auto_tower && auto_tower->n >= 2) {
            /* Multi-generator tower: route through qa_cancel_with_tower
             * which substitutes each α_i with its Q(γ) form, lifts to
             * QAUPoly over Q(γ), and runs qaupoly_gcd-based cancellation
             * end-to-end.  Returns NULL on lift failure; the caller
             * falls back to the no-extension path. */
            if (qa_tower_has_nested_radical(auto_tower)) {
                /* Layer-0 prefilter: when the tower has a nested-radical
                 * α_i (surfaced from a Power[Plus[...], p/q] node in the
                 * input), Step 1's γ-substitution leaves the surrounding
                 * Power[..., p/q] opaque to Step 4's no-extension
                 * Together — the result inflates past the leaf-count
                 * gate and gets rejected. Same gate also skips the
                 * N×fallback loop because together_recursive_ext on a
                 * nested-radical α_i hits the same opaque-Power wall.
                 * Drop straight to the no-extension path; the
                 * surrounding Simplify search picks up the denesting
                 * via simp_denest_sqrt on individual subnodes. */
                qa_tower_free(auto_tower);
                auto_tower = NULL;
            } else {
                Expr* tower_result = qa_cancel_with_tower(arg, auto_tower);
                if (tower_result) {
                    qa_tower_free(auto_tower);
                    return tower_result;
                }
                /* Layer-3 guided fallback. The previous linear N-try
                 * loop tried every tower generator (up to 4) and kept
                 * the smallest result, paying for each
                 * together_recursive_ext call sequentially. The
                 * single-α path's effectiveness is proportional to how
                 * often the chosen α appears in the input — generators
                 * that don't appear in any denominator can't collapse
                 * anything. Picking the most-used α gives the same
                 * result as the linear loop in most cases at
                 * ~1/N the cost. If the top pick doesn't beat the
                 * input, fall through (the linear loop's other tries
                 * would have failed the leaf-count gate anyway). */
                {
                    bool is_sum = (arg->type == EXPR_FUNCTION
                                   && arg->data.function.head
                                   && arg->data.function.head->type == EXPR_SYMBOL
                                   && arg->data.function.head->data.symbol.name == SYM_Plus);
                    int idx = pick_best_tower_generator(arg, auto_tower);
                    Expr* best = NULL;
                    if (idx >= 0) {
                        const Expr* gen = auto_tower->alpha_renders[idx];
                        Expr* cand = is_sum
                            ? together_recursive_ext(arg, gen)
                            : cancel_with_extension(arg, gen);
                        if (cand) {
                            Expr* tg = expr_new_function(expr_new_symbol(SYM_Together),
                                (Expr*[]){cand}, 1);
                            Expr* folded = evaluate(tg);
                            expr_free(tg);
                            if (folded) {
                                int64_t in_size = leaf_count_internal((Expr*)arg, true);
                                int64_t lc = leaf_count_internal(folded, true);
                                if (lc < in_size) {
                                    best = folded;
                                } else {
                                    expr_free(folded);
                                }
                            }
                        }
                    }
                    qa_tower_free(auto_tower);
                    auto_tower = NULL;
                    if (best) return best;
                }
            }
        }
    }

    if (alpha) {
        /* For Plus / sum-of-fractions inputs the user typically expects
         * "combine into a single fraction over Q(α), then cancel".
         * together_recursive_ext threads Extension -> α through the
         * underlying PolynomialLCM and PolynomialQuotient calls, so the
         * inner polynomial arithmetic stays in Q(α)[x] (no multivariate
         * Q[α, x] GCD blowup). */
        bool is_sum = (arg->type == EXPR_FUNCTION
                       && arg->data.function.head
                       && arg->data.function.head->type == EXPR_SYMBOL
                       && arg->data.function.head->data.symbol.name == SYM_Plus);
        if (is_sum) {
            Expr* result = together_recursive_ext(arg, alpha);
            if (result) {
                if (alpha_auto) expr_free(alpha_auto);
                if (auto_tower) qa_tower_free(auto_tower);
                return result;
            }
        } else {
            Expr* result = cancel_with_extension(arg, alpha);
            if (result) {
                if (alpha_auto) expr_free(alpha_auto);
                if (auto_tower) qa_tower_free(auto_tower);
                return result;
            }
        }
        /* Fall back to non-extension cancel on failure. */
        if (alpha_auto) { expr_free(alpha_auto); alpha_auto = NULL; }
        if (auto_tower) { qa_tower_free(auto_tower); auto_tower = NULL; }
    }

    /* General Extension -> Automatic fallback for a single fraction P(x)/Q(x).
     *
     * The per-alpha paths above can miss the full splitting field: the
     * single-generator autodetect drops a generator (notably I), and the
     * multi-generator qa_cancel_with_tower can decline outright.  But
     * PolynomialGCD and PolynomialQuotient with Extension -> Automatic each
     * re-run extension_autodetect internally and reduce over a working
     * primitive element -- so cancelling a single fraction directly through
     * them succeeds where the routing above returned the input unreduced
     * (e.g. Cancel[P/Q, Extension -> Automatic] with P carrying both I and
     * Sqrt[3] coefficients, the shape the cube-root Goursat descent produces).
     * Accept only when it strictly shrinks the input, matching the guided
     * fallback's contract; on no-change, fall through to the legacy paths. */
    if (auto_flag) {
        bool is_sum = (arg->type == EXPR_FUNCTION && arg->data.function.head
                       && arg->data.function.head->type == EXPR_SYMBOL
                       && arg->data.function.head->data.symbol.name == SYM_Plus);
        if (!is_sum) {
            Expr* red = cancel_auto_gcd_quotient(arg);
            if (red) {
                int64_t in_size = leaf_count_internal((Expr*)arg, true);
                int64_t lc = leaf_count_internal(red, true);
                if (lc < in_size) return red;
                expr_free(red);
            }
        }
    }

    /* Phase E: single-generator polynomial-radicand path.  Triggered
     * when Extension -> Automatic is requested and the standard
     * autodetect path didn't produce a tower (typically: the input
     * contains a Sqrt[poly] / Power[poly, 1/q] whose radicand has free
     * symbols, which qa_resolve_nested_radical's expr_collect_
     * atomic_algebraics rejects).  See qa_cancel_with_poly_radical
     * for the full algorithm + the documented Cardano-style multi-
     * radical limitation. */
    if (auto_flag && !alpha) {
        Expr* result = qa_cancel_with_poly_radical(arg);
        if (result) {
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return result;
        }
    }

    /* Inexact coefficients block the rational-arithmetic cancellation
     * machinery (e.g. (x^2/9 - y^2/25.) — the 25. defeats Polynomial GCD).
     * Force-rationalise on the way in, numericalise on the way out. */
    if (internal_args_contain_inexact_coefficient(res)) {
        return internal_rationalize_then_numericalize_algebraic(res, builtin_cancel,
                                                               internal_inexact_rescale_keep);
    }

#ifdef USE_FLINT
    {
        Expr* nk = rat_nested_kernels(arg, SYM_Cancel, builtin_cancel_compute);
        if (nk) return nk;
    }
#endif

    /* Algebraic-generator pass: if the input contains a sub-expression
     * u with fractional rational exponents (u^(p/q), q != 1), substitute
     * u -> g^m, run Together's recursive normalisation in g, then
     * substitute back.  together_recursive is preferred over
     * cancel_recursive directly because the substituted form may have
     * Plus terms with different g-exponents that need fraction
     * combination before GCD cancellation can fire. */
    {
        Expr* base = NULL;
        Expr* atom = NULL;
        int64_t m = 1;
        if (poly_find_radical_gen(arg, &base, &atom, &m)) {
            /* A pure numeric constant (e.g. (1 - I Sqrt[3])/2) has no polynomial
             * variable to cancel; substituting the radical for a fresh generator
             * would make it look like a polynomial in that generator and blow up
             * the downstream GCD (exact_poly_div swell).  Skip the pass — fall to
             * cancel_recursive, whose numeric-const guard leaves it reduced. */
            if (rat_is_numeric_const(arg)) {
                expr_free(base); expr_free(atom);
            } else {
                char* gen = poly_make_fresh_gen(arg);
                Expr* substituted = poly_subst_radical_to_gen(arg, base, atom, m, gen);
                Expr* combined = together_recursive(substituted);
                expr_free(substituted);
                Expr* final = poly_subst_radical_from_gen(combined, base, atom, m, gen);
                expr_free(combined);
                expr_free(base);
                expr_free(atom);
                free(gen);
                return final;
            }
        }
    }

    return cancel_recursive(arg);
}

/* The heads Together threads over, as in the reference: lists, equations and
 * inequalities, logical connectives and rules.  And/Or/Not hold their
 * arguments but reach Together already evaluated, so they thread too. */
static bool together_threads_over(const char* head) {
    return head == SYM_List || head == SYM_Equal || head == SYM_Unequal ||
           head == SYM_Less || head == SYM_LessEqual || head == SYM_Greater ||
           head == SYM_GreaterEqual || head == SYM_And || head == SYM_Or ||
           head == SYM_Not || head == SYM_Rule || head == SYM_RuleDelayed;
}

static Expr* together_recursive(Expr* e) {
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    if (together_head_holds(e) &&
        !(e->data.function.head->type == EXPR_SYMBOL &&
          together_threads_over(e->data.function.head->data.symbol.name)))
        return expr_copy(e);
    
    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* head = e->data.function.head->data.symbol.name;
        
        if (head == SYM_Plus) {
            size_t count = e->data.function.arg_count;
            Expr** args = malloc(sizeof(Expr*) * count);
            for (size_t i = 0; i < count; i++) {
                args[i] = together_recursive(e->data.function.args[i]);
            }
            
            Expr** nums = malloc(sizeof(Expr*) * count);
            Expr** dens = malloc(sizeof(Expr*) * count);
            for (size_t i = 0; i < count; i++) {
                extract_num_den(args[i], &nums[i], &dens[i]);
            }
            
            Expr* lcm_den = count > 0 ? expr_copy(dens[0]) : expr_new_integer(1);
            for (size_t i = 1; i < count; i++) {
                Expr* call_lcm = expr_new_function(expr_new_symbol(SYM_PolynomialLCM), (Expr*[]){expr_copy(lcm_den), expr_copy(dens[i])}, 2);
                Expr* new_lcm = evaluate(call_lcm);
                expr_free(call_lcm);
                expr_free(lcm_den);
                lcm_den = new_lcm;
            }
            
            /* Strict-quotient combine: each lcm_den/dens[i] must divide
             * exactly in Q[vars]. If any quotient is not exact, the
             * iterative PolynomialLCM was unsound for the working
             * multivariate ring (typically: dens[i] divides lcm_den only
             * in some algebraic-extension ring, e.g. multi-radical sums
             * over Q like Sqrt[2]a+Sqrt[3]+Sqrt[5]+Sqrt[7]). Propagating
             * a symbolic Times[lcm_den, Power[dens[i], -1]] leaves a
             * Power[Plus[...], -1] inside the combined numerator, which
             * sends the downstream cancel_recursive -> PolynomialGCD
             * path into multivariate Euclid on a rational input -- this
             * is the case-13 hang. Bail cleanly: the Plus stays
             * uncombined and Simplify's simp_algebraic seed handles the
             * extension structure when applicable. */
            Expr** new_nums = malloc(sizeof(Expr*) * count);
            bool exact = true;
            for (size_t i = 0; i < count; i++) {
                Expr* q = cancel_exact_div_strict(lcm_den, dens[i]);
                if (!q) {
                    exact = false;
                    /* Free the partial quotients we already wrapped. */
                    for (size_t j = 0; j < i; j++) expr_free(new_nums[j]);
                    new_nums[i] = NULL;
                    break;
                }
                new_nums[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){expr_copy(nums[i]), q}, 2));
            }

            if (!exact) {
                /* Cleanup and return the input Plus unchanged (the
                 * already-together'd summands are owned in args[]). */
                Expr* ret;
                if (count == 1) {
                    ret = expr_copy(args[0]);
                } else {
                    Expr** plus_args = malloc(sizeof(Expr*) * count);
                    for (size_t i = 0; i < count; i++) plus_args[i] = expr_copy(args[i]);
                    ret = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), plus_args, count));
                    free(plus_args);
                }
                for (size_t i = 0; i < count; i++) {
                    expr_free(args[i]);
                    expr_free(nums[i]);
                    expr_free(dens[i]);
                }
                free(args); free(nums); free(dens); free(new_nums);
                expr_free(lcm_den);
                return ret;
            }

            /* All quotients exact -- proceed with the standard combine. */
            Expr* combined_num = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), new_nums, count));
            /* Together's numerator is expanded: the summands combine through
             * the field operations, so (-a - b) f[c] + (a + b) f[c] is 0 (issue
             * #113).  With a real denominator the GCD division in
             * cancel_recursive already expands and cancels the numerator; a sum
             * with no denominators (lcm_den = 1) instead reached its den == 1
             * early-out unexpanded and came back unchanged, so expand exactly
             * that case.  (Expanding ahead of a real denominator's GCD division
             * changes the form it cancels: x^(1/(a-1)) (a-1)^2 ... / ((a-1) a)
             * no longer reduces once (a-1)^2 is multiplied out against the
             * a-dependent kernel.) */
            if (lcm_den->type == EXPR_INTEGER && lcm_den->data.integer == 1) {
                /* expr_expand hands back an unevaluated tree (the FLINT path
                 * emits Times[1, a]); re-evaluate to canonical form before the
                 * cancel/GCD machinery reads it. */
                Expr* expanded = eval_and_free(expr_expand(combined_num));
                if (getenv("DBG_TOG") && !expr_eq(expanded, combined_num)) { char* a1 = expr_to_string(combined_num); char* a2 = expr_to_string(expanded); fprintf(stderr, "TOG %s\n  -> %s\n", a1, a2); free(a1); free(a2); }
                expr_free(combined_num);
                combined_num = expanded;
            }
            Expr* inv_den = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){expr_copy(lcm_den), expr_new_integer(-1)}, 2));
            Expr* combined_expr = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){combined_num, inv_den}, 2));

            Expr* res = cancel_recursive(combined_expr);
            expr_free(combined_expr);

            for (size_t i = 0; i < count; i++) {
                expr_free(args[i]);
                expr_free(nums[i]);
                expr_free(dens[i]);
            }
            free(args);
            free(nums);
            free(dens);
            free(new_nums);

            expr_free(lcm_den);

            return res;
        }
        
        if (together_threads_over(head)) {
            size_t count = e->data.function.arg_count;
            Expr** args = malloc(sizeof(Expr*) * count);
            for (size_t i = 0; i < count; i++) {
                args[i] = together_recursive(e->data.function.args[i]);
            }
            Expr* ret = eval_and_free(expr_new_function(expr_copy(e->data.function.head), args, count));
            free(args);
            return ret;
        }

        /* Every other head is an opaque kernel, as in the reference: Together
         * combines only through the field operations, so it never rewrites the
         * argument of Gamma[2 - D/2], Sin[1/a + 1/b] or f[...], nor a symbolic
         * exponent (x^(1/a + 1/b), (1/a + 1/b)^n).  A power with a rational
         * exponent is algebraic in its base, which is combined:
         * Sqrt[1/a + 1/b] -> Sqrt[(a + b)/(a b)]. */
        if (head == SYM_Power && e->data.function.arg_count == 2) {
            const Expr* ex = e->data.function.args[1];
            bool rational_exp = ex->type == EXPR_INTEGER || ex->type == EXPR_BIGINT ||
                (ex->type == EXPR_FUNCTION && ex->data.function.head->type == EXPR_SYMBOL &&
                 ex->data.function.head->data.symbol.name == SYM_Rational);
            if (!rational_exp) return expr_copy(e);
        } else if (head != SYM_Times) {
            return expr_copy(e);
        }

        size_t count = e->data.function.arg_count;
        Expr** args = malloc(sizeof(Expr*) * count);
        for (size_t i = 0; i < count; i++) {
            args[i] = together_recursive(e->data.function.args[i]);
        }
        Expr* ret = eval_and_free(expr_new_function(expr_copy(e->data.function.head), args, count));
        free(args);
        
        Expr* cancelled = cancel_recursive(ret);
        expr_free(ret);
        return cancelled;
    }
    
    return cancel_recursive(e);
}

#ifdef USE_FLINT
/* True if e structurally contains the imaginary unit (a Complex[..] atom, which is
 * how the evaluator stores I, or a bare symbol I). */
static bool rat_contains_i(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Complex) return true;
    if (rat_contains_i(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rat_contains_i(e->data.function.args[i])) return true;
    return false;
}

/* Together/Cancel over Q(i): the plain-Q fmpz_mpoly_q fast path
 * (flint_rational_together / _cancel) declines on I, so a multivariate Gaussian
 * rational — e.g. an undetermined-coefficient residual with complex coefficients —
 * falls to the classical multivariate-GCD combine, which blows up
 * super-exponentially in the number of unknowns.  Substitute the Gaussian
 * constants onto Q[t] (t a fresh indeterminate), run `reduce` over the plain-Q
 * image, then restore t -> I (the evaluator reduces I^k).  Correct for any
 * well-defined input: N(t)/D(t) = sum_j n_j/d_j is an identity in the FREE
 * variable t, so evaluating at t = I preserves it (no denominator vanishes at
 * t = I for a well-defined fraction).  Declines (NULL) when I is absent, when the
 * image still carries an algebraic atom (a genuine Q(i, √d) tower, left to the
 * extension path), or when the plain-Q reduction declines. */
/* True if an imaginary unit occurs INSIDE a variable-binding operator
 * (poly_is_binding_operator: an unevaluated Integrate, Sum, D, ...).  The Gaussian
 * rewrite below is a whole-tree ReplaceAll, so it would re-evaluate such an
 * operator with I -> t in its body -- Integrate re-runs its whole cascade on the
 * TrigToExp'd integrand (an exp-tower Risch search) only for the result to be
 * discarded, since the I would come back.  Decline instead. */
static bool rat_i_inside_binder(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (poly_is_binding_operator(e)) return rat_contains_i(e);
    if (rat_i_inside_binder(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rat_i_inside_binder(e->data.function.args[i])) return true;
    return false;
}

/* arg with every Gaussian constant a + b I written a + b t, t the fresh symbol
 * returned in *t_out (owned by the caller); NULL (nothing to free) when arg has
 * no I, has one inside a binder, or keeps an I or an algebraic atom. */
static Expr* rat_gaussian_forward(const Expr* arg, Expr** t_out) {
    *t_out = NULL;
    if (!rat_contains_i(arg)) return NULL;
    if (rat_i_inside_binder(arg)) return NULL;
    Expr* t = expr_new_symbol("Rat$gaussI");
    /* The imaginary unit is stored as Complex[0, 1] (and a+b I as Complex[a, b]),
     * NOT as the symbol I, so a bare `I -> t` rule never matches. Substitute the
     * Complex atom itself: Complex[a_, b_] :> a + b t maps every Gaussian constant
     * onto Q[t], after which the plain-Q reduction runs and t -> I restores it. */
    Expr* pa = expr_new_function(expr_new_symbol(SYM_Pattern),
        (Expr*[]){ expr_new_symbol("Rat$gaussA"),
                   expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0) }, 2);
    Expr* pb = expr_new_function(expr_new_symbol(SYM_Pattern),
        (Expr*[]){ expr_new_symbol("Rat$gaussB"),
                   expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0) }, 2);
    Expr* lhs = expr_new_function(expr_new_symbol(SYM_Complex),
        (Expr*[]){ pa, pb }, 2);
    Expr* rhs = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ expr_new_symbol("Rat$gaussA"),
                   expr_new_function(expr_new_symbol(SYM_Times),
                       (Expr*[]){ expr_new_symbol("Rat$gaussB"), expr_copy(t) }, 2) }, 2);
    Expr* fwd = expr_new_function(expr_new_symbol(SYM_RuleDelayed),
        (Expr*[]){ lhs, rhs }, 2);
    Expr* e2 = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
        (Expr*[]){ expr_copy((Expr*)arg), fwd }, 2));
    if (!e2 || rat_contains_i(e2) || rat_has_algebraic_atom(e2)) {
        if (e2) expr_free(e2);
        expr_free(t);
        return NULL;
    }
    *t_out = t;
    return e2;
}

static Expr* rat_gaussian_reduce(const Expr* arg, Expr* (*reduce)(const Expr*)) {
    Expr* t;
    Expr* e2 = rat_gaussian_forward(arg, &t);
    if (!e2) return NULL;
    Expr* red = reduce(e2);
    expr_free(e2);
    if (!red) { expr_free(t); return NULL; }
    Expr* bwd = expr_new_function(expr_new_symbol(SYM_Rule),
        (Expr*[]){ t, expr_new_symbol(SYM_I) }, 2);           /* adopts t */
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
        (Expr*[]){ red, bwd }, 2));                           /* adopts red */
}

static Expr* flint_gaussian_together(const Expr* arg) {
    return rat_gaussian_reduce(arg, flint_rational_together);
}

static Expr* flint_gaussian_cancel(const Expr* arg) {
    return rat_gaussian_reduce(arg, flint_rational_cancel);
}

/* Gaussian rational functions over Q(I) proper.  rat_gaussian_reduce (above)
 * maps I to a FREE variable t, so it cannot see that x - I divides x^2 + 1
 * (t^2 = -1 is not imposed): Cancel[(x^2 + 1)/(x - I)] stayed unreduced, and
 * a degree-8 Gaussian quotient -I x q/q came back as a 17-term fraction that
 * stalled DSolve's verification.  Here every Gaussian constant a + b I is
 * written over the number field Q(I) (AlgebraicNumber[I, {a, b}]) and the
 * certified number-field reduction runs; its coefficients are mapped back. */
/* Does head h occur anywhere in e? */
static bool rat_has_head(const Expr* e, const char* h) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL && e->data.function.head->data.symbol.name == h)
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rat_has_head(e->data.function.args[i], h)) return true;
    return false;
}

static int rat_gaussian_field_active = 0;   /* re-entry guard */

/* A rational function over Q(I) in plain symbols: numbers, symbols, and
 * Plus / Times / integer powers of those -- no function kernels. */
static bool rat_plain_gaussian(const Expr* e) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_BIGINT: return true;
        case EXPR_SYMBOL: return !expr_is_numeric_quantity(e);
        case EXPR_FUNCTION: {
            const Expr* h = e->data.function.head;
            if (h->type != EXPR_SYMBOL) return false;
            const char* hn = h->data.symbol.name;
            if (hn == SYM_Rational || hn == SYM_Complex) return true;
            if (hn == SYM_Power)
                return e->data.function.arg_count == 2
                    && e->data.function.args[1]->type == EXPR_INTEGER
                    && rat_plain_gaussian(e->data.function.args[0]);
            if (hn == SYM_Plus || hn == SYM_Times) {
                for (size_t i = 0; i < e->data.function.arg_count; i++)
                    if (!rat_plain_gaussian(e->data.function.args[i])) return false;
                return true;
            }
            return false;
        }
        default: return false;
    }
}

/* Numeric non-rational atoms of e (E, Pi, Log[2], ...): a numeric
 * constant symbol, or a numeric function application that is not arithmetic
 * (Plus, Times, an integer Power, Rational, Complex).  Collected once each. */
static void rat_gauss_numeric_atoms(const Expr* e, Expr*** atoms, size_t* n, size_t* cap) {
    if (!e || *n == (size_t)-1) return;
    /* cheap leaf tests only (this runs on every Gaussian Together/Cancel): a
     * numeric constant symbol, or Log of a rational number.  An algebraic
     * number (a non-integer power of a number, Root, AlgebraicNumber) stops
     * the abstraction altogether: its relation (Sqrt[2]^2 = 2) is what the
     * radical paths use (nested-radical Together, the d2 test). */
    bool atom = false;
    if (e->type == EXPR_SYMBOL) atom = expr_is_numeric_quantity(e);
    else if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* hn = e->data.function.head->data.symbol.name;
        if (hn == SYM_Log && e->data.function.arg_count == 1) {
            const Expr* a = e->data.function.args[0];
            atom = a->type == EXPR_INTEGER || a->type == EXPR_BIGINT ||
                   (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL &&
                    a->data.function.head->data.symbol.name == SYM_Rational);
        } else if (hn == SYM_Root || hn == SYM_AlgebraicNumber ||
                   (hn == SYM_Power && e->data.function.arg_count == 2 &&
                    e->data.function.args[1]->type != EXPR_INTEGER &&
                    (e->data.function.args[0]->type == EXPR_INTEGER ||
                     e->data.function.args[0]->type == EXPR_BIGINT ||
                     (e->data.function.args[0]->type == EXPR_FUNCTION &&
                      e->data.function.args[0]->data.function.head->type == EXPR_SYMBOL &&
                      e->data.function.args[0]->data.function.head->data.symbol.name == SYM_Rational)))) {
            *n = (size_t)-1; return;
        }
    }
    if (atom) {
        for (size_t i = 0; i < *n; i++) if (expr_eq((*atoms)[i], (Expr*)e)) return;
        if (*n == *cap) { *cap = *cap ? 2 * *cap : 4; *atoms = realloc(*atoms, *cap * sizeof(Expr*)); }
        (*atoms)[(*n)++] = (Expr*)e;   /* borrowed */
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count && *n != (size_t)-1; i++)
        rat_gauss_numeric_atoms(e->data.function.args[i], atoms, n, cap);
}

/* e with each atom replaced by the matching symbol (structural; owned). */
static Expr* rat_gauss_subst(const Expr* e, Expr* const* from, Expr* const* to, size_t n) {
    for (size_t i = 0; i < n; i++) if (expr_eq((Expr*)e, from[i])) return expr_copy(to[i]);
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t m = e->data.function.arg_count;
    Expr** a = malloc((m ? m : 1) * sizeof(Expr*));
    for (size_t i = 0; i < m; i++) a[i] = rat_gauss_subst(e->data.function.args[i], from, to, n);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, m);
    free(a);
    return out;
}

static Expr* rat_gaussian_field_core(const Expr* arg, const char* head);

/* Gaussian reduction with numeric constants abstracted.  The field path
 * accepts Gaussian-rational coefficients only, and a numeric constant (E, Pi,
 * Log[2]) sent the whole fraction to a path with I a free variable,
 * where (-E + I E u)/(I + u) does not cancel to I E: then Risch's base Risch DE
 * saw a pole at u = -I that is not there and certified a false "no" (FriCAS
 * comparison C2, gauss hunt).  Each such atom is a fresh symbol for the
 * reduction and is put back after: an identity in independent indeterminates
 * holds for every value of them, so this is never wrong -- at worst an unknown
 * relation among the atoms goes unused.  Algebraic numbers are not abstracted
 * (an input with a radical keeps its old path). */
static Expr* rat_gaussian_field(const Expr* arg, const char* head) {
    if (rat_gaussian_field_active) return NULL;
    if (!rat_contains_i(arg) || rat_i_inside_binder(arg)) return NULL;
    Expr** atoms = NULL; size_t na = 0, cap = 0;
    rat_gauss_numeric_atoms(arg, &atoms, &na, &cap);
    if (na == 0 || na == (size_t)-1) { free(atoms); return rat_gaussian_field_core(arg, head); }
    if (na > 16) { free(atoms); return NULL; }
    Expr** syms = malloc(na * sizeof(Expr*));
    for (size_t i = 0; i < na; i++) {
        char nm[32]; snprintf(nm, sizeof nm, "Rat$gaussK%zu", i + 1);
        syms[i] = expr_new_symbol(nm);
    }
    Expr* abs_arg = rat_gauss_subst(arg, atoms, syms, na);
    Expr* red = rat_gaussian_field_core(abs_arg, head);
    expr_free(abs_arg);
    Expr* out = NULL;
    if (red) {
        out = eval_and_free(rat_gauss_subst(red, syms, atoms, na));
        expr_free(red);
    }
    for (size_t i = 0; i < na; i++) expr_free(syms[i]);
    free(syms); free(atoms);
    return out;
}

static Expr* rat_gaussian_field_core(const Expr* arg, const char* head) {
    Expr* alg_i = expr_new_function(expr_new_symbol(SYM_AlgebraicNumber),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Complex),
                       (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2),
                   expr_new_function(expr_new_symbol(SYM_List),
                       (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2) }, 2);
    Expr* pa = expr_new_function(expr_new_symbol(SYM_Pattern),
        (Expr*[]){ expr_new_symbol("Rat$gaussA"), expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0) }, 2);
    Expr* pb = expr_new_function(expr_new_symbol(SYM_Pattern),
        (Expr*[]){ expr_new_symbol("Rat$gaussB"), expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0) }, 2);
    Expr* fwd = expr_new_function(expr_new_symbol(SYM_RuleDelayed),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Complex), (Expr*[]){ pa, pb }, 2),
                   expr_new_function(expr_new_symbol(SYM_Plus),
                       (Expr*[]){ expr_new_symbol("Rat$gaussA"),
                                  expr_new_function(expr_new_symbol(SYM_Times),
                                      (Expr*[]){ expr_new_symbol("Rat$gaussB"), alg_i }, 2) }, 2) }, 2);
    Expr* e2 = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
        (Expr*[]){ expr_copy((Expr*)arg), fwd }, 2));
    /* The whole Cancel / Together on the field form: its number-field paths
     * (single- and multivariate) take it; the guard keeps the AlgebraicNumber
     * generator, which itself contains I, from re-entering here. */
    Expr* red = NULL;
    if (e2) {
        /* the number-field kernel itself first; then, for a plain Gaussian
         * rational function it declined (the multivariate shapes), the
         * whole operation on the field form */
        red = (head == SYM_Cancel) ? flint_field_cancel(e2) : flint_field_together(e2);
        if (!red && rat_plain_gaussian(arg)) {
            rat_gaussian_field_active = 1;
            red = eval_and_free(expr_new_function(expr_new_symbol(head), (Expr*[]){ e2 }, 1));
            rat_gaussian_field_active = 0;
        } else {
            expr_free(e2);
        }
    }
    if (!red) return NULL;
    if (!rat_has_head(red, SYM_AlgebraicNumber)) { expr_free(red); return NULL; }   /* declined */
    /* AlgebraicNumber[t, {a, b}] -> a + b t, with the generator t the field
     * engine actually used (it may be another root of x^2 + 1 than I). */
    Expr* qt = expr_new_function(expr_new_symbol(SYM_Pattern),
        (Expr*[]){ expr_new_symbol("Rat$gaussT"), expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0) }, 2);
    Expr* qa = expr_new_function(expr_new_symbol(SYM_Pattern),
        (Expr*[]){ expr_new_symbol("Rat$gaussA"), expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0) }, 2);
    Expr* qb = expr_new_function(expr_new_symbol(SYM_Pattern),
        (Expr*[]){ expr_new_symbol("Rat$gaussB"), expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0) }, 2);
    Expr* bwd = expr_new_function(expr_new_symbol(SYM_RuleDelayed),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_AlgebraicNumber),
                       (Expr*[]){ qt, expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ qa, qb }, 2) }, 2),
                   expr_new_function(expr_new_symbol(SYM_Plus),
                       (Expr*[]){ expr_new_symbol("Rat$gaussA"),
                                  expr_new_function(expr_new_symbol(SYM_Times),
                                      (Expr*[]){ expr_new_symbol("Rat$gaussB"),
                                                 expr_new_symbol("Rat$gaussT") }, 2) }, 2) }, 2);
    Expr* out = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
        (Expr*[]){ red, bwd }, 2));
    if (out && rat_has_head(out, SYM_AlgebraicNumber)) { expr_free(out); return NULL; }
    return out;
}

/* Together over Q(I) in two stages.  rat_gaussian_field runs the number-field
 * Together over the whole input; on a sum of many fractions that is ~400x the
 * cost of combining it with I as a free variable t (29.6 s against 0.07 s, the
 * per-component identity check of Tan[x]^(1/4)).  So:
 *   1. combine over Q[vars, t] (flint_rational_together on a + b I -> a + b t);
 *   2. map t -> I (the evaluator reduces I^2 = -1) and reduce that ONE fraction
 *      over Q(I) by rat_gaussian_field: one cancellation, canonical output.
 * Step 1 is an identity of rational functions in t; at t = I it holds when the
 * combined denominator does not vanish there, i.e. (t^2 + 1 irreducible) when
 * t^2 + 1 does not divide it -- checked; otherwise (an input denominator that
 * vanishes at I without evaluating to 0) the one-stage route runs, as before.
 * The result is the same value, reduced (numerator and denominator coprime
 * over Q(I)); like the one-stage route it is unique only up to a unit (a
 * factor -1 or +-I may sit in the numerator or the denominator).  On 400
 * random Gaussian sums every difference from the one-stage form was such a
 * unit.  NULL to decline. */
/* Infinity, ComplexInfinity or Indeterminate anywhere in e: not a rational
 * function, so the two-stage route stays out (defensive; the one-stage route
 * keeps its own handling of them). */
static bool rat_has_nonfinite(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        return s == SYM_Infinity || s == SYM_ComplexInfinity || s == SYM_Indeterminate;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (rat_has_nonfinite(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rat_has_nonfinite(e->data.function.args[i])) return true;
    return false;
}

static Expr* rat_gaussian_together_two_stage(const Expr* arg) {
    if (rat_has_nonfinite(arg)) return NULL;
    Expr* t;
    Expr* e2 = rat_gaussian_forward(arg, &t);
    if (!e2) return NULL;
    Expr* red = flint_rational_together(e2);
    expr_free(e2);
    if (!red) { expr_free(t); return NULL; }
    /* t^2 + 1 must not divide the denominator */
    Expr* t2p1 = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ expr_new_integer(1),
                   expr_new_function(expr_new_symbol(SYM_Power),
                       (Expr*[]){ expr_copy(t), expr_new_integer(2) }, 2) }, 2);
    Expr* chk = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_PolynomialRemainder),
            (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Denominator), (Expr*[]){ expr_copy(red) }, 1),
                       t2p1, expr_copy(t) }, 3) }, 1));
    int vanishes = !chk || (chk->type == EXPR_INTEGER && chk->data.integer == 0);
    if (chk) expr_free(chk);
    if (vanishes) { expr_free(red); expr_free(t); return NULL; }
    Expr* bwd = expr_new_function(expr_new_symbol(SYM_Rule),
        (Expr*[]){ t, expr_new_symbol(SYM_I) }, 2);           /* adopts t */
    Expr* pre = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
        (Expr*[]){ red, bwd }, 2));                           /* adopts red */
    if (!pre) return NULL;
    /* every I cancelled: a fraction over Q, coprime over Q and so over Q(I) */
    if (!rat_contains_i(pre)) return pre;
    Expr* out = rat_gaussian_field(pre, SYM_Together);
    expr_free(pre);
    return out;
}

#endif

static Expr* builtin_together_compute(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;

#ifdef USE_FLINT
    /* Modulus -> p: the whole computation over GF(p).  Modulus -> 0 is the
     * default and is dropped before the rest of the dispatch. */
    {
        mpz_t p; mpz_init(p);
        Expr* stripped = NULL;
        int mr = ratfun_modulus_option(res, SYM_Together, p, &stripped);
        Expr* out = NULL;
        if (mr == 1) out = ratfun_together_mod(res->data.function.args[0], p);
        mpz_clear(p);
        if (mr != 0) return out;
        if (stripped) {
            out = builtin_together_compute(stripped);
            expr_free(stripped);
            return out;
        }
    }
    {
        Expr* nr = rat_nfrat(res, SYM_Together);
        if (nr) return nr;
        nr = rat_root_generators(res, SYM_Together, builtin_together_compute);
        if (nr) return nr;
        nr = rat_nested_field(res, SYM_Together);
        if (nr) return nr;
        nr = rat_symrad_field(res, SYM_Together);
        if (nr) return nr;
    }
    /* Factored rational-function engine first (see builtin_cancel_compute). */
    if (res->data.function.arg_count == 1 && ratfun_enabled() &&
        !internal_args_contain_inexact(res)) {
        Expr* rf = ratfun_together(res->data.function.args[0]);
        if (rf) return rf;
        if (!rat_has_head(res->data.function.args[0], SYM_AlgebraicNumber)) {
            rf = flint_field_together(res->data.function.args[0]);   /* see Cancel */
            if (rf) return rf;
        }
    }
    if (res->data.function.arg_count == 1 && !internal_args_contain_inexact(res)) {
        /* two stages first: combine with I free, then reduce the one
         * fraction over Q(I) (rat_gaussian_together_two_stage) */
        Expr* gf = rat_gaussian_together_two_stage(res->data.function.args[0]);
        if (gf) return gf;
        gf = rat_gaussian_field(res->data.function.args[0], SYM_Together);
        if (gf) return gf;
    }
    /* Phase 2: unified field-structure dispatch first (see builtin_cancel_compute). */
    if (rat_canon_enabled() && !internal_args_contain_inexact(res)) {
        size_t rac = res->data.function.arg_count; bool raf = false;
        (void)extract_extension_option_full(res, &rac, &raf);
        if (rac == 1) {
            Expr* rd = rat_canon_normalize(res->data.function.args[0], RCM_TOGETHER);
            if (rd) return rd;
        }
    }
#endif

    /* Strip a trailing Extension -> α option, if any.  `Extension ->
     * Automatic` triggers extension_autodetect on the polynomial
     * argument; a single-generator detection routes through the
     * existing α path. */
    size_t argc = res->data.function.arg_count;
    bool auto_flag = false;
    const Expr* alpha = extract_extension_option_full(res, &argc, &auto_flag);
    if (argc != 1) return NULL;
    Expr* arg = res->data.function.args[0];

#ifdef USE_FLINT
    /* Together = combine into a single fraction + cancel common factors, which
     * is exactly flint_cancel_fraction (extract num/den, GCD, exact-divide).
     * Route the algebraic-extension cases (incl. the parametric Q(a,b,k)(Sqrt k)
     * the QA autodetect below cannot see) through FLINT; NULL for plain-rational
     * or nothing-to-do inputs falls through to the classical path. Fixes the
     * Goursat descent's together_ext over the radical tower/parametric ring. */
    {
        Expr* fc = flint_cancel_fraction(arg);
        if (fc) return fc;
    }
    /* Plain rational function over Q (no algebraic generator, so the extension
     * paths above declined): combine into a single reduced fraction directly in
     * fmpz_mpoly_q. This is the fast path for the ordinary case where the
     * classical together_recursive expands and GCDs a high-degree denominator at
     * O(seconds); the FLINT output is the same expanded/reduced num/den. Gated
     * (inside) to fire only when there is a denominator to combine, so a
     * denominator-free product/polynomial is still left factored. */
    if (!alpha && !auto_flag) {
        Expr* ft = flint_rational_together(arg);
        if (ft) return ft;
        /* Q(i) Gaussian rational: the plain-Q path above declines on I; combine
         * over Q[vars, t] with I -> t and map back, avoiding the classical
         * multivariate-GCD blow-up on a complex-coefficient residual. */
        Expr* gi = flint_gaussian_together(arg);
        if (gi) return gi;
        /* Number-field rational: AlgebraicNumber[theta,{..}]-coefficient sum of
         * fractions over one field K = Q(theta).  The plain-Q and Gaussian paths
         * reject the AlgebraicNumber head; combine and reduce natively over
         * K[gens] (self-certified) instead of the term-by-term evaluator. */
        Expr* fld = flint_field_together(arg);
        if (fld) return fld;
    }
#endif

    Expr* alpha_auto = NULL;
    QATower* auto_tower = NULL;
    /* Layer-0 input-level prefilter: see builtin_cancel for the
     * rationale. extension_autodetect's primitive-element construction
     * is the bulk of the cost for nested-radical inputs, and the tower
     * path is going to be rejected by qa_tower_has_nested_radical
     * downstream anyway. Skip both. */
    if (!alpha && auto_flag && !expr_has_nested_radical_radicand(arg)) {
        auto_tower = extension_autodetect(arg);
        if (auto_tower && auto_tower->n == 1) {
            alpha_auto = expr_copy(auto_tower->alpha_renders[0]);
            alpha = alpha_auto;
        } else if (auto_tower && auto_tower->n >= 2
                   && !internal_args_contain_inexact(res)) {
            /* Multi-generator tower: route through qa_cancel_with_tower.
             * For Together this gives "combine + cancel over Q(γ)" in
             * one shot — the function combines fractions internally
             * before lifting. */
            if (qa_tower_has_nested_radical(auto_tower)) {
                /* Layer-0 prefilter: nested-radical α_i (originating from
                 * Power[Plus[...], p/q] in the input) cannot be reduced
                 * by the γ-substitution path — Step 1 leaves the
                 * Power[non_int_base, p/q] structurally opaque to
                 * Step 4's no-extension Together. Tower call would
                 * inflate, hit the leaf-count gate, and return NULL.
                 * The N×fallback hits the same wall. Drop to the
                 * no-extension path; surrounding Simplify handles
                 * denesting via simp_denest_sqrt. */
                qa_tower_free(auto_tower);
                auto_tower = NULL;
            } else {
                Expr* tower_result = qa_cancel_with_tower(arg, auto_tower);
                if (tower_result) {
                    qa_tower_free(auto_tower);
                    return tower_result;
                }
                /* Layer-3 guided fallback (see builtin_cancel for full
                 * rationale). Pick the generator that occurs most often
                 * in the input — that's the α whose single-α Together
                 * is most likely to collapse fractions. The remaining
                 * generators pass through as opaque coefficients in
                 * together_recursive_ext, and the final no-extension
                 * Together fold-up combines like-coefficient terms. */
                {
                    int idx = pick_best_tower_generator(arg, auto_tower);
                    Expr* best = NULL;
                    if (idx >= 0) {
                        const Expr* gen = auto_tower->alpha_renders[idx];
                        Expr* cand = together_recursive_ext(arg, gen);
                        if (cand) {
                            Expr* tg = expr_new_function(expr_new_symbol(SYM_Together),
                                (Expr*[]){cand}, 1);
                            Expr* folded = evaluate(tg);
                            expr_free(tg);
                            if (folded) {
                                int64_t in_size = leaf_count_internal((Expr*)arg, true);
                                int64_t lc = leaf_count_internal(folded, true);
                                if (lc < in_size) {
                                    best = folded;
                                } else {
                                    expr_free(folded);
                                }
                            }
                        }
                    }
                    qa_tower_free(auto_tower);
                    auto_tower = NULL;
                    if (best) return best;
                }
            }
        }
    }

    /* Extension-aware path: combine + cancel in Q(α)[x] directly, with
     * Extension -> α threaded through PolynomialLCM and PolynomialQuotient
     * so the inner arithmetic stays on the qaupoly substrate. */
    if (alpha && !internal_args_contain_inexact(res)) {
        Expr* result = together_recursive_ext(arg, alpha);
        if (result) {
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return result;
        }
        if (alpha_auto) { expr_free(alpha_auto); alpha_auto = NULL; }
        if (auto_tower) { qa_tower_free(auto_tower); auto_tower = NULL; }
    }

    /* Phase E: single-generator polynomial-radicand path.  Same wiring
     * as builtin_cancel_compute; see qa_cancel_with_poly_radical for
     * the algorithm. */
    if (auto_flag && !alpha) {
        Expr* result = qa_cancel_with_poly_radical(arg);
        if (result) {
            if (alpha_auto) expr_free(alpha_auto);
            if (auto_tower) qa_tower_free(auto_tower);
            return result;
        }
    }

    /* Inexact coefficients can't be combined by exact polynomial-LCM
     * machinery; rationalise inputs, run, then re-numericalise. */
    if (internal_args_contain_inexact_coefficient(res)) {
        return internal_rationalize_then_numericalize_algebraic(res, builtin_together,
                                                               internal_inexact_rescale_keep);
    }

#ifdef USE_FLINT
    {
        Expr* nk = rat_nested_kernels(arg, SYM_Together, builtin_together_compute);
        if (nk) return nk;
    }
#endif

    /* Algebraic-generator pass (see builtin_cancel for the rationale). */
    {
        Expr* base = NULL;
        Expr* atom = NULL;
        int64_t m = 1;
        if (poly_find_radical_gen(arg, &base, &atom, &m)) {
            /* Numeric constant: skip the radical->generator pass (would blow up
             * the GCD); cancel_recursive's numeric-const guard handles it. */
            if (rat_is_numeric_const(arg)) {
                expr_free(base); expr_free(atom);
            } else {
                char* gen = poly_make_fresh_gen(arg);
                Expr* substituted = poly_subst_radical_to_gen(arg, base, atom, m, gen);
                Expr* combined = together_recursive(substituted);
                expr_free(substituted);
                Expr* final = poly_subst_radical_from_gen(combined, base, atom, m, gen);
                expr_free(combined);
                expr_free(base);
                expr_free(atom);
                free(gen);
                return final;
            }
        }
    }

    /* Dependent trig/hyperbolic kernels over an algebraic field Q(i, √d): the
     * classical Plus-combine (PolynomialLCM + content GCD) explodes on the
     * multiple-angle / conjugate-residue forms of an a Sin[x] + b Cos[x]
     * antiderivative check.  Leave uncombined — correctness-preserving (a sum of
     * trig terms over an extension has no genuine common factor), pure-Q trig
     * excluded by the algebraic-constant gate (see cancel_recursive). */
    {
        Expr* n; Expr* d;
        extract_num_den(arg, &n, &d);
        bool bail = rat_has_dependent_trig_algebraic(n, d);
        expr_free(n); expr_free(d);
        if (bail) return expr_copy(arg);
    }

    return together_recursive(arg);
}

/* Layer-5 memoisation wrapper for Cancel.  builtin_simplify pushes a
 * FactorMemo for the duration of one Simplify call (see
 * simp.c:builtin_simplify), and the per-subnode descent in simp_search
 * re-asks the same `Cancel[arg, options...]` repeatedly across rounds.
 * Keying on the full `res` expression (which already encodes the args
 * and any Extension -> α option) hits cleanly when the same call is
 * issued from different code paths in the search.  Skip the cache
 * when no Simplify is active (factor_memo_active() returns NULL) so
 * standalone Cancel calls see no overhead. */
/* Together/Cancel mutually recurse (cancel_recursive -> exact_poly_div ->
 * expand -> evaluate -> internal_together -> ...) and, on a pathological
 * rational function over an algebraic kernel (e.g. a denominator carrying
 * 2^(1/2)), that cycle can fail to make progress and recurse without bound,
 * overflowing the C stack.  A shared re-entry depth counter caps the cycle:
 * beyond the cap the normalisation is left as-is (a correct, if unsimplified,
 * result), which keeps the process alive instead of crashing.  The cap is far
 * above any genuine nesting depth. */
/* Powers with a symbolic exponent as polynomial generators (expsplit.c, as
 * in Factor): b^(n + k t) is b^n (b^t)^k.  Taken as opaque atoms, x^(-2 e)
 * and x^(-1 - 2 e) share no factor, so Together[2 x^(-2 e) - 2 x x^(-1 - 2 e)]
 * combined over the "LCM" x^(1 + 4 e) instead of giving 0 (FeynCalc's
 * FactorList2 check then sent Simplify into seconds of search).
 *
 * Only that situation is changed: two powers of one base whose exponents
 * differ by a nonzero integer (exp_offset_pair), and only when the result over
 * the generators is strictly smaller.  Otherwise the opaque reading stands --
 * the reference keeps Cancel[x^(n - 1)/(1 + x^n)] as it is and the factored
 * denominator (-1 + E^x) (1 + E^x) of a sum over E^x and E^(2 x). */
static void exp_split_offset(const Expr* p, Expr** rest, Expr** off) {
    *off = NULL;
    *rest = NULL;
    if (p->type == EXPR_FUNCTION && p->data.function.head->type == EXPR_SYMBOL &&
        p->data.function.head->data.symbol.name == SYM_Plus) {
        size_t n = p->data.function.arg_count, k = 0;
        Expr** a = malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            Expr* t = p->data.function.args[i];
            if (!*off && (t->type == EXPR_INTEGER || t->type == EXPR_BIGINT)) *off = t;
            else a[k++] = expr_copy(t);
        }
        *rest = (k == 1) ? a[0] : expr_new_function(expr_new_symbol(SYM_Plus), a, k);
        free(a);
        return;
    }
    *rest = expr_copy((Expr*)p);
}

typedef struct { const Expr* base; Expr* rest; const Expr* off; } ExpOffRec;

static bool exp_offset_scan(const Expr* e, ExpOffRec** recs, size_t* n, size_t* cap) {
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* p = e->data.function.args[1];
        if (!expr_is_numeric_like((Expr*)p)) {
            Expr* rest; Expr* off;
            exp_split_offset(p, &rest, &off);
            for (size_t i = 0; i < *n; i++) {
                ExpOffRec* r = &(*recs)[i];
                if (expr_eq((Expr*)r->base, (Expr*)b) && expr_eq(r->rest, rest) &&
                    !((r->off == NULL && off == NULL) ||
                      (r->off && off && expr_eq((Expr*)r->off, off)))) {
                    expr_free(rest);
                    return true;
                }
            }
            if (*n == *cap) {
                *cap = *cap ? 2 * *cap : 8;
                *recs = realloc(*recs, *cap * sizeof(ExpOffRec));
            }
            (*recs)[(*n)++] = (ExpOffRec){ b, rest, off };
        }
    }
    if (exp_offset_scan(e->data.function.head, recs, n, cap)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (exp_offset_scan(e->data.function.args[i], recs, n, cap)) return true;
    return false;
}

/* True when two powers of one base have exponents differing by an integer. */
static bool exp_offset_pair(const Expr* e) {
    ExpOffRec* recs = NULL;
    size_t n = 0, cap = 0;
    bool hit = exp_offset_scan(e, &recs, &n, &cap);
    for (size_t i = 0; i < n; i++) expr_free(recs[i].rest);
    free(recs);
    return hit;
}

/* `head` applied over the exponent generators, or NULL (see above). */
/* A power of a sum with a symbolic exponent ((c + d)^n): every fast engine
 * declines it, and the classical path multiplies it into the other
 * denominator factors -- Together[1/((a - b) (c + d)^n)] came back as
 * 1/(a (c + d)^n - b (c + d)^n).  Over the generators it is one opaque factor,
 * as in the reference. */
static bool rat_has_sum_power(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[0], SYM_Plus) &&
        !expr_is_numeric_like(e->data.function.args[1]))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rat_has_sum_power(e->data.function.args[i])) return true;
    return false;
}

static Expr* rat_over_exponent_generators(Expr* res, const char* head) {
    if (res->data.function.arg_count < 1 ||
        !(exp_offset_pair(res->data.function.args[0]) ||
          (head == SYM_Together && rat_has_sum_power(res->data.function.args[0]))))
        return NULL;
    ExpSplitTab st = {0};
    Expr* split = exp_offset_pair(res->data.function.args[0])
                ? expsplit_abstract(res->data.function.args[0], &st)
                : expsplit_abstract_all(res->data.function.args[0], &st);
    if (!split) return NULL;
    size_t n = res->data.function.arg_count;
    Expr** fa = malloc(n * sizeof(Expr*));
    fa[0] = split;
    for (size_t i = 1; i < n; i++) fa[i] = expr_copy(res->data.function.args[i]);
    /* The inner call is nested, so it would answer in the expanded internal
     * form; a user-level Together keeps the factored one over the
     * generators too (1/((a - b) (c + d)^n), not 1/(a (c + d)^n - ...)). */
    Expr* f = NULL;
#ifdef USE_FLINT
    if (head == SYM_Together && n == 1 && ratfun_factored_form()) f = ratfun_together_factored(fa[0]);
#endif
    if (f) { for (size_t i = 0; i < n; i++) expr_free(fa[i]); }
    else f = eval_and_free(expr_new_function(expr_new_symbol(head), fa, n));
    free(fa);
    Expr* out = f ? expsplit_restore(f, &st) : NULL;
    expsplit_free(&st);
    return out;
}

/* The generator result when it is strictly smaller than `plain`. */
static Expr* rat_prefer_smaller(Expr* plain, Expr* gen) {
    if (!gen) return plain;
    if (!plain) return gen;
    if (leaf_count_internal(gen, true) < leaf_count_internal(plain, true)) { expr_free(plain); return gen; }
    expr_free(gen);
    return plain;
}

#define RAT_TOGETHER_CANCEL_MAX_DEPTH 400
static int rat_together_cancel_depth = 0;

static Expr* builtin_cancel_body(Expr* res);
/* Bracketed by exact_poly_div's nested-radical scope (poly.h): with a nested
 * radical in the argument, the exponent-generator and cancel passes multiply
 * it back through the evaluator, which respells it, so the numeric-radical
 * unit of the coefficient division stays off and the old behaviour holds. */
/* Options[Together] = Options[Cancel] = Options[Apart]: spelled out, or
 * written with :>, a registered default is no option at all (options.h).
 * Together[e, Extension -> None] lost the factored denominator and
 * Together[e, Modulus :> 0] stayed unevaluated. */
static const OptDefault RAT_OPT_DEFAULTS[] = {
    { "Extension", "None" }, { "Modulus", "0" }, { "Trig", "False" },
};

Expr* builtin_cancel(Expr* res) {
    {
        bool handled;
        Expr* n = options_call_normalized(res, builtin_cancel, RAT_OPT_DEFAULTS, 3, &handled);
        if (handled) return n;
    }
    {
        Expr* t = trig_option_apply(res, SYM_Cancel, builtin_cancel, true);
        if (t) return t;
    }
    int bump = exact_poly_div_nested_enter(res);
    Expr* r = builtin_cancel_body(res);
    exact_poly_div_nested_release(bump);
    return r;
}

static Expr* builtin_cancel_body(Expr* res) {
    if (rat_together_cancel_depth >= RAT_TOGETHER_CANCEL_MAX_DEPTH)
        return expr_copy(res);
    /* A Rule, relation or logical connective threads, as in the reference
     * (the Inequality operator slots kept). */
    {
        Expr* t = alg_thread_call(res);
        if (t) return t;
    }
    FactorMemo* memo = factor_memo_active();
    if (memo) {
        const Expr* hit = factor_memo_lookup(memo, res);
        if (hit) return expr_copy((Expr*)hit);
    }
    rat_together_cancel_depth++;
    Expr* gen = rat_over_exponent_generators(res, SYM_Cancel);
    Expr* out = rat_prefer_smaller(builtin_cancel_compute(res), gen);
    rat_together_cancel_depth--;
    if (out && memo) factor_memo_store(memo, res, out);
    return out;
}

/* Layer-5 memoisation wrapper for Together (see builtin_cancel above). */
/* B^(k + s) with an integer k != 0, a symbolic s and a base B whose
 * normal form is a negated associate (b - a, 1 - x, -x, 2 - 2 x: Together
 * writes 1/(b - a) as -1/(a - b)): the integer part is a rational factor and
 * joins the fraction in normal form, B^s staying as it is --
 * Together[(b - a)^(-1 + n)] = -((-a + b)^n/(a - b)), as in the reference
 * (FCFeynmanParametrize ID26).  A base already in normal form (a + b, a - b,
 * -1 + x) keeps the power whole.  Returns the rewritten tree, or NULL. */
static Expr* together_split_signed_power(const Expr* p) {
    const Expr* b = p->data.function.args[0];
    const Expr* x = p->data.function.args[1];
    if (b->type != EXPR_FUNCTION || expr_is_numeric_like((Expr*)b) ||
        expr_is_numeric_like((Expr*)x) || !head_is((Expr*)x, SYM_Plus))
        return NULL;
    Expr *s, *off;
    exp_split_offset(x, &s, &off);
    /* a positive integer part stays: its factor would merge straight back
     * into B^s */
    if (!off || off->type != EXPR_INTEGER || off->data.integer >= 0) { expr_free(s); return NULL; }
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Together),
                  (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Power),
                                 (Expr*[]){ expr_copy((Expr*)b), expr_new_integer(-1) }, 2) }, 1));
    if (!is_superficially_negative(r)) { expr_free(r); expr_free(s); return NULL; }
    /* B^k = (1/B)^(-k), with 1/B in normal form */
    Expr* bk = expr_new_function(expr_new_symbol(SYM_Power),
                   (Expr*[]){ r, expr_new_integer(-off->data.integer) }, 2);
    Expr* bs = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy((Expr*)b), s }, 2);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ bs, bk }, 2));
}

static Expr* together_split_signed_powers(const Expr* e, bool* changed) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* r = together_split_signed_power(e);
        if (r) { *changed = true; return r; }
    }
    size_t m = e->data.function.arg_count;
    Expr** a = malloc((m ? m : 1) * sizeof(Expr*));
    bool sub = false;
    for (size_t i = 0; i < m; i++) a[i] = together_split_signed_powers(e->data.function.args[i], &sub);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, m);
    free(a);
    if (sub) { *changed = true; return eval_and_free(r); }
    return r;
}

/* Is there a power with a non-numeric Plus exponent anywhere in e? */
static bool together_has_offset_power(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[1], SYM_Plus) &&
        !expr_is_numeric_like(e->data.function.args[1]))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (together_has_offset_power(e->data.function.args[i])) return true;
    return false;
}

static Expr* builtin_together_body(Expr* res);
/* Bracketed by exact_poly_div's nested-radical scope (poly.h): with a nested
 * radical in the argument, the exponent-generator and cancel passes multiply
 * it back through the evaluator, which respells it, so the numeric-radical
 * unit of the coefficient division stays off and the old behaviour holds. */
/* ---- Together[expr, Trig -> v] (audit Together#1) ----------------------
 * Trig -> False (the default) is the ordinary Together.  Trig -> True treats
 * the circular functions as rational functions of Sin and Cos: every
 * Sin/Cos/Tan/Cot/Sec/Csc[u] is written over the two kernels s_u = Sin[u],
 * c_u = Cos[u] (each a fresh symbol), the result is combined as a rational
 * function of them, and the kernels are put back -- so
 * Together[Tan[x] + 1, Trig -> True] is (Cos[x] + Sin[x])/Cos[x]. */
typedef struct { Expr** args; Expr** s; Expr** c; size_t n, cap; } TrigKern;

static size_t trig_kern_slot(TrigKern* k, Expr* u) {
    for (size_t i = 0; i < k->n; i++) if (expr_eq(k->args[i], u)) return i;
    if (k->n == k->cap) {
        size_t nc = k->cap ? 2 * k->cap : 4;
        k->args = realloc(k->args, nc * sizeof(Expr*));
        k->s = realloc(k->s, nc * sizeof(Expr*));
        k->c = realloc(k->c, nc * sizeof(Expr*));
        k->cap = nc;
    }
    char nm[48];
    snprintf(nm, sizeof nm, "Together`Private`s$%zu", k->n + 1);
    k->s[k->n] = expr_new_symbol(nm);
    snprintf(nm, sizeof nm, "Together`Private`c$%zu", k->n + 1);
    k->c[k->n] = expr_new_symbol(nm);
    k->args[k->n] = expr_copy(u);
    return k->n++;
}

static Expr* trig_kern_power(Expr* b, int64_t e) {
    return expr_new_function(expr_new_symbol(SYM_Power),
                             (Expr*[]){ b, expr_new_integer(e) }, 2);
}

static Expr* trig_kern_abstract(const Expr* e, TrigKern* k) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && e->data.function.arg_count == 1) {
        const char* hn = h->data.symbol.name;
        if (hn == SYM_Sin || hn == SYM_Cos || hn == SYM_Tan || hn == SYM_Cot ||
            hn == SYM_Sec || hn == SYM_Csc) {
            Expr* u = trig_kern_abstract(e->data.function.args[0], k);
            size_t i = trig_kern_slot(k, u);
            expr_free(u);
            Expr* S = expr_copy(k->s[i]);
            Expr* C = expr_copy(k->c[i]);
            if (hn == SYM_Sin) { expr_free(C); return S; }
            if (hn == SYM_Cos) { expr_free(S); return C; }
            if (hn == SYM_Sec) { expr_free(S); return trig_kern_power(C, -1); }
            if (hn == SYM_Csc) { expr_free(C); return trig_kern_power(S, -1); }
            if (hn == SYM_Tan)
                return expr_new_function(expr_new_symbol(SYM_Times),
                                         (Expr*[]){ S, trig_kern_power(C, -1) }, 2);
            return expr_new_function(expr_new_symbol(SYM_Times),
                                     (Expr*[]){ C, trig_kern_power(S, -1) }, 2);
        }
    }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = trig_kern_abstract(e->data.function.args[i], k);
    Expr* out = expr_new_function(trig_kern_abstract(h, k), a, n);
    free(a);
    return out;
}

/* Shared Trig -> v handling for Together, Cancel, Numerator and Denominator
 * (audit Together#1, Cancel#3, Denominator#2): the option is removed; under
 * Trig -> True the circular functions are abstracted to their Sin/Cos kernels
 * first and put back after.  With `pyth`, the numerator and denominator are
 * also reduced modulo Sin[u]^2 + Cos[u]^2 == 1 (each Cos[u]^2 written as
 * 1 - Sin[u]^2), so Cancel[(1 - Cos[x]^2)/Sin[x], Trig -> True] is Sin[x].
 * `fn` is the head's own builtin, called directly on the call without the
 * option (so the call stays user-level).  NULL when there is no Trig option. */
static Expr* builtin_together_wrap(Expr* e);

static size_t trig_leaves(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return 1;
    size_t n = trig_leaves(e->data.function.head);
    for (size_t i = 0; i < e->data.function.arg_count; i++) n += trig_leaves(e->data.function.args[i]);
    return n;
}

static Expr* trig_option_apply(Expr* res, const char* head, Expr* (*fn)(Expr*), bool pyth) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    size_t argc = res->data.function.arg_count, at = argc;
    for (size_t i = 1; i < argc; i++) {
        Expr* o = res->data.function.args[i];
        if ((head_is(o, SYM_Rule) || head_is(o, SYM_RuleDelayed)) &&
            o->data.function.arg_count == 2 &&
            o->data.function.args[0]->type == EXPR_SYMBOL &&
            o->data.function.args[0]->data.symbol.name == SYM_Trig) { at = i; break; }
    }
    if (at == argc) return NULL;
    Expr* v = res->data.function.args[at]->data.function.args[1];
    bool on = v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True;
    /* Together's default path keeps its own Trig -> False handling. */
    if (!on && head == SYM_Together) return NULL;
    /* The call without the Trig option. */
    Expr** a = malloc(argc * sizeof(Expr*));
    size_t m = 0;
    TrigKern k = { NULL, NULL, NULL, 0, 0 };
    for (size_t i = 0; i < argc; i++) {
        if (i == at) continue;
        a[m++] = (i == 0 && on) ? trig_kern_abstract(res->data.function.args[0], &k)
                                : expr_copy(res->data.function.args[i]);
    }
    Expr* alt = NULL;     /* pyth: the reduction in the other kernel */
    if (on && pyth && k.n > 0) {
        /* Reduce once eliminating Cos[u]^2 and once eliminating Sin[u]^2;
         * the smaller result after fn is kept (s^2 - 1 over c cancels only in
         * the second, 1 - c^2 over s only in the first). */
        Expr* t = builtin_together_wrap(expr_copy(a[0]));
        Expr* red[2];
        for (int w = 0; w < 2; w++) {
            Expr* num = eval_and_free(expr_new_function(expr_new_symbol(SYM_Numerator), (Expr*[]){ expr_copy(t) }, 1));
            Expr* den = eval_and_free(expr_new_function(expr_new_symbol(SYM_Denominator), (Expr*[]){ expr_copy(t) }, 1));
            for (size_t i = 0; i < k.n; i++) {
                Expr* rel = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_new_integer(-1), trig_kern_power(expr_copy(k.s[i]), 2),
                               trig_kern_power(expr_copy(k.c[i]), 2) }, 3));
                Expr* kv = w == 0 ? k.c[i] : k.s[i];
                num = eval_and_free(expr_new_function(expr_new_symbol(SYM_PolynomialRemainder),
                          (Expr*[]){ num, expr_copy(rel), expr_copy(kv) }, 3));
                den = eval_and_free(expr_new_function(expr_new_symbol(SYM_PolynomialRemainder),
                          (Expr*[]){ den, rel, expr_copy(kv) }, 3));
            }
            red[w] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                         (Expr*[]){ num, trig_kern_power(den, -1) }, 2));
        }
        expr_free(t);
        expr_free(a[0]);
        a[0] = red[0];
        alt = red[1];
    }
    if (alt) {
        /* fn on the alternative spelling; the smaller of the two wins */
        Expr** b = malloc(m * sizeof(Expr*));
        b[0] = alt;
        for (size_t i = 1; i < m; i++) b[i] = expr_copy(a[i]);
        Expr* call2 = expr_new_function(expr_new_symbol(head), b, m);
        free(b);
        Expr* r2 = fn(call2);
        if (!r2) r2 = expr_copy(call2->data.function.args[0]);
        expr_free(call2);
        alt = r2;
    }
    /* called directly, not evaluated: the call stays user-level, so the
     * factored form survives (ratfun.c rf_factored_form) */
    Expr* call = expr_new_function(expr_new_symbol(head), a, m);
    free(a);
    Expr* r = fn(call);
    if (!r) r = expr_copy(call);
    expr_free(call);
    if (alt) {
        if (trig_leaves(alt) < trig_leaves(r)) { expr_free(r); r = alt; }
        else expr_free(alt);
    }
    if (on && k.n > 0 && r) {
        Expr** rules = malloc(2 * k.n * sizeof(Expr*));
        for (size_t i = 0; i < k.n; i++) {
            rules[2 * i] = expr_new_function(expr_new_symbol(SYM_Rule),
                (Expr*[]){ expr_copy(k.s[i]), expr_new_function(expr_new_symbol(SYM_Sin),
                               (Expr*[]){ expr_copy(k.args[i]) }, 1) }, 2);
            rules[2 * i + 1] = expr_new_function(expr_new_symbol(SYM_Rule),
                (Expr*[]){ expr_copy(k.c[i]), expr_new_function(expr_new_symbol(SYM_Cos),
                               (Expr*[]){ expr_copy(k.args[i]) }, 1) }, 2);
        }
        Expr* lst = expr_new_function(expr_new_symbol(SYM_List), rules, 2 * k.n);
        free(rules);
        r = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                                            (Expr*[]){ r, lst }, 2));
    }
    for (size_t i = 0; i < k.n; i++) { expr_free(k.args[i]); expr_free(k.s[i]); expr_free(k.c[i]); }
    free(k.args); free(k.s); free(k.c);
    return r;
}

/* Together[e] on an owned e, evaluated through the user-level builtin. */
static Expr* builtin_together_wrap(Expr* e) {
    Expr* call = expr_new_function(expr_new_symbol(SYM_Together), (Expr*[]){ e }, 1);
    Expr* r = builtin_together(call);
    if (!r) r = expr_copy(call->data.function.args[0]);
    expr_free(call);
    return r;
}

Expr* builtin_together(Expr* res) {
    {
        bool handled;
        Expr* n = options_call_normalized(res, builtin_together, RAT_OPT_DEFAULTS, 3, &handled);
        if (handled) return n;
    }
    {
        Expr* t = trig_option_apply(res, SYM_Together, builtin_together, false);
        if (t) return t;
    }
    int bump = exact_poly_div_nested_enter(res);
    Expr* r = builtin_together_body(res);
    exact_poly_div_nested_release(bump);
    return r;
}

static Expr* builtin_together_body(Expr* res) {
    if (rat_together_cancel_depth >= RAT_TOGETHER_CANCEL_MAX_DEPTH)
        return expr_copy(res);
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 1 &&
        together_has_offset_power(res->data.function.args[0])) {
        bool changed = false;
        Expr* sp = together_split_signed_powers(res->data.function.args[0], &changed);
        if (changed) {
            size_t n = res->data.function.arg_count;
            Expr** fa = malloc(n * sizeof(Expr*));
            fa[0] = sp;
            for (size_t i = 1; i < n; i++) fa[i] = expr_copy(res->data.function.args[i]);
            Expr* call = expr_new_function(expr_copy(res->data.function.head), fa, n);
            free(fa);
            /* called directly, not evaluated: the call stays user-level, so
             * the factored form survives (ratfun.c rf_factored_form) */
            Expr* r = builtin_together(call);
            if (!r) return call;
            expr_free(call);
            return r;
        }
        expr_free(sp);
    }
    /* A Rule, relation or logical connective threads, as in the reference
     * (the Inequality operator slots kept). */
    {
        Expr* t = alg_thread_call(res);
        if (t) return t;
    }
    FactorMemo* memo = factor_memo_active();
    if (memo) {
        const Expr* hit = factor_memo_lookup(memo, res);
        if (hit) return expr_copy((Expr*)hit);
    }
    rat_together_cancel_depth++;
    Expr* gen = rat_over_exponent_generators(res, SYM_Together);
    Expr* out;
#ifdef USE_FLINT
    /* A sum's symbolic power alone triggered the generators: at user level
     * that answer is the factored engine's own normal form, which the leaf
     * count must not trade for the classical one (-1/2 (2 - 2 x)^n/(-1 + x),
     * not -(2 - 2 x)^n/(-2 + 2 x)). */
    if (gen && ratfun_factored_form() && !exp_offset_pair(res->data.function.args[0]))
        out = gen;
    else
#endif
    out = rat_prefer_smaller(builtin_together_compute(res), gen);
    rat_together_cancel_depth--;
    /* Under Extension -> Automatic, canonicalise the denominator sign of a
     * fractional result so its leading term is positive — Wolfram's Together
     * convention.  The algebraic / parametric field engines can emit the
     * sign-flipped associate (e.g. -(2 x)/((p+q)^(2/3) - x^2) or
     * -(2 x)/(p^2 - x^2)) where the canonical form is (2 x)/(x^2 - (p+q)^(2/3))
     * / (2 x)/(x^2 - p^2).  Scoped to Extension -> Automatic to leave the
     * default Together output paths untouched. */
    if (out) {
        size_t argc_probe = 0;
        bool auto_flag = false;
        (void)extract_extension_option_full(res, &argc_probe, &auto_flag);
        if (auto_flag) out = qa_normalize_fraction_sign(out);
    }
    if (out && memo) factor_memo_store(memo, res, out);
    return out;
}

/* Internal`NumberFieldCanonical[e]: the canonical form of a rational function
 * over the number field of its constant algebraic atoms (nfrat_canonical), or
 * $Failed when e is not such a function (no algebraic atom, another head, an
 * inexact coefficient, a field past the engine's bounds). */
static Expr* builtin_numberfield_canonical(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    const Expr* e = res->data.function.args[0];
    Expr* out = NULL;
    if (!internal_args_contain_inexact(res)) out = nfrat_canonical(e);
    return out ? out : expr_new_symbol(SYM_DollarFailed);
}

void rat_init(void) {
    symtab_add_builtin("Internal`NumberFieldCanonical", builtin_numberfield_canonical);
    symtab_get_def("Internal`NumberFieldCanonical")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Internal`NumberFieldCanonical",
        "Internal`NumberFieldCanonical[e] is the canonical form of a rational function e whose "
        "coefficients are constant algebraic numbers, over the number field K they generate: "
        "numerator and denominator expanded, every constant reduced in K, a numeric algebraic "
        "denominator inverted over K, the denominator monic up to a rational scale. Equal "
        "functions give identical output. $Failed when e is not such a function.");
    symtab_add_builtin("Numerator", builtin_numerator);
    symtab_get_def("Numerator")->attributes |= ATTR_LISTABLE | ATTR_PROTECTED;
    symtab_add_builtin("Denominator", builtin_denominator);
    symtab_get_def("Denominator")->attributes |= ATTR_LISTABLE | ATTR_PROTECTED;
    symtab_add_builtin("Cancel", builtin_cancel);
    symtab_get_def("Cancel")->attributes |= ATTR_LISTABLE | ATTR_PROTECTED;
    symtab_add_builtin("Together", builtin_together);
    symtab_get_def("Together")->attributes |= ATTR_LISTABLE | ATTR_PROTECTED;
    /* Nesting counters a TimeConstrained timeout jump would leave raised: one
     * leaked level per jump out of a Together/Cancel in flight (measured), and
     * at RAT_TOGETHER_CANCEL_MAX_DEPTH every later Together/Cancel silently
     * returns its input; a stuck re-entry guard disables the Gaussian pass. */
    tc_register_unwind_counter(&rat_together_cancel_depth);
#ifdef USE_FLINT
    tc_register_unwind_counter(&rat_gaussian_field_active);   /* FLINT-only pass */
#endif
    tc_register_unwind_counter(&cancel_recursive_inside_gcd);
    tc_register_unwind_counter(ratfun_kernels_counter());
    tc_register_unwind_counter(ratfun_force_factored_counter());
}
