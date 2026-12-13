/* nt_util.c -- shared GCD/LCM/rational helpers (single_arg_abs_or_copy, rational_like_*, mpz_pair_to_rational_expr, lcm_checked).
 * Split from numbertheory.c; see numbertheory.h and
 * numbertheory_internal.h for the subsystem layout. */

#include "numbertheory.h"
#include "numbertheory_internal.h"
#include "arithmetic.h"
#include "eval.h"
#include "sym_names.h"
#include "internal.h"
#include "print.h"
#include "symtab.h"
#include "attr.h"
#include "message.h"   /* mth_message_gated: Quiet/Check funnel */
#include "checked_int.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <gmp.h>

/* Single-argument GCD/LCM: mathematically the GCD or LCM of one number
 * is its absolute value (GCD[-5] == 5, GCD[-1/2] == 1/2).  Symbolic
 * input is returned unchanged so user-supplied rules / OneIdentity
 * pattern matching still apply (GCD[x] == x). */
Expr* single_arg_abs_or_copy(Expr* arg) {
    int64_t n, d;
    if (is_rational(arg, &n, &d)) {
        /* d > 0 for a canonical rational; only n can be INT64_MIN, where
         * llabs overflows (GCD[-2^63] was -2^63). */
        return n < 0 ? make_rational_neg(n, d) : make_rational(n, d);
    }
    if (arg->type == EXPR_BIGINT) {
        mpz_t a;
        mpz_init(a);
        mpz_abs(a, arg->data.bigint);
        Expr* r = expr_bigint_normalize(expr_new_bigint_from_mpz(a));
        mpz_clear(a);
        return r;
    }
    /* A Rational with a BigInt part: negate a negative numerator
     * (GCD[-2^70/3] is 2^70/3). */
    if (arg->type == EXPR_FUNCTION && arg->data.function.arg_count == 2 &&
        arg->data.function.head->type == EXPR_SYMBOL &&
        arg->data.function.head->data.symbol.name == SYM_Rational &&
        expr_is_integer_like(arg->data.function.args[0]) &&
        expr_is_integer_like(arg->data.function.args[1]) &&
        expr_numeric_sign(arg->data.function.args[0]) < 0) {
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_new_integer(-1), expr_copy(arg) }, 2));
    }
    /* A symbolic argument with a negative coefficient (-x, -2 y): its value
     * carries a sign that GCD and LCM never give, so the call stays
     * unevaluated (NULL) instead of answering -x. */
    if (arg->type == EXPR_FUNCTION && arg->data.function.head->type == EXPR_SYMBOL &&
        arg->data.function.head->data.symbol.name == SYM_Times &&
        arg->data.function.arg_count >= 1 &&
        expr_is_numeric_like(arg->data.function.args[0]) &&
        expr_numeric_sign(arg->data.function.args[0]) < 0)
        return NULL;
    return expr_copy(arg);
}

/* Extract an integer-like or rational-like expression into two
 * initialized mpz_t variables (num, den). Caller owns both; this helper
 * does NOT call mpz_init on its arguments — they must already be init'd.
 * Used by GCD/LCM to support Rational[BigInt, _] without overflowing the
 * int64 rational fold. */
void rational_like_to_mpz_pair(const Expr* e, mpz_t num, mpz_t den) {
    /* num/den are already init'd by the caller (see the contract above), but
     * expr_to_mpz re-inits its output -- calling it directly on num/den would
     * leak their existing limb allocations (once per invocation across a fold).
     * Extract through a temporary and mpz_set into the caller's targets. */
    mpz_t tmp;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) {
        expr_to_mpz(e, tmp);          /* inits tmp */
        mpz_set(num, tmp);
        mpz_clear(tmp);
        mpz_set_ui(den, 1);
        return;
    }
    /* is_rational_like guaranteed: Rational[Integer|BigInt, Integer|BigInt]. */
    expr_to_mpz(e->data.function.args[0], tmp);
    mpz_set(num, tmp);
    mpz_clear(tmp);
    expr_to_mpz(e->data.function.args[1], tmp);
    mpz_set(den, tmp);
    mpz_clear(tmp);
}

/* Returns true when at least one component of a rational-like arg is a
 * BigInt (the bare BigInt case, or either part of a Rational). The int64
 * rational fold below cannot handle these; the mpz fold must. */
bool rational_like_needs_bigint(const Expr* e) {
    if (e->type == EXPR_BIGINT) return true;
    if (e->type == EXPR_FUNCTION &&
        e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Rational &&
        e->data.function.arg_count == 2) {
        return e->data.function.args[0]->type == EXPR_BIGINT ||
               e->data.function.args[1]->type == EXPR_BIGINT;
    }
    return false;
}

/* Build a normalised Integer or Rational expression from a num/den pair
 * supplied as mpz_t. Reduces the pair by their GCD first; if the
 * resulting denominator is 1, returns Integer/BigInt; otherwise builds
 * Rational[num, den]. Inputs are read-only and not freed. */
Expr* mpz_pair_to_rational_expr(const mpz_t num_in, const mpz_t den_in) {
    mpz_t n, d, g;
    mpz_init_set(n, num_in);
    mpz_init_set(d, den_in);
    mpz_init(g);
    mpz_gcd(g, n, d);
    if (mpz_cmp_ui(g, 1) > 0) {
        mpz_divexact(n, n, g);
        mpz_divexact(d, d, g);
    }
    Expr* out;
    if (mpz_cmp_ui(d, 1) == 0) {
        out = expr_bigint_normalize(expr_new_bigint_from_mpz(n));
    } else {
        Expr* en = expr_bigint_normalize(expr_new_bigint_from_mpz(n));
        Expr* ed = expr_bigint_normalize(expr_new_bigint_from_mpz(d));
        Expr* args[2] = { en, ed };
        out = expr_new_function(expr_new_symbol(SYM_Rational), args, 2);
    }
    mpz_clears(n, d, g, NULL);
    return out;
}

/* int64 LCM with overflow detection. Returns LCM(|a|, |b|); sets *overflow
 * when the result does not fit in int64_t (the int64 fast paths fall back to
 * the GMP folds below in that case). Callers handle the zero operands. */
int64_t lcm_checked(int64_t a, int64_t b, bool *overflow) {
    if (a == 0 || b == 0) return 0;
    a = llabs(a);
    b = llabs(b);
    int64_t g = gcd(a, b);
    int64_t prod;
    if (ci_mul_i64(a / g, b, &prod)) {   /* checked int64: portable C99 */
        *overflow = true;
        return 0;
    }
    return prod;
}

/* ---- shared diagnostics -------------------------------------------------- */

/* The first argument of res that is an inexact number -- a Real, an MPFR
 * real, or a Complex with an inexact part -- or NULL. */
Expr* nt_first_inexact_arg(Expr* res) {
    for (size_t i = 0; i < res->data.function.arg_count; i++) {
        Expr* a = res->data.function.args[i];
        Expr *re, *im;
        if (a->type == EXPR_REAL
#ifdef USE_MPFR
            || a->type == EXPR_MPFR
#endif
            ) return a;
        if (is_complex(a, &re, &im) &&
            (re->type == EXPR_REAL || im->type == EXPR_REAL
#ifdef USE_MPFR
             || re->type == EXPR_MPFR || im->type == EXPR_MPFR
#endif
             )) return a;
    }
    return NULL;
}

/* head::exact -- "Argument a in call is not an exact number."  Returns NULL so
 * the caller can `return nt_emit_exact(...)` and leave the call unevaluated. */
Expr* nt_emit_exact(const char* head, Expr* arg, Expr* res) {
    char* a = expr_to_string(arg);
    char* call = expr_to_string(res);
    mth_message_gated(g_arith_warnings_muted, head, "exact",
                      "Argument %s in %s is not an exact number.",
                      a ? a : "?", call ? call : "?");
    free(a); free(call);
    return NULL;
}

/* head::int -- "Integer expected at position k in call." */
Expr* nt_emit_int(const char* head, size_t pos, Expr* res) {
    char* call = expr_to_string(res);
    mth_message_gated(g_arith_warnings_muted, head, "int",
                      "Integer expected at position %zu in %s.", pos, call ? call : "?");
    free(call);
    return NULL;
}

/* ---- the GaussianIntegers -> True | False option ------------------------- *
 * Shared by the heads whose only option it is (DivisorSigma, PrimeQ, PrimeNu,
 * PrimeOmega). Reads args[first ..] as options, left to right, with
 * the standard messages: a non-rule is head::nonopt, a name other than
 * GaussianIntegers head::optx, a value other than True / False head::opttf.
 * Rule and RuleDelayed both count; of repeated settings the first wins.
 * Returns false (message emitted, caller leaves the call unevaluated) on any
 * error; *set reports whether the option appeared. */
bool nt_parse_gaussian_options(Expr* res, size_t first, const char* head,
                               bool* gaussian, bool* set) {
    size_t argc = res->data.function.arg_count;
    Expr** args = res->data.function.args;
    *set = false;
    for (size_t i = first; i < argc; i++) {
        Expr* opt = args[i];
        bool is_rule = opt->type == EXPR_FUNCTION
            && opt->data.function.head->type == EXPR_SYMBOL
            && (opt->data.function.head->data.symbol.name == SYM_Rule
                || opt->data.function.head->data.symbol.name == SYM_RuleDelayed)
            && opt->data.function.arg_count == 2;
        if (!is_rule) {
            char* bad = expr_to_string(opt);
            char* call = expr_to_string(res);
            mth_message_gated(g_arith_warnings_muted, head, "nonopt",
                "Options expected (instead of %s) beyond position %zu in %s. "
                "An option must be a rule or a list of rules.",
                bad ? bad : "?", first, call ? call : "?");
            free(bad); free(call);
            return false;
        }
        Expr* key = opt->data.function.args[0];
        Expr* val = opt->data.function.args[1];
        if (!(key->type == EXPR_SYMBOL && key->data.symbol.name == SYM_GaussianIntegers)) {
            char* kname = key->type == EXPR_STRING ? NULL : expr_to_string(key);
            char* call = expr_to_string(res);
            mth_message_gated(g_arith_warnings_muted, head, "optx",
                "Unknown option %s in %s.",
                key->type == EXPR_STRING ? key->data.string : (kname ? kname : "?"),
                call ? call : "?");
            free(kname); free(call);
            return false;
        }
        const char* v = val->type == EXPR_SYMBOL ? val->data.symbol.name : NULL;
        if (v != SYM_True && v != SYM_False) {
            char* bad = expr_to_string(opt);
            mth_message_gated(g_arith_warnings_muted, head, "opttf",
                "Value of option %s should be True or False.", bad ? bad : "?");
            free(bad);
            return false;
        }
        if (!*set) { *gaussian = (v == SYM_True); *set = true; }
    }
    return true;
}
