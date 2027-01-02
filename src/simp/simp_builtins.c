#include "linkedlist.h"
#include "infinity_rules.h"   /* infinity_direction: Element[Infinity, Reals] */
#include "simp.h"
#include "simp_internal.h"
#include "simp_stats.h"
#include "radrat.h"
#include "simp_trigexp_zero.h"
#include "simp_trig_multiangle.h"
#include "arithmetic.h"
#include "attr.h"
#include "common.h"
#include "eval.h"
#include "expand.h"
#include "facpoly.h"
#include "numeric.h"
#include "parse.h"
#include "simp_sf_engine.h"   /* sf_contains_head */
#include "print.h"
#include "symtab.h"
#include "expr.h"
#include "rationalize.h"
#include "sym_names.h"
#include "mtime.h"
#include "sym_intern.h"
#include "trigrat.h"
#include "qa.h"
#include "qafactor.h"
#include "simp_log.h"
#include "expsplit.h"
#include "flint_qqbar.h"
#include "algfield.h"
#include "simp_constfield.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif


/* ----------------------------------------------------------------------- */
/* builtin_simplify                                                        */
/* ----------------------------------------------------------------------- */

Expr* read_dollar_assumptions(void) {
    /* Read the OwnValue directly. We must NOT evaluate $Assumptions, because
     * once an assumption like Element[x, Reals] becomes the bound value, our
     * own Element evaluator would recurse on it (Element reads $Assumptions
     * to decide -> evaluator fires the OwnValue rule -> Element[x, Reals]
     * gets re-evaluated -> ...). The first OwnValue rule on a symbol is its
     * current value (newest first); we deep-copy its replacement. */
    Rule* r = symtab_get_own_values("$Assumptions");
    if (!r || !r->replacement) return expr_new_symbol(SYM_True);
    return expr_copy(r->replacement);
}

/* ----------------------------------------------------------------------- */
/* builtin_element -- Element[x, Domain]                                   */
/* ----------------------------------------------------------------------- */

static bool is_complex_literal(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Complex
        && e->data.function.arg_count == 2;
}

bool is_rational_literal(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational
        && e->data.function.arg_count == 2;
}

/* True iff `r` is exactly representable as a 64-bit integer. */
static bool real_is_integer(double r) {
    if (r != r) return false;                       /* NaN */
    if (r > 9.2233720368547758e18) return false;    /* > INT64_MAX */
    if (r < -9.2233720368547758e18) return false;
    long long i = (long long)r;
    return (double)i == r;
}

/* ---- exact numeric constants: algebraic vs certified transcendental ----
 *
 * The literal arms of element_decide below see only Integer / Rational /
 * Real / Complex; an exact constant such as Sqrt[2], Log[2] or Pi was left
 * undecided in Rationals, Algebraics and Integers.  Two sound tests close the
 * common cases and leave everything else (Pi + E, EulerGamma, ...) open:
 *
 *  - ALGEBRAIC: a symbol-free expression the qqbar converter accepts
 *    (rationals, radicals, I, roots of unity, Root, GoldenRatio) is algebraic.
 *    Its canonical qqbar form is a rational literal exactly when it is
 *    rational, which decides Rationals and Integers too.
 *  - TRANSCENDENTAL: c0 + c1 T^k with c0 algebraic, c1 a certified non-zero
 *    algebraic, k a non-zero rational and T one of Pi, E, Log[r] or E^r (r
 *    rational, r != 1 for Log, r != 0 for E^r).  T is transcendental by
 *    Lindemann / Hermite-Lindemann, and were c0 + c1 T^k algebraic then T^k,
 *    hence T, would be.  Only that one-atom shape is certified. */

static bool is_exact_rational_atom(const Expr* e) {
    return e && (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT ||
                 is_rational_literal(e));
}

static bool is_zero_int(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == 0;
}

static bool is_one_int(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == 1;
}

/* T in {Pi, E, Log[r] (r rational, r > 0, r != 1), E^r (r rational != 0)}. */
static bool is_transcendental_atom(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_Pi || e->data.symbol.name == SYM_E;
    if (head_is(e, SYM_Log) && e->data.function.arg_count == 1) {
        const Expr* r = e->data.function.args[0];
        if (!is_exact_rational_atom(r) || is_one_int(r) || is_zero_int(r)) return false;
        if (r->type == EXPR_INTEGER) return r->data.integer > 0;
        if (r->type == EXPR_BIGINT) return mpz_sgn(r->data.bigint) > 0;
        const Expr* num = r->data.function.args[0];      /* Rational[p, q], q > 0 */
        return (num->type == EXPR_INTEGER) ? num->data.integer > 0
             : (num->type == EXPR_BIGINT && mpz_sgn(num->data.bigint) > 0);
    }
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* x = e->data.function.args[1];
        return b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_E &&
               is_exact_rational_atom(x) && !is_zero_int(x);
    }
    return false;
}

/* A factor certified non-zero and algebraic: a non-zero rational, a Complex
 * with rational parts (canonical Complex has a non-zero imaginary part), I,
 * or a power of a non-zero rational with a rational exponent. */
static bool is_certified_nonzero_algebraic(const Expr* e) {
    if (is_exact_rational_atom(e)) return !is_zero_int(e);
    if (is_complex_literal(e))
        return is_exact_rational_atom(e->data.function.args[0]) &&
               is_exact_rational_atom(e->data.function.args[1]);
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2)
        return is_exact_rational_atom(e->data.function.args[0]) &&
               !is_zero_int(e->data.function.args[0]) &&
               is_exact_rational_atom(e->data.function.args[1]);
    return false;
}

/* T^k (k a non-zero rational) or T itself. */
static bool is_transcendental_power(const Expr* e) {
    if (is_transcendental_atom(e)) return true;
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2)
        return is_transcendental_atom(e->data.function.args[0]) &&
               is_exact_rational_atom(e->data.function.args[1]) &&
               !is_zero_int(e->data.function.args[1]);
    return false;
}

/* c1 T^k: exactly one transcendental power, every other factor certified. */
static bool is_transcendental_term(const Expr* e) {
    if (is_transcendental_power(e)) return true;
    if (!head_is(e, SYM_Times)) return false;
    int nt = 0;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        const Expr* f = e->data.function.args[i];
        if (is_transcendental_power(f)) nt++;
        else if (!is_certified_nonzero_algebraic(f)) return false;
    }
    return nt == 1;
}

/* 1 = certified transcendental, 0 = algebraic, -1 = neither known. */
static int exact_constant_class(const Expr* x) {
    if (flint_qqbar_is_constant_algebraic(x)) return 0;
    if (is_transcendental_term(x)) return 1;
    if (head_is(x, SYM_Plus)) {
        int nt = 0;
        for (size_t i = 0; i < x->data.function.arg_count; i++) {
            const Expr* t = x->data.function.args[i];
            if (is_transcendental_term(t)) nt++;
            else if (!flint_qqbar_is_constant_algebraic(t)) return -1;
        }
        if (nt == 1) return 1;
    }
    return -1;
}

/* Membership of an exact constant in Algebraics / Rationals / Integers:
 * 1, 0, or -1 (undecided). */
static int exact_constant_in(const Expr* x, const char* dom) {
    if (!x || (x->type != EXPR_FUNCTION && x->type != EXPR_SYMBOL)) return -1;
    int cls = exact_constant_class(x);
    if (cls == 1) return 0;                     /* transcendental: in none */
    if (cls != 0) return -1;
    if (strcmp(dom, "Algebraics") == 0) return 1;
    Expr* c = flint_qqbar_canonical(x, QQBAR_METHOD_AUTOMATIC);
    if (!c) return -1;
    int ans;
    if (c->type == EXPR_INTEGER || c->type == EXPR_BIGINT) ans = 1;
    else if (is_rational_literal(c)) ans = strcmp(dom, "Rationals") == 0 ? 1 : 0;
    else ans = 0;                               /* canonical irrational form */
    expr_free(c);
    return ans;
}

/* Element[x, dom] decision: 1 = True, 0 = False, -1 = undetermined. Exported
 * (declared in simp_internal.h) so Refine can decide Element statements under
 * its own assumption context. */
int element_decide(const Expr* x, const char* dom, const AssumeCtx* ctx) {
    if (!x || !dom) return -1;

    /* Direct fact lookup is always safe regardless of domain. */
    if (ctx) {
        for (size_t i = 0; i < ctx->count; i++) {
            if (fact_in_domain(ctx->facts[i], x, dom)) return 1;
        }
    }

    if (strcmp(dom, "Integers") == 0) {
        if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT) return 1;
        if (x->type == EXPR_REAL) return real_is_integer(x->data.real) ? 1 : 0;
        if (is_rational_literal(x)) return 0;
        if (is_complex_literal(x)) return 0;
        if (prov_int(ctx, x)) return 1;
        {
            int r = exact_constant_in(x, dom);
            if (r >= 0) return r;
        }
        /* Element#5: an exact numeric quantity whose value is plainly not an
         * integer -- off the real axis, or a real number bounded away from
         * every integer ((-1 + 1/Pi)/2) -- is not one.  The same margin as
         * Element#4 below: a negative certificate only. */
        if (expr_is_numeric_quantity(x) && !internal_contains_inexact((Expr*)x)) {
            Expr* nv = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
                           (Expr*[]){ expr_copy((Expr*)x) }, 1));
            bool off = false;
            double dre = NAN, dim = 0.0;
            if (nv && nv->type == EXPR_REAL) dre = nv->data.real;
            else if (nv && head_is(nv, SYM_Complex) && nv->data.function.arg_count == 2) {
                const Expr* re = nv->data.function.args[0];
                const Expr* im = nv->data.function.args[1];
                dre = re->type == EXPR_REAL ? re->data.real
                    : re->type == EXPR_INTEGER ? (double)re->data.integer : NAN;
                dim = im->type == EXPR_REAL ? im->data.real
                    : im->type == EXPR_INTEGER ? (double)im->data.integer : NAN;
            }
            if (isfinite(dre) && isfinite(dim)) {
                double tol = 1e-8 * (1.0 + fabs(dre));
                off = fabs(dim) > tol || fabs(dre - nearbyint(dre)) > tol;
            }
            if (nv) expr_free(nv);
            if (off) return 0;
        }
        return -1;
    }

    if (strcmp(dom, "Rationals") == 0) {
        if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT) return 1;
        if (is_rational_literal(x)) return 1;
        if (x->type == EXPR_REAL) return 1;             /* every double is dyadic */
        if (is_complex_literal(x)) return 0;
        if (prov_int(ctx, x)) return 1;
        return exact_constant_in(x, dom);
    }

    if (strcmp(dom, "Algebraics") == 0) {
        if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT) return 1;
        if (is_rational_literal(x)) return 1;
        if (x->type == EXPR_REAL) return 1;
        if (is_complex_literal(x)) return 1;            /* canonical Complex parts are rational */
        if (prov_int(ctx, x)) return 1;
        return exact_constant_in(x, dom);
    }

    if (strcmp(dom, "Reals") == 0) {
        if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT || x->type == EXPR_REAL) return 1;
        if (is_rational_literal(x)) return 1;
        if (is_complex_literal(x)) {
            /* canonical Complex always carries a non-zero imaginary part */
            Expr* im = x->data.function.args[1];
            if (im->type == EXPR_INTEGER && im->data.integer == 0) return 1;
            return 0;
        }
        if (prov_re(ctx, x)) return 1;
        /* Element#4: an exact numeric quantity whose value is plainly off
         * the real axis (I Sqrt[2]) is not real. */
        if (expr_is_numeric_quantity(x) && !internal_contains_inexact((Expr*)x)) {
            Expr* nv = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
                           (Expr*[]){ expr_copy((Expr*)x) }, 1));
            bool off = false;
            if (nv && head_is(nv, SYM_Complex) && nv->data.function.arg_count == 2) {
                const Expr* re = nv->data.function.args[0];
                const Expr* im = nv->data.function.args[1];
                double dre = re->type == EXPR_REAL ? re->data.real
                           : re->type == EXPR_INTEGER ? (double)re->data.integer : NAN;
                double dim = im->type == EXPR_REAL ? im->data.real
                           : im->type == EXPR_INTEGER ? (double)im->data.integer : NAN;
                off = isfinite(dre) && isfinite(dim) && fabs(dim) > 1e-8 * (1.0 + fabs(dre));
            }
            if (nv) expr_free(nv);
            if (off) return 0;
        }
        return -1;
    }

    if (strcmp(dom, "Complexes") == 0) {
        if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT || x->type == EXPR_REAL) return 1;
        if (is_rational_literal(x)) return 1;
        if (is_complex_literal(x)) return 1;
        if (prov_re(ctx, x)) return 1;
        return -1;
    }

    if (strcmp(dom, "Booleans") == 0) {
        if (x->type == EXPR_SYMBOL) {
            if (x->data.symbol.name == SYM_True)  return 1;
            if (x->data.symbol.name == SYM_False) return 1;
        }
        /* Element#2: a number or a string is not a truth value. */
        if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT || x->type == EXPR_REAL ||
            x->type == EXPR_STRING || is_rational_literal(x) || is_complex_literal(x))
            return 0;
        return -1;
    }

    /* Element#2: a non-integer number is neither prime nor composite, and the
     * composites are the integers n >= 4 that are not prime (0, 1 and the
     * negatives are not). */
    if ((strcmp(dom, "Primes") == 0 || strcmp(dom, "Composites") == 0) &&
        (x->type == EXPR_REAL || is_rational_literal(x) || is_complex_literal(x)))
        return 0;
    if (strcmp(dom, "Composites") == 0 && x->type == EXPR_INTEGER && x->data.integer < 2)
        return 0;

    /* Element#5: the sign-restricted integer domains. */
    if (strcmp(dom, "PositiveIntegers") == 0 || strcmp(dom, "NonNegativeIntegers") == 0 ||
        strcmp(dom, "NegativeIntegers") == 0 || strcmp(dom, "NonPositiveIntegers") == 0) {
        int in_z = element_decide(x, "Integers", ctx);
        if (in_z == 0) return 0;
        int sg = 2;   /* unknown */
        if (x->type == EXPR_INTEGER) sg = x->data.integer > 0 ? 1 : x->data.integer < 0 ? -1 : 0;
        else if (x->type == EXPR_BIGINT) sg = mpz_sgn(x->data.bigint);
        else if (prov_pos(ctx, x)) sg = 1;
        else if (prov_neg(ctx, x)) sg = -1;
        bool want_pos = strcmp(dom, "PositiveIntegers") == 0;
        bool want_neg = strcmp(dom, "NegativeIntegers") == 0;
        if (sg == 2) {
            /* the sign alone can still exclude */
            if (strcmp(dom, "PositiveIntegers") == 0 && prov_np(ctx, x)) return 0;
            if (strcmp(dom, "NonNegativeIntegers") == 0 && prov_neg(ctx, x)) return 0;
            if (strcmp(dom, "NegativeIntegers") == 0 && prov_nn(ctx, x)) return 0;
            if (strcmp(dom, "NonPositiveIntegers") == 0 && prov_pos(ctx, x)) return 0;
            return -1;
        }
        bool ok_sign = want_pos ? sg > 0
                     : want_neg ? sg < 0
                     : strcmp(dom, "NonNegativeIntegers") == 0 ? sg >= 0 : sg <= 0;
        if (!ok_sign) return 0;
        return in_z == 1 ? 1 : -1;
    }

    if (strcmp(dom, "Primes") == 0) {
        if (x->type == EXPR_INTEGER || x->type == EXPR_BIGINT) {
            Expr* primeq = call_unary_copy("PrimeQ", x);
            int ans = -1;
            if (primeq && primeq->type == EXPR_SYMBOL) {
                if (primeq->data.symbol.name == SYM_True) ans = 1;
                if (primeq->data.symbol.name == SYM_False) ans = 0;
            }
            if (primeq) expr_free(primeq);
            return ans;
        }
        return -1;
    }

    if (strcmp(dom, "Composites") == 0) {
        if ((x->type == EXPR_INTEGER && x->data.integer >= 2) || x->type == EXPR_BIGINT) {
            Expr* primeq = call_unary_copy("PrimeQ", x);
            int ans = -1;
            if (primeq && primeq->type == EXPR_SYMBOL) {
                if (primeq->data.symbol.name == SYM_True) ans = 0;
                if (primeq->data.symbol.name == SYM_False) ans = 1;
            }
            if (primeq) expr_free(primeq);
            return ans;
        }
        return -1;
    }

    /* Sign domains as *queried* membership, decided by the sign provers (which
     * already fold numeric literals and assumption facts). Positive excludes 0;
     * a provably nonpositive x is therefore definitely not Positive, etc. */
    if (strcmp(dom, "Positive") == 0) {
        if (prov_pos(ctx, x)) return 1;
        if (prov_np(ctx, x))  return 0;   /* x <= 0 => not positive */
        return -1;
    }
    if (strcmp(dom, "Negative") == 0) {
        if (prov_neg(ctx, x)) return 1;
        if (prov_nn(ctx, x))  return 0;   /* x >= 0 => not negative */
        return -1;
    }
    if (strcmp(dom, "NonNegative") == 0) {
        if (prov_nn(ctx, x))  return 1;
        if (prov_neg(ctx, x)) return 0;   /* x < 0 => not nonnegative */
        return -1;
    }
    if (strcmp(dom, "NonPositive") == 0) {
        if (prov_np(ctx, x))  return 1;
        if (prov_pos(ctx, x)) return 0;   /* x > 0 => not nonpositive */
        return -1;
    }

    return -1;
}

Expr* builtin_element(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 2) return NULL;

    Expr* x   = res->data.function.args[0];
    Expr* dom = res->data.function.args[1];

    /* Element[{x1, x2, ...}, dom] and Element[x1|x2|..., dom] are both
     * shorthand for the conjunction Element[x1, dom] && ... && Element[xN, dom].
     * We collapse to a single True/False only when every component decides;
     * otherwise we leave the original Element[{...}, dom] / Element[x|y, dom]
     * in place so downstream consumers (Simplify's AssumeCtx; see ctx_walk in
     * simp_assume.c) can still treat it as a multi-variable real/integer/...
     * assumption.
     *
     * Threading to a `List` of Element calls (the old behaviour) was
     * incorrect: a list of partial Element facts in the assumption position
     * would cause threading to split the joint assumption into per-variable
     * Simplify runs that each only see one of the facts. */
    if (x->type == EXPR_FUNCTION && x->data.function.head &&
        x->data.function.head->type == EXPR_SYMBOL &&
        (x->data.function.head->data.symbol.name == SYM_List ||
         x->data.function.head->data.symbol.name == SYM_Alternatives)) {
        size_t n = x->data.function.arg_count;
        bool all_true = (n > 0);
        bool any_false = false;
        for (size_t i = 0; i < n; i++) {
            Expr* sub_args[2] = { expr_copy(x->data.function.args[i]), expr_copy(dom) };
            Expr* call = expr_new_function(expr_new_symbol(SYM_Element), sub_args, 2);
            Expr* sub = evaluate(call);
            expr_free(call);
            if (sub && sub->type == EXPR_SYMBOL) {
                if (sub->data.symbol.name == SYM_True) {
                    /* keep all_true */
                } else if (sub->data.symbol.name == SYM_False) {
                    any_false = true;
                    all_true = false;
                } else {
                    all_true = false;
                }
            } else {
                all_true = false;
            }
            if (sub) expr_free(sub);
            if (any_false) break;
        }
        if (any_false) return expr_new_symbol(SYM_False);
        if (all_true)  return expr_new_symbol(SYM_True);
        return NULL;
    }

    if (dom->type != EXPR_SYMBOL) return NULL;
    const char* d = dom->data.symbol.name;

    /* An infinity is not a number of any numeric domain (audit Element#3,
     * NotElement#3): Infinity, -Infinity, I Infinity, ComplexInfinity. */
    if ((d == SYM_Reals || d == SYM_Complexes || d == SYM_Integers ||
         d == SYM_Rationals || d == SYM_Algebraics || d == SYM_Primes) &&
        infinity_direction(x, NULL) != INF_DIR_NONE)
        return expr_new_symbol(SYM_False);

    /* An approximate number is not an integer, rational, prime or algebraic
     * number: Element[2., Integers] is False, as in the reference (audit
     * Element#1).  Only at the user-facing head -- element_decide is also
     * the assumption engine's, which reads facts about exact quantities. */
    if ((d == SYM_Integers || d == SYM_Rationals || d == SYM_Algebraics || d == SYM_Primes) &&
        expr_is_numeric_like(x) && arg_is_inexact(x))
        return expr_new_symbol(SYM_False);

    /* Build context from current $Assumptions. */
    Expr* dollar = read_dollar_assumptions();
    AssumeCtx* ctx = assume_ctx_from_expr(dollar);
    expr_free(dollar);

    int decision = element_decide(x, d, ctx);
    assume_ctx_free(ctx);

    if (decision == 1)  return expr_new_symbol(SYM_True);
    if (decision == 0)  return expr_new_symbol(SYM_False);
    return NULL;
}

static Expr* combine_with_and(Expr* a, Expr* b) {
    /* Both inputs owned and consumed. */
    Expr* args[2] = { a, b };
    Expr* call = expr_new_function(expr_new_symbol(SYM_And), args, 2);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* ----------------------------------------------------------------------- */
/* Equation / inequality rebalancing                                       */
/*                                                                         */
/* For a binary relation `lhs OP rhs`, compute d = lhs - rhs as an         */
/* evaluated Plus, then rewrite as `pos OP neg` after dividing through by  */
/* the GCD of integer coefficients. Negative-coefficient terms move to    */
/* the opposite side. The result is correctness-preserving for both       */
/* equality and ordering relations (we never multiply or divide by a      */
/* negative quantity, only the positive integer GCD).                     */
/* ----------------------------------------------------------------------- */

bool simp_eq_head_sym(const Expr* e, const char* name) {
    return head_is(e, intern_symbol(name));
}

/* Decompose a Plus term into integer-coefficient * rest. Returns false
 * for terms whose leading numeric factor isn't an int64 (Real, BigInt,
 * Rational), which signals the caller to skip rebalancing -- mixing in
 * those would risk losing precision or introducing fractions. */
static bool simp_plus_term_int_coeff(const Expr* term, int64_t* coef,
                                     Expr** rest_out) {
    if (term->type == EXPR_INTEGER) {
        *coef = term->data.integer;
        *rest_out = expr_new_integer(1);
        return true;
    }
    if (term->type == EXPR_BIGINT || term->type == EXPR_REAL) return false;

    if (simp_eq_head_sym(term, "Times") &&
        term->data.function.arg_count >= 1) {
        const Expr* a0 = term->data.function.args[0];
        if (a0->type == EXPR_INTEGER) {
            *coef = a0->data.integer;
            size_t n = term->data.function.arg_count;
            if (n == 2) {
                *rest_out = expr_copy(term->data.function.args[1]);
            } else {
                Expr** args = (Expr**)calloc(n - 1, sizeof(Expr*));
                for (size_t i = 1; i < n; i++) {
                    args[i - 1] = expr_copy(term->data.function.args[i]);
                }
                *rest_out = expr_new_function(
                    expr_new_symbol(SYM_Times), args, n - 1);
                free(args);
            }
            return true;
        }
        if (a0->type == EXPR_BIGINT || a0->type == EXPR_REAL) return false;
        if (simp_eq_head_sym(a0, "Rational")) return false;
    }

    /* Generic term: implicit coefficient 1, rest = term. */
    *coef = 1;
    *rest_out = expr_copy((Expr*)term);
    return true;
}

/* Build `c * rest`, dropping a coefficient of 1 and Times wrappers when
 * rest = 1. Takes ownership of `rest`. */
static Expr* simp_make_term(int64_t c, Expr* rest) {
    if (rest->type == EXPR_INTEGER && rest->data.integer == 1) {
        expr_free(rest);
        return expr_new_integer(c);
    }
    if (c == 1) return rest;
    /* Flatten into existing Times; otherwise wrap. */
    if (simp_eq_head_sym(rest, "Times")) {
        size_t n = rest->data.function.arg_count;
        Expr** args = (Expr**)calloc(n + 1, sizeof(Expr*));
        args[0] = expr_new_integer(c);
        for (size_t i = 0; i < n; i++) {
            args[i + 1] = expr_copy(rest->data.function.args[i]);
        }
        Expr* out = expr_new_function(
            expr_new_symbol(SYM_Times), args, n + 1);
        free(args);
        expr_free(rest);
        return out;
    }
    Expr* args[2] = { expr_new_integer(c), rest };
    return expr_new_function(expr_new_symbol(SYM_Times), args, 2);
}

/* Returns NULL when no rebalanced form is produced (non-int64 coeffs,
 * fully symbolic d, or d = 0). The caller compares scores. */
static Expr* simp_try_rebalance_relation(const Expr* relation) {
    if (!relation || relation->type != EXPR_FUNCTION) return NULL;
    if (relation->data.function.arg_count != 2) return NULL;
    const Expr* h = relation->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return NULL;
    const char* hn = h->data.symbol.name;
    bool ok = (hn == SYM_Equal ||
               hn == SYM_Unequal ||
               hn == SYM_Less ||
               hn == SYM_LessEqual ||
               hn == SYM_Greater ||
               hn == SYM_GreaterEqual);
    if (!ok) return NULL;

    /* d = lhs - rhs, evaluated. */
    Expr* neg_args[2] = {
        expr_new_integer(-1),
        expr_copy(relation->data.function.args[1])
    };
    Expr* neg_rhs = expr_new_function(
        expr_new_symbol(SYM_Times), neg_args, 2);
    Expr* d_args[2] = {
        expr_copy(relation->data.function.args[0]),
        neg_rhs
    };
    Expr* d_call = expr_new_function(
        expr_new_symbol(SYM_Plus), d_args, 2);
    Expr* d_sum = eval_and_free(d_call);
    /* Expand so Times[2, Plus[...]] partitions term-by-term. The threaded
     * input may already have collected common factors via Collect, which
     * defeats coefficient-level rebalancing. */
    Expr* exp_args[1] = { d_sum };
    Expr* d_exp_call = expr_new_function(
        expr_new_symbol(SYM_Expand), exp_args, 1);
    Expr* d = eval_and_free(d_exp_call);

    Expr* d_singleton[1];
    Expr** terms;
    size_t n;
    if (simp_eq_head_sym(d, "Plus")) {
        n = d->data.function.arg_count;
        terms = d->data.function.args;
    } else {
        d_singleton[0] = d;
        terms = d_singleton;
        n = 1;
    }
    if (n == 0) { expr_free(d); return NULL; }

    /* Extract integer coefficients. Bail on non-int64. */
    int64_t* coefs = (int64_t*)calloc(n, sizeof(int64_t));
    Expr** rests = (Expr**)calloc(n, sizeof(Expr*));
    bool ok2 = true;
    for (size_t i = 0; i < n; i++) {
        if (!simp_plus_term_int_coeff(terms[i], &coefs[i], &rests[i])) {
            ok2 = false;
            for (size_t j = 0; j < i; j++) expr_free(rests[j]);
            break;
        }
    }
    if (!ok2) {
        free(coefs);
        free(rests);
        expr_free(d);
        return NULL;
    }

    /* GCD of |coefs|. */
    int64_t g = 0;
    for (size_t i = 0; i < n; i++) {
        int64_t c = coefs[i];
        if (c == INT64_MIN) { g = 1; break; }
        if (c < 0) c = -c;
        g = (g == 0) ? c : gcd(g, c);
    }
    if (g == 0) g = 1;

    /* Polarity: pick the first non-constant term's coefficient sign so the
     * leading variable term ends up positive after dividing through. This
     * turns `-2 x == 4` into `x == -2` rather than `0 == x + 2`. For strict
     * inequalities (Less, Greater) a negative divisor flips the operator;
     * the non-strict and equality forms are direction-symmetric. */
    int64_t divisor = g;
    bool flipped = false;
    for (size_t i = 0; i < n; i++) {
        bool is_const = (rests[i]->type == EXPR_INTEGER &&
                         rests[i]->data.integer == 1);
        if (!is_const) {
            if (coefs[i] < 0) { divisor = -g; flipped = true; }
            break;
        }
    }
    for (size_t i = 0; i < n; i++) coefs[i] /= divisor;

    const char* out_head = hn;
    if (flipped) {
        if      (hn == SYM_Less)         out_head = "Greater";
        else if (hn == SYM_Greater)      out_head = "Less";
        else if (hn == SYM_LessEqual)    out_head = "GreaterEqual";
        else if (hn == SYM_GreaterEqual) out_head = "LessEqual";
    }

    /* Build LHS from positive-coef variable terms, RHS from
     * negated-negative-coef variable terms plus the negated constant. */
    Expr** pos = (Expr**)calloc(n, sizeof(Expr*));
    Expr** neg = (Expr**)calloc(n, sizeof(Expr*));
    size_t pn = 0, nn = 0;
    int64_t const_sum = 0;       /* moves to RHS as -const_sum */
    bool const_overflow = false; /* on overflow, fall back to a Plus term */
    Expr** const_terms = (Expr**)calloc(n, sizeof(Expr*));
    size_t cn = 0;
    for (size_t i = 0; i < n; i++) {
        bool is_const = (rests[i]->type == EXPR_INTEGER &&
                         rests[i]->data.integer == 1);
        if (is_const) {
            int64_t c = coefs[i];
            /* Track sum but guard against int64 overflow. */
            int64_t sum;
            if (!const_overflow &&
                ((c > 0 && const_sum > INT64_MAX - c) ||
                 (c < 0 && const_sum < INT64_MIN - c))) {
                const_overflow = true;
            }
            if (!const_overflow) {
                sum = const_sum + c;
                const_sum = sum;
            }
            /* Always keep the term in case we hit overflow later. */
            const_terms[cn++] = simp_make_term(c, rests[i]);
        } else {
            if (coefs[i] > 0) {
                pos[pn++] = simp_make_term(coefs[i], rests[i]);
            } else if (coefs[i] < 0) {
                neg[nn++] = simp_make_term(-coefs[i], rests[i]);
            } else {
                expr_free(rests[i]);
            }
        }
    }

    Expr* new_lhs;
    if (pn == 0)      new_lhs = expr_new_integer(0);
    else if (pn == 1) new_lhs = pos[0];
    else              new_lhs = expr_new_function(
                          expr_new_symbol(SYM_Plus), pos, pn);

    /* RHS = (negated negative-coef vars) + (-const). */
    size_t total_rhs = nn + cn;
    Expr* new_rhs;
    if (total_rhs == 0) {
        new_rhs = expr_new_integer(0);
        for (size_t i = 0; i < cn; i++) expr_free(const_terms[i]);
    } else {
        Expr** rhs_terms = (Expr**)calloc(total_rhs, sizeof(Expr*));
        size_t rt = 0;
        for (size_t i = 0; i < nn; i++) rhs_terms[rt++] = neg[i];
        if (!const_overflow) {
            /* Single integer for the constant: -const_sum (zero is fine). */
            for (size_t i = 0; i < cn; i++) expr_free(const_terms[i]);
            if (const_sum != 0 || rt == 0) {
                /* Build -const_sum, watching INT64_MIN. */
                int64_t neg_const = (const_sum == INT64_MIN)
                                        ? INT64_MAX  /* impossible in practice */
                                        : -const_sum;
                rhs_terms[rt++] = expr_new_integer(neg_const);
            }
        } else {
            /* Overflow path: keep each constant term, negated. */
            for (size_t i = 0; i < cn; i++) {
                /* Negate the leading coefficient. */
                if (const_terms[i]->type == EXPR_INTEGER) {
                    /* Replace, don't mutate: the integer atom may be
                     * shared (M3 atom-sharing). */
                    int64_t v = -const_terms[i]->data.integer;
                    expr_free(const_terms[i]);
                    rhs_terms[rt++] = expr_new_integer(v);
                } else {
                    /* Wrap in Times[-1, ...]. */
                    Expr* args[2] = { expr_new_integer(-1), const_terms[i] };
                    rhs_terms[rt++] = expr_new_function(
                        expr_new_symbol(SYM_Times), args, 2);
                }
            }
        }
        if (rt == 0) {
            new_rhs = expr_new_integer(0);
            free(rhs_terms);
        } else if (rt == 1) {
            new_rhs = rhs_terms[0];
            free(rhs_terms);
        } else {
            new_rhs = expr_new_function(
                expr_new_symbol(SYM_Plus), rhs_terms, rt);
            free(rhs_terms);
        }
    }

    free(const_terms);
    free(pos);
    free(neg);
    free(coefs);
    free(rests);
    expr_free(d);

    /* Re-evaluate each side so canonical ordering / Plus flattening kicks in. */
    Expr* lhs_e = eval_and_free(new_lhs);
    Expr* rhs_e = eval_and_free(new_rhs);

    Expr* rel_args[2] = { lhs_e, rhs_e };
    Expr* out = expr_new_function(
        expr_new_symbol(out_head), rel_args, 2);
    Expr* out_eval = eval_and_free(out);
    return out_eval;
}

/* Thread Simplify over the elements of a List, deciding numeric contagion
 * independently per element. Numeric inexactness must not cross a List
 * boundary: an exact element that merely shares a list with an inexact
 * sibling stays exact (WL: `{1., 1} // Simplify` === `{1., 1}`). The blanket
 * rationalise-then-numericalise path (see builtin_simplify below) would
 * otherwise numericalise the whole result tree, turning every exact number
 * in the list inexact. Trailing options / assumptions are preserved on each
 * per-element call; nested lists (e.g. matrices) are handled by the
 * recursive re-entry through the evaluator. */
static Expr* simplify_thread_list(Expr* res) {
    Expr*  list = res->data.function.args[0];
    size_t n    = list->data.function.arg_count;
    size_t argc = res->data.function.arg_count;

    Expr** out = (n > 0) ? (Expr**)malloc(n * sizeof(Expr*)) : NULL;
    for (size_t i = 0; i < n; i++) {
        /* Build Simplify[el_i, opts...] and evaluate it. Re-entry lets each
         * element take the inexact-or-exact branch on its own merits. */
        Expr** call_args = (Expr**)malloc(argc * sizeof(Expr*));
        call_args[0] = expr_copy(list->data.function.args[i]);
        for (size_t j = 1; j < argc; j++)
            call_args[j] = expr_copy(res->data.function.args[j]);
        Expr* call = expr_new_function(expr_new_symbol(SYM_Simplify),
                                       call_args, argc);
        free(call_args);
        out[i] = eval_and_free(call);
    }

    Expr* result = expr_new_function(expr_new_symbol(SYM_List), out, n);
    if (out) free(out);
    return result;
}

/* True iff some Power[base, Rational[p, q]] (q >= 2) in `e` has a *compound*
 * polynomial base -- base is a function whose head is not Rational/Complex
 * (e.g. Sqrt[6 + x^2]). That is a radicand the radical-fraction polish's
 * Factor call can actually expose. It deliberately EXCLUDES bare-symbol or
 * integer radicands like Sqrt[u] or Sqrt[6]: Factor cannot help there, and
 * over algebraically-dependent generators such as Sqrt[u] and u it would
 * hand poly_gcd_internal a degenerate pseudo-remainder sequence. Paired with
 * simp_has_rational_root as the polish gate below. */
static bool has_compound_radicand(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* head = e->data.function.head;
    size_t argc = e->data.function.arg_count;
    if (head && head->type == EXPR_SYMBOL && head->data.symbol.name == SYM_Power
        && argc == 2) {
        const Expr* base = e->data.function.args[0];
        const Expr* exp  = e->data.function.args[1];
        if (exp->type == EXPR_FUNCTION && exp->data.function.head
            && exp->data.function.head->type == EXPR_SYMBOL
            && exp->data.function.head->data.symbol.name == SYM_Rational
            && exp->data.function.arg_count == 2) {
            const Expr* qq = exp->data.function.args[1];
            if (qq->type == EXPR_INTEGER && qq->data.integer >= 2
                && base->type == EXPR_FUNCTION && base->data.function.head
                && base->data.function.head->type == EXPR_SYMBOL
                && base->data.function.head->data.symbol.name != SYM_Rational
                && base->data.function.head->data.symbol.name != SYM_Complex) {
                return true;
            }
        }
    }
    for (size_t i = 0; i < argc; i++) {
        if (has_compound_radicand(e->data.function.args[i])) return true;
    }
    return false;
}

/* Parse a TimeConstraint option value into a per-subexpression budget in
 * seconds. Accepts a machine-real number (Integer/Real/BigInt/Rational),
 * Infinity / DirectedInfinity[1] (-> no limit), and a list {tLoc, ...} whose
 * first element is the per-subexpression budget (matching FullSimplify's tLoc).
 * Anything else, or a non-positive value, yields HUGE_VAL == "no limit" so the
 * default path stays inert. The WHOLE-CALL cap is parsed separately by
 * simp_parse_total_budget. */
static double simp_parse_time_budget(const Expr* e) {
    if (!e) return HUGE_VAL;
    if (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity)
        return HUGE_VAL;
    if (e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_DirectedInfinity) return HUGE_VAL;   /* +Infinity */
        if (h == SYM_List && e->data.function.arg_count >= 1)
            return simp_parse_time_budget(e->data.function.args[0]);
    }
    double v;
    if (common_machine_real_value(e, &v) && v > 0.0) return v;
    return HUGE_VAL;
}

/* Parse a TimeConstraint option value into a WHOLE-CALL budget in seconds
 * (HUGE_VAL == no cap). This bounds the entire Simplify call, closing the gap
 * where a user-set budget was previously ignored on the SHAPE_RATIONAL
 * dispatch path and during bottom-up descent.
 *   scalar t          -> t          (the intuitive "bound the call to ~t")
 *   {tLoc, tTot, ...}  -> tTot       (power-user form; matches FullSimplify)
 *   {t}                -> t          (single-element list, treated like scalar)
 *   Infinity           -> HUGE_VAL   (no cap, the default)
 * Keeping the scalar form as a whole-call cap is the Mathematica-aligned
 * reading and what makes "guarantee termination" hold for a user-set budget. */
static double simp_parse_total_budget(const Expr* e) {
    if (!e) return HUGE_VAL;
    if (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity)
        return HUGE_VAL;
    if (e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_DirectedInfinity) return HUGE_VAL;   /* +Infinity */
        if (h == SYM_List && e->data.function.arg_count >= 1) {
            size_t idx = e->data.function.arg_count >= 2 ? 1 : 0;
            return simp_parse_total_budget(e->data.function.args[idx]);
        }
    }
    double v;
    if (common_machine_real_value(e, &v) && v > 0.0) return v;
    return HUGE_VAL;
}

/* ----------------------------------------------------------------------- */
/* Inverse-trig rational-angle combination zero test (Machin-like)          */
/* ----------------------------------------------------------------------- */

typedef enum { IA_ATAN, IA_ASIN, IA_ACOS } IAKind;

/* Build e^{i * invtrig[a]} as an UNEVALUATED constant-algebraic Expr (so the
 * Complex[0,1] and Sqrt structure survives for to_qqbar):
 *   e^{i ArcTan a} = (1 + i a) / Sqrt[1 + a^2]
 *   e^{i ArcSin a} = Sqrt[1 - a^2] + i a
 *   e^{i ArcCos a} = a + i Sqrt[1 - a^2]
 * matching the principal branches (ArcTan,ArcSin in (-pi/2,pi/2]; ArcCos in
 * [0,pi]), so the exp product encodes the true signed angle sum. */
static Expr* ia_imag_unit(void) {
    return expr_new_function(expr_new_symbol(SYM_Complex),
             (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2);
}
static Expr* ia_sqrt_1pm_a2(const Expr* a, int plus) {
    Expr* a2 = expr_new_function(expr_new_symbol(SYM_Power),
                 (Expr*[]){ expr_copy((Expr*)a), expr_new_integer(2) }, 2);
    Expr* term = plus ? a2
        : expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_new_integer(-1), a2 }, 2);
    Expr* inside = expr_new_function(expr_new_symbol(SYM_Plus),
                     (Expr*[]){ expr_new_integer(1), term }, 2);
    return expr_new_function(expr_new_symbol(SYM_Sqrt), (Expr*[]){ inside }, 1);
}
static Expr* ia_unit_expr(IAKind k, const Expr* a) {
    if (k == IA_ATAN) {
        Expr* num = expr_new_function(expr_new_symbol(SYM_Plus),
                      (Expr*[]){ expr_new_integer(1),
                        expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ ia_imag_unit(), expr_copy((Expr*)a) }, 2) }, 2);
        Expr* invsq = expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ ia_sqrt_1pm_a2(a, 1), expr_new_integer(-1) }, 2);
        return expr_new_function(expr_new_symbol(SYM_Times),
                 (Expr*[]){ num, invsq }, 2);
    }
    if (k == IA_ASIN) {
        return expr_new_function(expr_new_symbol(SYM_Plus),
                 (Expr*[]){ ia_sqrt_1pm_a2(a, 0),
                   expr_new_function(expr_new_symbol(SYM_Times),
                     (Expr*[]){ ia_imag_unit(), expr_copy((Expr*)a) }, 2) }, 2);
    }
    /* IA_ACOS */
    return expr_new_function(expr_new_symbol(SYM_Plus),
             (Expr*[]){ expr_copy((Expr*)a),
               expr_new_function(expr_new_symbol(SYM_Times),
                 (Expr*[]){ ia_imag_unit(), ia_sqrt_1pm_a2(a, 0) }, 2) }, 2);
}

/* Split `term` into a numeric coefficient and the single non-numeric atom.
 * Returns 0 if the term has no atom or more than one. coeff is owned. */
static int ia_term_coeff_atom(const Expr* term, Expr** coeff, const Expr** atom) {
    if (term->type == EXPR_FUNCTION && term->data.function.head->type == EXPR_SYMBOL &&
        term->data.function.head->data.symbol.name == SYM_Times) {
        size_t n = term->data.function.arg_count;
        Expr* c = expr_new_integer(1);
        const Expr* at = NULL;
        for (size_t i = 0; i < n; i++) {
            const Expr* f = term->data.function.args[i];
            if (f->type == EXPR_INTEGER || f->type == EXPR_BIGINT ||
                (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
                 f->data.function.head->data.symbol.name == SYM_Rational)) {
                Expr* nc = expr_new_function(expr_new_symbol(SYM_Times),
                             (Expr*[]){ c, expr_copy((Expr*)f) }, 2);
                c = eval_and_free(nc);
            } else if (!at) {
                at = f;
            } else { expr_free(c); return 0; }   /* two non-numeric factors */
        }
        if (!at) { expr_free(c); return 0; }
        *coeff = c; *atom = at; return 1;
    }
    *coeff = expr_new_integer(1); *atom = term; return 1;
}

static int ia_is_integer(const Expr* e) {
    return e && (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT);
}

/* Returns 1 iff `e` is a Z-linear combination of ArcTan/ArcSin/ArcCos of
 * constant arguments plus a rational multiple of Pi that is identically 0.
 * EXACT certificate: e^{i e} == 1 (via the qqbar constant-algebraic engine),
 * which proves e == 0 (mod 2 Pi); a numeric screen then selects the branch
 * k = round(e / 2 Pi) and the identity holds only when k == 0.  The numeric
 * step merely disambiguates the integer multiple (a discrete choice with a
 * ~pi margin, far above double precision) -- the zero itself is certified
 * algebraically, never by sampling. */
static int simp_invtrig_combo_is_zero(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION ||
        e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_Plus) return 0;
    size_t nt = e->data.function.arg_count;

    /* W = product of e^{i * coeff * invtrig} times e^{i * piCoeff * Pi}. */
    Expr* W = expr_new_integer(1);
    Expr* piAccum = NULL;            /* sum of Pi coefficients (rational) */
    int have_invtrig = 0, ok = 1;

    for (size_t i = 0; i < nt && ok; i++) {
        Expr* coeff = NULL; const Expr* atom = NULL;
        if (!ia_term_coeff_atom(e->data.function.args[i], &coeff, &atom)) { ok = 0; break; }
        if (atom->type == EXPR_SYMBOL && atom->data.symbol.name == SYM_Pi) {
            piAccum = piAccum ? expr_new_function(expr_new_symbol(SYM_Plus),
                                  (Expr*[]){ piAccum, coeff }, 2)
                              : coeff;
            continue;
        }
        IAKind k;
        if (atom->type == EXPR_FUNCTION && atom->data.function.arg_count == 1 &&
            atom->data.function.head->type == EXPR_SYMBOL) {
            const char* h = atom->data.function.head->data.symbol.name;
            if      (h == SYM_ArcTan) k = IA_ATAN;
            else if (h == SYM_ArcSin) k = IA_ASIN;
            else if (h == SYM_ArcCos) k = IA_ACOS;
            else { expr_free(coeff); ok = 0; break; }
        } else { expr_free(coeff); ok = 0; break; }
        if (!ia_is_integer(coeff)) { expr_free(coeff); ok = 0; break; }  /* integer coeff only */
        have_invtrig = 1;
        Expr* unit = ia_unit_expr(k, atom->data.function.args[0]);
        Expr* powu = expr_new_function(expr_new_symbol(SYM_Power),
                       (Expr*[]){ unit, coeff }, 2);     /* consumes coeff */
        W = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ W, powu }, 2);
    }

    if (ok && piAccum) {
        /* e^{i piCoeff Pi} = Power[E, Times[Complex[0, piCoeff], Pi]] */
        Expr* cplx = expr_new_function(expr_new_symbol(SYM_Complex),
                       (Expr*[]){ expr_new_integer(0), piAccum }, 2);  /* consumes piAccum */
        Expr* arg = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ cplx, expr_new_symbol(SYM_Pi) }, 2);
        Expr* epi = expr_new_function(expr_new_symbol(SYM_Power),
                      (Expr*[]){ expr_new_symbol(SYM_E), arg }, 2);
        W = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ W, epi }, 2);
        piAccum = NULL;
    } else if (piAccum) {
        expr_free(piAccum); piAccum = NULL;
    }

    if (!ok || !have_invtrig) { expr_free(W); return 0; }

    /* Exact: reduce W over the algebraic numbers; identity needs W == 1. */
    int proven = 0;
    Expr* Wval = flint_qqbar_canonical(W, QQBAR_METHOD_AUTOMATIC);
    expr_free(W);
    if (Wval) {
        int is_one = (Wval->type == EXPR_INTEGER && Wval->data.integer == 1);
        expr_free(Wval);
        if (is_one) {
            /* Branch selection: e == 2 Pi k; keep only k == 0.  N[e] has error
             * ~1e-15 << pi, so round(N[e]/2pi) is the exact k. */
            Expr* nv = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
                         (Expr*[]){ expr_copy((Expr*)e) }, 1));
            double v;
            if (nv && common_machine_real_value(nv, &v)) {
                double twopi = 2.0 * acos(-1.0);
                double kf = v / twopi;
                long k = (long)(kf < 0 ? kf - 0.5 : kf + 0.5);   /* round */
                if (k == 0 && (v > -0.5 && v < 0.5)) proven = 1;
            }
            if (nv) expr_free(nv);
        }
    }
    return proven;
}

typedef enum { IH_ASINH, IH_ACOSH, IH_ATANH } IHKind;

/* Build e^{ArcHyp[a]} as an UNEVALUATED constant-algebraic Expr (real, for real
 * a in the function's domain):
 *   e^{ArcSinh a} = a + Sqrt[1 + a^2]
 *   e^{ArcCosh a} = a + Sqrt[a^2 - 1]        (a >= 1)
 *   e^{ArcTanh a} = Sqrt[1 + a] / Sqrt[1 - a]  (|a| < 1)
 * Since exp is strictly monotonic on R, a real combination c = sum ck ArcHyp[ak]
 * is 0 iff e^c = 1 -- NO branch screen needed (unlike the circular case). */
static Expr* ih_unit_expr(IHKind k, const Expr* a) {
    if (k == IH_ASINH)
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
            (Expr*[]){ expr_copy((Expr*)a), ia_sqrt_1pm_a2(a, 1) }, 2));
    if (k == IH_ACOSH) {
        Expr* a2m1 = expr_new_function(expr_new_symbol(SYM_Plus),
            (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ expr_copy((Expr*)a), expr_new_integer(2) }, 2),
                       expr_new_integer(-1) }, 2);
        Expr* sq = expr_new_function(expr_new_symbol(SYM_Sqrt), (Expr*[]){ a2m1 }, 1);
        return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
            (Expr*[]){ expr_copy((Expr*)a), sq }, 2));
    }
    /* IH_ATANH: Sqrt[1+a] * Sqrt[1-a]^(-1) */
    Expr* num = expr_new_function(expr_new_symbol(SYM_Sqrt),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_new_integer(1), expr_copy((Expr*)a) }, 2) }, 1);
    Expr* den = expr_new_function(expr_new_symbol(SYM_Sqrt),
        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_new_integer(1),
                      expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)a) }, 2) }, 2) }, 1);
    Expr* deninv = expr_new_function(expr_new_symbol(SYM_Power),
        (Expr*[]){ den, expr_new_integer(-1) }, 2);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ num, deninv }, 2));
}

/* Numeric domain screen: the argument `a` (a constant) lies in ArcHyp's real
 * domain (ArcCosh: a>=1; ArcTanh: -1<a<1; ArcSinh: all).  A discrete check with
 * margin -- it only confirms we are on the real branch (so e^c=1 <=> c=0); the
 * zero itself is certified algebraically. */
static int ih_arg_in_domain(IHKind k, const Expr* a) {
    if (k == IH_ASINH) return 1;
    Expr* nv = eval_and_free(expr_new_function(expr_new_symbol(SYM_N),
                   (Expr*[]){ expr_copy((Expr*)a) }, 1));
    double v; int ok = 0;
    if (nv && common_machine_real_value(nv, &v)) {
        if (k == IH_ACOSH) ok = (v >= 1.0 - 1e-9);
        else /* IH_ATANH */ ok = (v > -1.0 + 1e-9 && v < 1.0 - 1e-9);
    }
    if (nv) expr_free(nv);
    return ok;
}

/* Returns 1 iff `e` is a Z-combination of ArcSinh/ArcCosh/ArcTanh of constant
 * (real, in-domain) arguments that is identically 0.  EXACT: e^e == 1 over the
 * algebraic numbers (exp injective on R, so no branch ambiguity). */
static int simp_invhyp_combo_is_zero(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION ||
        e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_Plus) return 0;
    size_t nt = e->data.function.arg_count;
    Expr* W = expr_new_integer(1);
    int have = 0, ok = 1;
    for (size_t i = 0; i < nt && ok; i++) {
        Expr* coeff = NULL; const Expr* atom = NULL;
        if (!ia_term_coeff_atom(e->data.function.args[i], &coeff, &atom)) { ok = 0; break; }
        IHKind k;
        if (atom->type == EXPR_FUNCTION && atom->data.function.arg_count == 1 &&
            atom->data.function.head->type == EXPR_SYMBOL) {
            const char* h = atom->data.function.head->data.symbol.name;
            if      (h == SYM_ArcSinh) k = IH_ASINH;
            else if (h == SYM_ArcCosh) k = IH_ACOSH;
            else if (h == SYM_ArcTanh) k = IH_ATANH;
            else { expr_free(coeff); ok = 0; break; }
        } else { expr_free(coeff); ok = 0; break; }
        if (!ia_is_integer(coeff) || !ih_arg_in_domain(k, atom->data.function.args[0])) {
            expr_free(coeff); ok = 0; break;
        }
        have = 1;
        Expr* unit = ih_unit_expr(k, atom->data.function.args[0]);
        Expr* powu = expr_new_function(expr_new_symbol(SYM_Power),
                       (Expr*[]){ unit, coeff }, 2);
        W = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ W, powu }, 2);
    }
    if (!ok || !have) { expr_free(W); return 0; }
    int proven = 0;
    Expr* Wval = flint_qqbar_canonical(W, QQBAR_METHOD_AUTOMATIC);
    expr_free(W);
    if (Wval) {
        proven = (Wval->type == EXPR_INTEGER && Wval->data.integer == 1);
        expr_free(Wval);
    }
    return proven;
}

/* Dispatcher: a constant inverse-function combination is zero (circular via
 * the e^{i e}==1 certifier, hyperbolic via e^e==1). */
/* True iff some Times in e has a Plus factor: a constant multiple of a sum
 * that the term-by-term deciders below read as ONE opaque term. */
static bool simp_has_times_over_plus(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Times))
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (head_is(e->data.function.args[i], SYM_Plus)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (simp_has_times_over_plus(e->data.function.args[i])) return true;
    return false;
}

static int simp_invfn_combo_is_zero(const Expr* e) {
    if (simp_invtrig_combo_is_zero(e) || simp_invhyp_combo_is_zero(e)) return 1;
    /* The deciders read a Z-combination term by term, so a constant factor
     * over a sum -- 2 (ArcTan[1/2] + ArcTan[2]) - Pi -- hid its atoms inside
     * one term and the addition identity never fired.  Distribute and retry
     * (Expand of a constant combination only multiplies out coefficients). */
    if (simp_has_times_over_plus(e)) {
        Expr* x = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                                                  (Expr*[]){ expr_copy((Expr*)e) }, 1));
        int z = x && !expr_eq(x, e) && x->type == EXPR_FUNCTION &&
                (simp_invtrig_combo_is_zero(x) || simp_invhyp_combo_is_zero(x));
        if (x) expr_free(x);
        return z;
    }
    return 0;
}

/* ----------------------------------------------------------------------- */
/* Phase 2: region-identity engine (derivative-constancy on a box)          */
/* ----------------------------------------------------------------------- */
/*
 * Proves f(x1..xn) == 0 on the assumption region R, for f a combination of
 * inverse trig/hyperbolic functions (the addition identities), by the theorem:
 * if R is connected, f is continuous on R, grad f == 0 on R, and f(p)=0 for one
 * p in R, then f == 0 on R.  Each hypothesis is discharged SOUNDLY:
 *   - R connected: require R to be a BOX (every assumption constrains a single
 *     variable) -- convex, hence connected;
 *   - grad f == 0: each partial D[f,xi] is proven 0 by the exact Simplify zero
 *     machinery (no sampling);
 *   - f continuous on R: each inverse-function subterm's argument is verified by
 *     Reduce/CAD entailment to stay in that function's real continuity domain
 *     throughout R, so no branch cut is crossed;
 *   - f(p)=0: a sample point p in R (FindInstance) yields a CONSTANT combination
 *     certified 0 exactly by simp_invfn_combo_is_zero.
 * Declines (0) on any failure; the result is never certified by sampling. */

static const char* region_inv_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 1 ||
        !e->data.function.head || e->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_ArcTan||h == SYM_ArcSin||h == SYM_ArcCos||
        h == SYM_ArcCot||h == SYM_ArcSinh||h == SYM_ArcCosh||
        h == SYM_ArcTanh||h == SYM_ArcCoth) return h;
    return NULL;
}
static void region_vars(const Expr* e, const Expr*** v, size_t* n, size_t* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        if (is_real_constant_symbol(e->data.symbol.name)) return;
        for (size_t i=0;i<*n;i++) if ((*v)[i]->data.symbol.name==e->data.symbol.name) return;
        if (*n==*cap){*cap=*cap?*cap*2:8;*v=realloc((void*)*v,*cap*sizeof(Expr*));}
        (*v)[(*n)++]=e; return;
    }
    if (e->type==EXPR_FUNCTION)
        for (size_t i=0;i<e->data.function.arg_count;i++)
            region_vars(e->data.function.args[i],v,n,cap);
}
static size_t region_count_vars_in(const Expr* e, const Expr** vars, size_t nv) {
    const Expr** seen=NULL; size_t ns=0, cap=0;
    region_vars(e,&seen,&ns,&cap);
    size_t c=0;
    for (size_t i=0;i<nv;i++)
        for (size_t j=0;j<ns;j++)
            if (vars[i]->data.symbol.name==seen[j]->data.symbol.name){c++;break;}
    free((void*)seen);
    return c;
}
/* Is `e` a branch-sensitive node (an inverse trig/hyp, Log, Sqrt, or an
 * even-root Power) whose continuity on R must be verified? */
static bool region_branch_node(const Expr* e) {
    if (region_inv_head(e)) return true;
    if (!e || e->type != EXPR_FUNCTION || !e->data.function.head ||
        e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if ((h == SYM_Log || h == SYM_Sqrt) && n == 1) return true;
    if (h == SYM_Power && n == 2 && is_rational_literal(e->data.function.args[1])) {
        const Expr* q = e->data.function.args[1]->data.function.args[1];
        if (q->type == EXPR_INTEGER && q->data.integer != 1 && (q->data.integer % 2) == 0)
            return true;   /* even root: real only for nonneg base */
    }
    return false;
}
static void region_collect_branch(const Expr* e, const Expr*** out, size_t* n, size_t* cap) {
    if (!e) return;
    if (region_branch_node(e)) {
        if (*n==*cap){*cap=*cap?*cap*2:8;*out=realloc((void*)*out,*cap*sizeof(Expr*));}
        (*out)[(*n)++]=e;
    }
    if (e->type==EXPR_FUNCTION)
        for (size_t i=0;i<e->data.function.arg_count;i++)
            region_collect_branch(e->data.function.args[i],out,n,cap);
}
/* Continuity-domain predicate for a branch-sensitive node (owned), or NULL when
 * it is continuous for all real inputs with no finiteness issue. */
static Expr* region_domain_cond(const Expr* node) {
    const char* head = node->data.function.head->data.symbol.name;
    const Expr* g = node->data.function.args[0];
    if (head == SYM_ArcTanh || head == SYM_ArcSin || head == SYM_ArcCos) {
        Expr* lo = expr_new_function(expr_new_symbol(SYM_Less),
            (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)g) }, 2);
        Expr* hi = expr_new_function(expr_new_symbol(SYM_Less),
            (Expr*[]){ expr_copy((Expr*)g), expr_new_integer(1) }, 2);
        return expr_new_function(expr_new_symbol(SYM_And), (Expr*[]){ lo, hi }, 2);
    }
    if (head == SYM_ArcCosh)
        return expr_new_function(expr_new_symbol(SYM_Greater),
            (Expr*[]){ expr_copy((Expr*)g), expr_new_integer(1) }, 2);
    /* Log[g] and Sqrt[g] / even-root Power[g,_]: real-continuous for g > 0. */
    if (head == SYM_Log || head == SYM_Sqrt || head == SYM_Power)
        return expr_new_function(expr_new_symbol(SYM_Greater),
            (Expr*[]){ expr_copy((Expr*)g), expr_new_integer(0) }, 2);
    /* ArcTan/ArcSinh/ArcCot/ArcCoth: continuous for all real g except poles of g;
     * require Denominator[g] != 0 on R (trivial when g is polynomial). */
    Expr* den = eval_and_free(expr_new_function(expr_new_symbol(SYM_Denominator),
                    (Expr*[]){ expr_copy((Expr*)g) }, 1));
    if (den && (den->type == EXPR_INTEGER || den->type == EXPR_BIGINT)) { expr_free(den); return NULL; }
    return expr_new_function(expr_new_symbol(SYM_Unequal),
        (Expr*[]){ den, expr_new_integer(0) }, 2);
}
static Expr* region_assum_conj(const AssumeCtx* ctx) {
    if (!ctx || ctx->count==0) return expr_new_symbol(SYM_True);
    Expr** k = calloc(ctx->count, sizeof(Expr*)); size_t nk=0;
    for (size_t i=0;i<ctx->count;i++) k[nk++]=expr_copy(ctx->facts[i]);
    Expr* out = (nk==1)?k[0]:expr_new_function(expr_new_symbol(SYM_And),k,nk);
    free(k); return out;
}

/* The engine fires only on a Plus whose TOP-LEVEL terms are each an inverse
 * function, a Log (Cap A may convert ArcSinh->Log), or a variable-free constant
 * -- the clean shape of an addition identity.  This both tightens the gate and,
 * crucially, keeps the recursive Simplify calls (gradient, sample value) from
 * re-entering: a gradient (rational), a constant (var-free), or a forward-of-
 * inverse residual like Cosh[ArcCosh x + ...] all fail this shape, so no
 * re-entrancy guard is needed (and none can leak across a TimeConstrained abort). */
static bool region_shape_ok(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_Plus) return false;
    bool has_inv = false;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* coeff = NULL; const Expr* atom = NULL;
        if (!ia_term_coeff_atom(e->data.function.args[i], &coeff, &atom)) return false;
        expr_free(coeff);
        if (region_inv_head(atom)) { has_inv = true; continue; }
        if (atom->type == EXPR_FUNCTION && atom->data.function.head->type == EXPR_SYMBOL &&
            atom->data.function.head->data.symbol.name == SYM_Log &&
            atom->data.function.arg_count == 1) continue;
        const Expr** sv = NULL; size_t ns = 0, cap = 0;
        region_vars(atom, &sv, &ns, &cap);
        free((void*)sv);
        if (ns == 0) continue;            /* a variable-free constant term */
        return false;                      /* anything else (Cosh[..], poly, ...) */
    }
    return has_inv;
}

static int simp_region_identity_is_zero(const Expr* e, const AssumeCtx* ctx) {
    if (!ctx || ctx->count == 0 || ctx->inconsistent) return 0;
    if (!region_shape_ok(e)) return 0;

    const Expr** vars=NULL; size_t nv=0, vcap=0;
    region_vars(e,&vars,&nv,&vcap);
    if (nv == 0 || nv > 4) { free((void*)vars); return 0; }
    for (size_t i=0;i<nv;i++) if (!prov_re(ctx, vars[i])) { free((void*)vars); return 0; }

    /* Performance gate: the derivative of ArcSin/ArcCos/ArcSinh/ArcCosh is
     * algebraic, and its multi-variable zero test (Sqrt of a 2-var expression)
     * is not provable by the exact machinery and is costly -- so for >= 2
     * variables with such a head present, decline here rather than grind on the
     * gradient.  (Those addition identities are closed by the pointwise
     * hyperbolic recognizer, or genuinely need a 2-var multi-radical test.)
     * ArcTan/ArcTanh (rational derivative) and the 1-variable case are kept. */
    if (nv >= 2) {
        const Expr** br=NULL; size_t nb=0, bc=0;
        region_collect_branch(e,&br,&nb,&bc);
        int algebraic = 0;
        for (size_t i=0;i<nb;i++) {
            const char* h = region_inv_head(br[i]);
            if (h && (h == SYM_ArcSin||h == SYM_ArcCos||
                      h == SYM_ArcSinh||h == SYM_ArcCosh)) { algebraic = 1; break; }
        }
        free((void*)br);
        if (algebraic) { free((void*)vars); return 0; }
    }

    /* Region must be a BOX: every relational fact constrains <= 1 of our vars. */
    for (size_t i=0;i<ctx->count;i++)
        if (ctx->facts[i]->type==EXPR_FUNCTION &&
            region_count_vars_in(ctx->facts[i], vars, nv) >= 2) { free((void*)vars); return 0; }

    /* Gradient: each partial D[e,xi] must prove to literal 0 under R. */
    Expr* conj = region_assum_conj(ctx);
    int grad_ok = 1;
    for (size_t i=0;i<nv && grad_ok;i++) {
        Expr* d = expr_new_function(expr_new_symbol(SYM_D),
                    (Expr*[]){ expr_copy((Expr*)e), expr_copy((Expr*)vars[i]) }, 2);
        Expr* simp = eval_and_free(expr_new_function(expr_new_symbol(SYM_Simplify),
                        (Expr*[]){ d, expr_copy(conj) }, 2));
        if (!(simp && simp->type==EXPR_INTEGER && simp->data.integer==0)) grad_ok = 0;
        if (simp) expr_free(simp);
    }
    if (!grad_ok) { expr_free(conj); free((void*)vars); return 0; }

    /* Continuity: each branch-sensitive argument (inverse fn, Log, Sqrt, even
     * root) stays in its real continuity domain throughout R, so e has no branch
     * cut on the (connected) box. */
    const Expr** br=NULL; size_t ni=0, icap=0;
    region_collect_branch(e,&br,&ni,&icap);
    int cont_ok = 1;
    for (size_t i=0;i<ni && cont_ok;i++) {
        Expr* cond = region_domain_cond(br[i]);
        if (cond) { if (assume_reduce_entails(ctx, cond) != 1) cont_ok = 0; expr_free(cond); }
    }
    free((void*)br);
    if (!cont_ok) { expr_free(conj); free((void*)vars); return 0; }

    /* Sample point in R via FindInstance; certify the constant value is 0. */
    Expr** vlist = malloc(nv*sizeof(Expr*));
    for (size_t i=0;i<nv;i++) vlist[i]=expr_copy((Expr*)vars[i]);
    free((void*)vars);
    Expr* vl = expr_new_function(expr_new_symbol(SYM_List), vlist, nv);
    free(vlist);
    Expr* fi = eval_and_free(expr_new_function(expr_new_symbol(SYM_FindInstance),
                   (Expr*[]){ conj, vl, expr_new_symbol(SYM_Reals) }, 3));
    int proven = 0;
    if (fi && fi->type==EXPR_FUNCTION && fi->data.function.head->type==EXPR_SYMBOL &&
        fi->data.function.head->data.symbol.name==SYM_List &&
        fi->data.function.arg_count >= 1) {
        Expr* ep = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                       (Expr*[]){ expr_copy((Expr*)e),
                                  expr_copy(fi->data.function.args[0]) }, 2));
        if (ep) {
            /* ep is a CONSTANT combination: 0 directly, via the exact inverse-fn
             * certifier, or (for Log-converted forms like ArcCosh[2]-Log[2+Sqrt3])
             * via a recursive Simplify of the constant.  All exact, no sampling. */
            if (ep->type==EXPR_INTEGER && ep->data.integer==0) proven = 1;
            else if (simp_invfn_combo_is_zero(ep)) proven = 1;
            else if (ep->type == EXPR_FUNCTION) {
                Expr* s = eval_and_free(expr_new_function(expr_new_symbol(SYM_Simplify),
                              (Expr*[]){ expr_copy(ep) }, 1));
                if (s && s->type==EXPR_INTEGER && s->data.integer==0) proven = 1;
                if (s) expr_free(s);
                /* A mixed inverse-hyperbolic / Log constant, e.g. ArcTanh[1/4] -
                 * 1/2 Log[5/3] from the sample x = 1/4 of 0 < x < 1/2: in log
                 * form it is a rational combination of logs of positive
                 * rationals, which the Log fuser decides exactly. */
                /* Only when every Log argument in that form is a positive real:
                 * ArcTan[c] becomes logs of COMPLEX numbers, where Log[a] +
                 * Log[b] = Log[a b] fails, and fusing them proved the
                 * Pi-valued ArcTan[3] + ArcTan[3] - ArcTan[-3/4] "zero". */
                if (!proven) {
                    Expr* lf = eval_and_free(expr_new_function(expr_new_symbol(SYM_TrigToExp),
                                   (Expr*[]){ expr_copy(ep) }, 1));
                    Expr* ok = eval_and_free(expr_new_function(expr_new_symbol(SYM_And),
                        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_FreeQ),
                                       (Expr*[]){ expr_copy(lf), expr_new_symbol(SYM_Complex) }, 2),
                                   expr_new_function(expr_new_symbol(SYM_AllTrue),
                                       (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Cases),
                                                      (Expr*[]){ expr_copy(lf),
                                                          expr_new_function(expr_new_symbol(SYM_RuleDelayed),
                                                              (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Log),
                                                                             (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Pattern),
                                                                                 (Expr*[]){ expr_new_symbol("Simplify`a$"),
                                                                                            expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0) }, 2) }, 1),
                                                                         expr_new_symbol("Simplify`a$") }, 2),
                                                          expr_new_symbol(SYM_Infinity) }, 3),
                                                  expr_new_function(expr_new_symbol(SYM_Function),
                                                      (Expr*[]){ expr_new_function(expr_new_symbol(SYM_TrueQ),
                                                          (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Greater),
                                                              (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Slot),
                                                                             (Expr*[]){ expr_new_integer(1) }, 1),
                                                                         expr_new_integer(0) }, 2) }, 1) }, 1) }, 2) }, 2));
                    if (ok && ok->type == EXPR_SYMBOL && ok->data.symbol.name == SYM_True) {
                        Expr* t = eval_and_free(expr_new_function(expr_new_symbol(SYM_Simplify),
                                      (Expr*[]){ expr_copy(lf) }, 1));
                        if (t && t->type==EXPR_INTEGER && t->data.integer==0) proven = 1;
                        if (t) expr_free(t);
                    }
                    if (ok) expr_free(ok);
                    expr_free(lf);
                }
            }
            expr_free(ep);
        }
    }
    if (fi) expr_free(fi);
    return proven;
}

/* Inverse-HYPERBOLIC addition identities on a region: ArcSinh[a]+ArcSinh[b] =
 * ArcSinh[c], and likewise ArcCosh / ArcTanh.  Unlike the circular Sin/Cos case
 * (2-to-1, needing a radical range condition Reduce cannot discharge), the
 * hyperbolic forward functions are injective enough that the identity is
 * POINTWISE once the INPUT arguments are in domain -- the target's domain
 * follows automatically from c = F[theta] (Cosh>=1, Tanh in (-1,1)), and
 * ArcF[F[theta]] = theta holds (no branch reflection: ArcSinh/ArcTanh are full
 * inverses on R; ArcCosh[Cosh[theta]]=theta for theta>=0, and theta =
 * ArcCosh[a]+ArcCosh[b] >= 0 automatically).  So NO connectedness, sample point,
 * or radical range check is needed: verify F[theta] = c (algebraic) and the two
 * input args lie in F's domain (a POLYNOMIAL condition Reduce handles). */
static int simp_invhyp_addition_is_zero(const Expr* e, const AssumeCtx* ctx) {
    if (!e || e->type != EXPR_FUNCTION ||
        e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.head->data.symbol.name != SYM_Plus ||
        e->data.function.arg_count != 3) return 0;
    if (!ctx || ctx->count == 0 || ctx->inconsistent) return 0;

    const char* arc = NULL; const Expr* args[3]; int sg[3];
    for (size_t i = 0; i < 3; i++) {
        Expr* coeff = NULL; const Expr* atom = NULL;
        if (!ia_term_coeff_atom(e->data.function.args[i], &coeff, &atom)) return 0;
        int s = 0;
        if (coeff->type == EXPR_INTEGER && coeff->data.integer == 1) s = 1;
        else if (coeff->type == EXPR_INTEGER && coeff->data.integer == -1) s = -1;
        expr_free(coeff);
        if (!s) return 0;
        if (atom->type != EXPR_FUNCTION || atom->data.function.arg_count != 1 ||
            atom->data.function.head->type != EXPR_SYMBOL) return 0;
        const char* h = atom->data.function.head->data.symbol.name;
        if (strcmp(h,"ArcSinh") && strcmp(h,"ArcCosh") && strcmp(h,"ArcTanh")) return 0;
        if (!arc) arc = h; else if (strcmp(arc, h) != 0) return 0;
        args[i] = atom->data.function.args[0]; sg[i] = s;
    }
    /* Exactly one term has the minority sign; the other two sum to theta. */
    int sum = sg[0]+sg[1]+sg[2];
    int maj = (sum > 0) ? 1 : -1, oddi = -1, nodd = 0;
    for (int i = 0; i < 3; i++) if (sg[i] != maj) { oddi = i; nodd++; }
    if (nodd != 1) return 0;
    int ia = -1, ib = -1;
    for (int i = 0; i < 3; i++) if (i != oddi) { if (ia < 0) ia = i; else ib = i; }

    const char* Fh = (arc == SYM_ArcSinh) ? "Sinh"
                   : (arc == SYM_ArcCosh) ? "Cosh" : "Tanh";

    /* theta = ArcF[args[ia]] + ArcF[args[ib]]; step 1: F[theta] - c == 0. */
    Expr* th = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
        expr_new_function(expr_new_symbol(arc), (Expr*[]){ expr_copy((Expr*)args[ia]) }, 1),
        expr_new_function(expr_new_symbol(arc), (Expr*[]){ expr_copy((Expr*)args[ib]) }, 1) }, 2);
    /* TrigExpand forces the forward-of-inverse expansion F[ArcF a + ArcF b] ->
     * algebraic (e.g. Cosh[ArcCosh a + ArcCosh b] -> a b + Sqrt[a^2-1]Sqrt[b^2-1]),
     * which the plain pipeline does not always reach under an assumption set. */
    Expr* fexp = eval_and_free(expr_new_function(expr_new_symbol(SYM_TrigExpand),
                     (Expr*[]){ expr_new_function(expr_new_symbol(Fh), (Expr*[]){ th }, 1) }, 1));
    Expr* diff = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
        fexp,
        expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)args[oddi]) }, 2) }, 2);
    /* Use the assumptions: Cap A may have rewritten the target's radical form
     * (Sqrt[a]Sqrt[b] -> Sqrt[a b]) under them, so matching needs them too. */
    Expr* s1 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Simplify),
                   (Expr*[]){ diff, region_assum_conj(ctx) }, 2));
    int step1 = (s1 && s1->type == EXPR_INTEGER && s1->data.integer == 0);
    if (s1) expr_free(s1);
    if (!step1) return 0;

    /* Domain of the two input args (a POLYNOMIAL condition): ArcCosh arg >= 1,
     * ArcTanh arg in (-1,1); ArcSinh any real (require reality of free vars). */
    for (int t = 0; t < 2; t++) {
        const Expr* a = (t == 0) ? args[ia] : args[ib];
        Expr* cond = NULL;
        if (arc == SYM_ArcCosh)
            cond = expr_new_function(expr_new_symbol(SYM_GreaterEqual),
                       (Expr*[]){ expr_copy((Expr*)a), expr_new_integer(1) }, 2);
        else if (arc == SYM_ArcTanh) {
            Expr* lo = expr_new_function(expr_new_symbol(SYM_Less),
                (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)a) }, 2);
            Expr* hi = expr_new_function(expr_new_symbol(SYM_Less),
                (Expr*[]){ expr_copy((Expr*)a), expr_new_integer(1) }, 2);
            cond = expr_new_function(expr_new_symbol(SYM_And), (Expr*[]){ lo, hi }, 2);
        }
        if (cond) { int ent = assume_reduce_entails(ctx, cond); expr_free(cond); if (ent != 1) return 0; }
        else { /* ArcSinh: require the argument's free symbols real. */
            const Expr** sv=NULL; size_t ns=0, cap=0;
            region_vars(a, &sv, &ns, &cap);
            int allr = (ns > 0);
            for (size_t i=0;i<ns;i++) if (!prov_re(ctx, sv[i])) { allr = 0; break; }
            free((void*)sv);
            if (!allr) return 0;
        }
    }
    return 1;
}

/* ----------------------------------------------------------------------- */
/* Constant complex-power fold: Power[c1, c2] -> Exp[c2 Log[c1]]            */
/* ----------------------------------------------------------------------- */

/* Soundness: z^w := Exp[w Log z] is the principal-power definition for z != 0,
 * exactly how src/power.c treats powers everywhere (the Sqrt[I] special-value
 * code agrees), so the fold introduces no branch inconsistency. We fold only
 * variable-free numeric-constant Power nodes whose base is NOT a positive real
 * (positive-real bases already evaluate, and their Exp form only reverts), then
 * re-evaluate; the existing Log[I] -> I Pi/2, Log[-1] -> I Pi closed forms plus
 * Exp[I q Pi] folding collapse I^I -> E^(-Pi/2), (-1)^I -> E^(-Pi), etc.
 *
 * The caller keeps the result ONLY on a whole-expression complexity win, which
 * is essential: SimplifyCount[I^I] = 7 < SimplifyCount[E^(-Pi/2)] = 8, so a
 * per-node gate would never fire, yet I^I - E^(-Pi/2) collapses to 0 (which
 * wins) and a standalone I^I (whose fold scores worse) is correctly preserved.
 * Non-collapsing or surd bases are idempotent under the fold ((-1)^(1/3) ->
 * Exp[I Pi/3] -> (-1)^(1/3)), so they never change and are never replaced. */

/* True iff e is a variable-free numeric constant: numeric literals, recognized
 * numeric constant symbols (Pi/E/...), and arithmetic combinations thereof
 * (Complex/Rational/Plus/Times/Power). Any free symbol or non-arithmetic head
 * makes it false, so a passing (base, exp) is a genuine closed-form constant. */
static bool cpow_numeric_constant(const Expr* e) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER:
        case EXPR_REAL:
        case EXPR_BIGINT:
#ifdef USE_MPFR
        case EXPR_MPFR:
#endif
            return true;
        case EXPR_SYMBOL:
            return is_real_constant_symbol(e->data.symbol.name)
                || is_positive_constant_symbol(e->data.symbol.name);
        case EXPR_FUNCTION: {
            Expr* h = e->data.function.head;
            if (!h || h->type != EXPR_SYMBOL) return false;
            const char* hn = h->data.symbol.name;
            if (hn != SYM_Complex && hn != SYM_Rational && hn != SYM_Plus
                && hn != SYM_Times && hn != SYM_Power) return false;
            for (size_t i = 0; i < e->data.function.arg_count; i++) {
                if (!cpow_numeric_constant(e->data.function.args[i]))
                    return false;
            }
            return true;
        }
        default:
            return false;
    }
}

/* Bottom-up walk rewriting every eligible Power[c1, c2] -> Exp[c2 Log[c1]].
 * Eligible: both c1, c2 variable-free numeric constants, c1 != E, and c1 is
 * NOT a positive real and NOT zero (numeric_sign == -1 negative real, or == 2
 * non-real/algebraic constant like I). *changed records whether anything fired.
 * Caller owns the returned tree. */
static Expr* const_cpow_fold_walk(const Expr* e, bool* changed) {
    if (!e) return NULL;
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);

    size_t n = e->data.function.arg_count;
    Expr* new_head = const_cpow_fold_walk(e->data.function.head, changed);
    Expr** new_args = NULL;
    if (n > 0) {
        new_args = (Expr**)malloc(sizeof(Expr*) * n);
        for (size_t i = 0; i < n; i++) {
            new_args[i] = const_cpow_fold_walk(e->data.function.args[i], changed);
        }
    }

    if (new_head && new_head->type == EXPR_SYMBOL
        && new_head->data.symbol.name == SYM_Power
        && n == 2 && new_args && new_args[0] && new_args[1]) {
        Expr* base = new_args[0];
        Expr* exp_ = new_args[1];
        bool base_is_E = base->type == EXPR_SYMBOL
                         && base->data.symbol.name == SYM_E;
        int bs = numeric_sign(base);  /* 1 pos-real, 0 zero, -1 neg-real, 2 other */
        if (!base_is_E && (bs == -1 || bs == 2)
            && cpow_numeric_constant(base) && cpow_numeric_constant(exp_)) {
            /* Power[E, Times[exp, Log[base]]] = Exp[exp Log[base]]. */
            Expr* logb = expr_new_function(
                expr_new_symbol(SYM_Log), (Expr*[]){ base }, 1);
            Expr* prod = expr_new_function(
                expr_new_symbol(SYM_Times), (Expr*[]){ exp_, logb }, 2);
            Expr* out = expr_new_function(
                expr_new_symbol(SYM_Power),
                (Expr*[]){ expr_new_symbol(SYM_E), prod }, 2);
            free(new_args);        /* base, exp_ now owned by `out` */
            expr_free(new_head);
            *changed = true;
            return out;
        }
    }

    Expr* result = expr_new_function(new_head, new_args, n);
    if (new_args) free(new_args);
    return result;
}

/* Returns the folded+evaluated form of `e` (caller owns), or NULL when no
 * eligible constant Power node was present (nothing to do). */
static Expr* simp_const_cpow_fold(const Expr* e) {
    bool changed = false;
    Expr* walked = const_cpow_fold_walk(e, &changed);
    if (!changed) {
        if (walked) expr_free(walked);
        return NULL;
    }
    Expr* result = eval_and_free(walked);
    return result;
}

/* True iff e mentions a head whose integer-assumption rewrite the heuristic
 * search can leave on the table for a bare input (Floor[n] -> n etc.). The
 * confluence post-pass runs only then, so it never re-evaluates (and thereby
 * re-contracts) an already-good power/log form such as a^c b^c. */
static bool simp_has_rounding_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Floor || h == SYM_Ceiling ||
            h == SYM_Round || h == SYM_IntegerPart ||
            h == SYM_FractionalPart || h == SYM_Mod ||
            h == SYM_Quotient || h == SYM_GCD ||
            h == SYM_LCM || h == SYM_LegendreP ||
            /* sign-fact rewrites that a bare input otherwise loses:
             * Simplify[HeavisideTheta[x], x > 0] = 1 (HeavisideTheta#1) */
            h == SYM_Sign || h == SYM_HeavisideTheta || h == SYM_UnitStep)
            return true;
        /* The complex-part heads: Simplify[Re[x], x in Reals] is x and
         * Simplify[Abs[x]^2, x in Reals] is x^2 by the same structural
         * rewrites Refine applies (audit Simplify#1). */
        if (h == SYM_Re || h == SYM_Im || h == SYM_Conjugate ||
            h == SYM_Abs || h == SYM_Arg || h == SYM_Sign)
            return true;
        /* The Gamma family's conditional relation table:
         * Simplify[GammaRegularized[a, 0], a > 0] = 1 (simp_sf_gamma_cond.c). */
        if (gamma_cond_relevant(e)) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (simp_has_rounding_head(e->data.function.args[i])) return true;
    return false;
}

/* ---- exponent and argument normal form ---------------------------------
 *
 * a^(3 (-1 + e)) - a^(-3 + 3 e) and g[2 (1 + e)] - g[2 + 2 e] are 0 to the
 * reference's Simplify: the exponents (arguments) are one polynomial written
 * two ways.  Before and after the pipeline, every compound exponent and every
 * compound argument of an ordinary head is a "slot"; a slot is rewritten when
 *   - another slot in the same place (an exponent of the same base, or the
 *     same argument position of the same head) has the same expansion: all of
 *     them take the factored form of that expansion, as the reference writes
 *     it (a^(3 (-1 + e)) (b + c)), so the terms can combine; or
 *   - it is an exponent whose expansion is strictly smaller:
 *     la^(2 + 2 (-1 + e)) is la^(2 e).
 * Every other slot keeps its form (a lone a^(3 (-1 + e)) stays). */
typedef struct {
    const Expr* parent;     /* the Power, or the call */
    size_t pos;             /* argument index in parent */
    Expr* expanded;         /* Expand of the slot */
    uint64_t place;         /* hash of the place (expn_same_place) */
    uint64_t eh;            /* hash of expanded (0 when NULL) */
    bool twin;              /* a slot in the same place has the same expansion
                               and a different spelling */
} ExpSlot;

static long expn_leaves(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return 1;
    long n = expn_leaves(e->data.function.head);
    for (size_t i = 0; i < e->data.function.arg_count; i++) n += expn_leaves(e->data.function.args[i]);
    return n;
}

static bool expn_head_is(const Expr* e, const char* h) {
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == h;
}

static bool expn_is_poly_slot(const Expr* c) {
    return (expn_head_is(c, SYM_Plus) || expn_head_is(c, SYM_Times)) && !expr_is_numeric_like(c);
}

/* Is argument `pos` of e a slot? Exponents of Power; arguments of an
 * ordinary (non-arithmetic, non-structural) head. */
static bool expn_is_slot(const Expr* e, size_t pos) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    const Expr* c = e->data.function.args[pos];
    if (!expn_is_poly_slot(c)) return false;
    if (h == SYM_Power) return pos == 1 && e->data.function.arg_count == 2;
    return h != SYM_Plus && h != SYM_Times && h != SYM_List && h != SYM_Rule &&
           h != SYM_Equal && h != SYM_Less && h != SYM_Greater && h != SYM_LessEqual &&
           h != SYM_GreaterEqual && h != SYM_And && h != SYM_Or && h != SYM_Not &&
           h != SYM_Rational && h != SYM_Complex;
}

/* A hash of the place of slot (e, pos): equal for slots expn_same_place
 * accepts. */
static uint64_t expn_place_hash(const Expr* e, size_t pos) {
    uint64_t h = expr_hash(e->data.function.head) * UINT64_C(0x9E3779B97F4A7C15) + (uint64_t)pos;
    if (expn_head_is(e, SYM_Power)) h ^= expr_hash(e->data.function.args[0]) * UINT64_C(0xC2B2AE3D27D4EB4F);
    else h ^= (uint64_t)e->data.function.arg_count * UINT64_C(0x165667B19E3779F9);
    return h;
}

static void expn_collect(const Expr* e, ExpSlot** v, size_t* n, size_t* cap) {
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (expn_is_slot(e, i)) {
            if (*n == *cap) { *cap = *cap ? 2 * *cap : 16; *v = realloc(*v, *cap * sizeof(ExpSlot)); }
            (*v)[*n].parent = e;
            (*v)[*n].pos = i;
            (*v)[*n].expanded = expr_expand(e->data.function.args[i]);
            (*v)[*n].place = expn_place_hash(e, i);
            (*v)[*n].eh = (*v)[*n].expanded ? expr_hash((*v)[*n].expanded) : 0;
            (*v)[*n].twin = false;
            (*n)++;
        }
        expn_collect(e->data.function.args[i], v, n, cap);
    }
}

/* Slots i and j sit in the same place: exponents of equal bases, or the same
 * argument position of calls with the same head. */
static bool expn_same_place(const ExpSlot* a, const ExpSlot* b) {
    if (a->pos != b->pos) return false;
    if (!expr_eq(a->parent->data.function.head, b->parent->data.function.head)) return false;
    if (expn_head_is(a->parent, SYM_Power))
        return expr_eq(a->parent->data.function.args[0], b->parent->data.function.args[0]);
    return a->parent->data.function.arg_count == b->parent->data.function.arg_count;
}

/* Slot lookup by (parent, pos): open addressing over the first index of
 * each key (a shared subtree is one parent node met several times; its slots
 * are identical). */
typedef struct { size_t* idx; size_t cap; const ExpSlot* v; } ExpIndex;

static uint64_t expn_key_hash(const Expr* parent, size_t pos) {
    uint64_t h = (uint64_t)(uintptr_t)parent * UINT64_C(0x9E3779B97F4A7C15) + pos;
    return h ^ (h >> 29);
}

static void expn_index_build(ExpIndex* X, const ExpSlot* v, size_t n) {
    X->v = v;
    X->cap = 16;
    while (X->cap < 2 * n) X->cap *= 2;
    X->idx = malloc(X->cap * sizeof(size_t));
    for (size_t k = 0; k < X->cap; k++) X->idx[k] = SIZE_MAX;
    for (size_t i = 0; i < n; i++) {
        size_t k = (size_t)expn_key_hash(v[i].parent, v[i].pos) & (X->cap - 1);
        for (;;) {
            size_t j = X->idx[k];
            if (j == SIZE_MAX) { X->idx[k] = i; break; }
            if (v[j].parent == v[i].parent && v[j].pos == v[i].pos) break;   /* keep the first */
            k = (k + 1) & (X->cap - 1);
        }
    }
}

static const ExpSlot* expn_index_find(const ExpIndex* X, const Expr* parent, size_t pos) {
    size_t k = (size_t)expn_key_hash(parent, pos) & (X->cap - 1);
    for (;;) {
        size_t j = X->idx[k];
        if (j == SIZE_MAX) return NULL;
        if (X->v[j].parent == parent && X->v[j].pos == pos) return &X->v[j];
        k = (k + 1) & (X->cap - 1);
    }
}

static const ExpSlot* g_expn_sort_v;
static int expn_sort_cmp(const void* pa, const void* pb) {
    const ExpSlot* a = &g_expn_sort_v[*(const size_t*)pa];
    const ExpSlot* b = &g_expn_sort_v[*(const size_t*)pb];
    if (a->place != b->place) return a->place < b->place ? -1 : 1;
    if (a->eh != b->eh) return a->eh < b->eh ? -1 : 1;
    return 0;
}

/* Mark the twins: slots in the same place with the same expansion and a
 * different spelling.  Sorted by (place, expansion) hashes, only the slots of
 * one run can be twins; within a run, the slots are split into classes of
 * exactly equal place and expansion, and every member of a class with two
 * distinct spellings is a twin.  O(n log n) where the pairwise scan was
 * O(n^2) (0.28 s of a 0.31 s Simplify on the 6x6 determinant of #274, whose
 * 720 products repeat the same 36 arguments). */
static void expn_mark_twins(ExpSlot* v, size_t n) {
    size_t* ord = malloc((n ? n : 1) * sizeof(size_t));
    for (size_t i = 0; i < n; i++) ord[i] = i;
    g_expn_sort_v = v;
    qsort(ord, n, sizeof(size_t), expn_sort_cmp);
    g_expn_sort_v = NULL;
    size_t* cls = malloc((n ? n : 1) * sizeof(size_t));     /* class leader of each run member */
    size_t* lead = malloc((n ? n : 1) * sizeof(size_t));
    for (size_t a = 0; a < n; ) {
        size_t b = a + 1;
        while (b < n && v[ord[b]].place == v[ord[a]].place && v[ord[b]].eh == v[ord[a]].eh) b++;
        if (b - a >= 2 && v[ord[a]].expanded) {
            size_t nl = 0;
            for (size_t k = a; k < b; k++) {
                ExpSlot* s = &v[ord[k]];
                if (!s->expanded) { cls[k - a] = SIZE_MAX; continue; }
                size_t c = nl;
                for (size_t l = 0; l < nl; l++)
                    if (expn_same_place(&v[lead[l]], s) && expr_eq(v[lead[l]].expanded, s->expanded)) { c = l; break; }
                if (c == nl) lead[nl++] = ord[k];
                cls[k - a] = c;
            }
            for (size_t l = 0; l < nl; l++) {
                const Expr* first = v[lead[l]].parent->data.function.args[v[lead[l]].pos];
                bool two = false;
                for (size_t k = a; k < b && !two; k++) {
                    const ExpSlot* s = &v[ord[k]];
                    if (cls[k - a] == l && !expr_eq(s->parent->data.function.args[s->pos], (Expr*)first)) two = true;
                }
                if (two)
                    for (size_t k = a; k < b; k++) if (cls[k - a] == l) v[ord[k]].twin = true;
            }
        }
        a = b;
    }
    free(ord); free(cls); free(lead);
}

/* The replacement for slot (parent, pos), freshly owned, or NULL to keep it. */
static Expr* expn_choice(const Expr* parent, size_t pos, const ExpIndex* X) {
    const ExpSlot* s = expn_index_find(X, parent, pos);
    if (!s || !s->expanded) return NULL;
    const Expr* p = parent->data.function.args[pos];
    if (s->twin) {
        Expr* f = eval_and_free(expr_new_function(expr_new_symbol(SYM_Factor),
                      (Expr*[]){ expr_copy(s->expanded) }, 1));
        if (f && expr_eq(f, (Expr*)p)) { expr_free(f); return NULL; }
        return f;
    }
    if (expn_head_is(parent, SYM_Power) && !expr_eq(s->expanded, (Expr*)p) &&
        expn_leaves(s->expanded) < expn_leaves(p))
        return expr_copy(s->expanded);
    return NULL;
}

static Expr* expn_rebuild(const Expr* e, const ExpIndex* X, bool* changed) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t m = e->data.function.arg_count;
    Expr** a = malloc((m ? m : 1) * sizeof(Expr*));
    for (size_t i = 0; i < m; i++) {
        Expr* ch = expn_is_slot(e, i) ? expn_choice(e, i, X) : NULL;
        if (ch) { a[i] = ch; *changed = true; }
        else a[i] = expn_rebuild(e->data.function.args[i], X, changed);
    }
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, m);
    free(a);
    return r;
}

/* e in exponent/argument normal form (evaluated), or NULL when nothing
 * changes. */
static Expr* simp_normalize_exponents(const Expr* e) {
    ExpSlot* v = NULL;
    size_t n = 0, cap = 0;
    expn_collect(e, &v, &n, &cap);
    Expr* out = NULL;
    if (n) {
        expn_mark_twins(v, n);
        ExpIndex X;
        expn_index_build(&X, v, n);
        bool changed = false;
        Expr* r = expn_rebuild(e, &X, &changed);
        if (changed) out = eval_and_free(r);
        else expr_free(r);
        free(X.idx);
    }
    for (size_t i = 0; i < n; i++) expr_free(v[i].expanded);
    free(v);
    return out;
}

/* ---- integer exponent content into an exact base --------------------------
 *
 * b^(g a) = (b^g)^a for an exact positive base b and an integer g: the
 * reference's Simplify moves the integer content of a symbolic exponent into
 * the base whenever that is no more complex (4^(-2 + 2 e) -> 16^(-1 + e),
 * 2^(4 x) -> 16^x, 2^(2 x) 3^(2 x) -> 36^x, 2^(-2 x) -> 4^(-x)). FeynCalc's
 * Feynman-parameter prefactors are compared in this form (Parametrize ID11).
 * The content is taken over the terms' integer coefficients only; a rational
 * coefficient leaves the power alone. Returns a freshly owned rebuilt tree
 * when something folded, else NULL. */
static bool nb_rat(const Expr* x, mpz_t num, mpz_t den);

static bool fold_term_coeff(const Expr* t, mpz_t c) {
    if (expr_is_integer_like(t)) { mpz_t v; expr_to_mpz(t, v); mpz_set(c, v); mpz_clear(v); return true; }
    if (expr_is_numeric_like(t)) return false;
    if (expn_head_is(t, SYM_Times) && t->data.function.arg_count >= 2) {
        const Expr* a0 = t->data.function.args[0];
        if (expr_is_integer_like(a0)) { mpz_t v; expr_to_mpz(a0, v); mpz_set(c, v); mpz_clear(v); return true; }
        if (expr_is_numeric_like(a0)) return false;
    }
    mpz_set_ui(c, 1);
    return true;
}

/* t with its integer coefficient divided by g (exact), unevaluated. */
static Expr* fold_term_div(const Expr* t, const mpz_t g) {
    mpz_t v, q;
    mpz_init(q);
    if (expr_is_integer_like(t)) {
        expr_to_mpz(t, v);
        mpz_divexact(q, v, g);
        mpz_clear(v);
        Expr* r = expr_bigint_normalize(expr_new_bigint_from_mpz(q));
        mpz_clear(q);
        return r;
    }
    /* Times[c, rest...] with c an integer (fold_term_coeff vouched for it) */
    size_t n = t->data.function.arg_count;
    Expr** a = malloc(n * sizeof(Expr*));
    expr_to_mpz(t->data.function.args[0], v);
    mpz_divexact(q, v, g);
    mpz_clear(v);
    a[0] = expr_bigint_normalize(expr_new_bigint_from_mpz(q));
    mpz_clear(q);
    for (size_t i = 1; i < n; i++) a[i] = expr_copy(t->data.function.args[i]);
    Expr* r = expr_new_function(expr_new_symbol(SYM_Times), a, n);
    free(a);
    return r;
}

static Expr* fold_power_content(const Expr* p) {
    const Expr* b = p->data.function.args[0];
    const Expr* x = p->data.function.args[1];
    if (expr_is_numeric_like(x)) return NULL;
    mpz_t bn, bd;
    mpz_init(bn); mpz_init(bd);
    if (!nb_rat(b, bn, bd) || mpz_sgn(bn) <= 0 ||
        (mpz_cmp_ui(bn, 1) == 0 && mpz_cmp_ui(bd, 1) == 0)) {
        mpz_clear(bn); mpz_clear(bd);
        return NULL;
    }
    bool plus = expn_head_is(x, SYM_Plus);
    size_t nt = plus ? x->data.function.arg_count : 1;
    mpz_t g, c;
    mpz_init(g); mpz_init(c);
    bool ok = true;
    for (size_t i = 0; i < nt && ok; i++) {
        ok = fold_term_coeff(plus ? x->data.function.args[i] : x, c);
        if (ok) mpz_gcd(g, g, c);
    }
    Expr* out = NULL;
    /* the folded base b^g stays small: bits(b) g <= 256 */
    if (ok && mpz_cmp_ui(g, 2) >= 0 &&
        (mpz_sizeinbase(bn, 2) + mpz_sizeinbase(bd, 2)) * mpz_get_ui(g) <= 256) {
        unsigned long gu = mpz_get_ui(g);
        mpz_pow_ui(bn, bn, gu);
        mpz_pow_ui(bd, bd, gu);
        Expr* nx;
        if (plus) {
            Expr** a = malloc(nt * sizeof(Expr*));
            for (size_t i = 0; i < nt; i++) a[i] = fold_term_div(x->data.function.args[i], g);
            nx = expr_new_function(expr_new_symbol(SYM_Plus), a, nt);
            free(a);
        } else {
            nx = fold_term_div(x, g);
        }
        Expr* cand = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                         (Expr*[]){ make_rational_mpz(bn, bd), nx }, 2));
        if (simp_default_complexity(cand) <= simp_default_complexity(p)) out = cand;
        else expr_free(cand);
    }
    mpz_clear(g); mpz_clear(c); mpz_clear(bn); mpz_clear(bd);
    return out;
}

static Expr* fold_rebuild(const Expr* e, bool* changed) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t m = e->data.function.arg_count;
    Expr** a = malloc((m ? m : 1) * sizeof(Expr*));
    bool sub = false;
    for (size_t i = 0; i < m; i++) a[i] = fold_rebuild(e->data.function.args[i], &sub);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, m);
    free(a);
    if (sub) { r = eval_and_free(r); *changed = true; }
    if (expn_head_is(r, SYM_Power) && r->data.function.arg_count == 2) {
        Expr* f = fold_power_content(r);
        if (f) { expr_free(r); r = f; *changed = true; }
    }
    return r;
}

/* Any Power with an exact non-unit base and an exponent with an integer
 * coefficient >= 2 in reach? A cheap scan, so a tree with nothing to fold is
 * not rebuilt. */
static bool fold_any(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (expn_head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
        !expr_is_numeric_like(e->data.function.args[1]) &&
        (expr_is_integer_like(e->data.function.args[0]) ||
         expn_head_is(e->data.function.args[0], SYM_Rational)))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (fold_any(e->data.function.args[i])) return true;
    return false;
}

static Expr* simp_fold_exponent_content(const Expr* e) {
    if (!fold_any(e)) return NULL;
    bool changed = false;
    Expr* r = fold_rebuild(e, &changed);
    if (changed) return r;
    expr_free(r);
    return NULL;
}

/* ---- numeric powers over one coprime basis --------------------------------
 *
 * Terms whose numeric powers share factors across the WHOLE expression, not
 * just within one product, can only cancel once they are written over a
 * common basis: 2^(2 - 2 e) 61600520868438199372961^(1 - 2 e) and
 * 123201041736876398745922^(1 - 2 e) (twice the second base) are the same
 * power family in different clothes.  The reference's Simplify finds such a
 * sum to be 0 (FeynCalc's FactorList2 check).  This pre-pass gathers every
 * power of a rational base with a symbolic exponent ((-a)^x as (-1)^x a^x,
 * valid on the principal branch for a > 0), refines the
 * bases into a coprime basis by gcds (no factoring, so huge bases are cheap),
 * and rewrites each power as the product of basis powers; when every base is
 * already a basis element nothing changes. */
static bool nb_rat(const Expr* x, mpz_t num, mpz_t den) {
    if (expr_is_integer_like(x)) {
        mpz_t t; expr_to_mpz(x, t); mpz_set(num, t); mpz_clear(t); mpz_set_ui(den, 1);
        return true;
    }
    if (expn_head_is(x, SYM_Rational) && x->data.function.arg_count == 2 &&
        expr_is_integer_like(x->data.function.args[0]) && expr_is_integer_like(x->data.function.args[1])) {
        mpz_t t;
        expr_to_mpz(x->data.function.args[0], t); mpz_set(num, t); mpz_clear(t);
        expr_to_mpz(x->data.function.args[1], t); mpz_set(den, t); mpz_clear(t);
        return true;
    }
    return false;
}

static bool nb_is_power(const Expr* e) {
    if (!expn_head_is(e, SYM_Power) || e->data.function.arg_count != 2) return false;
    if (expr_is_numeric_like(e->data.function.args[1])) return false;
    mpz_t n, d; mpz_init(n); mpz_init(d);
    bool ok = nb_rat(e->data.function.args[0], n, d) && mpz_sgn(n) != 0;
    if (ok) mpz_abs(n, n);
    ok = ok && !(mpz_cmp_ui(n, 1) == 0 && mpz_cmp_ui(d, 1) == 0);
    mpz_clear(n); mpz_clear(d);
    return ok;
}

typedef struct { mpz_t* v; size_t n, cap; } NbList;

static void nb_push(NbList* L, const mpz_t x) {
    if (mpz_cmp_ui(x, 1) <= 0) return;
    for (size_t i = 0; i < L->n; i++) if (mpz_cmp(L->v[i], x) == 0) return;
    if (L->n == L->cap) { L->cap = L->cap ? 2 * L->cap : 16; L->v = realloc(L->v, L->cap * sizeof(mpz_t)); }
    mpz_init_set(L->v[L->n++], x);
}

static void nb_collect(const Expr* e, NbList* L) {
    if (e->type != EXPR_FUNCTION) return;
    if (nb_is_power(e)) {
        mpz_t n, d; mpz_init(n); mpz_init(d);
        nb_rat(e->data.function.args[0], n, d);
        mpz_abs(n, n);
        nb_push(L, n); nb_push(L, d);
        mpz_clear(n); mpz_clear(d);
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++) nb_collect(e->data.function.args[i], L);
}

/* Refine L into a coprime basis; true when some element had to split. */
static bool nb_refine(NbList* L) {
    bool split = false, again = true;
    mpz_t g; mpz_init(g);
    while (again) {
        again = false;
        for (size_t i = 0; i < L->n && !again; i++)
            for (size_t j = i + 1; j < L->n && !again; j++) {
                mpz_gcd(g, L->v[i], L->v[j]);
                if (mpz_cmp_ui(g, 1) <= 0) continue;
                mpz_t x, y; mpz_init(x); mpz_init(y);
                mpz_divexact(x, L->v[i], g);
                mpz_divexact(y, L->v[j], g);
                NbList M = {0};
                for (size_t k = 0; k < L->n; k++) if (k != i && k != j) nb_push(&M, L->v[k]);
                nb_push(&M, g); nb_push(&M, x); nb_push(&M, y);
                for (size_t k = 0; k < L->n; k++) mpz_clear(L->v[k]);
                free(L->v);
                *L = M;
                mpz_clear(x); mpz_clear(y);
                split = again = true;
            }
    }
    mpz_clear(g);
    return split;
}

/* n^e over the basis: the product of b^(k e). */
static Expr* nb_over_basis(const mpz_t n0, const Expr* e, const NbList* B, int sgn) {
    mpz_t n; mpz_init_set(n, n0);
    Expr** f = malloc((B->n + 1) * sizeof(Expr*));
    size_t nf = 0;
    for (size_t k = 0; k < B->n; k++) {
        long c = 0;
        while (mpz_cmp_ui(n, 1) > 0 && mpz_divisible_p(n, B->v[k])) { mpz_divexact(n, n, B->v[k]); c++; }
        if (!c) continue;
        Expr* ex = expr_expand(eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                       (Expr*[]){ expr_new_integer((int64_t)(sgn * c)), expr_copy((Expr*)e) }, 2)));
        f[nf++] = expr_new_function(expr_new_symbol(SYM_Power),
                      (Expr*[]){ expr_bigint_normalize(expr_new_bigint_from_mpz(B->v[k])), ex }, 2);
    }
    mpz_clear(n);
    Expr* r = nf == 0 ? expr_new_integer(1) : expr_new_function(expr_new_symbol(SYM_Times), f, nf);
    free(f);
    return r;
}

static Expr* nb_rebuild(const Expr* e, const NbList* B);
static Expr* nb_rebuild(const Expr* e, const NbList* B) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (nb_is_power(e)) {
        mpz_t n, d; mpz_init(n); mpz_init(d);
        nb_rat(e->data.function.args[0], n, d);
        Expr* x = nb_rebuild(e->data.function.args[1], B);   /* 4^x inside the exponent too */
        /* (-a)^x = (-1)^x a^x for a > 0 on the principal branch */
        Expr* sgn = mpz_sgn(n) < 0
            ? expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_new_integer(-1), expr_copy(x) }, 2)
            : expr_new_integer(1);
        mpz_abs(n, n);
        Expr* r = expr_new_function(expr_new_symbol(SYM_Times),
                      (Expr*[]){ sgn, nb_over_basis(n, x, B, 1), nb_over_basis(d, x, B, -1) }, 3);
        expr_free(x);
        mpz_clear(n); mpz_clear(d);
        return r;
    }
    size_t m = e->data.function.arg_count;
    Expr** a = malloc((m ? m : 1) * sizeof(Expr*));
    for (size_t i = 0; i < m; i++) a[i] = nb_rebuild(e->data.function.args[i], B);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, m);
    free(a);
    return r;
}

/* e with its numeric powers over one coprime basis, each b^t of the basis
 * abstracted to a generator symbol (expsplit.c) BEFORE anything evaluates --
 * only the numeric-base powers: symbolic ones stay for the core --
 * evaluated, the equal-exponent merge would fold 2^(1 - 2 e) 48603329^(1 - 2 e)
 * back into 97206658^(1 - 2 e) -- or NULL when no base splits.  The caller
 * simplifies the result and restores it through *tab. */
static Expr* simp_numeric_power_basis(const Expr* e, ExpSplitTab* tab) {
    NbList L = {0};
    nb_collect(e, &L);
    Expr* out = NULL;
    if (L.n >= 2 && nb_refine(&L)) {
        Expr* r = nb_rebuild(e, &L);
        /* Numeric bases only: a symbolic power such as (la^2)^ep must reach
         * the core whole, where the assumption power rules can split it
         * (la > 0: la^(2 ep)); abstracted, it never would. */
        out = expsplit_abstract_numeric(r, tab);
        expr_free(r);
    }
    for (size_t k = 0; k < L.n; k++) mpz_clear(L.v[k]);
    free(L.v);
    return out;
}

static Expr* builtin_simplify_core(Expr* res);

/* builtin_simplify_core, counted for Internal`SimplifyStats: its depth (only the
 * outermost call records the winning stage) and its inclusive CPU. */
static Expr* simp_core_counted(Expr* res) {
    double t0 = simp_stats_t0(SS_CORE);
    int* depth = simp_stats_depth_counter();
    (*depth)++;
    Expr* out = builtin_simplify_core(res);
    (*depth)--;
    simp_stats_note(SS_CORE, t0, out != NULL);
    return out;
}

/* ------------------------------------------------------------------ */
/*  Equations among the assumptions                                    */
/* ------------------------------------------------------------------ */

/* Simplify[e, p == q] uses the equation, as the reference does:
 * Simplify[x[1] + x[2], x[1] + x[2] == 1] is 1, Simplify[x^2 + y, x == y] is
 * y (1 + y).  For each variable of the polynomial equations, e is reduced
 * modulo them with that variable eliminated first (PolynomialReduce's
 * remainder), the remainder is simplified, and the simplest candidate wins
 * only if it is no more complex than the plain result -- a tie goes to
 * the reduced form, as in the reference (Simplify[x[1] (a
 * x[1] + b x[2]), x[1] + x[2] == 1] stays).  FeynCalc's FCFeynmanPrepare
 * reduces its Feynman parameters this way (Reduce -> True). */
static void simp_collect_equations(const Expr* a, Expr*** eqs, size_t* n, size_t* cap) {
    if (!a || a->type != EXPR_FUNCTION || a->data.function.head->type != EXPR_SYMBOL) return;
    const char* h = a->data.function.head->data.symbol.name;
    if (h == SYM_And || h == SYM_List) {
        for (size_t i = 0; i < a->data.function.arg_count; i++)
            simp_collect_equations(a->data.function.args[i], eqs, n, cap);
        return;
    }
    if (h == SYM_Equal && a->data.function.arg_count == 2) {
        if (*n == *cap) { *cap = *cap ? 2 * *cap : 4; *eqs = realloc(*eqs, sizeof(Expr*) * *cap); }
        (*eqs)[(*n)++] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
            (Expr*[]){ expr_copy(a->data.function.args[0]),
                       expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ expr_new_integer(-1), expr_copy(a->data.function.args[1]) }, 2) }, 2));
    }
}

static Expr* simp_reduce_by_equations(Expr* out, const Expr* assum) {
    Expr** eqs = NULL; size_t ne = 0, cap = 0;
    simp_collect_equations(assum, &eqs, &ne, &cap);
    if (ne == 0) { free(eqs); return out; }
    if (out->type == EXPR_FUNCTION && head_is(out, SYM_List)) {
        for (size_t i = 0; i < out->data.function.arg_count; i++)
            out->data.function.args[i] = simp_reduce_by_equations(out->data.function.args[i], assum);
        for (size_t i = 0; i < ne; i++) expr_free(eqs[i]);
        free(eqs);
        return out;
    }
    Expr** ea = malloc(sizeof(Expr*) * ne);
    for (size_t i = 0; i < ne; i++) ea[i] = expr_copy(eqs[i]);
    Expr* eqlist = expr_new_function(expr_new_symbol(SYM_List), ea, ne);
    free(ea);
    Expr* vars = eval_and_free(expr_new_function(expr_new_symbol(SYM_Variables),
                                                 (Expr*[]){ expr_copy(eqlist) }, 1));
    bool poly = true;
    for (size_t i = 0; i < ne && poly; i++) {
        Expr* pq = eval_and_free(expr_new_function(expr_new_symbol(SYM_PolynomialQ),
                                                   (Expr*[]){ expr_copy(eqs[i]), expr_copy(vars) }, 2));
        poly = pq->type == EXPR_SYMBOL && pq->data.symbol.name == SYM_True;
        expr_free(pq);
    }
    if (poly && vars->type == EXPR_FUNCTION && vars->data.function.arg_count > 0) {
        size_t best_score = simp_default_complexity(out);
        Expr* best = NULL;
        size_t nv = vars->data.function.arg_count;
        for (size_t k = 0; k < nv; k++) {
            Expr** order = malloc(sizeof(Expr*) * nv);
            order[0] = expr_copy(vars->data.function.args[k]);
            for (size_t j = 0, m = 1; j < nv; j++) if (j != k) order[m++] = expr_copy(vars->data.function.args[j]);
            Expr* ol = expr_new_function(expr_new_symbol(SYM_List), order, nv);
            free(order);
            Expr* pr = eval_and_free(expr_new_function(expr_new_symbol(SYM_PolynomialReduce),
                           (Expr*[]){ expr_copy(out), expr_copy(eqlist), ol }, 3));
            if (pr->type == EXPR_FUNCTION && head_is(pr, SYM_List) && pr->data.function.arg_count == 2) {
                Expr* rem = eval_and_free(expr_new_function(expr_new_symbol(SYM_Simplify),
                                (Expr*[]){ expr_copy(pr->data.function.args[1]) }, 1));
                size_t sc = simp_default_complexity(rem);
                if (best ? sc < best_score : sc <= best_score) { if (best) expr_free(best); best = rem; best_score = sc; }
                else expr_free(rem);
            }
            expr_free(pr);
        }
        if (best) { expr_free(out); out = best; }
    }
    expr_free(vars);
    expr_free(eqlist);
    for (size_t i = 0; i < ne; i++) expr_free(eqs[i]);
    free(eqs);
    return out;
}

/* The assumptions a Simplify call carries: its positional second argument
 * and an Assumptions -> option (borrowed). */
static const Expr* simp_call_assumptions(const Expr* res, const Expr** opt) {
    const Expr* pos = NULL;
    *opt = NULL;
    for (size_t i = 1; i < res->data.function.arg_count; i++) {
        const Expr* a = res->data.function.args[i];
        if (is_rule_with_lhs((Expr*)a, "Assumptions")) *opt = a->data.function.args[1];
        else if (!pos && !(a->type == EXPR_FUNCTION && (head_is((Expr*)a, SYM_Rule) || head_is((Expr*)a, SYM_RuleDelayed))))
            pos = a;
    }
    return pos;
}

static Expr* builtin_simplify_inner(Expr* res);

/* ---- Boolean minimisation (audit Simplify#3) ----------------------------
 * A pure Boolean expression -- And/Or/Not/Xor/Nand/Nor/Xnor/Implies/
 * Equivalent over at most SB_MAX_ATOMS atoms (anything that is not a logical
 * connective is an atom: a, x > 0, f[y]) -- is decided by its truth table:
 * a tautology is True, a contradiction False, and anything else is replaced
 * by a minimal sum of prime implicants (Quine-McCluskey, greedy cover) when
 * that is strictly smaller.  Treating related atoms (x > 0, x < 0) as
 * independent only loses simplifications: an identity of the free Boolean
 * algebra holds for every assignment, so it holds for these too.
 * Simplify[a && !a] -> False, Simplify[a || !a] -> True,
 * Simplify[(a && b) || (a && !b)] -> a. */
#define SB_MAX_ATOMS 8

static const char* sb_nand, *sb_nor, *sb_xnor;

static int sb_is_conn(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return 0;
    const char* h = e->data.function.head->data.symbol.name;
    return h == SYM_And || h == SYM_Or || h == SYM_Not || h == SYM_Xor ||
           h == SYM_Implies || h == SYM_Equivalent || h == sb_nand || h == sb_nor ||
           h == sb_xnor;
}

/* Collect the atoms of e; false when there are too many or e is not a
 * Boolean expression at all. */
static bool sb_atoms(const Expr* e, const Expr** atoms, int* na) {
    if (e->type == EXPR_SYMBOL &&
        (e->data.symbol.name == SYM_True || e->data.symbol.name == SYM_False)) return true;
    if (sb_is_conn(e)) {
        if (e->data.function.head->data.symbol.name == SYM_Not && e->data.function.arg_count != 1)
            return false;
        if (e->data.function.head->data.symbol.name == SYM_Implies && e->data.function.arg_count != 2)
            return false;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!sb_atoms(e->data.function.args[i], atoms, na)) return false;
        return true;
    }
    /* a number, string or list is not a truth value */
    if (e->type != EXPR_SYMBOL && e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_List)) return false;
    for (int i = 0; i < *na; i++) if (expr_eq((Expr*)atoms[i], (Expr*)e)) return true;
    if (*na >= SB_MAX_ATOMS) return false;
    atoms[(*na)++] = e;
    return true;
}

static int sb_eval(const Expr* e, const Expr** atoms, int na, unsigned bits) {
    if (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True) return 1;
    if (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_False) return 0;
    if (!sb_is_conn(e)) {
        for (int i = 0; i < na; i++)
            if (expr_eq((Expr*)atoms[i], (Expr*)e)) return (int)((bits >> i) & 1u);
        return 0;
    }
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Not) return !sb_eval(e->data.function.args[0], atoms, na, bits);
    if (h == SYM_Implies)
        return !sb_eval(e->data.function.args[0], atoms, na, bits) ||
               sb_eval(e->data.function.args[1], atoms, na, bits);
    int acc_and = 1, acc_or = 0, acc_xor = 0, all_eq = 1, first = -1;
    for (size_t i = 0; i < n; i++) {
        int v = sb_eval(e->data.function.args[i], atoms, na, bits);
        acc_and &= v; acc_or |= v; acc_xor ^= v;
        if (first < 0) first = v; else if (v != first) all_eq = 0;
    }
    if (h == SYM_And) return acc_and;
    if (h == SYM_Or) return acc_or;
    if (h == SYM_Xor) return acc_xor;
    if (h == sb_nand) return !acc_and;
    if (h == sb_nor) return !acc_or;
    if (h == sb_xnor) return !acc_xor;
    return all_eq;                                   /* Equivalent */
}

static size_t sb_leaves(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return 1;
    size_t c = sb_leaves(e->data.function.head);
    for (size_t i = 0; i < e->data.function.arg_count; i++) c += sb_leaves(e->data.function.args[i]);
    return c;
}

typedef struct { unsigned val, mask; bool used; } SbImp;

/* ---- Univariate inequality systems (audit Simplify#4) ---------------------
 * An And/Or/Not of real comparisons, every side a polynomial in ONE symbol v
 * with exact coefficients, is decided by the univariate real solver: Reduce
 * gives its solution set, which is True/False (x < 2 && x > 3 is False) or a
 * smaller description of it (x > 3 && x > 2 is x > 3).  The leaf walk collects
 * v and rejects anything else; the Reduce form is taken only when strictly
 * smaller by LeafCount. */
static bool simp_ineq_leaves(const Expr* e, Expr** var, int depth) {
    if (depth > 32 || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_And || h == SYM_Or || h == SYM_Not) {
        if (n == 0) return false;
        for (size_t i = 0; i < n; i++)
            if (!simp_ineq_leaves(e->data.function.args[i], var, depth + 1)) return false;
        return true;
    }
    if (!(h == SYM_Less || h == SYM_LessEqual || h == SYM_Greater || h == SYM_GreaterEqual ||
          h == SYM_Inequality))
        return false;
    for (size_t i = 0; i < n; i++) {
        const Expr* side = e->data.function.args[i];
        if (h == SYM_Inequality && (i % 2) == 1) continue;     /* the relation symbols */
        if (internal_contains_inexact(side)) return false;
        Expr* vs = eval_and_free(expr_new_function(expr_new_symbol(SYM_Variables),
                       (Expr*[]){ expr_copy((Expr*)side) }, 1));
        bool ok = vs && head_is(vs, SYM_List);
        for (size_t j = 0; ok && j < vs->data.function.arg_count; j++) {
            Expr* s = vs->data.function.args[j];
            if (s->type != EXPR_SYMBOL) ok = false;
            else if (!*var) *var = expr_copy(s);
            else if (!expr_eq(*var, s)) ok = false;
        }
        if (ok) {
            Expr* pq = eval_and_free(expr_new_function(expr_new_symbol(SYM_PolynomialQ),
                           (Expr*[]){ expr_copy((Expr*)side),
                                      *var ? expr_copy(*var) : expr_new_symbol("System`$simpNoVar") }, 2));
            ok = pq && pq->type == EXPR_SYMBOL && pq->data.symbol.name == SYM_True;
            if (pq) expr_free(pq);
        }
        if (vs) expr_free(vs);
        if (!ok) return false;
    }
    return true;
}

static size_t simp_leafcount(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return 1;
    size_t n = simp_leafcount(e->data.function.head);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        n += simp_leafcount(e->data.function.args[i]);
    return n;
}

/* Re-entry guard: Reduce may Simplify its own conditions, which must not come
 * back here (a TimeConstrained unwind counter, registered in simp init). */
static int g_simp_ui_depth = 0;
int* simp_ui_depth_counter(void) { return &g_simp_ui_depth; }

/* The Reduce form of a univariate boolean combination `e` of relations in
 * `var` (consumed), or NULL when it is not strictly smaller. */
static Expr* simp_reduce_univariate(const Expr* e, Expr* var) {
    g_simp_ui_depth++;
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Reduce),
                  (Expr*[]){ expr_copy((Expr*)e), var, expr_new_symbol(SYM_Reals) }, 3));
    if (g_simp_ui_depth > 0) g_simp_ui_depth--;
    if (!r || eval_is_inflight_unwind(r) || head_is(r, SYM_Reduce) ||
        !(r->type == EXPR_SYMBOL || simp_leafcount(r) < simp_leafcount(e))) {
        if (r) expr_free(r);
        return NULL;
    }
    return r;
}

/* Merge the order relations of a boolean combination.  When the whole of `e`
 * is univariate it is reduced at once.  Otherwise the top-level operands of an
 * And (Or) are grouped by the one variable each mentions -- an operand that is
 * a univariate combination of relations -- and every group of two or more is
 * reduced on its own: x > 1 && y > 0 && x > 2 is x > 2 && y > 0.  Operands
 * coupling several variables (x + y > 0) or that are not relations are kept as
 * they are.  Each Reduce is an equivalence over the Reals, so the result is
 * equivalent to `e` under any assumptions; it is returned only when strictly
 * smaller than `e`. */
static Expr* simp_univariate_inequalities(const Expr* e) {
    if (g_simp_ui_depth > 0) return NULL;
    if (!(head_is(e, SYM_And) || head_is(e, SYM_Or))) return NULL;
    Expr* var = NULL;
    if (simp_ineq_leaves(e, &var, 0) && var) return simp_reduce_univariate(e, var);
    if (var) expr_free(var);

    size_t n = e->data.function.arg_count;
    Expr** vars = calloc(n, sizeof(Expr*));        /* operand -> its variable */
    for (size_t i = 0; i < n; i++) {
        Expr* v = NULL;
        if (simp_ineq_leaves(e->data.function.args[i], &v, 0) && v) vars[i] = v;
        else if (v) expr_free(v);
    }
    Expr** out = calloc(n, sizeof(Expr*));
    size_t nout = 0;
    bool changed = false;
    bool* used = calloc(n, sizeof(bool));
    for (size_t i = 0; i < n; i++) {
        if (used[i]) continue;
        used[i] = true;
        if (!vars[i]) { out[nout++] = expr_copy(e->data.function.args[i]); continue; }
        size_t cnt = 1;
        for (size_t j = i + 1; j < n; j++)
            if (!used[j] && vars[j] && expr_eq(vars[i], vars[j])) cnt++;
        if (cnt == 1) { out[nout++] = expr_copy(e->data.function.args[i]); continue; }
        Expr** g = malloc(cnt * sizeof(Expr*));
        size_t ng = 0;
        g[ng++] = expr_copy(e->data.function.args[i]);
        for (size_t j = i + 1; j < n; j++)
            if (!used[j] && vars[j] && expr_eq(vars[i], vars[j])) {
                used[j] = true;
                g[ng++] = expr_copy(e->data.function.args[j]);
            }
        Expr* grp = expr_new_function(expr_copy(e->data.function.head), g, ng);
        free(g);
        Expr* r = simp_reduce_univariate(grp, expr_copy(vars[i]));
        if (r) { changed = true; out[nout++] = r; expr_free(grp); }
        else out[nout++] = grp;      /* flattened by the evaluation below */
    }
    for (size_t i = 0; i < n; i++) if (vars[i]) expr_free(vars[i]);
    free(vars);
    free(used);
    if (!changed) {
        for (size_t i = 0; i < nout; i++) expr_free(out[i]);
        free(out);
        return NULL;
    }
    Expr* r = eval_and_free(expr_new_function(expr_copy(e->data.function.head), out, nout));
    free(out);
    if (!r || eval_is_inflight_unwind(r) || !(r->type == EXPR_SYMBOL ||
        simp_leafcount(r) < simp_leafcount(e))) {
        if (r) expr_free(r);
        return NULL;
    }
    return r;
}

static Expr* simp_boolean_minimize(const Expr* e) {
    if (!sb_nand) {
        sb_nand = intern_symbol("Nand");
        sb_nor  = intern_symbol("Nor");
        sb_xnor = intern_symbol("Xnor");
    }
    if (!sb_is_conn(e)) return NULL;
    const Expr* atoms[SB_MAX_ATOMS];
    int na = 0;
    if (!sb_atoms(e, atoms, &na)) return NULL;
    /* canonical atom order, so the answer does not depend on the input's */
    for (int i = 1; i < na; i++)
        for (int j = i; j > 0 && expr_compare((Expr*)atoms[j - 1], (Expr*)atoms[j]) > 0; j--) {
            const Expr* t = atoms[j]; atoms[j] = atoms[j - 1]; atoms[j - 1] = t;
        }
    unsigned rows = 1u << na;
    bool tt[1u << SB_MAX_ATOMS];
    unsigned ones = 0;
    for (unsigned b = 0; b < rows; b++) { tt[b] = sb_eval(e, atoms, na, b) != 0; ones += tt[b]; }
    if (ones == 0) return expr_new_symbol(SYM_False);
    if (ones == rows) return expr_new_symbol(SYM_True);

    /* Quine-McCluskey: merge implicants differing in one cared-for bit. */
    size_t cap = 4096, n = 0;
    SbImp* cur = malloc(cap * sizeof(SbImp));
    SbImp* primes = malloc(cap * sizeof(SbImp));
    size_t np = 0;
    if (!cur || !primes) { free(cur); free(primes); return NULL; }
    for (unsigned b = 0; b < rows; b++) if (tt[b]) { cur[n].val = b; cur[n].mask = 0; cur[n].used = false; n++; }
    while (n > 0) {
        SbImp* next = malloc(cap * sizeof(SbImp));
        size_t nn = 0;
        if (!next) { free(cur); free(primes); return NULL; }
        for (size_t i = 0; i < n; i++)
            for (size_t j = i + 1; j < n; j++) {
                if (cur[i].mask != cur[j].mask) continue;
                unsigned d = cur[i].val ^ cur[j].val;
                if (d == 0 || (d & (d - 1))) continue;
                cur[i].used = cur[j].used = true;
                unsigned v = cur[i].val & ~d, m = cur[i].mask | d;
                bool dup = false;
                for (size_t k = 0; k < nn && !dup; k++) dup = next[k].val == v && next[k].mask == m;
                if (!dup && nn < cap) { next[nn].val = v; next[nn].mask = m; next[nn].used = false; nn++; }
            }
        for (size_t i = 0; i < n; i++)
            if (!cur[i].used && np < cap) primes[np++] = cur[i];
        free(cur);
        cur = next; n = nn;
    }
    free(cur);

    /* Greedy cover: essential primes are taken by the same rule (the prime
     * covering the most uncovered minterms, fewest literals on a tie). */
    bool covered[1u << SB_MAX_ATOMS];
    for (unsigned b = 0; b < rows; b++) covered[b] = !tt[b];
    size_t* pick = malloc((np ? np : 1) * sizeof(size_t));
    size_t npick = 0;
    for (;;) {
        bool left = false;
        for (unsigned b = 0; b < rows && !left; b++) if (!covered[b]) left = true;
        if (!left) break;
        size_t best = np; unsigned bestc = 0; int bestlit = 99;
        for (size_t i = 0; i < np; i++) {
            unsigned c = 0;
            for (unsigned b = 0; b < rows; b++)
                if (!covered[b] && (b & ~primes[i].mask) == primes[i].val) c++;
            int lit = 0;
            for (int k = 0; k < na; k++) if (!((primes[i].mask >> k) & 1u)) lit++;
            if (c > bestc || (c == bestc && c > 0 && lit < bestlit)) { best = i; bestc = c; bestlit = lit; }
        }
        if (best == np) break;
        pick[npick++] = best;
        for (unsigned b = 0; b < rows; b++)
            if ((b & ~primes[best].mask) == primes[best].val) covered[b] = true;
    }

    Expr** terms = malloc((npick ? npick : 1) * sizeof(Expr*));
    for (size_t t = 0; t < npick; t++) {
        SbImp* p = &primes[pick[t]];
        Expr* lits[SB_MAX_ATOMS];
        int nl = 0;
        for (int k = 0; k < na; k++) {
            if ((p->mask >> k) & 1u) continue;
            Expr* a = expr_copy((Expr*)atoms[k]);
            lits[nl++] = ((p->val >> k) & 1u) ? a
                       : expr_new_function(expr_new_symbol(SYM_Not), &a, 1);
        }
        terms[t] = (nl == 1) ? lits[0] : expr_new_function(expr_new_symbol(SYM_And), lits, (size_t)nl);
    }
    Expr* out = (npick == 1) ? terms[0] : expr_new_function(expr_new_symbol(SYM_Or), terms, npick);
    free(terms); free(pick); free(primes);
    out = eval_and_free(out);
    if (sb_leaves(out) >= sb_leaves(e)) { expr_free(out); return NULL; }
    return out;
}

/* Is t a term carrying a reciprocal power (c/x, x^-2 y, ...)? */
static bool simp_term_has_reciprocal(const Expr* t) {
    const Expr* const* fs = &t;
    size_t n = 1;
    if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
        t->data.function.head->data.symbol.name == SYM_Times) {
        fs = (const Expr* const*)t->data.function.args;
        n = t->data.function.arg_count;
    }
    for (size_t i = 0; i < n; i++) {
        const Expr* f = fs[i];
        if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
            f->data.function.head->data.symbol.name == SYM_Power &&
            f->data.function.arg_count == 2) {
            const Expr* x = f->data.function.args[1];
            if ((x->type == EXPR_INTEGER && x->data.integer < 0) ||
                (x->type == EXPR_FUNCTION && x->data.function.head->type == EXPR_SYMBOL &&
                 x->data.function.head->data.symbol.name == SYM_Rational &&
                 x->data.function.args[0]->type == EXPR_INTEGER &&
                 x->data.function.args[0]->data.integer < 0))
                return true;
        }
    }
    return false;
}

/* Is p a sum with a term carrying a reciprocal power? */
static bool simp_is_divided_sum(const Expr* p) {
    if (p->type != EXPR_FUNCTION || p->data.function.head->type != EXPR_SYMBOL ||
        p->data.function.head->data.symbol.name != SYM_Plus) return false;
    for (size_t i = 0; i < p->data.function.arg_count; i++)
        if (simp_term_has_reciprocal(p->data.function.args[i])) return true;
    return false;
}

/* Does e hold a divided sum anywhere? */
static bool simp_has_divided_sum(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (simp_is_divided_sum(e)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (simp_has_divided_sum(e->data.function.args[i])) return true;
    return false;
}

/* Does e hold, anywhere, a product with a divided-sum factor:
 * c (p/x + q), (x^-1 + x^2)/2? */
static bool simp_has_divided_sum_factor(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Times) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (simp_is_divided_sum(e->data.function.args[i])) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (simp_has_divided_sum_factor(e->data.function.args[i])) return true;
    return false;
}

/* e with every divided-sum factor of a product put over its common
 * denominator (Together), re-evaluated; NULL when nothing changes. */
static Expr* simp_rejoin_divided_sum_factors(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return NULL;
    size_t n = e->data.function.arg_count;
    bool is_times = e->data.function.head->type == EXPR_SYMBOL &&
                    e->data.function.head->data.symbol.name == SYM_Times;
    Expr** args = NULL;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = e->data.function.args[i];
        Expr* na = NULL;
        if (is_times && simp_is_divided_sum(a)) {
            /* Together, then the numerator's integer content out:
             * -2 + 6/x -> (2 (3 - x))/x as one factor */
            Expr* t = eval_and_free(expr_new_function(expr_new_symbol(SYM_Together),
                                 (Expr*[]){ expr_copy((Expr*)a) }, 1));
            Expr* num = eval_and_free(expr_new_function(expr_new_symbol(SYM_FactorTerms),
                (Expr*[]){ eval_and_free(expr_new_function(expr_new_symbol(SYM_Numerator),
                               (Expr*[]){ expr_copy(t) }, 1)) }, 1));
            Expr* den = eval_and_free(expr_new_function(expr_new_symbol(SYM_Denominator),
                               (Expr*[]){ t }, 1));
            na = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ num, expr_new_function(expr_new_symbol(SYM_Power),
                                    (Expr*[]){ den, expr_new_integer(-1) }, 2) }, 2));
        } else {
            na = simp_rejoin_divided_sum_factors(a);
        }
        if (na) {
            if (!args) {
                args = malloc(sizeof(Expr*) * (n ? n : 1));
                for (size_t k = 0; k < n; k++) args[k] = NULL;
            }
            args[i] = na;
        }
    }
    if (!args) return NULL;
    for (size_t k = 0; k < n; k++)
        if (!args[k]) args[k] = expr_copy(e->data.function.args[k]);
    Expr* r = eval_and_free(expr_new_function(expr_copy(e->data.function.head), args, n));
    free(args);
    return r;
}

/* The field normal form of a rational function whose coefficients carry a
 * nested constant radical (algfield_normalize, Together over the number field
 * of the coefficients), when it scores strictly below the input; else NULL. */
static Expr* simp_nested_constant_field(const Expr* expr, const Expr* complexity) {
    if (!algfield_has_nested_constant_radical(expr)) return NULL;
    Expr* r = algfield_normalize(expr, SYM_Together);
    if (!r) return NULL;
    if (score_with_func(r, complexity) >= score_with_func(expr, complexity)) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* Simplify[e, ll] / Simplify[e, Assumptions -> ll]: a LinkedList of
 * assumptions means what the List of them means, their conjunction. The call
 * again with each such LinkedList replaced by And of its elements (read from
 * the slots), or NULL when no assumption is a LinkedList. */
static Expr* simp_ll_assumptions(const Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr** args = NULL;
    for (size_t i = 1; i < argc; i++) {
        const Expr* a = res->data.function.args[i];
        bool opt = is_rule_with_lhs((Expr*)a, "Assumptions");
        const Expr* v = opt ? a->data.function.args[1] : a;
        if (v->type != EXPR_LINKEDLIST) continue;
        if (!args) {
            args = malloc(sizeof(Expr*) * argc);
            for (size_t j = 0; j < argc; j++) args[j] = expr_copy(res->data.function.args[j]);
        }
        Expr* conj = eval_and_free(ll_call_with_elements(expr_new_symbol(SYM_And), v->data.llist));
        if (opt) {
            Expr* r = expr_copy(a->data.function.args[0]);
            conj = expr_new_function(expr_copy(a->data.function.head), (Expr*[]){ r, conj }, 2);
        }
        expr_free(args[i]);
        args[i] = conj;
    }
    if (!args) return NULL;
    Expr* out = expr_new_function(expr_copy(res->data.function.head), args, argc);
    free(args);
    return out;
}

static Expr* builtin_simplify_impl(Expr* res);

/* Simplify's entry: the exponential-form gate (simp_search.c) is set from the
 * whole input for the duration of the call. */
Expr* builtin_simplify(Expr* res) {
    int saved = (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 1)
              ? simp_exp_gate_enter(res->data.function.args[0])
              : *simp_exp_gate_slot();
    Expr* out = builtin_simplify_impl(res);
    simp_exp_gate_leave(saved);
    return out;
}

/* ---- Inputs that are already as simple as Simplify can make them ---------
 *
 * Simplify searches dozens of transforms (Factor over FLINT, Together, Apart,
 * per-variable Collect, ...) and keeps the cheapest form.  For two shapes the
 * search cannot win, and paying for it cost 100-400 us a call where the
 * reference implementation answers in a few: Rubi calls Simplify hundreds of
 * times per integral on exactly these shapes (d x^2, b/d, b c - a d,
 * -1 + m + 2 p).
 *
 *   A monomial: an exact rational coefficient times distinct free symbols to
 *   non-zero integer powers (x^2/(b d), -b/d, 3 x).  No rewrite of a single
 *   power product is shorter.
 *
 *   A "separated" polynomial: a sum of such monomials with integer
 *   coefficients whose content is 1, positive integer exponents, no two
 *   terms sharing a symbol, and some symbol of degree one (a + b x, b c - a d,
 *   -1 + m + 2 p).  Disjoint terms leave Collect nothing to group and Together,
 *   Apart, Expand nothing to do.  It is irreducible: if v has degree one,
 *   f = g v + h with g = (its term)/v a monomial whose symbols h does not
 *   contain, so a factor of f would divide gcd(g, h), a number, and the
 *   content is 1.
 *
 *   A product of such pieces (simp_simple_product).
 *
 * A free symbol here is an unprotected symbol with no value (system constants
 * such as Pi are protected).  Only Simplify[e] with no options and $Assumptions
 * True: assumptions can rewrite a monomial (Simplify[Sqrt[x^2]] is not one, but
 * Simplify[x y, x == 0] is 0). */
static bool simp_free_symbol(const Expr* e) {
    if (e->type != EXPR_SYMBOL) return false;
    const char* nm = e->data.symbol.name;
    if (get_attributes(nm) & ATTR_PROTECTED) return false;
    return symtab_get_own_values(nm) == NULL;
}

#define SIMP_FP_MAXV 32
typedef struct { const char* v[SIMP_FP_MAXV]; int n; bool linear; } SimpFpVars;

/* A power product of distinct free symbols (each to a non-zero integer power,
 * positive only when `positive`), its symbols added to *vs. */
static bool simp_fp_factor(const Expr* f, bool positive, SimpFpVars* vs) {
    const Expr* b = f;
    int64_t k = 1;
    if (head_is(f, SYM_Power) && f->data.function.arg_count == 2) {
        const Expr* ex = f->data.function.args[1];
        if (ex->type != EXPR_INTEGER || ex->data.integer == 0) return false;
        if (positive && ex->data.integer < 0) return false;
        b = f->data.function.args[0];
        k = ex->data.integer;
    }
    if (!simp_free_symbol(b) || vs->n == SIMP_FP_MAXV) return false;
    for (int i = 0; i < vs->n; i++) if (vs->v[i] == b->data.symbol.name) return false;
    vs->v[vs->n++] = b->data.symbol.name;
    if (k == 1) vs->linear = true;
    return true;
}

/* c * p1 * ... * pk; *coef gets c (NULL for 1). */
static bool simp_fp_monomial(const Expr* t, bool positive, bool int_coef,
                             SimpFpVars* vs, const Expr** coef) {
    *coef = NULL;
    if (!head_is(t, SYM_Times)) return simp_fp_factor(t, positive, vs);
    size_t n = t->data.function.arg_count;
    for (size_t i = 0; i < n; i++) {
        const Expr* f = t->data.function.args[i];
        if (i == 0 && (f->type == EXPR_INTEGER || (!int_coef && head_is(f, SYM_Rational)))) {
            *coef = f;
            continue;
        }
        if (!simp_fp_factor(f, positive, vs)) return false;
    }
    return vs->n > 0;
}

static int64_t simp_fp_gcd(int64_t a, int64_t b) {
    while (b) { int64_t t = a % b; a = b; b = t; }
    return a;
}

static bool simp_separated_sum(const Expr* e, SimpFpVars* vs);

/* SimplifyCount(-s) - SimplifyCount(s) for a sum s: what writing a factor's
 * base the other way round would cost (negative: it would pay). */
static long simp_flip_cost(const Expr* s) {
    Expr* neg = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)s) }, 2);
    Expr* ne = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand), &neg, 1));
    if (!ne) return -1;
    long d = (long)simp_default_complexity(ne) - (long)simp_default_complexity(s);
    expr_free(ne);
    return d;
}

/* A product of an optional rational coefficient, powers of distinct free
 * symbols with non-zero rational exponents, and non-zero integer powers of
 * separated sums no two of which share their set of symbols (so none is the
 * negative of another): ((b c - a d)^5 x^2)/(b^(9/2) d^(11/2)).  Each factor is
 * as simple as it gets and no two can combine.  The one move left is a sign:
 * Simplify writes a base the other way round, (-c^2 + 2 d)^3 as
 * -(c^2 - 2 d)^3, when that scores lower.  So every base must not score lower
 * negated, and when the coefficient is negative -- which an odd power's flip
 * would absorb, saving up to 3 -- an odd power's base must score more than 3
 * worse negated. */
static bool simp_simple_product(const Expr* e) {
    if (!head_is(e, SYM_Times)) return false;
    size_t n = e->data.function.arg_count;
    const char* syms[SIMP_FP_MAXV]; int ns = 0;
    bool recip_sym[SIMP_FP_MAXV];
    SimpFpVars sums[8]; int nsum = 0;
    bool sum_unit_pos[8];
    const Expr* f0 = e->data.function.args[0];
    bool neg_coef = (f0->type == EXPR_INTEGER && f0->data.integer < 0) ||
                    (head_is(f0, SYM_Rational) && f0->data.function.args[0]->type == EXPR_INTEGER &&
                     f0->data.function.args[0]->data.integer < 0);
    bool recip_sum = false, unit_sum = false;
    int nrecip = 0;
    long odd_min = -1; int odd_at = -1;
    for (size_t i = 0; i < n; i++) {
        const Expr* f = e->data.function.args[i];
        if (i == 0 && (f->type == EXPR_INTEGER || head_is(f, SYM_Rational))) continue;
        const Expr* b = f;
        const Expr* ex = NULL;
        if (head_is(f, SYM_Power) && f->data.function.arg_count == 2) {
            b = f->data.function.args[0];
            ex = f->data.function.args[1];
            bool negx = (ex->type == EXPR_INTEGER && ex->data.integer < 0) ||
                        (head_is(ex, SYM_Rational) && ex->data.function.args[0]->type == EXPR_INTEGER &&
                         ex->data.function.args[0]->data.integer < 0);
            if (negx) nrecip++;
        }
        if (b->type == EXPR_SYMBOL) {
            if (ex && !(ex->type == EXPR_INTEGER && ex->data.integer != 0) &&
                !head_is(ex, SYM_Rational)) return false;
            if (!simp_free_symbol(b) || ns == SIMP_FP_MAXV) return false;
            for (int k = 0; k < ns; k++) if (syms[k] == b->data.symbol.name) return false;
            recip_sym[ns] = ex && !(ex->type == EXPR_INTEGER && ex->data.integer > 0) &&
                            !(head_is(ex, SYM_Rational) && ex->data.function.args[0]->type == EXPR_INTEGER &&
                              ex->data.function.args[0]->data.integer > 0);
            syms[ns++] = b->data.symbol.name;
            continue;
        }
        if (!head_is(b, SYM_Plus) || nsum == 8) return false;
        bool frac = ex && head_is(ex, SYM_Rational);       /* Sqrt[a + b x], (c + d x)^(5/2) */
        if (ex && !frac && !(ex->type == EXPR_INTEGER && ex->data.integer != 0)) return false;
        SimpFpVars* vs = &sums[nsum];
        vs->n = 0; vs->linear = false;
        if (!simp_separated_sum(b, vs)) return false;
        for (int k = 0; k < nsum; k++) {          /* same symbols: may be +-each other */
            if (sums[k].n != vs->n) continue;
            bool same = true;
            for (int u = 0; u < vs->n && same; u++) {
                bool found = false;
                for (int w = 0; w < vs->n && !found; w++) found = sums[k].v[w] == vs->v[u];
                same = found;
            }
            if (same) return false;
        }
        long flip = simp_flip_cost(b);
        if (flip < 0) return false;
        bool odd = !frac && (!ex || (ex->data.integer % 2 != 0));
        if (odd) {
            if (odd_at < 0 || flip < odd_min) { odd_min = flip; odd_at = (int)i; }
        }
        if (ex && !frac && ex->data.integer == -1) recip_sum = true;
        if (!ex || (!frac && ex->data.integer == -1)) unit_sum = true;
        sum_unit_pos[nsum] = !ex;
        nsum++;
    }
    /* (a + 3 b)/b is dearer than 3 + a/b: a sum to the power 1 that shares a
     * symbol with a reciprocal factor may be divided term by term. */
    for (int k = 0; k < nsum; k++) {
        if (!sum_unit_pos[k]) continue;
        for (int u = 0; u < sums[k].n; u++)
            for (int w = 0; w < ns; w++)
                if (recip_sym[w] && syms[w] == sums[k].v[u]) return false;
    }
    /* x^-1 (a + b)^-1 is dearer than (a x + b x)^-1: a reciprocal sum beside
     * another reciprocal factor may be multiplied out (ExpandDenominator). */
    if (recip_sum && nrecip > 1) return false;
    /* (a + 2 b)/2 is dearer than a/2 + b: a fractional coefficient may be
     * multiplied into a sum to the power 1 or -1. */
    if (unit_sum && head_is(f0, SYM_Rational)) return false;
    /* A negative coefficient may be absorbed by writing an odd power's base the
     * other way round (-(c^2 - 2 d)^3 -> (-c^2 + 2 d)^3), which saves up to 3;
     * whether the search does so depends on more than the two costs, so such a
     * product is left to it unless the flip is clearly dearer. */
    if (neg_coef && odd_at >= 0 && odd_min <= 3) return false;
    return ns + nsum > 0;
}

/* A copy of e when Simplify cannot improve on it (see above); NULL otherwise. */
static Expr* simp_already_simple(const Expr* e) {
    SimpFpVars vs; vs.n = 0; vs.linear = false;
    const Expr* c = NULL;
    if (head_is(e, SYM_Plus)) return simp_separated_sum(e, &vs) ? expr_copy((Expr*)e) : NULL;
    if (simp_fp_monomial(e, false, false, &vs, &c)) return expr_copy((Expr*)e);
    return simp_simple_product(e) ? expr_copy((Expr*)e) : NULL;
}

static bool simp_separated_sum(const Expr* e, SimpFpVars* vs0) {
    SimpFpVars vs; vs.n = 0; vs.linear = false;
    const Expr* c = NULL;
    size_t n = e->data.function.arg_count;
    if (n < 2) return false;
    int64_t g = 0;                       /* gcd of the |coefficients| so far */
    bool constant = false;
    for (size_t i = 0; i < n; i++) {
        const Expr* t = e->data.function.args[i];
        if (t->type == EXPR_INTEGER) {   /* the constant term, once */
            if (constant) return false;
            constant = true;
            c = t;
        } else {
            int before = vs.n;
            if (!simp_fp_monomial(t, true, true, &vs, &c) || vs.n == before) return false;
        }
        int64_t k = c ? c->data.integer : 1;
        if (k == INT64_MIN || k == 0) return false;
        g = simp_fp_gcd(g, k < 0 ? -k : k);
    }
    *vs0 = vs;
    return vs.linear && g == 1;
}

static Expr* builtin_simplify_impl(Expr* res) {
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 1 &&
        res->data.function.head->type == EXPR_SYMBOL &&
        res->data.function.head->data.symbol.name == SYM_Simplify) {
        Expr* d = read_dollar_assumptions();
        bool trivial = d && d->type == EXPR_SYMBOL && d->data.symbol.name == SYM_True;
        if (d) expr_free(d);
        Expr* simple = trivial ? simp_already_simple(res->data.function.args[0]) : NULL;
        if (simple) return simple;
    }
    /* A LinkedList expression maps as a List does: one call per element, the
     * answers in a new LinkedList (linkedlist.h, ll_map_arg). */
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 1 &&
        res->data.function.args[0]->type == EXPR_LINKEDLIST)
        return ll_map_arg(res, 0);
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 2) {
        Expr* again = simp_ll_assumptions(res);
        if (again) return again;
    }
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 1) {
        /* Boole[c] / ConditionalExpression[v, c] whose condition the
         * assumptions decide: Refine settles it (Simplify[Boole[x > 0],
         * x > 0] is 1), and the settled form is simplified in turn.  A
         * Refine that changes nothing falls through, so this cannot loop. */
        Expr* e0 = res->data.function.args[0];
        if (sf_contains_head(e0, SYM_Boole) || sf_contains_head(e0, SYM_ConditionalExpression) ||
            sf_contains_head(e0, SYM_Max) || sf_contains_head(e0, SYM_Min)) {   /* FullSimplify#3 */
            size_t n = res->data.function.arg_count;
            /* Refine takes the expression and the assumptions (positional or
             * an Assumptions option); Simplify's other options are not its. */
            Expr* assum = NULL;
            for (size_t i = 1; i < n && !assum; i++) {
                Expr* ai = res->data.function.args[i];
                bool rule = (head_is(ai, SYM_Rule) || head_is(ai, SYM_RuleDelayed)) &&
                            ai->data.function.arg_count == 2;
                bool assum_opt = rule && ai->data.function.args[0]->type == EXPR_SYMBOL &&
                                 ai->data.function.args[0]->data.symbol.name == SYM_Assumptions;
                if (!rule || assum_opt) assum = ai;
            }
            Expr* r = NULL;
            Expr* dollar = assum ? NULL : read_dollar_assumptions();  /* FullSimplify binds it */
            if (dollar && dollar->type == EXPR_SYMBOL && dollar->data.symbol.name == SYM_True) {
                expr_free(dollar);
                dollar = NULL;
            }
            if (dollar) assum = dollar;
            if (assum) {
                Expr* ref = expr_new_function(expr_new_symbol(SYM_Refine),
                                (Expr*[]){ expr_copy(e0), expr_copy(assum) }, 2);
                r = evaluate(ref);
                expr_free(ref);
            }
            if (dollar) expr_free(dollar);
            if (r && !eval_is_inflight_unwind(r) && !expr_eq(r, e0) && !head_is(r, SYM_Refine)) {
                Expr* call = expr_new_function(expr_copy(res->data.function.head), NULL, n);
                call->data.function.args[0] = r;
                for (size_t i = 1; i < n; i++) call->data.function.args[i] = expr_copy(res->data.function.args[i]);
                Expr* out = evaluate(call);
                expr_free(call);
                return out;
            }
            if (r) expr_free(r);
        }
    }
    /* A predicate the assumptions settle is decided outright, as Refine
     * decides it: Simplify[x > 0, x > 1] is True, Simplify[x > 0, x < 0]
     * False, Simplify[x^2 >= 0, x in Reals] True (audit Simplify#2,
     * FullSimplify#1).  Only a True/False verdict is taken; anything else
     * goes through the ordinary pipeline.  With no positional or option
     * assumption the ambient $Assumptions decide it (one argument). */
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 1) {
        Expr* e0 = res->data.function.args[0];
        const char* h0 = (e0->type == EXPR_FUNCTION && e0->data.function.head->type == EXPR_SYMBOL)
                         ? e0->data.function.head->data.symbol.name : NULL;
        bool pred = h0 && (h0 == SYM_Less || h0 == SYM_LessEqual || h0 == SYM_Greater ||
                           h0 == SYM_GreaterEqual || h0 == SYM_Equal || h0 == SYM_Unequal ||
                           h0 == SYM_Element || h0 == SYM_NotElement || h0 == SYM_Inequality);
        const Expr* opt = NULL;
        const Expr* pos = pred ? simp_call_assumptions(res, &opt) : NULL;
        bool dollar = false;     /* $Assumptions in force (FullSimplify binds it) */
        if (pred && !pos && !opt) {
            Expr* d = read_dollar_assumptions();
            dollar = d && !(d->type == EXPR_SYMBOL && d->data.symbol.name == SYM_True);
            if (d) expr_free(d);
        }
        if (pred && (pos || opt || dollar)) {
            Expr* ra[3]; size_t rn = 0;
            ra[rn++] = expr_copy(e0);
            if (pos) ra[rn++] = expr_copy((Expr*)pos);
            if (opt) ra[rn++] = expr_new_function(expr_new_symbol(SYM_Rule),
                         (Expr*[]){ expr_new_symbol(SYM_Assumptions), expr_copy((Expr*)opt) }, 2);
            Expr* v = eval_and_free(expr_new_function(expr_new_symbol(SYM_Refine), ra, rn));
            if (v && v->type == EXPR_SYMBOL &&
                (v->data.symbol.name == SYM_True || v->data.symbol.name == SYM_False))
                return v;
            if (v) expr_free(v);
        }
    }
    /* Order relations are merged first (an equivalence over the Reals, hence
     * under any assumptions too).  With assumptions there are two candidates,
     * and the smaller is taken: the merged form simplified under them
     * (Simplify[1 < t && 2 < t, t > 0] is t > 2), and the original simplified
     * under them relation by relation with the merge held off
     * (Simplify[t > -1 && t < 5, t > 0] is t < 5, where the merged -1 < t < 5
     * is larger).  The merged form is not an And/Or of relations it could
     * merge again, so neither evaluation comes back here. */
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 1) {
        Expr* ui = simp_univariate_inequalities(res->data.function.args[0]);
        if (ui && (res->data.function.arg_count == 1 || ui->type == EXPR_SYMBOL))
            return ui;
        if (ui) {
            size_t argc = res->data.function.arg_count;
            Expr* call = expr_new_function(expr_copy(res->data.function.head), NULL, argc);
            call->data.function.args[0] = ui;
            for (size_t i = 1; i < argc; i++)
                call->data.function.args[i] = expr_copy(res->data.function.args[i]);
            Expr* merged = eval_and_free(call);
            if (!merged || eval_is_inflight_unwind(merged)) return merged;
            g_simp_ui_depth++;
            Expr* plain = evaluate(res);
            if (g_simp_ui_depth > 0) g_simp_ui_depth--;
            if (!plain || eval_is_inflight_unwind(plain)) { expr_free(merged); return plain; }
            if (simp_leafcount(plain) < simp_leafcount(merged)) { expr_free(merged); return plain; }
            expr_free(plain);
            return merged;
        }
    }
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 1) {
        Expr* bm = simp_boolean_minimize(res->data.function.args[0]);
        if (bm && bm->type == EXPR_SYMBOL) return bm;              /* True / False */
        if (bm) {
            /* the minimal form, its atoms then simplified as usual (the
             * minimiser reports only strictly smaller forms, so this
             * terminates) */
            size_t argc = res->data.function.arg_count;
            Expr** a = malloc(argc * sizeof(Expr*));
            a[0] = bm;
            for (size_t i = 1; i < argc; i++) a[i] = expr_copy(res->data.function.args[i]);
            Expr* call = expr_new_function(expr_copy(res->data.function.head), a, argc);
            free(a);
            return call;
        }
    }
    Expr* out = builtin_simplify_inner(res);
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 2) {
        const Expr* opt = NULL;
        const Expr* pos = simp_call_assumptions(res, &opt);
        if (pos || opt) {
            bool had = out != NULL;
            if (!out) out = expr_copy(res->data.function.args[0]);
            if (pos) out = simp_reduce_by_equations(out, pos);
            if (opt) out = simp_reduce_by_equations(out, opt);
            if (!had && expr_eq(out, res->data.function.args[0])) { expr_free(out); out = NULL; }
        }
    }
    return out;
}

static Expr* builtin_simplify_inner(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 1) return NULL;
    Expr* pre = simp_normalize_exponents(res->data.function.args[0]);
    ExpSplitTab nbtab = {0};
    {
        Expr* nb = simp_numeric_power_basis(pre ? pre : res->data.function.args[0], &nbtab);
        if (nb) { if (pre) expr_free(pre); pre = nb; }
    }
    Expr* out;
    if (pre) {
        size_t argc = res->data.function.arg_count;
        Expr** a = malloc(argc * sizeof(Expr*));
        a[0] = pre;
        for (size_t i = 1; i < argc; i++) a[i] = expr_copy(res->data.function.args[i]);
        Expr* call = expr_new_function(expr_copy(res->data.function.head), a, argc);
        free(a);
        out = simp_core_counted(call);
        if (nbtab.n) {                   /* put the basis generators back */
            if (!out) out = expr_copy(call->data.function.args[0]);
            out = expsplit_restore(out, &nbtab);
            expsplit_free(&nbtab);
            expr_free(call);
        } else {
            if (!out) return call;       /* Simplify[normalised] stays */
            expr_free(call);
        }
    } else {
        out = simp_core_counted(res);
        if (!out) return NULL;
    }
    Expr* post = simp_normalize_exponents(out);
    if (post) { expr_free(out); out = post; }
    Expr* fold = simp_fold_exponent_content(out);
    if (fold) { expr_free(out); out = fold; }
    return out;
}

/* The candidate (p/q) Pi, q <= 360 smallest, that the numeric quantity e is
 * within 1e-10 of, or NULL.  Only a screen: the caller proves E - (p/q) Pi
 * zero before folding. */
static Expr* simp_rational_pi_candidate(const Expr* e) {
    if (!expr_is_numeric_quantity(e)) return NULL;
    Expr* nv = numericalize_machine_unplanned(e);
    double v = NAN;
    if (nv && nv->type == EXPR_REAL) v = nv->data.real;
    if (nv) expr_free(nv);
    if (!(v == v) || fabs(v) > 1e6) return NULL;
    double r = v / 3.14159265358979323846;
    for (int64_t q = 1; q <= 360; q++) {
        double pq = r * (double)q, pr = floor(pq + 0.5);
        if (fabs(pq - pr) < 1e-10 * (double)q) {
            int64_t p = (int64_t)pr;
            if (p == 0) return NULL;
            Expr* c = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                expr_new_integer(p), expr_new_function(expr_new_symbol(SYM_Power),
                    (Expr*[]){ expr_new_integer(q), expr_new_integer(-1) }, 2),
                expr_new_symbol(SYM_Pi) }, 3);
            Expr* out = evaluate(c);
            expr_free(c);
            return out;
        }
    }
    return NULL;
}

/* e (a constant Plus/Times of inverse-trig values) folded to the nonzero
 * rational multiple (p/q) Pi it equals, or NULL.  The candidate comes from the
 * machine value; it is returned only when e - (p/q) Pi is PROVEN zero by the
 * exact inverse-function decider, so a numerical near-miss never folds. */
static Expr* simp_fold_invtrig_pi(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || !(head_is(e, SYM_Plus) || head_is(e, SYM_Times)))
        return NULL;
    if (!(sf_contains_head(e, SYM_ArcTan) || sf_contains_head(e, SYM_ArcSin)
          || sf_contains_head(e, SYM_ArcCos) || sf_contains_head(e, SYM_ArcCot)))
        return NULL;
    Expr* cand = simp_rational_pi_candidate(e);
    if (!cand) return NULL;
    Expr* diff = expr_new_function(expr_new_symbol(SYM_Plus),
        (Expr*[]){ expr_copy((Expr*)e), expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_new_integer(-1), expr_copy(cand) }, 2) }, 2);
    Expr* d = eval_and_free(diff);
    bool zero = d && d->type == EXPR_FUNCTION && simp_invfn_combo_is_zero(d);
    if (d) expr_free(d);
    if (zero) return cand;
    expr_free(cand);
    return NULL;
}

/* simp_fold_invtrig_pi at e and, bottom-up, at every constant sum inside it:
 * the identity ArcTan[1/2] + ArcTan[2] = Pi/2 holds wherever that sum sits,
 * so 3 (ArcTan[1/3] + ArcTan[3]) + 1 and (ArcTan[1/2] + ArcTan[2])/Pi fold
 * too, not only a whole expression that is itself a multiple of Pi.  Returns
 * the evaluated rewrite, or NULL when nothing folded.  e borrowed. */
static Expr* simp_fold_invtrig_pi_walk(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    Expr* top = simp_fold_invtrig_pi(e);
    if (top) return top;
    if (!(sf_contains_head(e, SYM_ArcTan) || sf_contains_head(e, SYM_ArcSin)
          || sf_contains_head(e, SYM_ArcCos) || sf_contains_head(e, SYM_ArcCot)))
        return NULL;
    size_t n = e->data.function.arg_count;
    Expr** na = malloc(sizeof(Expr*) * (n ? n : 1));
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
        Expr* r = simp_fold_invtrig_pi_walk(e->data.function.args[i]);
        if (r) changed = true;
        na[i] = r ? r : expr_copy(e->data.function.args[i]);
    }
    if (!changed) {
        for (size_t i = 0; i < n; i++) expr_free(na[i]);
        free(na);
        return NULL;
    }
    Expr* out = eval_and_free(expr_new_function(expr_copy(e->data.function.head), na, n));
    free(na);
    /* the rewritten whole may now be a multiple of Pi itself */
    Expr* again = simp_fold_invtrig_pi(out);
    if (again) { expr_free(out); return again; }
    return out;
}

/* ---- Factor's form of a product's polynomial part ----------------------------
 *
 * Factor writes a product in its own convention (content and sign pulled out
 * of each factor: -2 (4 + 3 a) (-1 + 3 x)), and the search offers Factor's
 * form as a candidate.  But Factor is gated off radicals and inputs with four
 * or more generators, so for -(b^(3/2) (-b + 2 c m + d y)^5) (SimplifyCount
 * 22) the search never saw b^(3/2) (b - 2 c m - d y)^5 (20), which is what
 * Factor gives for the whole product, while -((b c - a d)^3 Sqrt[a + b x]) y^3
 * got the same treatment from the algebraic-field stage.  This pass offers
 * Factor's form for any product the chain returns: the factors free of
 * fractional powers (with the coefficient) are handed to Factor together --
 * an already factored product, so cheap -- the radical factors kept as they
 * are, and the result is taken when it scores strictly lower.  Factor is
 * exact, so the value is unchanged. */
static Expr* simp_factor_polynomial_part(Expr* best, const Expr* complexity_func) {
    if (!best || !head_is(best, SYM_Times) || best->data.function.arg_count > 32) return best;
    size_t n = best->data.function.arg_count;
    Expr** poly = malloc(n * sizeof(Expr*));
    Expr** rad = malloc((n + 1) * sizeof(Expr*));
    size_t np = 0, nr = 0;
    bool has_sum = false;
    for (size_t i = 0; i < n; i++) {
        const Expr* f = best->data.function.args[i];
        if (has_non_integer_power(f)) rad[nr++] = expr_copy((Expr*)f);
        else {
            if (head_is(f, SYM_Plus) || (head_is(f, SYM_Power) && head_is(f->data.function.args[0], SYM_Plus)))
                has_sum = true;
            poly[np++] = expr_copy((Expr*)f);
        }
    }
    if (!has_sum || np < 2 || !contains_variable(best)) {
        for (size_t i = 0; i < np; i++) expr_free(poly[i]);
        for (size_t i = 0; i < nr; i++) expr_free(rad[i]);
        free(poly); free(rad);
        return best;
    }
    Expr* P = expr_new_function(expr_new_symbol(SYM_Times), poly, np);
    free(poly);
    factor_memo_push(NULL);
    Expr* fp = call_unary_owned("Factor", P);
    factor_memo_pop();
    Expr* cand = NULL;
    if (fp) {
        rad[nr++] = fp;
        cand = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), rad, nr));
    } else {
        for (size_t i = 0; i < nr; i++) expr_free(rad[i]);
    }
    free(rad);
    if (cand && score_with_func(cand, complexity_func) < score_with_func(best, complexity_func)) {
        expr_free(best);
        return cand;
    }
    if (cand) expr_free(cand);
    return best;
}

/* ---- A vanishing factor of a late stage's product --------------------------------
 * The zero deciders at the head of the core chain (constant field, TrigExpVanish,
 * the algebraic field, the atom abstraction) see only the input.  A stage after
 * them -- TogetherExtension, TrigRationalTop, BottomUpTop -- can hand back a
 * product one of whose sum factors is itself 0 in a way only those deciders see:
 *   (-1 - 3 E^x + E^x (3 + E^(-x)))/(3 + E^(-x))^(1/6)
 *   x Sqrt[2 + 3 x] (-Log[3] - Log[2 + x] + Log[6 + 3 x])
 *   (ArcSinh[x] - Log[x + Sqrt[1 + x^2]])/x
 * so Simplify was not idempotent: Simplify of its own answer was 0 (benchmark
 * 267: 314 of 1 940 non-zero residuals).  Each sum factor (or a positive integer
 * power of one) of such a product is simplified once more with the same options,
 * and only an exact 0 is taken: a factor 0 makes the product 0, while any other
 * rewrite of a factor would change the answers callers see.  One level only --
 * the factors' own Simplify calls do not look again (g_simp_zero_factor_depth,
 * restored on a TimeConstrained unwind) -- and inside the same call deadline.
 * Each factor's Simplify runs under TimeConstrained for the larger of 1 s and
 * the time this call has already spent (`spent`): a factor's Simplify is
 * unbounded in general, and on a large sum factor it can redo -- and exceed --
 * the whole outer search (0.7 s -> 30 s timeouts in benchmark 267), while the
 * factors that do vanish cost a few hundred ms at most there.  So the check at
 * most doubles a call's cost beyond the first second. */
static int g_simp_zero_factor_depth = 0;
int* simp_zero_factor_depth_counter(void) { return &g_simp_zero_factor_depth; }

static bool simp_product_has_zero_factor(const Expr* best, const Expr* res,
                                         double spent) {
    if (g_simp_zero_factor_depth > 0 || !head_is(best, SYM_Times)) return false;
    double budget = spent > 1.0 ? spent : 1.0;
    bool zero = false;
    g_simp_zero_factor_depth++;
    for (size_t i = 0; i < best->data.function.arg_count && !zero; i++) {
        const Expr* f = best->data.function.args[i];
        if (head_is(f, SYM_Power) && f->data.function.arg_count == 2 &&
            f->data.function.args[1]->type == EXPR_INTEGER &&
            f->data.function.args[1]->data.integer > 0)
            f = f->data.function.args[0];
        if (!head_is(f, SYM_Plus)) continue;
        size_t argc = res->data.function.arg_count;
        Expr** na = malloc(sizeof(Expr*) * argc);
        na[0] = expr_copy((Expr*)f);
        for (size_t j = 1; j < argc; j++) na[j] = expr_copy(res->data.function.args[j]);
        Expr* call = expr_new_function(expr_copy(res->data.function.head), na, argc);
        free(na);
        Expr* tca[2] = { call, expr_new_real(budget) };
        Expr* tc = expr_new_function(expr_new_symbol(SYM_TimeConstrained), tca, 2);
        Expr* r = evaluate(tc);
        expr_free(tc);
        zero = r && r->type == EXPR_INTEGER && r->data.integer == 0;
        if (r) expr_free(r);
    }
    g_simp_zero_factor_depth--;
    return zero;
}

/* Is the input 0 after the kernel shift x -> x - s (trigexp_kernel_shifted)?
 * Simplify of the shifted form `sh`, with the call's options, under the
 * larger of 0.5 s and the time this call has spent, and one level deep (its
 * own guard, restored on a TimeConstrained unwind; the inner call keeps its
 * zero-factor check, which is what finds the
 * 0 of a shifted product); only an exact 0 is taken: the shift is a bijective
 * change of variable, so it is a proof for the input, while any other form is
 * over the shifted variable. */
static int g_simp_shift_depth = 0;
int* simp_shift_depth_counter(void) { return &g_simp_shift_depth; }

static bool simp_shifted_is_zero(const Expr* sh, const Expr* res, double spent) {
    if (g_simp_shift_depth > 0 || g_simp_zero_factor_depth > 0) return false;
    /* the shifted forms that vanish do so within 0.3 s (benchmark 267); a
     * 1 s floor made each decline cost a second (0.2 s -> 1.2 s) */
    double budget = spent > 0.5 ? spent : 0.5;
    size_t argc = res->data.function.arg_count;
    Expr** na = malloc(sizeof(Expr*) * argc);
    na[0] = expr_copy((Expr*)sh);
    for (size_t j = 1; j < argc; j++) na[j] = expr_copy(res->data.function.args[j]);
    Expr* call = expr_new_function(expr_copy(res->data.function.head), na, argc);
    free(na);
    Expr* tca[2] = { call, expr_new_real(budget) };
    Expr* tc = expr_new_function(expr_new_symbol(SYM_TimeConstrained), tca, 2);
    g_simp_shift_depth++;
    Expr* r = evaluate(tc);
    g_simp_shift_depth--;
    expr_free(tc);
    bool zero = r && r->type == EXPR_INTEGER && r->data.integer == 0;
    if (r) expr_free(r);
    return zero;
}

/* Does the Simplify call `res` carry a ComplexityFunction option? */
static bool simplify_has_complexity_option(const Expr* res) {
    for (size_t i = 1; i < res->data.function.arg_count; i++) {
        const Expr* a = res->data.function.args[i];
        if ((head_is(a, SYM_Rule) || head_is(a, SYM_RuleDelayed))
            && a->data.function.arg_count == 2
            && a->data.function.args[0]->type == EXPR_SYMBOL
            && strcmp(a->data.function.args[0]->data.symbol.name, "ComplexityFunction") == 0)
            return true;
    }
    return false;
}

static Expr* builtin_simplify_core(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1) return NULL;

    /* The simplification pipeline routes through Together/Cancel/Apart/
     * Factor and the polynomial GCD machinery, all of which need rational
     * coefficients. Rationalise on entry, run the exact pipeline, then
     * numericalise on the way out so callers still see inexact-in /
     * inexact-out semantics. */
    if (internal_args_contain_inexact(res)) {
        /* Numeric contagion must not cross List boundaries: thread over the
         * list so each element's inexactness is judged on its own, instead of
         * numericalising the whole result tree (see simplify_thread_list). */
        Expr* expr0 = res->data.function.args[0];
        if (expr0->type == EXPR_FUNCTION && head_is(expr0, SYM_List)) {
            return simplify_thread_list(res);
        }
        g_simp_inexact_depth++;
        /* The exact answer's numeric content is an artefact of the
         * rationalisation; rescale it before numericalising (issue #228). */
        Expr* out = internal_rationalize_then_numericalize_post(res, builtin_simplify,
                                                                internal_inexact_rescale_absorb);
        g_simp_inexact_depth--;
        /* Measured on the approximate forms, the answer must be simpler
         * than the input, or the input stands: the exact core compared
         * rationals, whose digit counts an approximate number does not
         * have, so its choice can be a tie or a loss once numericalised
         * (2.0 (x + y) -> 2.0 x + 2.0 y after the rescale; 1/(3.0 + 2.0 x)
         * -> 0.5/(1.5 + x)).  The default measure only; a
         * ComplexityFunction is the caller's to apply. */
        if (out && !simplify_has_complexity_option(res)
            && simp_default_complexity(out) >= simp_default_complexity(expr0)) {
            expr_free(out);
            out = expr_copy(expr0);
        }
        return out;
    }

    Expr* expr = res->data.function.args[0];

    /* A constant with nested radicals that denest over their Kummer field
     * (Ramanujan's (2^(1/3) - 1)^(1/3) = (1 - 2^(1/3) + 4^(1/3))/9^(1/3)):
     * the proven denested form has strictly smaller nesting depth and is
     * returned as the simplification -- the search would trade it back
     * for a smaller-leaf Root object.  A constant does not depend on the
     * assumptions, so this holds under any (FullSimplify passes options).
     * The denested input is simplified in turn (its like radicals cancel,
     * a reciprocal is rationalised); that answer is kept unless it nests the
     * radicals again or reintroduces a Root object. */
    {
        Expr* dn = simp_kummer_denest(expr);
        if (dn) {
            Expr** na = malloc(sizeof(Expr*) * argc);
            na[0] = expr_copy(dn);
            for (size_t i = 1; i < argc; i++) na[i] = expr_copy(res->data.function.args[i]);
            Expr* call = expr_new_function(expr_copy(res->data.function.head), na, argc);
            free(na);
            Expr* again = evaluate(call);
            expr_free(call);
            if (again && simp_kummer_depth(again) <= simp_kummer_depth(dn)
                && !(sf_contains_head(again, SYM_Root) && !sf_contains_head(dn, SYM_Root))) {
                expr_free(dn);
                return again;
            }
            if (again) expr_free(again);
            return dn;
        }
    }

    /* Parse remaining args: at most one positional assumption, plus
     * options Rule[Assumptions, X], Rule[ComplexityFunction, f], and
     * Rule[TransformationFunctions, spec]. */
    Expr* positional_assum = NULL;
    Expr* opt_assumptions  = NULL;
    Expr* opt_complexity   = NULL;
    Expr* opt_transform    = NULL;
    Expr* opt_timeconstraint = NULL;

    for (size_t i = 1; i < argc; i++) {
        Expr* a = res->data.function.args[i];
        if (is_rule_with_lhs(a, "Assumptions")) {
            opt_assumptions = a->data.function.args[1];
        } else if (is_rule_with_lhs(a, "ComplexityFunction")) {
            opt_complexity = a->data.function.args[1];
        } else if (is_rule_with_lhs(a, "TransformationFunctions")) {
            opt_transform = a->data.function.args[1];
        } else if (is_rule_with_lhs(a, "TimeConstraint")) {
            /* Must precede the positional-assumption fallback: otherwise
             * TimeConstraint -> t is silently swallowed as an assumption. */
            opt_timeconstraint = a->data.function.args[1];
        } else if (positional_assum == NULL) {
            positional_assum = a;
        }
    }

    /* Per-subexpression wall-clock budget (HUGE_VAL == no limit, the default). */
    double time_budget = simp_parse_time_budget(opt_timeconstraint);
    /* Whole-call wall-clock cap (HUGE_VAL == no cap). Bounds the ENTIRE call,
     * so a user-set TimeConstraint is honoured on every path -- including the
     * SHAPE_RATIONAL dispatch route that bypasses simp_search's local window. */
    double time_total = simp_parse_total_budget(opt_timeconstraint);

    /* Resolve TransformationFunctions into (use_builtin, user_funcs[]).
     *   Automatic             -> built-in pipeline only (the default).
     *   {f1, ...}             -> ONLY f1, ... (built-in pipeline suppressed).
     *   {Automatic, f1, ...}  -> built-in pipeline plus f1, ...
     *   bare f                -> treat as the single-function list {f}.
     * The funcs are borrowed pointers into the option expression, which the
     * evaluator keeps alive until after this builtin returns. */
    bool   use_builtin = true;
    Expr** user_funcs  = NULL;
    size_t n_user_funcs = 0;
    if (opt_transform) {
        if (opt_transform->type == EXPR_SYMBOL &&
            opt_transform->data.symbol.name == SYM_Automatic) {
            /* Default: built-in only. */
        } else if (simp_eq_head_sym(opt_transform, "List")) {
            size_t m = opt_transform->data.function.arg_count;
            user_funcs = (Expr**)calloc(m ? m : 1, sizeof(Expr*));
            use_builtin = false; /* unless Automatic appears in the list */
            for (size_t i = 0; i < m; i++) {
                Expr* el = opt_transform->data.function.args[i];
                if (el->type == EXPR_SYMBOL && el->data.symbol.name == SYM_Automatic) {
                    use_builtin = true;
                } else {
                    user_funcs[n_user_funcs++] = el;
                }
            }
        } else {
            /* A bare function: {f}, built-ins suppressed. */
            user_funcs = (Expr**)calloc(1, sizeof(Expr*));
            user_funcs[0] = opt_transform;
            n_user_funcs = 1;
            use_builtin = false;
        }
    }

    /* ComplexityFunction -> Automatic is a synonym for the built-in
     * default. Treating it as NULL makes score_with_func use the fast
     * native simp_default_complexity path instead of evaluating
     * Automatic[candidate] (which would never reduce). */
    if (opt_complexity &&
        opt_complexity->type == EXPR_SYMBOL &&
        opt_complexity->data.symbol.name == SYM_Automatic) {
        opt_complexity = NULL;
    }
    /* Likewise Assumptions -> Automatic: the default, $Assumptions. */
    if (opt_assumptions &&
        opt_assumptions->type == EXPR_SYMBOL &&
        opt_assumptions->data.symbol.name == SYM_Automatic) {
        opt_assumptions = NULL;
    }

    /* Compute the effective assumption expression.
     *   - With Assumptions->X, X overrides the $Assumptions default.
     *   - Without, the positional assumption is appended to $Assumptions.
     * Then evaluate to canonicalise (e.g. And[True, x>0] -> x>0). */
    Expr* effective;
    if (opt_assumptions) {
        if (positional_assum) {
            effective = combine_with_and(expr_copy(positional_assum),
                                         expr_copy(opt_assumptions));
        } else {
            effective = evaluate(opt_assumptions);
        }
    } else {
        Expr* dollar = read_dollar_assumptions();
        if (positional_assum) {
            effective = combine_with_and(expr_copy(positional_assum), dollar);
        } else {
            effective = dollar;
        }
    }

    AssumeCtx* ctx = assume_ctx_from_expr(effective);
    expr_free(effective);

    /* If the input is a predicate that appears literally as one of our
     * assumed facts, it folds to True. This is a narrow win for simple
     * cases like Simplify[x > 0, x > 0]; it does not constitute a real
     * inequality reasoner (see Mathilda_spec.md for v1 gaps). */
    if (ctx) {
        for (size_t i = 0; i < ctx->count; i++) {
            if (expr_eq(expr, ctx->facts[i])) {
                assume_ctx_free(ctx);
                free(user_funcs);
                return expr_new_symbol(SYM_True);
            }
        }
    }

    /* Manual threading over Equal/Less/.../And/Or (List handled by
     * ATTR_LISTABLE on the Simplify symbol itself). For binary
     * relational heads we additionally try a rebalanced form
     * `pos OP neg` (after dividing through by the GCD of integer
     * coefficients) and pick the simpler of the two by SimplifyCount. */
    if (expr->type == EXPR_FUNCTION &&
        expr->data.function.head &&
        expr->data.function.head->type == EXPR_SYMBOL &&
        head_threads_over(expr->data.function.head->data.symbol.name)) {
        size_t n = expr->data.function.arg_count;
        Expr** new_args = (Expr**)calloc(n, sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            Expr** sub_args = (Expr**)calloc(argc, sizeof(Expr*));
            sub_args[0] = expr_copy(expr->data.function.args[i]);
            for (size_t k = 1; k < argc; k++) {
                sub_args[k] = expr_copy(res->data.function.args[k]);
            }
            Expr* call = expr_new_function(expr_new_symbol(SYM_Simplify), sub_args, argc);
            free(sub_args); /* expr_new_function copies the array contents */
            new_args[i] = evaluate(call);
            expr_free(call);
        }
        Expr* threaded = expr_new_function(expr_copy(expr->data.function.head), new_args, n);
        free(new_args);
        Expr* threaded_eval = eval_and_free(threaded);

        /* Rebalance candidate: only meaningful for a binary relation that
         * survived evaluation (Equal collapsed to True/False is not a
         * Function any more). */
        Expr* rebalanced = simp_try_rebalance_relation(threaded_eval);
        if (rebalanced && !expr_eq(rebalanced, threaded_eval)) {
            size_t s_threaded = score_with_func(threaded_eval, opt_complexity);
            size_t s_rebal    = score_with_func(rebalanced, opt_complexity);
            if (s_rebal < s_threaded) {
                expr_free(threaded_eval);
                threaded_eval = rebalanced;
            } else {
                expr_free(rebalanced);
            }
        } else if (rebalanced) {
            expr_free(rebalanced);
        }

        assume_ctx_free(ctx);
        /* The recursive per-component Simplify calls above re-parse the option
         * for each element, so the borrowed funcs list is not needed here. */
        free(user_funcs);
        return threaded_eval;
    }

    SimpMemo memo;
    simp_memo_init(&memo);

    FactorMemo* fmemo = factor_memo_new();
    factor_memo_push(fmemo);

    /* Top-level rational shortcut. simp_bottomup descends into every Plus /
     * Times child before dispatching at the top, and for a SHAPE_RATIONAL
     * input each child re-enters simp_dispatch -> simp_pipeline_rational.
     * Together / Cancel / Factor at the top combines all the children into
     * a single canonical num/den, so the per-child work is wasted: each
     * subnode's "best" form ends up subsumed by the top-level Together.
     *
     * Empirically, on multivariate rational inputs Simplify takes ~8 s vs
     * Cancel[Together[expr]] ~25 ms (~300x). Even when the search returns
     * the input unchanged, the cost is in the search itself. By dispatching
     * once at the top we cut directly to the pipeline that decides
     * acceptance against the input, bypassing the redundant per-subnode
     * traversal. The polish passes (lift_common_factor, PythagReduce,
     * canon_negate_pairs) still run on the result.
     *
     * Gated on SHAPE_RATIONAL: the classifier rejects inputs with trig,
     * log, abs, and non-integer powers, so we only take the shortcut when
     * the polynomial pipeline has full coverage. */
    /* The built-in transformation pipeline runs only when TransformationFunctions
     * permits it (Automatic, the default, or an explicit list that includes
     * Automatic). With an explicit user-only list we skip straight to applying
     * those functions to the input. */
    /* Arm the per-subexpression TimeConstraint for the simplification work
     * below. Save/restore the dynamically-scoped budget so nested Simplify
     * calls (e.g. a ComplexityFunction that itself simplifies, or the
     * per-element list threading) stack correctly and the outer budget is
     * always restored on return. All early returns above this point are
     * budget-neutral. */
    double saved_time_budget = simp_current_time_budget();
    simp_set_time_budget(time_budget);
    /* Arm the whole-call deadline too (save for restore; arm never relaxes an
     * outer deadline, so a nested Simplify can only tighten it). */
    double saved_call_deadline = simp_call_deadline();
    simp_arm_call_deadline(time_total);
    double core_t0 = mth_mono_seconds();  /* bounds the vanishing-factor check */

    Expr* best = NULL;
    double ss_t;                        /* SS_TIMED's clock (simp_stats.h) */
    SimpStage won_stage = SS_BOTTOMUP_TOP;
    double ss_post_t0 = 0.0;            /* the post-passes' start, and whether the */
    bool ss_chain_zero = false;         /* chain had already reached 0 before them */
    /* Nested constant radicals: the number field of the constants, built as a
     * tower (radrat.h, simp_constant_field), first.  An exact 0 is the
     * answer; a rewrite (the radical function-field normal form over K, or
     * every constant written compactly over K) becomes the expression the
     * rest of the pipeline works on.  It is exact and needs none of the qqbar
     * primitive-element searches over the atoms that give up on large nested
     * radicals. */
    Expr* cf_pre = NULL;
    Expr* expr_in = expr;
    /* A Root constant alone (no nested radical) asks only for the decision:
     * its rewrite over the tower -- the Root denested into radicals, say --
     * is a form the stages below are no better at (benchmark 267: four zeros
     * lost when they worked on it), while the decision decides Root constants
     * beside radicals of x in milliseconds that the chain times out on. */
    bool cf_nested = use_builtin && cf_has_nested_constant(expr);
    if (cf_nested || (use_builtin && cf_has_constant_root(expr))) {
        SS_RUN(SS_CONSTFIELD_PRE, cf_pre, simp_constant_field(expr, NULL, opt_complexity, cf_nested ? 0 : 1));
        if (cf_pre && cf_pre->type == EXPR_INTEGER && cf_pre->data.integer == 0) {
            won_stage = SS_CONSTFIELD_PRE;
            best = cf_pre;
            cf_pre = NULL;
        } else if (cf_pre) {
            expr = cf_pre;
        }
    }
    /* Trig of rational multiples of Pi among the constants (Cos[Pi/7],
     * Sin[3 Pi/14] in an antiderivative of 1/(x^7 - 1)): algebraic numbers,
     * which the stages below see as opaque trig and spend the budget on (10 s
     * timeouts in benchmark 267).  Read exactly over their number field, the
     * zero is one canonical form away; the decision only, so a non-zero answer
     * keeps its trig spelling. */
    if (use_builtin && !best) {
        Expr* tz = NULL;
        SS_RUN(SS_CONSTFIELD_TRIG, tz, simp_constant_field_trig_zero(expr));
        if (tz) { won_stage = SS_CONSTFIELD_TRIG; best = tz; }
    }
    /* Circular and hyperbolic functions of related arguments (Sin[t] beside
     * Sin[2 t] and Sin[t]^5, Sinh[x + y] beside Sinh[x], E^(I x) beside
     * Cos[x]): the structure theorem gives the Z-lattice of the arguments
     * modulo constants (rt_lattice_build), over whose generators every kernel
     * is a polynomial in Sin and Cos, and the ideal of the Pythagorean
     * relations makes that a canonical form (simp_trig_multiangle.h).  Its 0
     * is a proof, taken at once -- the singular trigonometric determinant of
     * issue #274 ran the bottom-up search past 60 s.  A nonzero canonical form
     * that is strictly smaller stands in for the bottom-up search below on
     * inputs past TMA_FORM_FLOOR leaves, where that search is impractical;
     * smaller inputs keep the search's richer heuristics. */
    Expr* tma_form = NULL;
    if (use_builtin && !best) {
        enum { TMA_FORM_FLOOR = 200 };
        Expr* tm = NULL;
        bool want = simp_default_complexity(expr) >= TMA_FORM_FLOOR;
        SS_RUN(SS_TRIG_MULTIANGLE, tm, simp_trig_multiangle(expr, want));
        if (tm && tm->type == EXPR_INTEGER && tm->data.integer == 0) {
            won_stage = SS_TRIG_MULTIANGLE; best = tm;
        } else tma_form = tm;
    }
    /* A radical inside another's radicand (FriCAS's ArcTan[c/(k Sqrt[A + B
     * Sqrt[1 + x]] + M)]): every engine below declines the nested radical, the
     * generator engine after seconds.  When the inner radical is of a radicand
     * linear (or, for a square root, quadratic) in one variable, the field it
     * generates is rational, and after that change of variable the outer
     * radicals are ordinary ones (radrat.h).  A decider before the chain: the
     * 0 alone (lesson 1 of SIMPLIFY_IMPROVEMENTS.md), and a cheap NULL without
     * a nested symbolic radical. */
    if (use_builtin && !best) {
        Expr* iz = NULL;
        SS_RUN(SS_INNER_RADICAL, iz, simp_inner_radical_zero(expr));
        if (iz) { won_stage = SS_INNER_RADICAL; best = iz; }
    }
    if (use_builtin) {
    if (best) {
        /* the pre-pass proved the input 0 */
    } else if (simp_classify(expr) == SIMP_SHAPE_RATIONAL) {
        won_stage = SS_RATIONAL_TOP;
        SS_RUN(SS_RATIONAL_TOP, best, simp_dispatch(expr, ctx, opt_complexity));
    } else if (SS_TIMED(SS_TRIGEXP_VANISH, best, transform_trigexp_vanish(expr)) != NULL) {
        won_stage = SS_TRIGEXP_VANISH;
        /* Exp-kernel vanishing fast path. A rational function of trig/exp
         * kernels that is identically 0 — canonically a Risch antiderivative
         * diff-back D[G]-f — is proven 0 here, BEFORE the per-subnode
         * bottom-up descent that otherwise fires a full simp_search on every
         * internal node and hangs: >40 s on the multiple-angle Sec^n/Csc^n
         * forms, >90 s on symbolic-parameter I-laden forms (SIMPLIFY_GAPS.md
         * Families 1 & 3). TrigToExp + E^(k I x) -> t^k kernelization + exact
         * numerator zero-test — a genuine symbolic decision, no sampling.
         * Declines cheaply (NULL) on non-vanishing / non-single-kernel inputs,
         * so the general search below runs unchanged for everything else. */
    } else if (SS_TIMED(SS_NESTED_CF, best, simp_nested_constant_field(expr, opt_complexity)) != NULL) {
        won_stage = SS_NESTED_CF;
        /* Nested constant radicals among the coefficients
         * (Sqrt[3/4 - 1/Sqrt[2]], Sqrt[1 + Sqrt[2]]): the rational function
         * over the number field of its coefficients, denested where the field
         * allows (algfield.h).  The general search below cannot see the
         * relations between such atoms and runs into the same swell as the
         * generator model.  Exact, so only the assumption-aware bottom-up
         * polish may improve on it. */
        Expr* polished = simp_bottomup(best, ctx, opt_complexity, &memo, 0);
        if (polished && score_with_func(polished, opt_complexity)
                            < score_with_func(best, opt_complexity)) {
            expr_free(best);
            best = polished;
        } else if (polished) {
            expr_free(polished);
        }
    } else if (SS_TIMED(SS_ALGFIELD_TOP, best, simp_algebraic_field(expr, ctx, opt_complexity)) != NULL) {
        won_stage = SS_ALGFIELD_TOP;
        /* Algebraic-function-field fast path. A rational function of radicals
         * (any number, with parameters and nesting) gets its canonical form
         * over the field the radicals generate: rationalised by one linear
         * solve, radicand factors absorbed back into the radicals. This is how
         * D[Integrate[f, x], x] of an algebraic f returns to f in milliseconds,
         * BEFORE the per-subnode descent re-simplifies every internal node.
         * NULL unless strictly simpler, so everything else falls through. The
         * canonical form ignores assumptions, so polish it with the
         * (assumption-aware) bottom-up pass and keep the better of the two. */
        Expr* polished = simp_bottomup(best, ctx, opt_complexity, &memo, 0);
        if (polished && score_with_func(polished, opt_complexity)
                            < score_with_func(best, opt_complexity)) {
            expr_free(best);
            best = polished;
        } else if (polished) {
            expr_free(polished);
        }
    } else {
        /* Top-level algebraic-rational fast path. When the input is a
         * Plus over a multi-generator algebraic-number tower (e.g. the
         * output of D[Integrate[a x/(x^3+2), x], x] which is a sum of 3
         * fractions over {2^(1/3), Sqrt[3], Sqrt[radicand-with-α-inside]}),
         * Together[expr, Extension -> Automatic] is the one transform
         * that can collapse it back to (a x)/(x^3+2) in a single pass via
         * builtin_together's multi-gen single-α fallback (rat.c, Phase F).
         * simp_bottomup's per-subnode descent doesn't reach this combined-
         * over-common-denominator form on its own.  Strict leaf-count gate
         * ensures no regression on inputs where Together-with-Auto is a
         * no-op or worse. */
        Expr* alg_top = NULL;
        if (expr->type == EXPR_FUNCTION
            && expr->data.function.head
            && expr->data.function.head->type == EXPR_SYMBOL
            && expr->data.function.head->data.symbol.name == SYM_Plus
            && simp_has_rational_root(expr)
            && !contains_explicit_complex(expr)
            && !expr_has_nested_radical_radicand(expr)
            && !simp_contains_root_head(expr)) {
            /* Root[...] objects would be handed to Together[..., Extension ->
             * Automatic] / the poly engine as independent generators and blow
             * up (algebraically-dependent roots -> degenerate pseudo-remainder).
             * Skip this fast path; the qqbar coefficient pass does the algebra. */
            /* Two flavours of radical-fraction sum collapse here, both of
             * which simp_bottomup's per-subnode descent cannot reach on its
             * own (it simplifies each Plus child separately and never combines
             * them over a common denominator):
             *
             *   - Multi-generator algebraic-number towers (e.g. the sum of
             *     three fractions over {2^(1/3), Sqrt[3], ...} from
             *     D[Integrate[a x/(x^3+2), x], x]).  extension_autodetect
             *     returns n >= 2 and Together[expr, Extension -> Automatic]
             *     collapses it via builtin_together's Phase F multi-gen
             *     single-alpha fallback.
             *
             *   - A single polynomial-radicand radical (e.g. the cube-root
             *     tower (1 - b x)^(p/3) in D[Integrate[(1-b x)^(1/3)/x, x], x]).
             *     extension_autodetect returns NULL here -- the QAExt
             *     machinery only represents integer-base minimal polynomials --
             *     so plain Together does the work via its Phase E poly-radical
             *     reduction.
             *
             * The outer gate is simp_has_rational_root (a genuine Power[_,
             * Rational[_, q>=2]]) rather than has_non_integer_power so we never
             * feed a symbolic-exponent power (a^x) to Together, which can hang
             * on those.  The strict leaf-count gate below keeps the combined
             * fraction only when it is genuinely simpler, so there is no
             * regression when Together is a no-op or worse.
             *
             * Layer-0 prefilter shared with builtin_together/cancel: the
             * nested-radical-radicand condition above skips the expensive
             * primitive-element compositum construction inside
             * extension_autodetect. */
            QATower* qa_t = extension_autodetect(expr);
            /* Use Together[Extension -> Automatic] whenever ANY algebraic
             * tower is detected — including a single generator (n == 1).
             * For a single radical (Sqrt) plain Together happens to work
             * because Mathilda auto-reduces Sqrt powers, but for a single
             * cyclotomic generator (e.g. (-1)^(2/3)) plain Together treats
             * the root of unity as opaque and blows up super-polynomially;
             * the extension path reduces it modulo Φ_n instead.  The
             * leaf-count gate below still rejects any non-improving result,
             * so radical cases are unaffected. */
            bool use_extension = (qa_t != NULL);
            if (qa_t) qa_tower_free(qa_t);

            Expr* tog;
            if (use_extension) {
                tog = expr_new_function(
                    expr_new_symbol(SYM_Together),
                    (Expr*[]){
                        expr_copy(expr),
                        expr_new_function(expr_new_symbol(SYM_Rule),
                            (Expr*[]){expr_new_symbol(SYM_Extension),
                                      expr_new_symbol(SYM_Automatic)}, 2)
                    }, 2);
            } else {
                tog = expr_new_function(
                    expr_new_symbol(SYM_Together),
                    (Expr*[]){ expr_copy(expr) }, 1);
            }
            Expr* cand;
            SS_RUN(SS_TOGETHER_EXT, cand, evaluate(tog));
            expr_free(tog);
            if (cand && simp_default_complexity(cand)
                            < simp_default_complexity(expr)) {
                won_stage = SS_TOGETHER_EXT;
                alg_top = cand;
            } else if (cand) {
                expr_free(cand);
            }
        }

        /* The transcendental-atom decider (radrat.h) after the cheap stages, and
         * only where they give no 0: TogetherExtension's or TrigRationalTop's
         * nonzero form, or before the bottom-up search when both decline. */
        Expr* atoms_zero = NULL;
        if (alg_top && !(alg_top->type == EXPR_INTEGER && alg_top->data.integer == 0)) {
            SS_RUN(SS_ATOMS_ZERO, atoms_zero, simp_algebraic_atoms_zero(expr, opt_complexity));
            if (atoms_zero) {
                expr_free(alg_top);
                alg_top = NULL;
                best = atoms_zero;
                won_stage = SS_ATOMS_ZERO;
            }
        }
        if (atoms_zero) {
            /* proven 0 */
        } else if (alg_top) {
            /* Use the algebraic collapse as the starting point.  Run
             * simp_bottomup on it to apply any further polish (rare for
             * already-canonical rational forms but harmless). */
            best = simp_bottomup(alg_top, ctx, opt_complexity, &memo, 0);
            size_t s_alg = score_with_func(alg_top, opt_complexity);
            size_t s_best = score_with_func(best, opt_complexity);
            if (s_alg <= s_best) {
                expr_free(best);
                best = alg_top;
            } else {
                expr_free(alg_top);
            }
        } else {
            /* Top-level trig-rational fast path. Substitutes Sin/Cos/Sinh/
             * Cosh (and Tan/Cot/Sec/Csc/Tanh/etc. after preprocessing) plus
             * every opaque non-rational subtree (Log[...], Exp[...], etc.)
             * into fresh ground-field symbols so the algebraic core sees a
             * pure rational function; works in the quotient ring modulo the
             * trig/hyp ideals, then back-substitutes. Strict leaf-count gate
             * inside ensures it never regresses; on no-improvement or when
             * the input is out of budget it returns NULL and we fall through
             * to the normal bottom-up search. Doing this BEFORE simp_bottomup
             * means we bypass the per-subnode descent (which itself is
             * extremely slow on inputs like
             *   D[Integrate[Tan[x]^2 + Tan[x] + 1, x], x]
             * because every internal node fires a full simp_search). */
            Expr* tr;
            SS_RUN(SS_TRIG_RATIONAL, tr, simp_trig_rational(expr, ctx, opt_complexity));
            if (!(tr && tr->type == EXPR_INTEGER && tr->data.integer == 0)) {
                /* Kernels at a constant shift that is not a rational angle
                 * (Tan[1 + x], Sec[1 + x]) are opaque to the stage above.
                 * After x -> x - s (trigexp_kernel_shifted, a bijective change
                 * of variable) the chain reads them: a Simplify of the shifted
                 * form, bounded like the zero-factor check and one level deep
                 * (simp_shifted_is_zero; its own chain runs the trig-rational
                 * stage first, so that is not called here unbounded -- it ran
                 * past 20 s on E^(I x) beside Tanh[x]).  Only a 0 is taken, a
                 * proof for the input; any other form is dropped -- mapped
                 * back, it stood in for the bottom-up search, which found the 0
                 * of other residuals (benchmark 267: two zeros lost when it
                 * did). */
                Expr* sh = trigexp_kernel_shifted(expr, NULL);
                if (sh) {
                    double t0 = simp_stats_t0(SS_TRIG_SHIFTED);
                    bool z = simp_shifted_is_zero(sh, res, mth_mono_seconds() - core_t0);
                    simp_stats_note(SS_TRIG_SHIFTED, t0, z);
                    expr_free(sh);
                    if (z) {
                        if (tr) expr_free(tr);
                        tr = expr_new_integer(0);
                    }
                }
            }
            if (!(tr && tr->type == EXPR_INTEGER && tr->data.integer == 0))
                SS_RUN(SS_ATOMS_ZERO, atoms_zero, simp_algebraic_atoms_zero(expr, opt_complexity));
            if (atoms_zero) {
                if (tr) expr_free(tr);
                won_stage = SS_ATOMS_ZERO;
                best = atoms_zero;
            } else if (tr) {
                won_stage = SS_TRIG_RATIONAL;
                best = tr;
            } else if (tma_form) {
                won_stage = SS_TRIG_MULTIANGLE;
                best = tma_form;
                tma_form = NULL;
            } else {
                SS_RUN(SS_BOTTOMUP_TOP, best, simp_bottomup(expr, ctx, opt_complexity, &memo, 0));
            }
        }
    }
    /* The pipeline ran on the pre-pass's rewrite, which stands when nothing
     * scored lower; the input is the input again for the polish below. */
    if (tma_form) { expr_free(tma_form); tma_form = NULL; }
    expr = expr_in;
    if (cf_pre) {
        if (!best || score_with_func(cf_pre, opt_complexity) < score_with_func(best, opt_complexity)) {
            if (best) expr_free(best);
            best = cf_pre;
        } else {
            expr_free(cf_pre);
        }
        cf_pre = NULL;
    }

    /* Stage stats: the post-passes below, and whether they are what made it 0. */
    ss_post_t0 = simp_stats_t0(SS_POST);
    ss_chain_zero = best && best->type == EXPR_INTEGER && best->data.integer == 0;

    /* Final-form polish: lift a shared algebraic generator out of a
     * top-level Plus (or out of a Plus child of a top-level Times -- the
     * numerator of a fraction with a non-integer-power denominator).
     * This catches:
     *   (8/105)(1+x^2)^(3/2) - (4/35)x^2(1+x^2)^(3/2) + (1/7)x^4(1+x^2)^(3/2)
     *     -> (1/105)(1+x^2)^(3/2)(8 - 12 x^2 + 15 x^4)
     *   (15 x^2 + 5 x^3)/(5+2x)^(3/2)
     *     -> (5 x^2 (3 + x))/(5+2x)^(3/2)
     * which Mathilda's polynomial Factor cannot reach because Variables[]
     * does not return non-integer-power generators. We apply it once at
     * the top level rather than as a seed in simp_search to avoid
     * destabilising the heuristic search on multi-variable trig inputs. */
    {
        Expr* lifted = simp_lift_common_factor(best);
        if (lifted && !expr_eq(lifted, best)) {
            size_t s_lift = score_with_func(lifted, opt_complexity);
            size_t s_best = score_with_func(best, opt_complexity);
            if (s_lift <= s_best) {
                expr_free(best);
                best = lifted;
            } else {
                expr_free(lifted);
            }
        } else if (lifted) {
            expr_free(lifted);
        }
    }

    /* Pythagorean polish: PythagReduce already runs as a seed inside
     * simp_search, but its result enters update_best with a strict `<`
     * tiebreak, so structurally-collapsed forms that tie on
     * SimplifyCount (e.g. `-Sech[x]^2` vs `-1 + Tanh[x]^2`, both score
     * 7) lose to whatever arrived at the score plateau first. As a
     * polish, accept on `<=`: when the pythag rules turn the result
     * into a single Power-of-trig head with the same score or lower,
     * take it. Bypass when the Tanh/Coth/Tan/Cot rules cannot fire
     * (no relevant head present). */
    {
        Expr* reduced = transform_pythag_reduce(best);
        if (reduced && !expr_eq(reduced, best)) {
            size_t s_red  = score_with_func(reduced, opt_complexity);
            size_t s_best = score_with_func(best, opt_complexity);
            if (s_red <= s_best) {
                expr_free(best);
                best = reduced;
            } else {
                expr_free(reduced);
            }
        } else if (reduced) {
            expr_free(reduced);
        }
    }

    /* Power-distribution polish: the bottom-up pass simplifies each part, but
     * a positive constant left inside a power of the reassembled result is
     * never split, so like terms stay apart:
     *   -4 (z/2)^(4/3) + 2^(2/3) z^(4/3)  ->  0
     * (the Struve ODE identity at n = 1/3).  Kept only on a strict score
     * improvement. */
    {
        Expr* dist = transform_power_distribute(best, ctx);
        if (dist && !expr_eq(dist, best) &&
            score_with_func(dist, opt_complexity) < score_with_func(best, opt_complexity)) {
            expr_free(best);
            best = dist;
        } else if (dist) {
            expr_free(dist);
        }
    }

    /* No termwise-divided sum factor the input did not have: Simplify of
     * (18 - 6 n^2 + n^4)/(96 n^2) stays as it is in the reference, where
     * the content lift and Apart gave (-6 + 18/n^2 + n^2)/96, and
     * a b (-3 + 2 x)/x is not a b (2 - 3/x), though both score lower.
     * The reference keeps such a factor when the input had one
     * (a (b + c/x), (1 + 1/x) y); a lone sum is not a factor, so
     * Simplify[(2 x - 3)/x] stays 2 - 3/x. */
    if (simp_has_divided_sum_factor(best)) {
        if (!simp_has_divided_sum(expr)) {
            Expr* rejoined = simp_rejoin_divided_sum_factors(best);
            if (rejoined) {
                expr_free(best);
                best = rejoined;
            }
        } else if (!simp_has_divided_sum_factor(expr) &&
                   score_with_func(best, opt_complexity) >= score_with_func(expr, opt_complexity)) {
            /* Simplify[2/x + 4 x] stays as it is (not 2 (x^-1 + 2 x), a tie) */
            expr_free(best);
            best = expr_copy(expr);
        }
    }

    /* Sign canonicalisation: flip pairs of negative-leading Plus factors
     * inside a top-level Times so each binomial leads with its
     * positive-coefficient term, e.g.
     *   ((-a + c) (-b + d))/(a b c d)  ->  ((a - c) (b - d))/(a b c d)
     * Value-preserving (flips occur in pairs so signs cancel). Accepted
     * only at equal or lower score: flipping a pair is score-neutral when
     * the flipped terms are symbolic, but turns -2 (-2 + eps) (-2 + x)
     * (11) into -2 (2 - eps) (2 - x) (15) when they are numeric. */
    {
        Expr* canon = canon_negate_pairs(best);
        if (canon && score_with_func(canon, opt_complexity) <
                     score_with_func(best, opt_complexity)) {
            expr_free(best);
            best = canon;
        } else if (canon) {
            expr_free(canon);
        }
    }

    /* Radical-fraction polish.  Simplify's Together/Cancel can leave a radical
     * Sqrt[p] in the NUMERATOR over an EXPANDED polynomial denominator, e.g.
     *   (Sqrt[6] Sqrt[6 + x^2]) / (6 x + x^3)
     * whose factored denominator x (6 + x^2) would cancel the radical back
     * into the denominator via the automatic Power[p, 1/2] Power[p, -1] ->
     * Power[p, -1/2] rule, giving WL's canonical Sqrt[6]/(x Sqrt[6 + x^2]).
     * The per-pass search never re-Factors its own Together output, so it
     * stops one step short.  Factoring the result exposes the shared radicand.
     * Gated on an actual radical (rational-root) present and a STRICT score
     * improvement, so non-radical results and no-improvement cases are
     * untouched, and Factor's own cost gates keep it bounded. */
    if (simp_has_rational_root(best) && has_compound_radicand(best)
            && !simp_contains_root_head(best)) {
        /* A Root[...] object is a constant algebraic number that Factor treats
         * as an independent polynomial generator; with several algebraically-
         * dependent roots the multivariate factoriser blows up exponentially
         * (the Sqrt[Tan[x]]-with-Root-coefficients hang). Decline here and let
         * the qqbar coefficient pass handle the algebra. */
        Expr* fac = expr_new_function(expr_new_symbol(SYM_Factor),
                                      (Expr*[]){ expr_copy(best) }, 1);
        Expr* factored = eval_and_free(fac);
        if (factored && !expr_eq(factored, best)) {
            size_t s_fac  = score_with_func(factored, opt_complexity);
            size_t s_best = score_with_func(best, opt_complexity);
            if (s_fac < s_best) {
                expr_free(best);
                best = factored;
            } else {
                expr_free(factored);
            }
        } else if (factored) {
            expr_free(factored);
        }
    }

    /* Constant-algebraic fold.  A variable-free expression built from Sin/Cos/
     * Tan/... at rational multiples of Pi (together with radicals, roots of
     * unity and Root objects) is an exact algebraic number.  The shape router
     * sends a bare trig constant to simp_trig_rational, which never reaches
     * simp_search's qqbar pre-pass, so the fold would otherwise be missed:
     * Cos[Pi/7] Cos[2 Pi/7] Cos[3 Pi/7] - 1/8 -> 0, Tan[Pi/7] Tan[2 Pi/7]
     * Tan[3 Pi/7] - Sqrt[7] -> 0.  Taken when no worse (<=, matching the
     * pre-pass); flint_qqbar_reduce_coeffs is a no-op copy when nothing folds.
     * (contains_variable is unusable here: it counts the Cos/Sin head symbol as
     * a variable; is_constant_algebraic is the precise gate — 0 on any free
     * variable, 1 on trig-at-rational-Pi / radicals / Root.) */
    if (flint_qqbar_is_constant_algebraic(best)) {
        Expr* q = flint_qqbar_reduce_coeffs(best, QQBAR_METHOD_AUTOMATIC);
        if (q) q = eval_and_free(q);
        if (q && !expr_eq(q, best) &&
            score_with_func(q, opt_complexity)
                <= score_with_func(best, opt_complexity)) {
            expr_free(best);
            best = q;
        } else if (q) {
            expr_free(q);
        }
    }

    /* Constant complex-power fold.  Power[c1, c2] with variable-free numeric
     * constants and a non-positive-real base (I, -1, negative reals, ...)
     * folds to its principal value Exp[c2 Log[c1]].  Closes I^I - E^(-Pi/2),
     * (-1)^I - E^(-Pi), I^(2I) - E^(-Pi).  Scored at the WHOLE-expression level
     * (strict win) -- mandatory, since SimplifyCount[I^I]=7 < SimplifyCount[
     * E^(-Pi/2)]=8, so the collapse only pays off via the enclosing Plus going
     * to 0; a standalone I^I scores worse folded and is left untouched, and
     * surds like (-1)^(1/3) are idempotent under the fold. */
    {
        Expr* cp = simp_const_cpow_fold(best);
        if (cp) {
            if (!expr_eq(cp, best)
                && score_with_func(cp, opt_complexity)
                       < score_with_func(best, opt_complexity)) {
                expr_free(best);
                best = cp;
            } else {
                expr_free(cp);
            }
        }
    }

    /* Inverse-trig rational-angle combination fold.  ArcTan/ArcSin/ArcCos of
     * constants are transcendental (not constant-algebraic, so the qqbar fold
     * above skips them), but a Z-combination that is identically a multiple of
     * Pi is decided exactly via e^{i e} == 1.  Closes the Machin-type identity
     * 4 ArcTan[1/5] - ArcTan[1/239] - Pi/4 -> 0 and ArcSin[3/5] + ArcSin[5/13]
     * - ArcSin[56/65] -> 0.  simp_invtrig_combo_is_zero returns 1 only on a
     * proven zero, so 0 (the simplest form) always wins. */
    if (best->type == EXPR_FUNCTION && simp_invfn_combo_is_zero(best)) {
        expr_free(best);
        best = expr_new_integer(0);
    }
    /* A Root object of a composed binomial / quadratic (the minimal
     * polynomial of a constant that RootReduce produced) is returned in
     * radicals: Ramanujan's cosine cube roots are the Root of
     * 4 x^9 - 30 x^6 + 75 x^3 + 32, i.e. -(3 7^(1/3)/2 - 5/2)^(1/3). */
    if (best->type == EXPR_FUNCTION && best->data.function.head->type == EXPR_SYMBOL
        && best->data.function.head->data.symbol.name == SYM_Root) {
        Expr* rr = simp_root_to_radicals(best);
        if (rr) { expr_free(best); best = rr; }
    }
    /* ...and the same decider FOLDS a combination that equals a nonzero
     * rational multiple of Pi: Machin's 4 ArcTan[1/5] - ArcTan[1/239] -> Pi/4,
     * Stormer's 44 ArcTan[1/57] + 7 ArcTan[1/239] - 12 ArcTan[1/682]
     * + 24 ArcTan[1/12943] -> Pi/4.  The candidate (p/q) Pi comes from the
     * machine value (smallest q <= 360); it is returned only when E - (p/q) Pi is
     * PROVEN zero, so a numerical near-miss can never be folded. */
    {
        Expr* folded = simp_fold_invtrig_pi_walk(best);
        if (folded) { expr_free(best); best = folded; }
    }

    /* Region-identity fold: an inverse-function addition identity that holds on
     * the assumption region (a box) is decided by the derivative-constancy
     * engine -- grad == 0, branch-cut-free on the box (Reduce), value 0 at a
     * sample point.  Only under assumptions; declines otherwise. */
    /* Inverse-function identities on the assumption region: the cheap pointwise
     * hyperbolic-addition recognizer (ArcSinh/ArcCosh/ArcTanh) first, then the
     * general derivative-constancy region engine.  Both use region_shape_ok, so
     * their recursive Simplify calls cannot re-enter (no guard needed). */
    if (best->type == EXPR_FUNCTION && ctx && ctx->count > 0 &&
        (simp_invhyp_addition_is_zero(best, ctx) ||
         simp_region_identity_is_zero(best, ctx))) {
        expr_free(best);
        best = expr_new_integer(0);
    }
    } else {
        /* TransformationFunctions -> {f1, ...} without Automatic: the
         * built-in pipeline is suppressed, so the search starts from the
         * input itself. */
        best = expr_copy(expr);
    }

    /* Apply any user-supplied transformation functions, keeping the
     * lowest-complexity result. Runs after the built-in pipeline (when
     * enabled) so the user functions refine the best built-in form. */
    if (n_user_funcs > 0) {
        Expr* t = simp_apply_transformations(best, user_funcs, n_user_funcs,
                                             opt_complexity);
        /* A transformation's output is itself simplified: the built-in
         * pipeline ran on the form BEFORE the transformation, so whatever the
         * new form exposes is otherwise left in place.  (FullSimplify's
         * Gauss-digamma transform turns EulerGamma + PolyGamma[0, 3/2] -
         * (2 - 2 Log[2]) into 2 Log[2] - Log[4], which the pipeline zeroes.)
         * The rerun is the same call without TransformationFunctions, so it
         * does not recurse; it is kept only when strictly simpler. */
        if (use_builtin && !expr_eq(t, best)) {
            Expr** na = malloc(sizeof(Expr*) * argc);
            size_t nn = 0;
            na[nn++] = expr_copy(t);
            for (size_t i = 1; i < argc; i++) {
                Expr* a = res->data.function.args[i];
                if (is_rule_with_lhs(a, "TransformationFunctions")) continue;
                na[nn++] = expr_copy(a);
            }
            Expr* again = eval_and_free(expr_new_function(expr_new_symbol(SYM_Simplify), na, nn));
            free(na);
            if (again && score_with_func(again, opt_complexity) < score_with_func(t, opt_complexity)) {
                expr_free(t);
                t = again;
            } else if (again) {
                expr_free(again);
            }
        }
        expr_free(best);
        best = t;
    }
    free(user_funcs);

    /* Confluence post-pass. The structural assumption rewrites
     * (Floor/Ceiling/Round/IntegerPart/FractionalPart/Mod of integers,
     * Re/Im/Conjugate/Arg, ...) are applied by apply_assumption_rules and
     * surfaced by Refine, but the heuristic search can drop them for a bare
     * input whose ONLY applicable rule is structural -- e.g.
     * Simplify[Floor[n], n in Integers] returned Floor[n] while
     * Refine[Floor[n], ...] gives n. apply_assumption_rules is
     * correctness-preserving under the assumption set, so run it once on the
     * final form and take it when no worse. A no-op (returns an expr_eq form
     * or NULL) for everything already reduced. */
    if (best && ctx && ctx->count > 0 && !ctx->inconsistent &&
        simp_has_rounding_head(best)) {
        /* Run the assumption rewrites to a fixpoint and keep the result only
         * if it is no worse than what the search produced. The fixpoint is
         * ungated per step because a sound rewrite can temporarily INCREASE
         * complexity before a later pass cancels it (e.g. floor-division
         * Floor[n/2] -> (n - Mod[n,2])/2 pays off only once Ceiling[n/2]'s
         * expansion cancels it to n); the end-to-end score gate against the
         * original best is what guarantees no regression. apply_assumption_rules
         * is a near no-op (returns an expr_eq form) for anything already
         * reduced, so the loop exits on the first pass in the common case. */
        size_t s0 = score_with_func(best, opt_complexity);
        Expr* cur = expr_copy(best);
        for (int it = 0; it < 8; it++) {
            Expr* ar = apply_assumption_rules(cur, ctx);
            if (!ar) break;
            if (expr_eq(ar, cur)) { expr_free(ar); break; }
            expr_free(cur); cur = ar;
        }
        if (!expr_eq(cur, best) &&
            score_with_func(cur, opt_complexity) <= s0) {
            expr_free(best); best = cur;
        } else {
            expr_free(cur);
        }
    }

    if (best) best = simp_factor_polynomial_part(best, opt_complexity);

    /* A late stage's product (in its final, post-passed form) with a factor only the
     * deciders at the head of the chain can see is 0. */
    if (best && (won_stage == SS_TOGETHER_EXT || won_stage == SS_TRIG_RATIONAL ||
                 won_stage == SS_BOTTOMUP_TOP)) {
        ss_t = simp_stats_t0(SS_ZERO_FACTOR);
        bool zf = simp_product_has_zero_factor(best, res, mth_mono_seconds() - core_t0);
        simp_stats_note(SS_ZERO_FACTOR, ss_t, zf);
        if (zf) {
            expr_free(best);
            best = expr_new_integer(0);
            won_stage = SS_ZERO_FACTOR;
        }
    }
    simp_stats_note(SS_POST, ss_post_t0, true);
    simp_stats_winner(won_stage, !ss_chain_zero && best && best->type == EXPR_INTEGER
                                     && best->data.integer == 0);

    factor_memo_pop();
    factor_memo_free(fmemo);

    simp_memo_free(&memo);
    assume_ctx_free(ctx);
    simp_set_time_budget(saved_time_budget);     /* restore dynamic scope */
    simp_set_call_deadline(saved_call_deadline); /* restore whole-call deadline */
    return best;
}

/* ----------------------------------------------------------------------- */
/* builtin_assuming -- desugar to Block[{$Assumptions = $A && a}, body]    */
/* ----------------------------------------------------------------------- */

Expr* builtin_assuming(Expr* res) {
    /* Assuming[lo < x < hi, ...]: the assumption is installed as the
     * Inequality it abbreviates, which every assumption reader understands. */
    { Expr* cc = comparison_chains_call(res, 0); if (cc) return cc; }
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 2) return NULL;

    Expr* assum = res->data.function.args[0];   /* already evaluated */
    Expr* body  = res->data.function.args[1];   /* held by HoldRest */

    /* Convert lists of assumptions to conjunctions, per Mathematica
     * semantics. */
    Expr* assum_norm;
    if (assum->type == EXPR_FUNCTION &&
        assum->data.function.head &&
        assum->data.function.head->type == EXPR_SYMBOL &&
        assum->data.function.head->data.symbol.name == SYM_List) {
        size_t n = assum->data.function.arg_count;
        Expr** copies = (Expr**)calloc(n, sizeof(Expr*));
        for (size_t i = 0; i < n; i++) copies[i] = expr_copy(assum->data.function.args[i]);
        Expr* and_call = expr_new_function(expr_new_symbol(SYM_And), copies, n);
        free(copies);
        assum_norm = and_call;  /* not yet evaluated; Block will evaluate it */
    } else {
        assum_norm = expr_copy(assum);
    }

    /* Build $Assumptions && assum_norm */
    Expr* and_args[2] = { expr_new_symbol(SYM_DollarAssumptions), assum_norm };
    Expr* combined = expr_new_function(expr_new_symbol(SYM_And), and_args, 2);

    /* Build Set[$Assumptions, combined] -- represents
     * "$Assumptions = $Assumptions && a" inside the Block var list. */
    Expr* set_args[2] = { expr_new_symbol(SYM_DollarAssumptions), combined };
    Expr* set_call = expr_new_function(expr_new_symbol(SYM_Set), set_args, 2);

    /* Block[{Set[$Assumptions, ...]}, body] */
    Expr* var_list_args[1] = { set_call };
    Expr* var_list = expr_new_function(expr_new_symbol(SYM_List), var_list_args, 1);

    Expr* block_args[2] = { var_list, expr_copy(body) };
    Expr* block_call = expr_new_function(expr_new_symbol(SYM_Block), block_args, 2);

    Expr* result = evaluate(block_call);
    expr_free(block_call);
    return result;
}

