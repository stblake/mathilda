/* ============================================================================
 * series.c - Series and SeriesData
 * ============================================================================
 *
 * This module implements the power-series machinery for Mathilda.
 *
 * SeriesData[x, x0, {a0, ..., a_{k-1}}, nmin, nmax, den] is the data head
 * that represents a truncated power series. The i-th coefficient multiplies
 * (x - x0)^((nmin + i)/den) and an O[x - x0]^(nmax/den) term captures the
 * dropped higher-order terms.
 *
 * Series[f, {x, x0, n}]  expands f as a power series in (x - x0) up to
 * order n. Series also accepts the leading-term form
 * Series[f, x -> x0] and the iterated multivariate form
 * Series[f, {x, x0, nx}, {y, y0, ny}, ...]. The algorithm is a recursive
 * "series algebra": primitive subexpressions become SeriesObj's, algebraic
 * heads (Plus, Times, Power) combine them, and elementary heads
 * (Exp, Log, Sin, Cos, Sinh, Cosh, Tan, Tanh) apply their known series
 * kernels. Unknown heads fall back to naive Taylor via D[...]. Expansion
 * about Infinity is handled by substituting x -> 1/u internally and
 * presenting the result with Power[x, -1] as the series variable.
 *
 * Normal[s] drops the O-term from a SeriesData and returns an ordinary sum.
 */

#include "options.h"
#include "infinity_rules.h"   /* infinity_direction: series about Infinity */
#include "ds_ops.h"
#include "stack_guard.h"
#include "series.h"
#include "checked_alloc.h"
#include "checked_int.h"   /* ci_*_i64: the dense-grid exponent arithmetic */

/* Head-room over the requested order assumed by the up-front allocation
 * check in do_series_single_dense (the Laurent pad of 12 and a first widening
 * round).  Not a bound: the widening loop may go past it, and each wider
 * grid is checked again where it is allocated (so_alloc). */
#define SERIES_ORDER_SLACK INT64_C(64)
#include "linkedlist.h"
#include "series_ratpoly.h" /* FLINT truncated-series arithmetic over Q */
#include "series_numeric.h" /* numeric Taylor expansion of inexact input */
#include "../poly/flint_bridge.h" /* packed expansion of the recurrence coefficients */
#include "../special_functions/meijer_g.h" /* meijerg_series_terms */
#include "../sparse/sparse.h"
#include "../message.h"    /* mth_message: the Quiet[]/Check[] funnel for Series::ivar. */
#include "../print.h"      /* expr_to_string, to name the offending variable. */
#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "eval.h"
#include "arithmetic.h"
#include "poly.h"
#include "rationalize.h"
#include "sym_names.h"
#include "ndarray.h"
#include "numeric.h"       /* expr_is_numeric_quantity: compound expansion variables */
#include "zero_test.h"     /* zero_test_decide: algebraic leading coefficients */
#include "simp.h"          /* AssumeCtx + assume_known_* / apply_assumption_rules:
                            * assumption-aware sign-of-x and coefficient cleanup. */
#include "simp_internal.h" /* assume_reduce_entails: deep sign of a compound
                            * argument at the expansion point (Times, Plus, ...)
                            * that the cheap prov_* layer deliberately skips. */
#include "common.h"   /* comparison_chains_assumptions_call */
#include "core.h"     /* tc_register_unwind_counter */
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <stdint.h>
#include <math.h>    /* isfinite, fabs: so_mul_machine */
#include <float.h>   /* DBL_MIN */

/* ----------------------------------------------------------------------------
 * Tiny Expr helpers
 * -------------------------------------------------------------------------- */

static int64_t abs_i64(int64_t v) { return v < 0 ? -v : v; }

static Expr* mk_symbol(const char* s) { return expr_new_symbol(s); }

/* Build a fresh function expression from owned pieces. The returned node
 * takes ownership of head and of each arg; the caller passes ownership in. */
static Expr* mk_fn(Expr* head, Expr** args, size_t n) {
    return expr_new_function(head, args, n);
}

static Expr* mk_fn1(const char* name, Expr* a) {
    Expr* args[1] = { a };
    return mk_fn(mk_symbol(name), args, 1);
}

static Expr* mk_fn2(const char* name, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return mk_fn(mk_symbol(name), args, 2);
}

static Expr* mk_plus(Expr* a, Expr* b)  { return mk_fn2("Plus",  a, b); }
static Expr* mk_times(Expr* a, Expr* b) { return mk_fn2("Times", a, b); }
static Expr* mk_power(Expr* a, Expr* b) { return mk_fn2("Power", a, b); }

/* Simplify via the evaluator; takes ownership, returns owned.
 * evaluate() does NOT consume its argument, so free `e` after. */
static Expr* simp(Expr* e) { return eval_and_free(e); }

/* WhittakerW terminates to an elementary closed form exactly when
 * a = m-k+1/2 is a non-positive integer -n (n >= 0): then
 *   U(-n, 2m+1, z) = (-1)^n n! LaguerreL[n, 2m, z],
 * so W_{k,m}(z) = e^(-z/2) z^(m+1/2) (-1)^n n! LaguerreL[n, 2m, z]. Returns that
 * expression (UNEVALUATED -- the caller evaluates/expands it), or NULL when W is
 * not terminating. K, M, Z are borrowed. */
static Expr* whittakerw_terminating_closed(Expr* K, Expr* M, Expr* Z) {
    Expr* a = simp(mk_plus(mk_plus(expr_copy(M),
                   mk_times(expr_new_integer(-1), expr_copy(K))),
                   make_rational(1, 2)));
    if (!(a && a->type == EXPR_INTEGER && a->data.integer <= 0)) {
        expr_free(a);
        return NULL;
    }
    int64_t n = -a->data.integer;
    expr_free(a);
    Expr* expfac = mk_fn1("Exp", mk_times(make_rational(-1, 2), expr_copy(Z)));
    Expr* zpow   = mk_power(expr_copy(Z), mk_plus(expr_copy(M), make_rational(1, 2)));
    Expr* coef   = mk_times(mk_power(expr_new_integer(-1), expr_new_integer(n)),
                            mk_fn1("Factorial", expr_new_integer(n)));
    Expr* lag_args[3] = { expr_new_integer(n),
                          mk_times(expr_new_integer(2), expr_copy(M)),
                          expr_copy(Z) };
    Expr* lag = mk_fn(mk_symbol("LaguerreL"), lag_args, 3);
    return mk_times(mk_times(mk_times(expfac, zpow), coef), lag);
}

static bool is_lit_zero(Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER) return e->data.integer == 0;
    if (e->type == EXPR_REAL)    return e->data.real == 0.0;
    if (e->type == EXPR_BIGINT)  return mpz_sgn(e->data.bigint) == 0;
    return false;
}

/* The sum factor of a term c P (P a Plus) with its coefficient c (owned), or
 * NULL when the term has not exactly one sum factor. */
static const Expr* coef_term_sum(const Expr* t, Expr** coef) {
    if (!t || t->type != EXPR_FUNCTION || t->data.function.head->type != EXPR_SYMBOL ||
        t->data.function.head->data.symbol.name != SYM_Times)
        return NULL;
    const Expr* sum = NULL;
    size_t n = t->data.function.arg_count, k = 0;
    Expr** rest = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        const Expr* f = t->data.function.args[i];
        bool is_sum = f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
                      f->data.function.head->data.symbol.name == SYM_Plus;
        if (is_sum && !sum) sum = f;
        else rest[k++] = expr_copy((Expr*)f);
    }
    if (!sum || k == n) { for (size_t i = 0; i < k; i++) expr_free(rest[i]); free(rest); return NULL; }
    *coef = k == 0 ? expr_new_integer(1)
          : k == 1 ? rest[0]
          : expr_new_function(expr_new_symbol(SYM_Times), rest, k);
    free(rest);
    return sum;
}

/* A summed series coefficient holding a cancelling pair c P + c Q, Q being P
 * negated term by term -- 1/2 (a + b) + 1/2 (-a - b), the shape -(1/2)(a + b)
 * takes once the sign distributes; Plus does not collect it (nor does the
 * reference's) -- has the pair removed. The test is structural (Q against
 * the term-wise negation of P), linear in the size of the pair: no Expand,
 * which on the large coefficients of a deep tower would not finish. Consumes
 * `sum`. */
static Expr* coef_cancel(Expr* sum) {
    if (!sum || sum->type != EXPR_FUNCTION || sum->data.function.head->type != EXPR_SYMBOL ||
        sum->data.function.head->data.symbol.name != SYM_Plus)
        return sum;
    size_t n = sum->data.function.arg_count;
    bool* gone = NULL;
    for (size_t i = 0; i < n; i++) {
        if (gone && gone[i]) continue;
        Expr* ci = NULL;
        const Expr* pi = coef_term_sum(sum->data.function.args[i], &ci);
        if (!pi) continue;
        Expr* neg = NULL;          /* -P term by term, built on demand */
        for (size_t j = i + 1; j < n; j++) {
            if (gone && gone[j]) continue;
            Expr* cj = NULL;
            const Expr* pj = coef_term_sum(sum->data.function.args[j], &cj);
            if (!pj) continue;
            bool same_c = expr_eq(ci, cj);
            expr_free(cj);
            if (!same_c || pj->data.function.arg_count != pi->data.function.arg_count) continue;
            if (!neg) {
                size_t m = pi->data.function.arg_count;
                Expr** t = malloc(sizeof(Expr*) * (m ? m : 1));
                for (size_t k = 0; k < m; k++)
                    t[k] = expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_new_integer(-1), expr_copy(pi->data.function.args[k]) }, 2);
                neg = simp(expr_new_function(expr_new_symbol(SYM_Plus), t, m));
                free(t);
            }
            if (expr_eq(neg, pj)) {
                if (!gone) gone = calloc(n, sizeof(bool));
                gone[i] = gone[j] = true;
                break;
            }
        }
        if (neg) expr_free(neg);
        expr_free(ci);
    }
    if (!gone) return sum;
    Expr** keep = malloc(sizeof(Expr*) * (n ? n : 1));
    size_t m = 0;
    for (size_t i = 0; i < n; i++)
        if (!gone[i]) keep[m++] = expr_copy(sum->data.function.args[i]);
    free(gone);
    expr_free(sum);
    Expr* out = simp(expr_new_function(expr_new_symbol(SYM_Plus), keep, m));
    free(keep);
    return out;
}

/* True when a call headed by the interned name `h` occurs anywhere in e. */
static bool series_mentions_head(const Expr* e, const char* h) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL && e->data.function.head->data.symbol.name == h)
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (series_mentions_head(e->data.function.args[i], h)) return true;
    return false;
}

static bool has_symbol_head(Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           strcmp(e->data.function.head->data.symbol.name, name) == 0;
}

/* Cheap structural test for SeriesData[x, x0, {coefs}, nmin, nmax, den]. Uses
 * the interned SYM_SeriesData pointer so the arithmetic builtins can scan their
 * arguments without a strcmp on the hot path. */
bool is_series_data(const Expr* e) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_SeriesData &&
           e->data.function.arg_count == 6;
}

/* Structural containment: true iff target does not appear anywhere in e. */
static bool expr_free_of(Expr* e, Expr* target) {
    if (!e) return true;
    if (expr_eq(e, target)) return false;
    if (e->type == EXPR_FUNCTION) {
        if (!expr_free_of(e->data.function.head, target)) return false;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (!expr_free_of(e->data.function.args[i], target)) return false;
        }
    }
    return true;
}


/* True when `coef` contains some symbol that occurs (in argument position) in
 * `fact` -- i.e. an assumption fact could actually speak about it. */
static bool coef_mentions_fact_symbol(Expr* coef, const Expr* fact) {
    if (!fact) return false;
    if (fact->type == EXPR_SYMBOL) return !expr_free_of(coef, (Expr*)fact);
    if (fact->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < fact->data.function.arg_count; i++)
        if (coef_mentions_fact_symbol(coef, fact->data.function.args[i])) return true;
    return false;
}

/* The assumption-time coefficient cleanup is keyed on assumed symbols: a
 * coefficient none of whose symbols occur in any fact has nothing to clean. */
static bool coef_mentions_assumed_symbol(Expr* coef, const AssumeCtx* a) {
    for (size_t i = 0; i < a->count; i++)
        if (coef_mentions_fact_symbol(coef, a->facts[i])) return true;
    return false;
}

/* ------------------------------------------------------------------------- *
 * split_two_term: decompose e = a + b*x^(p/q)
 *
 * A Maxima-style probe (cf. split-two-term-poly in series.lisp) that looks
 * at the structural shape of `e` without doing a full series expansion.
 * Returns true when `e` can be written as a sum of a term free of `x` and
 * a single monomial term in `x` with a rational exponent. This is used as
 * a cheap shape check by several fast paths:
 *
 *  - Log[a + b x^(p/q)] can be rewritten as Log[a] + Log[1 + (b/a) x^(p/q)]
 *    and handed to the Log1p kernel without expanding the arg.
 *  - (a + b x^(p/q))^alpha maps onto the monomial binomial fast path.
 *  - Apart preprocessing skips inputs that are already in "a + b x^c" form.
 *
 * On success the caller receives ownership of *a_out and *b_out.
 *
 * Handled forms:
 *   x                     -> (0, 1, 1/1)
 *   free-of-x expression  -> (e, 0, 1/1)
 *   Plus[t_i]             -> sum a-parts; at most one exponent class in b
 *   Times[f_i]            -> at most one non-free factor; others fold into prod
 *   Power[x, p/q]         -> (0, 1, p/q) when the exponent is a rational
 *
 * Returns false (and sets *a_out, *b_out to NULL) for anything else, e.g.
 * (1 + x)(1 + x) or Sin[x] -- those would need full series algebra.
 * ------------------------------------------------------------------------- */
bool series_split_two_term(Expr* e, Expr* x,
                           Expr** a_out, Expr** b_out,
                           int64_t* exp_num, int64_t* exp_den) {
    *a_out = NULL; *b_out = NULL;
    *exp_num = 1; *exp_den = 1;

    if (expr_eq(e, x)) {
        *a_out = expr_new_integer(0);
        *b_out = expr_new_integer(1);
        *exp_num = 1; *exp_den = 1;
        return true;
    }
    /* "Free of x" is tested *after* the e==x check so that nested
     * lookups into the same symbol still bind correctly. */
    if (expr_free_of(e, x)) {
        *a_out = expr_copy(e);
        *b_out = expr_new_integer(0);
        return true;
    }
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) {
        return false;
    }
    const char* head = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;

    if (head == SYM_Plus) {
        Expr* a_sum = expr_new_integer(0);
        Expr* b_sum = NULL;
        int64_t cn = 0, cd = 1;
        bool have_b = false;
        for (size_t i = 0; i < n; i++) {
            Expr* aa; Expr* bb; int64_t ccn, ccd;
            if (!series_split_two_term(e->data.function.args[i], x, &aa, &bb, &ccn, &ccd)) {
                expr_free(a_sum);
                if (b_sum) expr_free(b_sum);
                return false;
            }
            a_sum = simp(mk_plus(a_sum, aa));
            if (is_lit_zero(bb)) { expr_free(bb); continue; }
            if (!have_b) {
                b_sum = bb;
                cn = ccn; cd = ccd;
                have_b = true;
            } else {
                /* Require the same rational exponent. Compare p/q == p'/q' as
                 * p*q' == p'*q -- both fit int64 at the call sites we see. */
                if (ccn * cd != cn * ccd) {
                    expr_free(bb); expr_free(a_sum); expr_free(b_sum);
                    return false;
                }
                b_sum = simp(mk_plus(b_sum, bb));
            }
        }
        *a_out = a_sum;
        *b_out = b_sum ? b_sum : expr_new_integer(0);
        *exp_num = have_b ? cn : 1;
        *exp_den = have_b ? cd : 1;
        return true;
    }

    if (head == SYM_Times) {
        Expr* prod = expr_new_integer(1);
        Expr* a_inner = NULL;
        Expr* b_inner = NULL;
        int64_t cn = 0, cd = 1;
        bool have_nf = false;
        for (size_t i = 0; i < n; i++) {
            Expr* aa; Expr* bb; int64_t ccn, ccd;
            if (!series_split_two_term(e->data.function.args[i], x, &aa, &bb, &ccn, &ccd)) {
                expr_free(prod);
                if (a_inner) expr_free(a_inner);
                if (b_inner) expr_free(b_inner);
                return false;
            }
            if (is_lit_zero(bb)) {
                /* Factor has no b part -- multiply into prod. */
                expr_free(bb);
                prod = simp(mk_times(prod, aa));
                continue;
            }
            if (have_nf) {
                /* Two non-free factors would give cross terms we can't represent. */
                expr_free(aa); expr_free(bb); expr_free(prod);
                expr_free(a_inner); expr_free(b_inner);
                return false;
            }
            a_inner = aa; b_inner = bb;
            cn = ccn; cd = ccd;
            have_nf = true;
        }
        if (have_nf) {
            /* (a_inner + b_inner x^c) * prod = prod*a_inner + prod*b_inner * x^c. */
            *a_out = simp(mk_times(expr_copy(prod), a_inner));
            *b_out = simp(mk_times(prod, b_inner));
            *exp_num = cn; *exp_den = cd;
            return true;
        }
        *a_out = prod;
        *b_out = expr_new_integer(0);
        return true;
    }

    if (head == SYM_Power && n == 2) {
        Expr* base = e->data.function.args[0];
        Expr* exp  = e->data.function.args[1];
        if (expr_eq(base, x) && expr_free_of(exp, x)) {
            int64_t en, ed;
            if (exp->type == EXPR_INTEGER) { en = exp->data.integer; ed = 1; }
            else if (is_rational(exp, &en, &ed)) { /* ok */ }
            else return false;
            if (en == 0) return false;  /* x^0 would have been simplified away */
            *a_out = expr_new_integer(0);
            *b_out = expr_new_integer(1);
            *exp_num = en; *exp_den = ed;
            return true;
        }
        return false;
    }

    return false;
}

/* ReplaceAll helper: substitute `from` with `to` everywhere in `e`.
 * Returns a fresh expression (caller owns); does not free inputs. */
static Expr* replace_all_of(Expr* e, Expr* from, Expr* to) {
    Expr* rule_args[2] = { expr_copy(from), expr_copy(to) };
    Expr* rule = mk_fn(mk_symbol("Rule"), rule_args, 2);
    Expr* ra_args[2] = { expr_copy(e), rule };
    Expr* ra = mk_fn(mk_symbol("ReplaceAll"), ra_args, 2);
    return simp(ra);
}

/* ----------------------------------------------------------------------------
 * SeriesObj -- internal representation during computation
 *
 * A series is sum_{i=0..coef_count-1} coefs[i] * (x - x0)^((nmin+i)/den),
 * with an implied O[x - x0]^(order/den) term. Coefficients are ordinary
 * Expr* nodes (may contain symbolic expressions such as Log[x] or
 * Derivative[k][f][x0]) and are kept in canonical (evaluated) form.
 * -------------------------------------------------------------------------- */

typedef struct {
    Expr*   x;          /* expansion variable, owned */
    Expr*   x0;         /* expansion point, owned */
    Expr**  coefs;      /* owned coefficients, length == coef_count */
    size_t  coef_count;
    int64_t nmin;       /* leading exponent numerator */
    int64_t order;      /* O-term exponent numerator (exclusive) */
    int64_t den;        /* common denominator for exponents (>= 1) */
} SeriesObj;

/* Context threaded through the recursive series_expand. Defined here so the
 * branch-point handlers (which sit above series_expand in the file) can
 * inspect/mutate it directly. See full field documentation at the (former)
 * declaration site just above series_expand. */
typedef struct {
    Expr*   x;
    Expr*   x0;
    int64_t order;
    int64_t target_order;
    bool    allow_branch_wrap;
    Expr*   pending_add_const;
    Expr*   pending_log_coef;
    Expr*   pending_discriminator;
    /* Borrowed assumption context (from the Assumptions option or ambient
     * $Assumptions / Assuming[]); NULL == legacy assumption-free path. Never
     * freed by the recursion -- built and freed once in builtin_series. It
     * propagates for free because every recursive call reuses the same ctx. */
    const AssumeCtx* assume;
    /* Known sign of t = x - x0 on the expansion neighbourhood: +1 (the u = 1/x
     * remap at +Infinity, or an assumption x > x0), -1 (assumption x < x0), 0
     * when undecided. Resolves the branch phase of a fractional power of a
     * vanishing base (so_pow_lead_coef). Zero-initialised by every positional
     * initializer that omits it. */
    int     tsign;
} SeriesCtx;

static SeriesObj* series_expand(Expr* e, SeriesCtx* ctx);
static SeriesObj* series_plus_via_carrier(Expr* e, SeriesCtx* ctx);
static SeriesObj* so_copy(const SeriesObj* a);
static bool so_has_algebraic(Expr* e);
static Expr* so_canon_coef(Expr* c, const Expr* x);
static SeriesObj* so_from_seriesdata(Expr* sd);
static int64_t so_first_nonzero_exp(SeriesObj* s, int64_t from_exp);

/* ----------------------------------------------------------------------------
 * The dense grid and what can stop it
 *
 * A SeriesObj is dense over the common exponent denominator: one slot per step
 * of 1/den from nmin to order.  There is NO fixed ceiling on that slot count --
 * Series expands to whatever order it is asked for -- so the only grids that
 * are refused are those the machine genuinely cannot hold:
 *
 *   SO_OVF_GRID   an exponent on the common grid past int64 (so_rescale,
 *                 lcm_i64, so_pow_int): Series[1/k^(1 + 10^-13), {k,
 *                 Infinity, 4}] puts a denominator of 10^13 on the grid, and
 *                 x^(1/10^13) + x^(1/(10^13 + 1)) has no int64 common grid;
 *   SO_OVF_NOMEM  an allocation mth_alloc_ok refuses: more slots than the
 *                 machine's physical memory, or past an active
 *                 MemoryConstrained (whose frame is then tripped);
 *   SO_OVF_ABORT  a cooperative stop: a TimeConstrained deadline passed, a
 *                 MemoryConstrained budget was exceeded by the coefficients
 *                 themselves, or the user interrupted (so_poll_abort).
 *
 * Any of them hands back an EMPTY series (order == nmin, no coefficients),
 * which every consumer already tolerates, and poisons the whole computation:
 * so_to_expr refuses to build a SeriesData while a flag is raised, so an
 * expansion that was cut short is never returned as an answer (an empty series
 * would claim f = O[x]^nmin, which is false).
 *
 * The flags are scoped by the public entry points (so_guard_enter / _leave):
 * each starts with a clear flag and restores the caller's on the way out, so a
 * nested Series evaluated inside a coefficient neither clears an outer flag
 * nor leaks its own (it has already answered NULL, unevaluated, for it).  An
 * abort needs no propagation: tc_deadline_passed stays true until the
 * evaluator consumes the trip, so every enclosing loop's own poll sees it.
 * do_series_single turns NOMEM into General::nomem (mth_nomem_abort) and an
 * int64 grid overflow into Series::pgrid, after first re-expanding the input
 * with its rational power factors peeled off (series_peel_rational_powers),
 * which represents x^(p/q) g(x) for any q in O(terms of g) space.
 * -------------------------------------------------------------------------- */
/* A PRESENTATION / STRATEGY threshold, not a limit on the order: an input
 * whose fractional exponents need more grid slots than this (q per unit of
 * order) tries the peeled representation first (series_peel_rational_powers),
 * a re-indexed list longer than this keeps its power as a prefactor, and
 * SeriesData arithmetic that would spread a few coefficients over more slots
 * than this (x^(1/10^6) (x - x^3/6 + O[x]^5)) keeps the product as written.
 * Each of those is a complete answer to the requested order; a fine grid that
 * cannot be avoided (x^(1/10^6) + x) is still expanded densely. */
#define SO_GRID_PEEL_FIRST INT64_C(65536)

enum { SO_OVF_GRID = 1, SO_OVF_NOMEM = 2, SO_OVF_ABORT = 4 };
static int g_so_overflow = 0;

static int so_guard_enter(void) { int saved = g_so_overflow; g_so_overflow = 0; return saved; }
static void so_guard_leave(int saved) { g_so_overflow = saved; }

/* Cooperative stop for the expander's long loops (coefficient recurrences,
 * kernel tables, Horner compositions, widening rounds): true once a
 * TimeConstrained deadline has passed, a MemoryConstrained budget is
 * exceeded, or the user interrupted.  The trip is recorded (tc_note_deadline)
 * so the evaluator raises Abort[] at its next poll; the caller frees what it
 * holds and declines, and SO_OVF_ABORT keeps every enclosing step from
 * retrying.  Cheap enough to call once per coefficient: outside any
 * constraint it is two flag tests. */
static bool so_poll_abort(void) {
    /* Once stopping, every poll is also a heartbeat (tc_note_deadline bumps
     * the TimeConstrained poll count): the unwinding -- freeing grids of
     * millions of slots -- then never looks to the asynchronous backstop like
     * C code that stopped polling, which would jump over its frees. */
    if (g_so_overflow & SO_OVF_ABORT) { tc_note_deadline(); return true; }
    if (!tc_deadline_passed()) return false;
    tc_note_deadline();
    g_so_overflow |= SO_OVF_ABORT;
    return true;
}

static SeriesObj* so_alloc(Expr* x, Expr* x0, int64_t nmin, int64_t order, int64_t den) {
    SeriesObj* s = calloc(1, sizeof(SeriesObj));
    s->x = expr_copy(x);
    s->x0 = expr_copy(x0);
    s->nmin = nmin;
    s->order = order < nmin ? nmin : order;
    s->den = den <= 0 ? 1 : den;
    int64_t count, span;
    /* A large grid is a natural point to look at the deadline (its fill
     * and everything computed into it are O(count)). */
    if (!ci_sub_i64(s->order, s->nmin, &span) && span > 4096) (void)so_poll_abort();
    if (g_so_overflow & SO_OVF_ABORT) {
        /* A cooperative stop is in progress: every series built from here on
         * is discarded, so it is built EMPTY -- the O(n) loops between the
         * poll that noticed the deadline and the caller that unwinds then
         * cost nothing, and none of them outlasts the TimeConstrained grace
         * period (whose asynchronous backstop would leak their frames). */
        s->order = s->nmin;
        count = 0;
    } else if (ci_sub_i64(s->order, s->nmin, &count)) {
        g_so_overflow |= SO_OVF_GRID;    /* exponent span past int64: see above */
        s->order = s->nmin;
        count = 0;
    } else if (count > 0 && !mth_alloc_ok(count, sizeof(Expr*), NULL)) {
        /* Zero slots share one cached Integer, so a slot costs a pointer
         * until it holds a coefficient; what the coefficients themselves
         * take is charged as they are built (MemoryConstrained sees it). */
        g_so_overflow |= SO_OVF_NOMEM;
        s->order = s->nmin;
        count = 0;
    }
    if (count < 0) count = 0;
    s->coef_count = (size_t)count;
    if (count > 0) {
        s->coefs = calloc((size_t)count, sizeof(Expr*));
        if (!s->coefs) {                 /* the allocator refused after all */
            g_so_overflow |= SO_OVF_NOMEM;
            s->order = s->nmin;
            s->coef_count = 0;
            return s;
        }
        Expr* zero = expr_new_integer(0);
        for (int64_t i = 0; i < count; i++) {
            if ((i & 65535) == 65535 && so_poll_abort()) {
                s->coef_count = (size_t)i;           /* the flag poisons s */
                s->order = s->nmin + i;
                break;
            }
            s->coefs[i] = expr_copy(zero);
        }
        expr_free(zero);
    }
    return s;
}

static void so_free(SeriesObj* s) {
    if (!s) return;
    if (s->x) expr_free(s->x);
    if (s->x0) expr_free(s->x0);
    if (s->coefs) {
        for (size_t i = 0; i < s->coef_count; i++) {
            if (s->coefs[i]) expr_free(s->coefs[i]);
            if ((i & 65535) == 65535 && (g_so_overflow & SO_OVF_ABORT)) tc_note_deadline();
        }
        free(s->coefs);
    }
    free(s);
}

/* Replace coefficient at index i, freeing the previous value. */
static void so_set_coef(SeriesObj* s, size_t i, Expr* v) {
    if (i >= s->coef_count) { expr_free(v); return; }
    expr_free(s->coefs[i]);
    s->coefs[i] = v;
}

/* Drop leading zeros (advance nmin) and trailing zeros never happen to
 * affect `order` in the series algebra, so we only trim leading zeros. */
static void so_trim_leading(SeriesObj* s) {
    size_t drop = 0;
    while (drop < s->coef_count && is_lit_zero(s->coefs[drop])) drop++;
    if (drop == 0) return;
    if (drop == s->coef_count) {
        for (size_t i = 0; i < s->coef_count; i++) expr_free(s->coefs[i]);
        free(s->coefs);
        s->coefs = NULL;
        s->coef_count = 0;
        s->nmin = s->order; /* empty series, purely O-term */
        return;
    }
    size_t new_count = s->coef_count - drop;
    Expr** new_coefs = calloc(new_count, sizeof(Expr*));
    for (size_t i = 0; i < drop; i++) expr_free(s->coefs[i]);
    for (size_t i = 0; i < new_count; i++) new_coefs[i] = s->coefs[drop + i];
    free(s->coefs);
    s->coefs = new_coefs;
    s->coef_count = new_count;
    s->nmin += (int64_t)drop;
}

/* Rescale to a new (larger) denominator. The current denominator must
 * divide the new one. Exponents expand by factor k = new_den/den. */
static SeriesObj* so_rescale(SeriesObj* s, int64_t new_den) {
    if (new_den == s->den) {
        /* Return a copy so the caller can always free the result. */
        SeriesObj* c = so_alloc(s->x, s->x0, s->nmin, s->order, s->den);
        for (size_t i = 0; i < s->coef_count; i++) so_set_coef(c, i, expr_copy(s->coefs[i]));
        return c;
    }
    int64_t k = new_den / s->den;
    int64_t new_nmin, new_order;
    if (ci_mul_i64(s->nmin, k, &new_nmin) || ci_mul_i64(s->order, k, &new_order)) {
        g_so_overflow |= SO_OVF_GRID;            /* exponent grid past int64 */
        return so_alloc(s->x, s->x0, 0, 0, s->den);
    }
    SeriesObj* r = so_alloc(s->x, s->x0, new_nmin, new_order, new_den);
    /* Only multiples-of-k exponents carry coefficients. */
    for (size_t i = 0; i < s->coef_count; i++) {
        so_set_coef(r, (size_t)(i * k), expr_copy(s->coefs[i]));
    }
    return r;
}

static int64_t gcd_i64(int64_t a, int64_t b) {
    a = abs_i64(a); b = abs_i64(b);
    while (b) { int64_t t = a % b; a = b; b = t; }
    return a ? a : 1;
}

static int64_t lcm_i64(int64_t a, int64_t b) {
    if (a == 0 || b == 0) return 0;
    int64_t r;
    if (ci_mul_i64(a / gcd_i64(a, b), b, &r)) {
        g_so_overflow |= SO_OVF_GRID; /* a common denominator past int64 */
        return a;
    }
    return r;
}

/* Align two series to a common denominator. Returns fresh objects; the
 * caller owns both. */
static void so_align_den(SeriesObj* a, SeriesObj* b, SeriesObj** ra, SeriesObj** rb) {
    int64_t d = lcm_i64(a->den, b->den);
    *ra = so_rescale(a, d);
    *rb = so_rescale(b, d);
}

/* Constant series c + O[(x-x0)^order_over_den]. */
/* Sign of a real-valued constant `c` for branch decisions: -1 / +1 when it is
 * known, 0 when it cannot be decided.  A numeric constant (radicals, Pi, ...)
 * is settled by its N value -- the case a literal-negative test misses, e.g.
 * 1/(1 - Sqrt[3]) -- and a symbolic one by the assumptions.  A non-real
 * numeric value has no sign and answers 0: it used to answer +1, which put
 * ArcCot[(-1 + I) x^2 + x^3] at +Pi/2 where its value is -Pi/2. */
static int series_real_sign(Expr* c, const AssumeCtx* assume) {
    Expr* nv = simp(mk_fn1("N", expr_copy(c)));
    int sg = 0;
    if (nv) {
        bool cplx = nv->type == EXPR_FUNCTION && nv->data.function.head->type == EXPR_SYMBOL &&
                    nv->data.function.head->data.symbol.name == SYM_Complex;
        if (nv->type == EXPR_REAL) sg = nv->data.real < 0 ? -1 : 1;
        else if (nv->type == EXPR_INTEGER) sg = nv->data.integer < 0 ? -1 : 1;
        expr_free(nv);
        if (cplx) return 0;
    }
    if (sg != 0) return sg;
    if (!assume) return 0;
    if (assume_known_negative(assume, c)) return -1;
    Expr* gt = mk_fn2("Greater", expr_copy(c), expr_new_integer(0));
    int pos = assume_reduce_entails(assume, gt);
    expr_free(gt);
    if (pos == 1) return 1;
    Expr* lt = mk_fn2("Less", expr_copy(c), expr_new_integer(0));
    int neg = assume_reduce_entails(assume, lt);
    expr_free(lt);
    return neg == 1 ? -1 : 0;
}

static SeriesObj* so_from_constant(Expr* c, Expr* x, Expr* x0, int64_t order, int64_t den) {
    SeriesObj* s = so_alloc(x, x0, 0, order, den);
    if (s->coef_count > 0) {
        so_set_coef(s, 0, expr_copy(c));
    }
    return s;
}

/* Identity series: x expressed around x0, i.e. x = x0 + 1 * (x - x0). */
static SeriesObj* so_from_variable(Expr* x, Expr* x0, int64_t order, int64_t den) {
    SeriesObj* s = so_alloc(x, x0, 0, order, den);
    if (s->coef_count > 0) so_set_coef(s, 0, expr_copy(x0));
    if (s->coef_count > 1) so_set_coef(s, 1, expr_new_integer(1));
    return s;
}

/* ----------------------------------------------------------------------------
 * Conversion between SeriesObj and SeriesData Expr trees
 * -------------------------------------------------------------------------- */

static Expr* so_to_expr(const SeriesObj* s) {
    /* An expansion that was cut short (a grid past int64, an allocation
     * refused, a cooperative abort: see SO_OVF_*) is not an answer; the
     * caller leaves its call unevaluated. */
    if (g_so_overflow) return NULL;
    Expr** list_args = NULL;
    if (s->coef_count > 0) {
        list_args = calloc(s->coef_count, sizeof(Expr*));
        for (size_t i = 0; i < s->coef_count; i++) list_args[i] = expr_copy(s->coefs[i]);
    }
    Expr* coefs_list = expr_new_function(mk_symbol("List"), list_args, s->coef_count);
    if (list_args) free(list_args);
    Expr* args[6] = {
        expr_copy(s->x),
        expr_copy(s->x0),
        coefs_list,
        expr_new_integer(s->nmin),
        expr_new_integer(s->order),
        expr_new_integer(s->den)
    };
    return mk_fn(mk_symbol("SeriesData"), args, 6);
}

/* ----------------------------------------------------------------------------
 * Basic series arithmetic
 * -------------------------------------------------------------------------- */

static SeriesObj* so_add(SeriesObj* a, SeriesObj* b) {
    SeriesObj *aa, *bb;
    so_align_den(a, b, &aa, &bb);
    int64_t new_nmin  = aa->nmin  < bb->nmin  ? aa->nmin  : bb->nmin;
    int64_t new_order = aa->order < bb->order ? aa->order : bb->order;
    SeriesObj* r = so_alloc(aa->x, aa->x0, new_nmin, new_order, aa->den);
    for (int64_t k = new_nmin; k < new_order; k++) {
        if (((k - new_nmin) & 4095) == 4095 && so_poll_abort()) break;   /* flag poisons r */
        int64_t ia = k - aa->nmin;
        int64_t ib = k - bb->nmin;
        Expr* ca = (ia >= 0 && (size_t)ia < aa->coef_count) ? aa->coefs[ia] : NULL;
        Expr* cb = (ib >= 0 && (size_t)ib < bb->coef_count) ? bb->coefs[ib] : NULL;
        /* Two rational coefficients add exactly without the evaluator (a
         * literal 0 plus a rational is the rational, shared, not rebuilt). */
        Expr* q = ca && cb && is_lit_zero(ca) && srp_is_rational(cb) ? expr_copy(cb)
                : ca && cb && is_lit_zero(cb) && srp_is_rational(ca) ? expr_copy(ca)
                : ca && cb ? srp_add2(ca, cb)
                : ca && srp_is_rational(ca) ? expr_copy(ca)
                : cb && srp_is_rational(cb) ? expr_copy(cb)
                : (!ca && !cb) ? expr_new_integer(0) : NULL;
        if (q) { so_set_coef(r, (size_t)(k - new_nmin), q); continue; }
        Expr* sum = expr_new_integer(0);
        if (ia >= 0 && (size_t)ia < aa->coef_count) sum = simp(mk_plus(sum, expr_copy(aa->coefs[ia])));
        if (ib >= 0 && (size_t)ib < bb->coef_count) sum = simp(mk_plus(sum, expr_copy(bb->coefs[ib])));
        so_set_coef(r, (size_t)(k - new_nmin), coef_cancel(sum));
    }
    so_free(aa); so_free(bb);
    return r;
}

static SeriesObj* so_scalar_mul(Expr* c, SeriesObj* a) {
    /* 1 * a is a (Exp[c + u] with c = 0): share the coefficients. */
    if (c->type == EXPR_INTEGER && c->data.integer == 1 && !g_so_overflow) return so_copy(a);
    SeriesObj* r = so_alloc(a->x, a->x0, a->nmin, a->order, a->den);
    for (size_t i = 0; i < a->coef_count; i++) {
        if ((i & 4095) == 4095 && so_poll_abort()) break;          /* flag poisons r */
        Expr* q = srp_mul2(c, a->coefs[i]);   /* exact rational product */
        so_set_coef(r, i, q ? q : simp(mk_times(expr_copy(c), expr_copy(a->coefs[i]))));
    }
    return r;
}

static SeriesObj* so_neg(SeriesObj* a) {
    Expr* m1 = expr_new_integer(-1);
    SeriesObj* r = so_scalar_mul(m1, a);
    expr_free(m1);
    return r;
}

static SeriesObj* so_sub(SeriesObj* a, SeriesObj* b) {
    SeriesObj* nb = so_neg(b);
    SeriesObj* r = so_add(a, nb);
    so_free(nb);
    return r;
}

/* Machine-real coefficients: the convolution of so_mul's generic loop, in
 * doubles. Every coefficient of both factors must be a machine Real or an
 * exact 0 (the zeros a padded / shifted series carries); the loop below is the
 * generic one -- same skips (a literal 0 or 0.), same i-outer / j-inner order,
 * the first contribution replacing the exact 0 -- so each sum is the very
 * sequence of IEEE products and additions the evaluator's Times / Plus would
 * perform, without building and evaluating 2 n^2 expressions (Series of
 * (2.^(z/2 + 1) - 2)^30 to order 30 spent 29 ms there; its SeriesData power
 * 1 ms). A non-normal result (overflow, underflow, NaN: the evaluator's own
 * arbitrary-exponent / Overflow[] handling) declines to the generic loop.
 * Returns false (and writes nothing) on decline. */
static bool so_coefs_machine(const SeriesObj* a) {
    for (size_t i = 0; i < a->coef_count; i++) {
        const Expr* c = a->coefs[i];
        if (c->type == EXPR_REAL) continue;
        if (c->type == EXPR_INTEGER && c->data.integer == 0) continue;
        return false;
    }
    return true;
}

static bool so_mul_machine(const SeriesObj* aa, const SeriesObj* bb, SeriesObj* r,
                           int64_t result_nmin, int64_t result_order) {
    if (r->coef_count == 0 || !so_coefs_machine(aa) || !so_coefs_machine(bb)) return false;
    size_t m = r->coef_count;
    double* acc = malloc(m * sizeof(double));
    bool* set = calloc(m, sizeof(bool));
    if (!acc || !set) { free(acc); free(set); return false; }
    for (size_t i = 0; i < aa->coef_count; i++) {
        if (is_lit_zero(aa->coefs[i])) continue;
        double ai = aa->coefs[i]->data.real;
        for (size_t j = 0; j < bb->coef_count; j++) {
            if (is_lit_zero(bb->coefs[j])) continue;
            int64_t k = aa->nmin + (int64_t)i + bb->nmin + (int64_t)j;
            if (k < result_nmin || k >= result_order) continue;
            size_t idx = (size_t)(k - result_nmin);
            double prod = ai * bb->coefs[j]->data.real;
            double sum = set[idx] ? acc[idx] + prod : prod;
            if (!isfinite(prod) || prod == 0.0 || fabs(prod) < DBL_MIN ||
                !isfinite(sum) || (sum != 0.0 && fabs(sum) < DBL_MIN)) {
                free(acc); free(set);
                return false;
            }
            acc[idx] = sum;
            set[idx] = true;
        }
    }
    for (size_t idx = 0; idx < m; idx++)
        if (set[idx]) so_set_coef(r, idx, expr_new_real(acc[idx]));
    free(acc); free(set);
    return true;
}

#ifdef USE_MPFR
/* Smallest MPFR precision over a's coefficients when every one is an MPFR
 * real (an inexact zero 0``a included) or an exact integer 0; 0 otherwise. */
static mpfr_prec_t so_coefs_mpfr_bits(const SeriesObj* a) {
    mpfr_prec_t bits = 0;
    for (size_t i = 0; i < a->coef_count; i++) {
        const Expr* c = a->coefs[i];
        if (c->type == EXPR_INTEGER && c->data.integer == 0) continue;
        if (c->type != EXPR_MPFR || !mpfr_number_p(c->data.mpfr)) return 0;
        if (mpfr_zero_p(c->data.mpfr)) continue;   /* its precision is an accuracy */
        mpfr_prec_t p = mpfr_get_prec(c->data.mpfr);
        if (bits == 0 || p < bits) bits = p;
    }
    return bits;
}
#endif

/* The arbitrary-precision twin of so_mul_machine: every coefficient an MPFR
 * real (or an exact 0), the convolution in MPFR at the smallest input
 * precision -- the fixed-precision arithmetic Times and Plus of those numbers
 * perform, without the two evaluator calls per product the generic loop
 * below pays (Series[N[f, 60]^k, {z, 0, 110}] spent ~0.3 s per k there).
 * An inexact zero coefficient (0``a, the constant term of N[2^(z/2+1) - 2])
 * contributes nothing to a sum that has a nonzero term; a coefficient made of
 * such products alone is formed by the evaluator, exactly as the generic
 * loop forms it, so its accuracy is the evaluator's.  A product or sum that
 * leaves MPFR's exponent range or cancels to zero declines. */
static bool so_mul_mpfr(const SeriesObj* aa, const SeriesObj* bb, SeriesObj* r,
                        int64_t result_nmin, int64_t result_order) {
#ifdef USE_MPFR
    if (r->coef_count == 0) return false;
    mpfr_prec_t pa = so_coefs_mpfr_bits(aa), pb = so_coefs_mpfr_bits(bb);
    if (pa == 0 || pb == 0) return false;
    mpfr_prec_t bits = pa < pb ? pa : pb;
    size_t m = r->coef_count;
    mpfr_t* acc = malloc(m * sizeof(mpfr_t));
    bool* set = calloc(m, sizeof(bool));
    bool* zhit = calloc(m, sizeof(bool));     /* an inexact-zero product landed */
    if (!acc || !set || !zhit) { free(acc); free(set); free(zhit); return false; }
    for (size_t idx = 0; idx < m; idx++) mpfr_init2(acc[idx], bits);
    mpfr_t prod; mpfr_init2(prod, bits);
    bool ok = true;
    for (size_t i = 0; ok && i < aa->coef_count; i++) {
        if (is_lit_zero(aa->coefs[i])) continue;
        for (size_t j = 0; j < bb->coef_count; j++) {
            if (is_lit_zero(bb->coefs[j])) continue;
            int64_t k = aa->nmin + (int64_t)i + bb->nmin + (int64_t)j;
            if (k < result_nmin || k >= result_order) continue;
            size_t idx = (size_t)(k - result_nmin);
            if (mpfr_zero_p(aa->coefs[i]->data.mpfr) || mpfr_zero_p(bb->coefs[j]->data.mpfr)) {
                zhit[idx] = true;
                continue;
            }
            mpfr_mul(prod, aa->coefs[i]->data.mpfr, bb->coefs[j]->data.mpfr, MPFR_RNDN);
            if (!mpfr_regular_p(prod)) { ok = false; break; }
            if (set[idx]) mpfr_add(acc[idx], acc[idx], prod, MPFR_RNDN);
            else { mpfr_set(acc[idx], prod, MPFR_RNDN); set[idx] = true; }
            if (!mpfr_regular_p(acc[idx])) { ok = false; break; }
        }
    }
    mpfr_clear(prod);
    if (ok)
        for (size_t idx = 0; idx < m; idx++) {
            if (set[idx]) { so_set_coef(r, idx, expr_new_mpfr_copy(acc[idx])); continue; }
            if (!zhit[idx]) continue;
            /* zero products only: the evaluator's sum of them (its accuracy) */
            Expr* sum = expr_new_integer(0);
            int64_t k = result_nmin + (int64_t)idx;
            for (size_t i = 0; i < aa->coef_count; i++) {
                int64_t j = k - aa->nmin - (int64_t)i - bb->nmin;
                if (j < 0 || (size_t)j >= bb->coef_count) continue;
                if (is_lit_zero(aa->coefs[i]) || is_lit_zero(bb->coefs[j])) continue;
                Expr* p = simp(mk_times(expr_copy(aa->coefs[i]), expr_copy(bb->coefs[j])));
                sum = simp(mk_plus(sum, p));
            }
            so_set_coef(r, idx, sum);
        }
    for (size_t idx = 0; idx < m; idx++) mpfr_clear(acc[idx]);
    free(acc); free(set); free(zhit);
    return ok;
#else
    (void)aa; (void)bb; (void)r; (void)result_nmin; (void)result_order;
    return false;
#endif
}

static SeriesObj* so_mul(SeriesObj* a, SeriesObj* b) {
    SeriesObj *aa, *bb;
    so_align_den(a, b, &aa, &bb);
    /* The O-term of a product is set by the operands' TRUE leading exponents:
     * a factor known to O(x^178) that vanishes to x^165 carries its O-term 13
     * orders past its lead, and reading its untrimmed nmin (0) instead put
     * the product's O-term 165 orders too low -- the deep-cancellation
     * quotient f[g[x]]/g[f[x]] then needed a second, twice as wide pass.
     * Literal leading zeros are dropped first (so_trim_leading) -- unless
     * the true leads are so far out that their sum passes int64 (a power
     * (x^3 + a x^4)^(4 10^18) built by squaring): the untrimmed bookkeeping
     * then still yields the correct "zero to the order computed". */
    {
        size_t za = 0, zb = 0;
        while (za < aa->coef_count && is_lit_zero(aa->coefs[za])) za++;
        while (zb < bb->coef_count && is_lit_zero(bb->coefs[zb])) zb++;
        int64_t ta, tb, tn, t1, t2;
        if (!ci_add_i64(aa->nmin, (int64_t)za, &ta) && !ci_add_i64(bb->nmin, (int64_t)zb, &tb) &&
            !ci_add_i64(ta, tb, &tn) && !ci_add_i64(aa->order, tb, &t1) &&
            !ci_add_i64(bb->order, ta, &t2)) {
            so_trim_leading(aa);
            so_trim_leading(bb);
        }
    }
    /* result_order is min(a.order + b.nmin, b.order + a.nmin): the lowest
     * exponent at which we lose precision from either O-term contribution.
     * The sums are checked: repeated squaring (so_pow_int) doubles them. */
    int64_t result_nmin, oa, ob;
    if (ci_add_i64(aa->nmin, bb->nmin, &result_nmin) ||
        ci_add_i64(aa->order, bb->nmin, &oa) || ci_add_i64(bb->order, aa->nmin, &ob)) {
        if (aa->nmin >= 0 && bb->nmin >= 0) {
            /* Both factors vanish at x0 and their leads sum past int64: the
             * product is zero to at least the smaller operand order -- a
             * weaker but true O-term (repeated squaring of (x^3 + a x^4)
             * towards the power 4 10^18), not an overflow. */
            int64_t o = aa->order < bb->order ? aa->order : bb->order;
            SeriesObj* z = so_alloc(aa->x, aa->x0, o, o, aa->den);
            so_free(aa); so_free(bb);
            return z;
        }
        g_so_overflow |= SO_OVF_GRID;            /* exponent grid past int64 */
        so_free(aa); so_free(bb);
        return so_alloc(a->x, a->x0, 0, 0, 1);
    }
    int64_t result_order = oa < ob ? oa : ob;
    SeriesObj* r = so_alloc(aa->x, aa->x0, result_nmin, result_order, aa->den);
    if (so_mul_machine(aa, bb, r, result_nmin, result_order)
        || so_mul_mpfr(aa, bb, r, result_nmin, result_order)) {
        so_free(aa); so_free(bb);
        return r;
    }
    /* Rational coefficients: one truncated polynomial multiply (FLINT
     * mullow) replaces the O(n^2) evaluator products and sums below.  The
     * product's coefficient i + j lands at index i + j of r, truncated at
     * r's length -- the same convolution, exactly. */
    if (r->coef_count > 0) {
        Expr** out = malloc(r->coef_count * sizeof(Expr*));
        if (out && srp_mullow(aa->coefs, aa->coef_count, bb->coefs, bb->coef_count,
                              r->coef_count, out)) {
            for (size_t idx = 0; idx < r->coef_count; idx++) so_set_coef(r, idx, out[idx]);
            free(out);
            so_free(aa); so_free(bb);
            return r;
        }
        free(out);
    }
    for (size_t i = 0; i < aa->coef_count; i++) {
        if (is_lit_zero(aa->coefs[i])) continue;
        if (so_poll_abort()) break;              /* the flag poisons r */
        for (size_t j = 0; j < bb->coef_count; j++) {
            if (is_lit_zero(bb->coefs[j])) continue;
            int64_t k = aa->nmin + (int64_t)i + bb->nmin + (int64_t)j;
            if (k < result_nmin || k >= result_order) continue;
            size_t idx = (size_t)(k - result_nmin);
            Expr* prod = simp(mk_times(expr_copy(aa->coefs[i]), expr_copy(bb->coefs[j])));
            Expr* sum = simp(mk_plus(expr_copy(r->coefs[idx]), prod));
            so_set_coef(r, idx, sum);
        }
    }
    for (size_t idx = 0; idx < r->coef_count; idx++)
        so_set_coef(r, idx, so_canon_coef(coef_cancel(expr_copy(r->coefs[idx])), r->x));
    so_free(aa); so_free(bb);
    return r;
}

/* Multiply a series by (x - x0)^(p/q). In the rescaled (common-den) form
 * this is just a shift in nmin by p*den/q -- which requires q to divide
 * den (or we rescale). Returns a fresh series. */
static SeriesObj* so_shift_by_rational(SeriesObj* s, int64_t p, int64_t q) {
    int64_t g = gcd_i64(abs_i64(p), abs_i64(q));
    if (g) { p /= g; q /= g; }
    if (q < 0) { q = -q; p = -p; }
    int64_t needed_den = lcm_i64(s->den, q);
    SeriesObj* a = so_rescale(s, needed_den);
    int64_t shift, lo, hi;
    if (ci_mul_i64(p, needed_den / q, &shift) || ci_add_i64(a->nmin, shift, &lo) ||
        ci_add_i64(a->order, shift, &hi)) {
        g_so_overflow |= SO_OVF_GRID;            /* exponent grid past int64 */
        lo = hi = 0;
    }
    SeriesObj* r = so_alloc(a->x, a->x0, lo, hi, a->den);
    for (size_t i = 0; i < a->coef_count; i++) {
        so_set_coef(r, i, expr_copy(a->coefs[i]));
    }
    so_free(a);
    return r;
}

/* so_trim_leading, after first zero-testing the leading coefficients that are
 * exact numeric constants but not literal numbers.  Expanding about an
 * algebraic point leaves such a coefficient unreduced: 1 + x^2 + x^4 at
 * x0 = (-1)^(1/3) has constant term 1 - (-1)^(1/3) + (-1)^(2/3), which is 0
 * (x0^2 = x0 - 1) though no evaluation rule says so.  Read as nonzero, the
 * pole of 1/(1 + x^2 + x^4)^3 there vanished: Residue gave 0, and with it
 * Integrate[x^4/(1 + x^2 + x^4)^3, {x, 0, Infinity}].  Every reader of a
 * leading coefficient (inverse, fractional power, Log) needs the true one, so
 * the test runs here.  Only exact constants are tested (an inexact
 * coefficient's smallness is not zero), and the scan stops at the first
 * coefficient that is not provably zero, so a literal leading term costs
 * nothing. */
static void so_trim_leading_exact(SeriesObj* s) {
    for (size_t i = 0; i < s->coef_count; i++) {
        Expr* c = s->coefs[i];
        if (is_lit_zero(c)) continue;
        if (c->type != EXPR_FUNCTION || c->data.function.head->type != EXPR_SYMBOL)
            break;
        const char* h = c->data.function.head->data.symbol.name;
        if (h == SYM_Rational || h == SYM_Complex) break;      /* literal number */
        if (!expr_is_numeric_quantity(c) || internal_contains_inexact(c)) break;
        if (zero_test_decide(c) != ZERO_TEST_TRUE) break;
        so_set_coef(s, i, expr_new_integer(0));
    }
    so_trim_leading(s);
}

/* so_trim_leading_exact, then zero-test a SYMBOLIC leading coefficient too.
 * A symbolic lead that is identically zero would be inverted into 1/0
 * coefficients (Sin[a]^2 + Cos[a]^2 - 1), or taken as the base of a
 * fractional power or a Log that is regular where it is in fact a branch
 * point: Sqrt[225 - 25 y^2 - 9 x^2] about the symbolic root x0 = (5/3)
 * Sqrt[9 - y^2] has the constant term 225 - 25 y^2 - 25 (9 - y^2), which
 * Plus does not distribute, and was expanded as a Taylor series with
 * 1/Sqrt[0]-valued coefficients (issue #312).  so_trim_leading_exact settles
 * only numeric constants; the readers for which a zero lead is a wrong
 * answer rather than a wasted term (inverse, fractional power, Log) call
 * this, which tests an x-free symbolic lead as well (memoised, and a bare
 * symbol or polynomial is decided by the rational stage). */
static void so_trim_leading_symbolic(SeriesObj* a) {
    while (a->coef_count > 0) {
        Expr* c = a->coefs[0];
        if (c->type != EXPR_FUNCTION || expr_is_numeric_quantity(c) ||
            internal_contains_inexact(c) || !expr_free_of(c, a->x) ||
            zero_test_decide(c) != ZERO_TEST_TRUE)
            break;
        so_set_coef(a, 0, expr_new_integer(0));
        so_trim_leading_exact(a);
    }
}

/* A copy of a (coefficients shared by reference). */
static SeriesObj* so_copy(const SeriesObj* a) {
    SeriesObj* c = calloc(1, sizeof(SeriesObj));
    c->x = expr_copy(a->x);
    c->x0 = expr_copy(a->x0);
    c->nmin = a->nmin;
    c->order = a->order;
    c->den = a->den;
    c->coef_count = a->coef_count;
    if (a->coef_count) {
        c->coefs = malloc(a->coef_count * sizeof(Expr*));
        for (size_t i = 0; i < a->coef_count; i++) c->coefs[i] = expr_copy(a->coefs[i]);
    }
    return c;
}

/* Make a copy of a with leading zeros trimmed (exactly; see
 * so_trim_leading_exact). */
static SeriesObj* so_copy_trimmed(SeriesObj* a) {
    SeriesObj* c = so_alloc(a->x, a->x0, a->nmin, a->order, a->den);
    for (size_t i = 0; i < a->coef_count; i++) so_set_coef(c, i, expr_copy(a->coefs[i]));
    so_trim_leading_exact(c);
    return c;
}

/* Count non-zero coefficients (cheap check for "single-term" exactness). */
static size_t so_nonzero_count(SeriesObj* s) {
    size_t c = 0;
    for (size_t i = 0; i < s->coef_count; i++) if (!is_lit_zero(s->coefs[i])) c++;
    return c;
}

/* Series inverse: 1/a. Requires the leading coefficient to be non-zero
 * after trimming. Handles the exact single-term case without the usual
 * order reduction; otherwise the correction expansion loses 2*nmin of
 * precision against the O-term exponent. */
/* Local copy of a leaf-count walk so so_inv can estimate input size
 * without pulling in limit.c's helper.
 *
 * The count is CAPPED: it stops once it passes SO_LEAF_COUNT_CAP and returns
 * a value above every threshold a caller compares it with (a strategy choice
 * between two complete recurrences in so_inv), so every comparison reads the
 * same.  Series
 * coefficients are trees with shared subtrees (expr_copy is a reference
 * bump), so an uncapped walk is exponential in the DAG size: the limit of a
 * Trager antiderivative at the branch point x = -1 of
 * Sqrt[x - Sqrt[x^2 - 1]]/x (R6-D04b) spent > 120 s in this walk alone, in
 * so_inv's size estimate. */
#define SO_LEAF_COUNT_CAP 20001
static int64_t so_leaf_count_rec(Expr* e, int64_t acc) {
    if (!e) return acc;
    if (e->type != EXPR_FUNCTION) return acc + 1;
    acc = so_leaf_count_rec(e->data.function.head, acc);
    for (size_t i = 0; i < e->data.function.arg_count && acc <= SO_LEAF_COUNT_CAP; i++)
        acc = so_leaf_count_rec(e->data.function.args[i], acc);
    return acc;
}
static int64_t so_leaf_count(Expr* e) {
    return so_leaf_count_rec(e, 0);
}

/* A coefficient is "purely numeric" if it is built from integers, bigints,
 * reals, and the heads Rational/Complex/Times/Plus/Power with numeric
 * operands. Purely-numeric coefficients don't trigger the symbolic-blowup
 * problem the guardrail protects against, so so_inv can compute the full N
 * terms for them regardless of leaf count. */
static bool so_is_purely_numeric(Expr* e) {
    if (!e) return true;
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_BIGINT: case EXPR_REAL:
#ifdef USE_MPFR
        case EXPR_MPFR:
#endif
            return true;
        case EXPR_SYMBOL: case EXPR_STRING: case EXPR_NDARRAY: case EXPR_COMPILED:
        case EXPR_SPARSE: case EXPR_LINKEDLIST: case EXPR_PVEC: return false;
        case EXPR_FUNCTION: {
            Expr* h = e->data.function.head;
            if (h->type != EXPR_SYMBOL) return false;
            const char* s = h->data.symbol.name;
            if (s != SYM_Rational && s != SYM_Complex &&
                s != SYM_Times && s != SYM_Plus &&
                s != SYM_Power) return false;
            for (size_t i = 0; i < e->data.function.arg_count; i++) {
                if (!so_is_purely_numeric(e->data.function.args[i])) return false;
            }
            return true;
        }
    }
    return false;
}

/* Series inverse with symbolic coefficients, past the term count the plain
 * recurrence below is used for.  The recurrence runs on the numerators
 * c_k = b_k a0^(k+1), which are POLYNOMIALS in the coefficients,
 *     c_0 = 1,   c_k = -sum_{i=1..k} a_i a0^(i-1) c_(k-i),
 * each kept canonical by Expand, so the work per term is the size of one
 * canonical polynomial rather than of a nest of unsimplified reciprocals
 * (the super-linear growth on 1/(2^x - 3^x) the plain path has); b_k = c_k
 * a0^-(k+1).  It always computes the full requested order: there is no size
 * budget (one used to stop it early and move the O-term down, which returned
 * fewer terms than asked for).  Consumes a. */
/* Coefficients as polynomials in placeholder symbols: every subexpression that
 * is not a number, a symbol, a Plus, a Times or a non-negative integer power
 * (E^a, Sqrt[2], Complex[..], Sin[a]) becomes a fresh symbol, the same one for
 * equal subexpressions.  so_atoms_restore puts them back.  NULL when an
 * inexact number is met (the FLINT path is exact). */
typedef struct { int64_t n, d; } SoRat;            /* n/d, d > 0 */

static bool so_rat_norm(SoRat* r) {
    if (r->d == 0) return false;
    if (r->d < 0) { if (r->n == INT64_MIN || r->d == INT64_MIN) return false; r->n = -r->n; r->d = -r->d; }
    int64_t g = gcd_i64(r->n, r->d);
    if (g > 1) { r->n /= g; r->d /= g; }
    return true;
}

/* An Integer or a Rational of int64 parts. */
static bool so_rat_of(const Expr* e, SoRat* r) {
    if (e->type == EXPR_INTEGER) { r->n = e->data.integer; r->d = 1; return true; }
    if (has_symbol_head((Expr*)e, "Rational") && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_INTEGER &&
        e->data.function.args[1]->type == EXPR_INTEGER) {
        r->n = e->data.function.args[0]->data.integer;
        r->d = e->data.function.args[1]->data.integer;
        return so_rat_norm(r);
    }
    return false;
}

typedef struct {
    Expr** atom; Expr** sym; size_t n, cap;
    /* DAG memo: a coefficient built by a recurrence shares subtrees, and its
     * TREE size can be exponential in its node count (R6-D04b), so each
     * distinct node is atomized once and its result shared. */
    Expr** mk; Expr** mv; size_t mcap, mn;
} SoAtoms;

static Expr* so_atomize_node(Expr* e, SoAtoms* t);

static size_t so_ptr_hash(const Expr* e, size_t mask) {
    uintptr_t u = (uintptr_t)e;
    u ^= u >> 17; u *= (uintptr_t)0x9E3779B97F4A7C15ULL; u ^= u >> 29;
    return (size_t)u & mask;
}

static Expr* so_atomize(Expr* e, SoAtoms* t) {
    if (e->type != EXPR_FUNCTION) return so_atomize_node(e, t);
    if (t->mcap) {
        size_t k = so_ptr_hash(e, t->mcap - 1);
        while (t->mk[k]) {
            if (t->mk[k] == e) return t->mv[k] ? expr_copy(t->mv[k]) : NULL;
            k = (k + 1) & (t->mcap - 1);
        }
    }
    Expr* r = so_atomize_node(e, t);
    if (2 * (t->mn + 1) > t->mcap) {
        size_t nc = t->mcap ? 2 * t->mcap : 256;
        Expr** nk = calloc(nc, sizeof(Expr*));
        Expr** nv = calloc(nc, sizeof(Expr*));
        for (size_t i = 0; i < t->mcap; i++) {
            if (!t->mk[i]) continue;
            size_t k = so_ptr_hash(t->mk[i], nc - 1);
            while (nk[k]) k = (k + 1) & (nc - 1);
            nk[k] = t->mk[i]; nv[k] = t->mv[i];
        }
        free(t->mk); free(t->mv);
        t->mk = nk; t->mv = nv; t->mcap = nc;
    }
    size_t k = so_ptr_hash(e, t->mcap - 1);
    while (t->mk[k]) k = (k + 1) & (t->mcap - 1);
    t->mk[k] = expr_copy(e);                    /* keeps the key alive */
    t->mv[k] = r ? expr_copy(r) : NULL;
    t->mn++;
    return r;
}

/* The placeholder symbol of the atom a (consumed); the same one for equal
 * atoms. */
static Expr* so_atom_symbol(Expr* a, SoAtoms* t) {
    for (size_t i = 0; i < t->n; i++)
        if (expr_eq(t->atom[i], a)) { expr_free(a); return expr_copy(t->sym[i]); }
    if (t->n == t->cap) {
        t->cap = t->cap ? 2 * t->cap : 8;
        t->atom = realloc(t->atom, t->cap * sizeof(Expr*));
        t->sym = realloc(t->sym, t->cap * sizeof(Expr*));
    }
    char name[64];
    snprintf(name, sizeof name, "Series`Private`atom%zu", t->n);
    t->atom[t->n] = a;
    t->sym[t->n] = mk_symbol(name);
    t->n++;
    return expr_copy(t->sym[t->n - 1]);
}

static Expr* so_atomize_node(Expr* e, SoAtoms* t) {
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_BIGINT: case EXPR_SYMBOL:
            return expr_copy(e);
        case EXPR_FUNCTION: {
            Expr* hd = e->data.function.head;
            const char* h = hd->type == EXPR_SYMBOL ? hd->data.symbol.name : NULL;
            size_t na = e->data.function.arg_count;
            if (h == SYM_Rational && na == 2) return expr_copy(e);
            bool rec = h == SYM_Plus || h == SYM_Times ||
                       (h == SYM_Power && na == 2 &&
                        e->data.function.args[1]->type == EXPR_INTEGER &&
                        e->data.function.args[1]->data.integer >= 0);
            if (rec) {
                size_t m = h == SYM_Power ? 1 : na;
                Expr** args = malloc(na * sizeof(Expr*));
                for (size_t i = 0; i < na; i++) {
                    args[i] = i < m ? so_atomize(e->data.function.args[i], t)
                                    : expr_copy(e->data.function.args[i]);
                    if (!args[i]) {
                        for (size_t j = 0; j < i; j++) expr_free(args[j]);
                        free(args);
                        return NULL;
                    }
                }
                Expr* r = expr_new_function(expr_copy(hd), args, na);
                free(args);
                return r;
            }
            if (internal_contains_inexact(e)) return NULL;
            /* b^(p/q) and b^-k are powers of ONE atom, b^(1/q) / b^(-1/q) /
             * b^-1: the radicals of a branch-point expansion (Sqrt[1 + x],
             * (1 + x)^(-3/2), ...) otherwise become a separate generator each,
             * well past what a polynomial context holds. */
            if (h == SYM_Power && na == 2) {
                SoRat ex;
                if (so_rat_of(e->data.function.args[1], &ex) && (ex.d > 1 || ex.n < 0) &&
                    ex.n != INT64_MIN && !(ex.d == 1 && ex.n == -1)) {
                    int64_t k = ex.n < 0 ? -ex.n : ex.n;
                    Expr* root = mk_power(expr_copy(e->data.function.args[0]),
                                          ex.d > 1 ? make_rational(ex.n < 0 ? -1 : 1, ex.d)
                                                   : expr_new_integer(-1));
                    Expr* sym = so_atom_symbol(root, t);
                    return k == 1 ? sym : mk_power(sym, expr_new_integer(k));
                }
            }
            return so_atom_symbol(expr_copy(e), t);
        }
        default:
            return NULL;                         /* Real, MPFR, String, ... */
    }
}

static Expr* so_atoms_restore(Expr* e, const SoAtoms* t) {
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < t->n; i++)
            if (e->data.symbol.name == t->sym[i]->data.symbol.name) return expr_copy(t->atom[i]);
        return expr_copy(e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    size_t na = e->data.function.arg_count;
    Expr** args = malloc((na ? na : 1) * sizeof(Expr*));
    for (size_t i = 0; i < na; i++) args[i] = so_atoms_restore(e->data.function.args[i], t);
    Expr* r = expr_new_function(so_atoms_restore(e->data.function.head, t), args, na);
    free(args);
    return r;
}

static void so_atoms_free(SoAtoms* t) {
    for (size_t i = 0; i < t->n; i++) { expr_free(t->atom[i]); expr_free(t->sym[i]); }
    free(t->atom); free(t->sym);
    for (size_t i = 0; i < t->mcap; i++) {
        if (t->mk[i]) expr_free(t->mk[i]);
        if (t->mv[i]) expr_free(t->mv[i]);
    }
    free(t->mk); free(t->mv);
}

/* so_inv_symbolic_poly's numerators on FLINT (flint_series_inv_numerators):
 * c[0..N) filled with canonical (evaluated) Exprs, or false to fall back to
 * the Expr recurrence. */
static bool so_inv_numerators_flint(SeriesObj* a, size_t N, Expr** c) {
    size_t na = a->coef_count < N ? a->coef_count : N;
    if (na == 0) return false;
    /* Radicals and Root objects become independent generators here, so their
     * relations (Sqrt[b]^2 = b) are never applied and the numerators swell:
     * such coefficients take the Expr recurrence, which canonicalises each
     * term in its algebraic tower (so_canon_coef). */
    for (size_t i = 0; i < na; i++)
        if (so_has_algebraic(a->coefs[i])) return false;
    SoAtoms t = { NULL, NULL, 0, 0, NULL, NULL, 0, 0 };
    Expr** pa = malloc(na * sizeof(Expr*));
    bool ok = true;
    for (size_t i = 0; i < na && ok; i++) {
        pa[i] = so_atomize(a->coefs[i], &t);
        if (!pa[i]) { ok = false; for (size_t j = 0; j < i; j++) expr_free(pa[j]); }
    }
    if (ok) {
        ok = flint_series_inv_numerators(pa, na, N, c) == 1;
        for (size_t i = 0; i < na; i++) expr_free(pa[i]);
    }
    free(pa);
    if (ok) {
        for (size_t k = 0; k < N; k++) {
            Expr* r = t.n ? so_atoms_restore(c[k], &t) : expr_copy(c[k]);
            expr_free(c[k]);
            c[k] = simp(r);
            if (!c[k]) c[k] = expr_new_integer(0);
        }
    }
    so_atoms_free(&t);
    return ok;
}

static SeriesObj* so_inv_symbolic_poly(SeriesObj* a, size_t N) {
    Expr** c = calloc(N, sizeof(Expr*));
    Expr** a0p = calloc(N, sizeof(Expr*));     /* a0p[i] = a0^(i-1) */
    size_t got = 1;
    bool native = so_inv_numerators_flint(a, N, c);
    if (native) got = N;
    if (!native) c[0] = expr_new_integer(1);
    if (N > 1 && !native) a0p[1] = expr_new_integer(1);
    for (size_t k = native ? N : 1; k < N; k++) {
        if (so_poll_abort()) break;              /* the flag poisons the result */
        if (k >= 2) a0p[k] = so_canon_coef(simp(mk_fn1("Expand", mk_times(expr_copy(a0p[k - 1]),
                                                                         expr_copy(a->coefs[0])))),
                                           a->x);
        size_t pc = 0;
        Expr** parts = calloc(k, sizeof(Expr*));
        for (size_t i = 1; i <= k; i++) {
            if (i >= a->coef_count) break;
            if (is_lit_zero(a->coefs[i]) || is_lit_zero(c[k - i])) continue;
            parts[pc++] = mk_times(expr_copy(a->coefs[i]),
                                   mk_times(expr_copy(a0p[i]), expr_copy(c[k - i])));
        }
        Expr* sum;
        if (pc == 0)      sum = expr_new_integer(0);
        else if (pc == 1) sum = parts[0];
        else              sum = expr_new_function(mk_symbol("Plus"), parts, pc);
        free(parts);
        Expr* ck = so_canon_coef(simp(mk_fn1("Expand", mk_times(expr_new_integer(-1), sum))), a->x);
        c[k] = ck ? ck : expr_new_integer(0);
        got = k + 1;
    }
    int64_t r_order = -a->nmin + (int64_t)N;    /* = a->order - 2 nmin for the full N */
    SeriesObj* r = so_alloc(a->x, a->x0, -a->nmin, r_order, a->den);
    for (size_t k = 0; k < got; k++) {
        Expr* bk = is_lit_zero(c[k]) ? c[k]
                 : simp(mk_times(c[k], mk_power(expr_copy(a->coefs[0]),
                                                expr_new_integer(-(int64_t)(k + 1)))));
        if (!bk) bk = expr_new_integer(0);
        if (k < r->coef_count) so_set_coef(r, k, bk);
        else expr_free(bk);
    }
    for (size_t k = 0; k < N; k++) if (a0p[k]) expr_free(a0p[k]);
    free(c);
    free(a0p);
    so_free(a);
    return r;
}

/* Raised when an inversion or fractional power meets a series that is zero
 * to its whole order (1/(x^20 + x^21) expanded to O[x]^13): the operation has
 * no leading term to work from and declines, but the same expansion at a
 * higher internal order succeeds.  do_series_single_dense clears it before an
 * expansion and, when the expansion declines with it raised, retries at a
 * wider order instead of leaving the call unevaluated. */
static int g_so_vanished = 0;
/* The deepest expression node whose expansion declined with g_so_vanished
 * raised (recorded by series_expand_nested; owned): the widening loop derives
 * how far to widen from its valuation instead of doubling blindly. */
static Expr* g_so_vanish_node = NULL;

/* A STRATEGY threshold: a divisor with at most this many nonzero terms is
 * divided out by the long-division recurrence (srp_div_sparse), O(n) per
 * term; a denser one by a product with its Newton inverse.  Both exact. */
#define SO_SPARSE_DIV_TERMS 64

/* Nonzero coefficients of s, all rational?  -1 when one is not rational. */
static int64_t so_rational_nnz(const SeriesObj* s) {
    int64_t nz = 0;
    for (size_t i = 0; i < s->coef_count; i++) {
        if (is_lit_zero(s->coefs[i])) continue;
        if (!srp_is_rational(s->coefs[i])) return -1;
        nz++;
    }
    return nz;
}

/* a / b for a sparse rational b and a rational a, by the long-division
 * recurrence; the O-term is the one so_mul(a, so_inv(b)) gives.  NULL when
 * the operands are not of that shape (the caller takes the general route). */
static SeriesObj* so_div_sparse(SeriesObj* a_in, SeriesObj* b_in) {
    SeriesObj *a, *b;
    so_align_den(a_in, b_in, &a, &b);
    so_trim_leading(a);
    so_trim_leading_exact(b);
    SeriesObj* r = NULL;
    int64_t nzb = so_rational_nnz(b), nza = so_rational_nnz(a);
    int64_t nmin, o1, o2, t2;
    if (nzb > 0 && nzb <= SO_SPARSE_DIV_TERMS && nza >= 0 &&
        !ci_sub_i64(a->nmin, b->nmin, &nmin) && !ci_sub_i64(a->order, b->nmin, &o1) &&
        !ci_sub_i64(b->order, b->nmin, &t2) && !ci_sub_i64(t2, b->nmin, &t2) &&
        !ci_add_i64(t2, a->nmin, &o2)) {
        int64_t order = o1 < o2 ? o1 : o2;
        r = so_alloc(a->x, a->x0, nmin, order, a->den);
        size_t n = r->coef_count;
        if (n > 0) {
            Expr** out = malloc(n * sizeof(Expr*));
            if (out && srp_div_sparse(a->coefs, a->coef_count, b->coefs, b->coef_count, n, out)) {
                for (size_t i = 0; i < n; i++) so_set_coef(r, i, out[i]);
            } else {
                so_free(r);
                r = NULL;
            }
            free(out);
        }
    }
    so_free(a); so_free(b);
    return r;
}

static SeriesObj* so_inv(SeriesObj* a_in) {
    SeriesObj* a = so_copy_trimmed(a_in);
    so_trim_leading_symbolic(a);
    if (a->coef_count == 0) { so_free(a); g_so_vanished = 1; return NULL; }

    /* Single-term inversion: 1/(c (x-x0)^nmin) = (1/c) (x-x0)^-nmin.  The
     * RELATIVE accuracy carries over (order - nmin terms past the leading
     * one), so the O-term moves to -nmin + (order - nmin), as in the general
     * branch below.  Keeping a->order overstated the precision of a
     * truncated monomial whenever nmin != 0. */
    if (so_nonzero_count(a) == 1) {
        Expr* inv_c = simp(mk_power(expr_copy(a->coefs[0]), expr_new_integer(-1)));
        SeriesObj* r = so_alloc(a->x, a->x0, -a->nmin, a->order - 2 * a->nmin, a->den);
        if (r->coef_count > 0) so_set_coef(r, 0, inv_c);
        else expr_free(inv_c);
        so_free(a);
        return r;
    }

    int64_t ord_rel = a->order - a->nmin;
    size_t N = (size_t)ord_rel;
    if (N == 0) {
        SeriesObj* r = so_alloc(a->x, a->x0, -a->nmin, -a->nmin, a->den);
        so_free(a);
        return r;
    }
    /* Which recurrence (a STRATEGY choice; each computes the full order):
     * rational coefficients go to FLINT's Newton inversion; purely numeric
     * ones to the plain recurrence with per-term simp; symbolic ones to the
     * plain recurrence while the expansion is short (it keeps the established
     * coefficient spelling of short expansions) and to the polynomial-
     * numerator recurrence so_inv_symbolic_poly past a length set by the
     * size of the input coefficients, where the plain recurrence's nested
     * reciprocals would grow super-linearly.  Only non-zero, non-numeric
     * coefficients count towards that size. */
    /* Rational coefficients: Newton inversion over Q (FLINT inv_series),
     * exact to the full relative order, with no cap. */
    /* A sparse rational series (1 - x - x^2, 1 + x^2): the long-division
     * recurrence, O(N) per term, each step on numbers the size of the
     * coefficient itself. */
    {
        int64_t nz = so_rational_nnz(a);
        if (nz > 0 && nz <= SO_SPARSE_DIV_TERMS) {
            Expr** out = malloc(N * sizeof(Expr*));
            if (out && srp_div_sparse(NULL, 0, a->coefs, a->coef_count, N, out)) {
                SeriesObj* r = so_alloc(a->x, a->x0, -a->nmin, a->order - 2 * a->nmin, a->den);
                for (size_t i = 0; i < N; i++) {
                    if (i < r->coef_count) so_set_coef(r, i, out[i]);
                    else expr_free(out[i]);
                }
                free(out);
                so_free(a);
                return r;
            }
            free(out);
            if (so_poll_abort()) { so_free(a); return NULL; }     /* stopped, not declined */
        }
    }
    {
        Expr** out = malloc(N * sizeof(Expr*));
        if (out && srp_inv_series(a->coefs, a->coef_count, N, out)) {
            SeriesObj* r = so_alloc(a->x, a->x0, -a->nmin, a->order - 2 * a->nmin, a->den);
            for (size_t i = 0; i < N; i++) {
                if (i < r->coef_count) so_set_coef(r, i, out[i]);
                else expr_free(out[i]);
            }
            free(out);
            so_free(a);
            return r;
        }
        free(out);
    }
    int64_t total_leaves = 0;
    for (size_t i = 0; i < a->coef_count && i < N; i++) {
        if (is_lit_zero(a->coefs[i])) continue;
        if (so_is_purely_numeric(a->coefs[i])) continue;
        total_leaves += so_leaf_count(a->coefs[i]);
    }
    /* The length past which the polynomial-numerator recurrence takes over
     * (a strategy threshold, not a cap: see above). */
    size_t N_plain;
    if (total_leaves <= 4)        N_plain = 64;   /* numeric / trivial coefs */
    else if (total_leaves <= 20)  N_plain = 16;
    else if (total_leaves <= 60)  N_plain = 6;
    else                           N_plain = 4;
    bool coefs_all_numeric = true;
    for (size_t i = 0; i < a->coef_count; i++) {
        if (is_lit_zero(a->coefs[i])) continue;
        if (!so_is_purely_numeric(a->coefs[i])) { coefs_all_numeric = false; break; }
    }
    /* Symbolic coefficients enter the recurrences in canonical form
     * (so_canon_coef): a phase or radical coefficient left as built makes
     * every term computed from it larger than the last. */
    if (!coefs_all_numeric)
        for (size_t i = 0; i < a->coef_count; i++)
            a->coefs[i] = so_canon_coef(a->coefs[i], a->x);
    if (!coefs_all_numeric && N > N_plain) return so_inv_symbolic_poly(a, N);
#define SO_INV_PLAIN_GROWTH 2000
    Expr** b = calloc(N, sizeof(Expr*));
    Expr* inv_a0 = simp(mk_power(expr_copy(a->coefs[0]), expr_new_integer(-1)));
    b[0] = expr_copy(inv_a0);
    /* When every non-zero coefficient of `a` is purely numeric, the b[k]
     * recurrence stays numeric too, and we can accumulate with per-term simp()
     * without fearing O(k^2) symbolic blowup. This both avoids a pathology in
     * the evaluator when it sees a very large flat-Plus tree of numeric
     * products, and lets so_inv compute the full N b[]-values even for high-
     * order Laurent inversions (e.g. 1/Sin[x] at order 9+).
     *
     * For non-numeric inputs we fall back to the batched path, which exists
     * to prevent super-linear evaluation time when coefficients are
     * polynomials in independent symbolic constants like Log[2], Log[3]. */
    for (size_t k = 1; k < N; k++) {
        if (so_poll_abort()) {                   /* the flag poisons the result */
            for (size_t z = k; z < N; z++) b[z] = expr_new_integer(0);
            break;
        }
        if (coefs_all_numeric) {
            Expr* sum = expr_new_integer(0);
            for (size_t i = 1; i <= k; i++) {
                if (i >= a->coef_count) break;
                if (is_lit_zero(a->coefs[i])) continue;
                if (!b[k - i] || is_lit_zero(b[k - i])) continue;
                Expr* term = simp(mk_times(expr_copy(a->coefs[i]), expr_copy(b[k - i])));
                sum = simp(mk_plus(sum, term));
            }
            b[k] = simp(mk_times(expr_new_integer(-1),
                                 mk_times(expr_copy(inv_a0), sum)));
            if (!b[k]) b[k] = expr_new_integer(0);
            continue;
        }
        /* Batched path for symbolic coefficients: build a single flat Plus
         * of all non-zero product contributions and simp() it exactly once.
         * Reasons:
         *   1. Each term simp() call evaluates the partial sum plus a new
         *      product; because Mathilda's evaluator doesn't fully canonicalize
         *      polynomials in symbolic constants (e.g. Log[2], Log[3]), the
         *      inner-loop simp() can blow up to O(k^2) or worse in time.
         *   2. A single end-of-loop simp() lets Plus/Times flattening and
         *      Orderless sorting collapse common sub-expressions in one pass.
         * This matters for shapes like 1/(2^x - 3^x) where each a_i is a
         * polynomial in Log[2], Log[3]; the old loop took seconds per k
         * and never completed past a few iterations. */
        size_t pc = 0;
        Expr** parts = calloc(k, sizeof(Expr*));
        for (size_t i = 1; i <= k; i++) {
            if (i >= a->coef_count) break;
            if (is_lit_zero(a->coefs[i])) continue;
            if (!b[k - i] || is_lit_zero(b[k - i])) continue;
            parts[pc++] = mk_times(expr_copy(a->coefs[i]), expr_copy(b[k - i]));
        }
        Expr* sum;
        if (pc == 0)      sum = expr_new_integer(0);
        else if (pc == 1) sum = parts[0];
        else              sum = expr_new_function(mk_symbol("Plus"), parts, pc);
        free(parts);
        Expr* neg_over_a0 = mk_times(expr_new_integer(-1),
                                     mk_times(expr_copy(inv_a0), sum));
        b[k] = so_canon_coef(simp(neg_over_a0), a->x);
        if (!b[k]) b[k] = expr_new_integer(0);
        /* Strategy switch, not a cap: the plain recurrence keeps every b_k
         * unexpanded, which reads well for a short expansion but nests the
         * earlier coefficients -- a Plus coefficient such as 1 + a makes the
         * trees grow exponentially (1/(1 + a x + b x^2 + Sin[x]) took a
         * minute at order 40).  Once a coefficient outgrows
         * SO_INV_PLAIN_GROWTH leaves, the coefficients from there on come
         * from the polynomial-numerator recurrence, which computes the same
         * full order in canonical form; the ones already computed keep their
         * plain spelling (the padding of a short expansion reaches this point
         * without the user ever seeing those terms). */
        if (so_leaf_count(b[k]) > SO_INV_PLAIN_GROWTH) {
            SeriesObj* r = so_inv_symbolic_poly(so_copy(a), N);
            for (size_t z = 0; z <= k; z++) {
                if (z < k && z < r->coef_count) so_set_coef(r, z, b[z]);
                else expr_free(b[z]);
            }
            free(b);
            expr_free(inv_a0);
            so_free(a);
            return r;
        }
    }
    expr_free(inv_a0);

    int64_t r_order = -a->nmin + (int64_t)N;    /* = a->order - 2 nmin for the full N */
    SeriesObj* r = so_alloc(a->x, a->x0, -a->nmin, r_order, a->den);
    for (size_t i = 0; i < N; i++) {
        if (i < r->coef_count) so_set_coef(r, i, b[i]);
        else expr_free(b[i]);
    }
    free(b);
    so_free(a);
    return r;
}

static SeriesObj* so_div(SeriesObj* a, SeriesObj* b) {
    SeriesObj* binv = so_inv(b);
    if (!binv) return NULL;
    SeriesObj* r = so_mul(a, binv);
    so_free(binv);
    return r;
}

static SeriesObj* so_pow_int(SeriesObj* a, int64_t n) {
    if (n == 1) return so_copy(a);              /* 1/b = (1/b)^1: no round trip */
    if (n == 0) {
        SeriesObj* one = so_alloc(a->x, a->x0, 0, a->order - a->nmin, a->den);
        if (one->coef_count > 0) so_set_coef(one, 0, expr_new_integer(1));
        return one;
    }
    if (n < 0) {
        if (n == INT64_MIN) {                    /* -n is not an int64 */
            g_so_overflow |= SO_OVF_GRID;
            return so_alloc(a->x, a->x0, 0, 0, 1);
        }
        SeriesObj* inv = so_inv(a);
        if (!inv) return NULL;
        SeriesObj* p = so_pow_int(inv, -n);
        so_free(inv);
        return p;
    }
    /* Rational coefficients: a = t^nmin A(t), a^n = t^(n nmin) A^n, known to
     * the same relative length as a (what the binary powering below gives:
     * each so_mul keeps order - nmin), computed by one FLINT pow_trunc. */
    if (a->coef_count > 0) {
        size_t cnt = a->coef_count;
        Expr** out = malloc(cnt * sizeof(Expr*));
        if (out && srp_pow_trunc(a->coefs, cnt, (uint64_t)n, cnt, out)) {
            /* n nmin and the O-exponent past int64 (1/(x^3 + x^4)^(4 10^18))
             * wrapped to a garbage O-term; flag it so the call declines. */
            int64_t nmin_n, order_n;
            if (ci_mul_i64(a->nmin, n, &nmin_n) ||
                ci_add_i64(nmin_n, (int64_t)cnt, &order_n)) {
                for (size_t i = 0; i < cnt; i++) expr_free(out[i]);
                free(out);
                g_so_overflow |= SO_OVF_GRID;
                return so_alloc(a->x, a->x0, 0, 0, 1);
            }
            SeriesObj* r = so_alloc(a->x, a->x0, nmin_n, order_n, a->den);
            for (size_t i = 0; i < cnt; i++) so_set_coef(r, i, out[i]);
            free(out);
            return r;
        }
        free(out);
    }
    /* Binary exponentiation. */
    SeriesObj* result = NULL;
    SeriesObj* base = so_alloc(a->x, a->x0, a->nmin, a->order, a->den);
    for (size_t i = 0; i < a->coef_count; i++) so_set_coef(base, i, expr_copy(a->coefs[i]));
    int64_t e = n;
    while (e > 0) {
        if (e & 1) {
            if (!result) {
                result = so_alloc(base->x, base->x0, base->nmin, base->order, base->den);
                for (size_t i = 0; i < base->coef_count; i++) so_set_coef(result, i, expr_copy(base->coefs[i]));
            } else {
                SeriesObj* nr = so_mul(result, base);
                so_free(result);
                result = nr;
            }
        }
        e >>= 1;
        if (e > 0) {
            SeriesObj* sq = so_mul(base, base);
            so_free(base);
            base = sq;
        }
    }
    so_free(base);
    return result;
}

/* Monomial fast path for (1 + c*x^e)^alpha.
 *
 * When u has exactly one non-zero coefficient (a monomial), the generic
 * Horner-composition step in so_pow_1plus_alpha spends O(N^2) work on
 * so_mul convolutions that are mostly multiplying by zero. Here we emit
 * coefficients directly: the k-th binomial coefficient sits at exponent
 * k * e, and everything in between is zero.
 *
 *   (1 + c*x^e)^alpha = sum_k C(alpha, k) * c^k * x^(e*k)
 *
 * with C(alpha, k) generated by the recurrence
 *   C(alpha, 0) = 1,  C(alpha, k+1) = C(alpha, k) * (alpha - k) / (k + 1).
 *
 * Returns NULL if u has more than one non-zero coefficient (caller should
 * fall back to the generic path). Preserves u.den and u.order. */
static SeriesObj* so_pow_1plus_alpha_monomial(SeriesObj* u, Expr* alpha) {
    size_t monomial_idx = SIZE_MAX;
    for (size_t i = 0; i < u->coef_count; i++) {
        if (is_lit_zero(u->coefs[i])) continue;
        if (monomial_idx != SIZE_MAX) return NULL;
        monomial_idx = i;
    }

    SeriesObj* r = so_alloc(u->x, u->x0, 0, u->order, u->den);
    if (r->coef_count == 0) return r;

    /* (1 + 0)^alpha = 1 when u is the zero series. */
    if (monomial_idx == SIZE_MAX) {
        so_set_coef(r, 0, expr_new_integer(1));
        return r;
    }

    int64_t e = u->nmin + (int64_t)monomial_idx;   /* monomial exponent numerator */
    if (e <= 0) { so_free(r); return NULL; }       /* u.nmin >= 1 invariant */

    Expr* c = expr_copy(u->coefs[monomial_idx]);
    Expr* b_k = expr_new_integer(1);               /* C(alpha, 0) */
    Expr* c_k = expr_new_integer(1);               /* c^0 */

    for (int64_t k = 0; ; k++) {
        int64_t exp_num = k * e;
        if (exp_num >= u->order) break;
        size_t idx = (size_t)exp_num;
        if (idx >= r->coef_count) break;
        Expr* coef_val = simp(mk_times(expr_copy(b_k), expr_copy(c_k)));
        so_set_coef(r, idx, coef_val);
        /* Advance b_{k+1} = b_k * (alpha - k) / (k + 1). */
        Expr* diff = simp(mk_plus(expr_copy(alpha), expr_new_integer(-k)));
        Expr* numer = simp(mk_times(b_k, diff));
        Expr* rat   = make_rational(1, k + 1);
        b_k = simp(mk_times(numer, rat));
        /* Advance c_{k+1} = c_k * c. */
        Expr* c_next = simp(mk_times(c_k, expr_copy(c)));
        c_k = c_next;
    }
    expr_free(b_k);
    expr_free(c_k);
    expr_free(c);
    return r;
}

/* Compute (1 + u)^alpha, given u with u.nmin >= 1 (u has no constant term),
 * using the recurrence b_{k+1} = (alpha - k)/(k+1) * b_k applied
 * symbolically. alpha can be an arbitrary Expr (rational, symbolic).
 * Returns a series whose exponents are multiples of u.nmin up to
 * u.order (in u.den), i.e. in the original common denominator. */
static SeriesObj* so_pow_1plus_alpha(SeriesObj* u, Expr* alpha) {
    /* Exact arm: a rational exponent and rational coefficients -- (1 + u)^(p/q)
     * in FLINT rationals (Miller's recurrence, or exp(alpha log) when dense),
     * with no evaluator call per coefficient.  The monomial path below spent
     * ~4 simp() calls per coefficient on growing rationals (14 ms for
     * (1 - 4 x)^(-1/2) to x^1500), the Horner path O(N) series products. */
    {
        int64_t p, q;
        if (u->nmin >= 1 && u->order > 0 && is_rational(alpha, &p, &q) && q > 1) {
            size_t L = (size_t)u->order;
            Expr** f = malloc(sizeof(Expr*) * L);
            bool ok = f != NULL;
            for (size_t j = 0; ok && j < L; j++) {
                int64_t i = (int64_t)j - u->nmin;
                f[j] = j == 0 ? expr_new_integer(1)
                     : (i >= 0 && (size_t)i < u->coef_count) ? expr_copy(u->coefs[i])
                     : expr_new_integer(0);
            }
            SeriesObj* r = ok ? so_alloc(u->x, u->x0, 0, u->order, u->den) : NULL;
            Expr** g = r && r->coef_count ? malloc(sizeof(Expr*) * r->coef_count) : NULL;
            if (g && srp_pow_rational(f, L, p, q, r->coef_count, g)) {
                for (size_t j = 0; j < r->coef_count; j++) so_set_coef(r, j, g[j]);
                free(g);
                for (size_t j = 0; j < L; j++) expr_free(f[j]);
                free(f);
                return r;
            }
            free(g);
            if (r) so_free(r);
            if (f) { for (size_t j = 0; j < L; j++) expr_free(f[j]); free(f); }
        }
    }
    /* Fast path: u is a monomial (0 or 1 non-zero coefficient). */
    {
        SeriesObj* fast = so_pow_1plus_alpha_monomial(u, alpha);
        if (fast) return fast;
    }

    /* Determine how many terms of the 1+u kernel we need: u.nmin is the
     * minimum power contributed, and we need kernel-index k such that
     * k * u.nmin < u.order. */
    int64_t u_nmin = u->nmin;
    int64_t u_order = u->order;
    if (u_nmin <= 0) {
        /* u must have no constant term. Caller's responsibility. */
        return NULL;
    }
    int64_t N = 0;
    while ((N + 1) * u_nmin < u_order) N++;
    /* Build binomial coefficients b_0..b_N symbolically. */
    Expr** bcoef = calloc((size_t)(N + 1), sizeof(Expr*));
    bcoef[0] = expr_new_integer(1);
    for (int64_t k = 0; k < N; k++) {
        /* b_{k+1} = b_k * (alpha - k) / (k+1) */
        Expr* diff = simp(mk_plus(expr_copy(alpha), expr_new_integer(-k)));
        Expr* num = simp(mk_times(expr_copy(bcoef[k]), diff));
        Expr* inv = expr_new_integer(k + 1);
        Expr* inv_rat = simp(mk_power(inv, expr_new_integer(-1)));
        bcoef[k + 1] = simp(mk_times(num, inv_rat));
    }
    /* Compose: sum_k b_k * u^k, via Horner from high-degree to low. */
    SeriesObj* result = so_alloc(u->x, u->x0, 0, u->order, u->den);
    if (result->coef_count > 0) so_set_coef(result, 0, expr_copy(bcoef[N]));
    for (int64_t k = N - 1; k >= 0; k--) {
        SeriesObj* mul = so_mul(result, u);
        so_free(result);
        result = mul;
        /* Add b_k * (x-x0)^0 constant. */
        SeriesObj* c = so_from_constant(bcoef[k], u->x, u->x0, u->order, u->den);
        SeriesObj* sum = so_add(result, c);
        so_free(result); so_free(c);
        result = sum;
    }
    for (int64_t i = 0; i <= N; i++) expr_free(bcoef[i]);
    free(bcoef);
    return result;
}

/* s^alpha for alpha an arbitrary Expr. Factor out the leading monomial:
 *   s = a0 * (x-x0)^(nmin/den) * (1 + u)
 * with u = s/(a0*(x-x0)^(nmin/den)) - 1 having u.nmin >= 1.
 * Then s^alpha = a0^alpha * (x-x0)^(nmin*alpha/den) * (1+u)^alpha. */
static Expr* series_build_xmx0(Expr* x, Expr* x0);
static Expr* build_x_minus_x0(Expr* x, Expr* x0);
static Expr* make_imag_unit_signed(int sign);

/* Sign of a constant that is a real NUMBER (Integer/Rational/Real, or a
 * numeric expression such as 1 - Sqrt[3] whose N value is real): +1 / -1.
 * 0 for zero, a complex number, or anything symbolic. Unlike
 * series_real_sign this never reports a complex value as positive -- the
 * branch-phase factoring below relies on the sign being literally true. */
static int so_real_number_sign(Expr* c) {
    if (!expr_is_numeric_quantity(c)) return 0;
    Expr* nv = simp(mk_fn1("N", expr_copy(c)));
    int sg = 0;
    if (nv->type == EXPR_REAL)         sg = (nv->data.real > 0) - (nv->data.real < 0);
    else if (nv->type == EXPR_INTEGER) sg = (nv->data.integer > 0) - (nv->data.integer < 0);
    expr_free(nv);
    return sg;
}

/* Is c a negative real number?  Literals are read structurally (the common
 * case costs no evaluation); other numeric constants by their N value. */
static bool so_is_negative_real(Expr* c) {
    if (c->type == EXPR_INTEGER) return c->data.integer < 0;
    if (c->type == EXPR_REAL)    return c->data.real < 0;
    int64_t p, q;
    if (is_rational(c, &p, &q))  return p < 0;
    if (c->type == EXPR_BIGINT || c->type == EXPR_SYMBOL) return false;
    return so_real_number_sign(c) < 0;
}

/* Is c a numeric constant with a non-zero imaginary part?  Literal reals
 * answer false without evaluation. */
static bool so_is_nonreal_number(Expr* c) {
    if (is_lit_zero(c) || c->type == EXPR_INTEGER || c->type == EXPR_REAL ||
        c->type == EXPR_BIGINT || is_rational(c, NULL, NULL) ||
        !expr_is_numeric_quantity(c))
        return false;
    Expr* nv = simp(mk_fn1("N", expr_copy(c)));
    bool nonreal = nv->type == EXPR_FUNCTION && nv->data.function.head->type == EXPR_SYMBOL &&
                   nv->data.function.head->data.symbol.name == SYM_Complex &&
                   nv->data.function.arg_count == 2 &&
                   !is_lit_zero(nv->data.function.args[1]);
    expr_free(nv);
    return nonreal;
}

/* Which side of the cut does c + w lie on, for a negative real c and a
 * vanishing series w = flip * u (u->nmin >= 1, t = x - x0)?  Log and the
 * fractional powers are cut along the negative reals, so their value at
 * c + w is Log[-c] + I Pi S (resp. (-c)^alpha E^(2 alpha)) with S = +1 for
 * Im w >= 0 and -1 below; taking the principal Log[c] (S = +1) put
 * Log[-1 + I x] at +I Pi for Re x < 0, where it is -I Pi.
 *
 * For a real t, Im w is decided by the first non-real coefficient c_j (the
 * real ones before it contribute nothing); for a complex t by the leading
 * terms.  P = flip (c_1 t^e_1 + ... + c_j t^e_j) is right for both, and the
 * unit E = I S is
 *
 *     E = Sqrt[-1/P] Sqrt[P]        (I for Im P >= 0, -I below),
 *
 * constant on each side, so it rides in the coefficients.  With t known real
 * (tsign != 0, integer exponents) S is read off Im(c_j) tsign^e_j directly.
 * Returns NULL -- the legacy principal sheet -- when every coefficient is a
 * real number (u real on the real line: the usual case, and the convention
 * the real-coefficient expansions follow) or when a symbolic coefficient
 * precedes any non-real one. */
static Expr* so_cut_side_unit(const SeriesObj* u, int flip, int tsign) {
    int64_t j = -1;
    for (size_t i = 0; i < u->coef_count; i++) {
        Expr* c = u->coefs[i];
        if (is_lit_zero(c) || c->type == EXPR_INTEGER || c->type == EXPR_REAL ||
            c->type == EXPR_BIGINT || is_rational(c, NULL, NULL))
            continue;
        if (!expr_is_numeric_quantity(c)) return NULL;
        if (so_is_nonreal_number(c)) { j = (int64_t)i; break; }
    }
    if (j < 0) return NULL;
    if (tsign != 0 && u->den == 1) {
        Expr* im = simp(mk_fn1("Im", mk_times(expr_new_integer(flip),
                         mk_times(expr_copy(u->coefs[j]),
                                  mk_power(expr_new_integer(tsign),
                                           expr_new_integer(u->nmin + j))))));
        int sg = so_real_number_sign(im);
        expr_free(im);
        if (sg != 0) return make_imag_unit_signed(sg);
    }
    Expr* t = build_x_minus_x0(u->x, u->x0);
    Expr* P = expr_new_integer(0);
    for (int64_t i = 0; i <= j; i++) {
        if (is_lit_zero(u->coefs[i])) continue;
        Expr* e = make_rational(u->nmin + i, u->den);
        P = mk_plus(P, mk_times(expr_copy(u->coefs[i]), mk_power(expr_copy(t), e)));
    }
    expr_free(t);
    P = simp(mk_times(expr_new_integer(flip), P));
    Expr* E = mk_times(mk_power(simp(mk_times(expr_new_integer(-1),
                                              mk_power(expr_copy(P), expr_new_integer(-1)))),
                                make_rational(1, 2)),
                       mk_power(P, make_rational(1, 2)));
    return simp(E);
}

/* Leading coefficient of s^alpha, where s = a0 t^r (1 + u), t = x - x0,
 * r = nmin/den != 0, alpha a non-integer rational.
 *
 * Writing s^alpha = (a0 t^r)^alpha (1+u)^alpha = P(t) t^(r alpha) (1+u)^alpha
 * puts the whole branch behaviour into the phase
 *
 *     P(t) = (a0 t^r)^alpha / t^(r alpha),
 *
 * which is NOT 1 in general: Sqrt[x^2] = x Sqrt[x^2]/x, the phase being Sign[x]
 * on the real line. Reducing it to a0^alpha (the old behaviour) silently took
 * the principal root of the leading monomial, so Series[Sqrt[x^2], {x,0,2}]
 * was x + O[x]^3 and Limit[Sqrt[x^2]/x, x -> 0, Direction -> 1] was 1 (truth
 * -1). The phase is constant on each real half-line, so:
 *
 *   tsign = +1  (t known positive, e.g. the u = 1/x remap at +Infinity):
 *               P = P(1) = a0^alpha -- byte-for-byte the legacy coefficient;
 *   tsign = -1  (t known negative): P = P(-1), a constant;
 *   tsign =  0  (side unknown): P is kept symbolic in t, as the reference
 *               system does (SeriesData[x, 0, {Sqrt[x^2]/x}, 1, 4, 1]).
 *
 * A positive part of a0 (|a0| for a real number, a0 itself when assumed
 * positive) factors out of the radical exactly, keeping Sqrt[2 x + x^2] at
 * Sqrt[2] x^(1/2) + ... rather than Sqrt[2 x]/Sqrt[x] x^(1/2) + .... For
 * -1 < r <= 1 the evaluator cancels (t^r)^alpha t^(-r alpha) to 1 itself, so
 * Sqrt[x], Sqrt[Sin[x]], (x + x^2)^(1/3) keep their plain coefficients. */
static Expr* so_pow_lead_coef(Expr* a0, int64_t nmin, int64_t den, Expr* alpha,
                              Expr* x, Expr* x0, int tsign,
                              const AssumeCtx* assume) {
    int64_t p, q;
    if (nmin == 0 || tsign > 0 || !is_rational(alpha, &p, &q) || q == 1)
        return simp(mk_power(expr_copy(a0), expr_copy(alpha)));
    /* a0 = c * a1 with c > 0 pulled out of the radical. */
    Expr* c;
    Expr* a1;
    int sg = so_real_number_sign(a0);
    if (sg > 0 || (sg == 0 && assume && assume_known_positive(assume, a0))) {
        c = expr_copy(a0);  a1 = expr_new_integer(1);
    } else if (sg < 0) {
        c = simp(mk_times(expr_new_integer(-1), expr_copy(a0)));
        a1 = expr_new_integer(-1);
    } else {
        c = expr_new_integer(1);  a1 = expr_copy(a0);
    }
    Expr* t = tsign < 0 ? expr_new_integer(-1) : series_build_xmx0(x, x0);
    int64_t g = gcd_i64(abs_i64(nmin), den);
    Expr* r = simp(expr_new_function(mk_symbol("Rational"),
        (Expr*[]){ expr_new_integer(nmin / g), expr_new_integer(den / g) }, 2));
    Expr* lead  = mk_times(a1, mk_power(expr_copy(t), expr_copy(r)));
    Expr* neg_ra = simp(mk_times(expr_new_integer(-1), mk_times(expr_copy(r), expr_copy(alpha))));
    Expr* phase = mk_times(mk_power(lead, expr_copy(alpha)), mk_power(t, neg_ra));
    expr_free(r);
    return simp(mk_times(mk_power(c, expr_copy(alpha)), phase));
}

/* Log of the leading monomial a0 t^r (t = x - x0, r = nmin/den != 0), the
 * symbolic constant term of Log[a0 t^r (1 + u)] = Log[a0 t^r] + Log[1 + u].
 *
 * Splitting it as Log[a0] + r Log[t] (the old behaviour) is a branch error off
 * the positive half-line: Log[x^2] is not 2 Log[x] for x < 0 (they differ by
 * 2 Pi I), nor is Log[-x] = I Pi + Log[x]. So:
 *   - a positive part c of a0 always splits off exactly: Log[c] + Log[a1 t^r];
 *   - Log[t^r] = r Log[t] exactly when a1 = 1 and -1 < r <= 1;
 *   - tsign = +1: Log[a0] + r Log[t], byte-for-byte the legacy coefficient;
 *   - tsign = -1: Log[a1 (-1)^r] - r Log[-1] + r Log[t] (the value of
 *     Log[a1 t^r] - r Log[t], constant on t < 0, at t = -1);
 *   - otherwise Log[a1 t^r] is kept, as the reference system does
 *     (SeriesData[x, 0, {Log[x^2], ...}, 0, ...]). Owned result. */
static Expr* so_log_lead_const(Expr* a0, int64_t nmin, int64_t den,
                               Expr* x, Expr* x0, int tsign,
                               const AssumeCtx* assume) {
    int64_t g = gcd_i64(abs_i64(nmin), den);
    Expr* r = simp(expr_new_function(mk_symbol("Rational"),
        (Expr*[]){ expr_new_integer(nmin / g), expr_new_integer(den / g) }, 2));
    Expr* t = series_build_xmx0(x, x0);
    Expr* r_log_t = mk_times(expr_copy(r), mk_fn1("Log", expr_copy(t)));
    if (tsign > 0) {
        expr_free(t); expr_free(r);
        return simp(mk_plus(mk_fn1("Log", expr_copy(a0)), r_log_t));
    }
    Expr* c;
    Expr* a1;
    int sg = so_real_number_sign(a0);
    if (sg > 0 || (sg == 0 && assume && assume_known_positive(assume, a0))) {
        c = expr_copy(a0);  a1 = expr_new_integer(1);
    } else if (sg < 0) {
        c = simp(mk_times(expr_new_integer(-1), expr_copy(a0)));
        a1 = expr_new_integer(-1);
    } else {
        c = expr_new_integer(1);  a1 = expr_copy(a0);
    }
    bool a1_one = (a1->type == EXPR_INTEGER && a1->data.integer == 1);
    bool r_in_range = (nmin > -den) && (nmin <= den);   /* -1 < r <= 1 */
    Expr* rest;
    if (a1_one && r_in_range) {
        expr_free(a1);
        rest = r_log_t;
    } else if (tsign < 0) {
        Expr* phase = mk_fn1("Log", mk_times(a1, mk_power(expr_new_integer(-1),
                                                          expr_copy(r))));
        Expr* corr = mk_times(mk_times(expr_new_integer(-1), expr_copy(r)),
                              mk_fn1("Log", expr_new_integer(-1)));
        rest = mk_plus(mk_plus(phase, corr), r_log_t);
    } else {
        expr_free(r_log_t);
        rest = mk_fn1("Log", mk_times(a1, mk_power(expr_copy(t), expr_copy(r))));
    }
    expr_free(t); expr_free(r);
    return simp(mk_plus(mk_fn1("Log", c), rest));
}

static SeriesObj* so_pow_expr(SeriesObj* s_in, Expr* alpha, int tsign,
                              const AssumeCtx* assume) {
    if (alpha->type == EXPR_INTEGER) {
        return so_pow_int(s_in, alpha->data.integer);
    }

    SeriesObj* s = so_copy_trimmed(s_in);
    so_trim_leading_symbolic(s);
    if (s->coef_count == 0) { so_free(s); g_so_vanished = 1; return NULL; }
    Expr* a0 = s->coefs[0];

    /* Build u = s / (a0 * (x-x0)^(nmin/den)) - 1, a series with nmin >= 1. */
    /* Step 1: scalar-divide by a0 (so leading coef becomes 1). */
    Expr* inv_a0 = simp(mk_power(expr_copy(a0), expr_new_integer(-1)));
    SeriesObj* s_scaled = so_scalar_mul(inv_a0, s);
    expr_free(inv_a0);
    /* Step 2: shift so leading exponent is 0 (i.e. subtract nmin from every
     * exponent, then drop the leading 1 and keep u = the rest). */
    int64_t nmin = s->nmin;
    SeriesObj* shifted = so_shift_by_rational(s_scaled, -nmin, s->den);
    so_free(s_scaled);
    /* Step 3: u = shifted - 1 (remove the constant term, should be 1). */
    Expr* one = expr_new_integer(1);
    SeriesObj* cone = so_from_constant(one, shifted->x, shifted->x0, shifted->order, shifted->den);
    SeriesObj* u = so_sub(shifted, cone);
    so_free(cone); so_free(shifted); expr_free(one);
    so_trim_leading(u);
    if (u->coef_count == 0) {
        /* Exact single-term input: s = a0*(x-x0)^(nmin/den), so
         * s^alpha = a0^alpha * (x-x0)^(nmin*alpha/den). If alpha is rational,
         * we can express the shift exactly; otherwise we give up. */
        so_free(u);
        Expr* a0_pow = so_pow_lead_coef(a0, nmin, s->den, alpha, s->x, s->x0,
                                        tsign, assume);
        if (nmin == 0) {
            SeriesObj* r = so_alloc(s->x, s->x0, 0, s->order, s->den);
            if (r->coef_count > 0) so_set_coef(r, 0, a0_pow);
            else expr_free(a0_pow);
            so_free(s);
            return r;
        }
        int64_t p, q;
        if (alpha->type == EXPR_INTEGER) { p = alpha->data.integer; q = 1; }
        else if (is_rational(alpha, &p, &q)) { /* ok */ }
        else { expr_free(a0_pow); so_free(s); return NULL; }
        /* Build SeriesData with the single coefficient a0_pow at exponent
         * nmin*p/(den*q). */
        int64_t out_p, out_q;
        if (ci_mul_i64(nmin, p, &out_p) || ci_mul_i64(s->den, q, &out_q)) {
            g_so_overflow |= SO_OVF_GRID;        /* exponent past int64 */
            SeriesObj* r = so_alloc(s->x, s->x0, 0, 0, 1);
            expr_free(a0_pow); so_free(s);
            return r;
        }
        int64_t g = gcd_i64(abs_i64(out_p), abs_i64(out_q));
        if (g) { out_p /= g; out_q /= g; }
        if (out_q < 0) { out_q = -out_q; out_p = -out_p; }
        /* The O-term: s = a0 x^(nmin/den) (1 + O(x^((order-nmin)/den))), so
         * s^alpha carries the SAME relative error past its new leading power,
         * O-exponent out_p/out_q + (order - nmin)/den. Both have to be put on
         * one denominator; reusing s->order as a count of 1/out_q steps (as
         * this did) put x^(1/6) at O[x]^(25/6) for any requested order, and was
         * right for out_q = 2 only because the pad happens to make 25/2 the
         * target. */
        int64_t D = lcm_i64(out_q, s->den);
        int64_t nmin_D, span, order_D;
        if (ci_mul_i64(out_p, D / out_q, &nmin_D) ||
            ci_mul_i64(s->order - nmin, D / s->den, &span) ||
            ci_add_i64(nmin_D, span, &order_D)) {
            g_so_overflow |= SO_OVF_GRID;        /* exponent past int64 */
            nmin_D = order_D = 0;
        }
        SeriesObj* r = so_alloc(s->x, s->x0, nmin_D, order_D, D);
        if (r->coef_count > 0) so_set_coef(r, 0, a0_pow);
        else expr_free(a0_pow);
        so_free(s);
        return r;
    }
    /* Step 4: (1+u)^alpha. */
    SeriesObj* oneplus_pow = so_pow_1plus_alpha(u, alpha);
    so_free(u);
    if (!oneplus_pow) { so_free(s); return NULL; }

    /* Step 5: scalar multiply by a0^alpha and shift by nmin*alpha/den.  A
     * negative real a0 with a non-real tail w = s - a0 sits on the cut of
     * the power: (a0 + w)^alpha = (-a0)^alpha E^(2 alpha), E = I S the side
     * of the cut (so_cut_side_unit), since Exp[alpha (Log[-a0] + I Pi S)]
     * and I S = Exp[I Pi S/2]. */
    Expr* a0_pow_alpha = NULL;
    if (nmin == 0 && so_is_negative_real(a0)) {
        SeriesObj* w = so_alloc(s->x, s->x0, 0, s->order, s->den);
        for (size_t i = 1; i < s->coef_count && i < w->coef_count; i++)
            so_set_coef(w, i, expr_copy(s->coefs[i]));
        so_trim_leading(w);
        Expr* E = w->nmin >= 1 ? so_cut_side_unit(w, 1, tsign) : NULL;
        so_free(w);
        if (E) {
            Expr* ma0 = simp(mk_times(expr_new_integer(-1), expr_copy(a0)));
            Expr* two_alpha = simp(mk_times(expr_new_integer(2), expr_copy(alpha)));
            a0_pow_alpha = simp(mk_times(mk_power(ma0, expr_copy(alpha)),
                                         mk_power(E, two_alpha)));
        }
    }
    if (!a0_pow_alpha)
        a0_pow_alpha = so_pow_lead_coef(a0, nmin, s->den, alpha, s->x, s->x0,
                                        tsign, assume);
    SeriesObj* scaled = so_scalar_mul(a0_pow_alpha, oneplus_pow);
    expr_free(a0_pow_alpha);
    so_free(oneplus_pow);

    SeriesObj* final_result = scaled;
    if (nmin != 0) {
        int64_t p, q;
        if (alpha->type == EXPR_INTEGER) { p = alpha->data.integer; q = 1; }
        else if (is_rational(alpha, &p, &q)) { /* ok */ }
        else { so_free(scaled); so_free(s); return NULL; }
        int64_t sp, sq;
        if (ci_mul_i64(nmin, p, &sp) || ci_mul_i64(s->den, q, &sq)) {
            g_so_overflow |= SO_OVF_GRID;        /* exponent past int64 */
            final_result = so_alloc(scaled->x, scaled->x0, 0, 0, 1);
        } else {
            final_result = so_shift_by_rational(scaled, sp, sq);
        }
        so_free(scaled);
    }
    so_free(s);
    return final_result;
}

/* ----------------------------------------------------------------------------
 * Elementary kernels and function application
 * -------------------------------------------------------------------------- */

/* True if e contains a radical (a Power with a Rational exponent, e.g.
 * Sqrt[2] = 2^(1/2)). Plain evaluation does not distribute Times over Plus,
 * so a product like Sqrt[2]*(a + b*Sqrt[2]) is left un-multiplied; when that
 * pattern recurs through a Horner composition the coefficient nests
 * exponentially. We detect it so only the affected coefficients pay for the
 * distributing Expand below -- integer/rational/polynomial coefficients (the
 * overwhelming majority) keep their exact current handling. */
static bool expr_contains_radical(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2) {
        Expr* ex = e->data.function.args[1];
        if (ex && ex->type == EXPR_FUNCTION &&
            ex->data.function.head->type == EXPR_SYMBOL &&
            ex->data.function.head->data.symbol.name == SYM_Rational)
            return true;
    }
    if (!expr_contains_radical(e->data.function.head)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (expr_contains_radical(e->data.function.args[i])) return true;
        return false;
    }
    return true;
}

/* A radical (Power[b, p/q]) or a Root object anywhere in e. */
static bool so_has_algebraic(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL && e->data.function.head->data.symbol.name == SYM_Root)
        return true;
    if (expr_contains_radical(e)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (so_has_algebraic(e->data.function.args[i])) return true;
    return false;
}

/* A STRATEGY threshold (presentation-neutral): an algebraic coefficient past
 * this many leaves is put in the canonical form of its algebraic tower. */
#define SO_CANON_LEAVES 200

/* The coefficient c (consumed) in a canonical form, where an expression tree
 * would swell:
 *   - c depends on the expansion variable x (a branch phase kept symbolic,
 *     Sqrt[-1 - x]/Sqrt[1 + x] at x0 = -1, constant on each side): always.
 *     Such a coefficient is an element of Q(x)(radicals), and products of
 *     phases come back as rational functions that cancel -- 1 - 2/(1 + x) -
 *     2 x/(1 + x) is -1 -- which no evaluation rule applies, so every term
 *     built from them grew with its index;
 *   - c free of x, carrying radicals or Root objects, past SO_CANON_LEAVES.
 * The field arithmetic of K = Q(params)(radicals) (flint_algebraic_field_
 * canonical, the engine behind RootReduce) applies Sqrt[b]^2 = b and the
 * cancellation; a rational function of x alone (a phase squared) is reduced
 * by Together over Q(x), and one with a transcendental kernel (Log[x]) is
 * left as it is.  A 712-leaf
 * phase power is 37 leaves canonical.  At a branch point with radical
 * coefficients (the one-sided limits of a Trager ArcTanh term, R6-D04b) the
 * expansion otherwise swelled without bound: this, not a cap, keeps each term
 * cheap.  Kept as computed when the canonical form is not available or not
 * smaller. */
/* Does x occur in e only under Plus, Times and Power (no kernel such as
 * Log[x] or Sin[x] around it)? */
static bool so_x_algebraic_only(const Expr* e, const Expr* x) {
    if (e->type != EXPR_FUNCTION) return true;
    const Expr* h = e->data.function.head;
    const char* n = h->type == EXPR_SYMBOL ? h->data.symbol.name : NULL;
    if (n != SYM_Plus && n != SYM_Times && n != SYM_Power && !expr_free_of((Expr*)e, (Expr*)x))
        return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!so_x_algebraic_only(e->data.function.args[i], x)) return false;
    return true;
}

static Expr* so_canon_coef(Expr* c, const Expr* x) {
    if (!c || c->type != EXPR_FUNCTION) return c;
    /* x-dependence through a kernel (Log[x] beside a Laurent term) is not a
     * phase: such a coefficient keeps its spelling. */
    bool dep = x && !expr_free_of(c, (Expr*)x);
    if (dep && !so_x_algebraic_only(c, x)) return c;
    bool alg = so_has_algebraic(c);
    if (!dep && (!alg || so_leaf_count(c) <= SO_CANON_LEAVES)) return c;
    int64_t lc = so_leaf_count(c);
    Expr* r = alg ? flint_algebraic_field_canonical(c) : flint_rational_together(c);
    if (r && so_leaf_count(r) <= lc) { expr_free(c); return r; }
    if (r) expr_free(r);
    /* Out of the fast kernels' scope (I and Sqrt[2] beside a rational
     * function of x): the general Together -- for an algebraic phase only;
     * a coefficient carrying Log[x] or another kernel keeps its spelling
     * (flint_rational_together declines it above). */
    if (dep && alg) {
        r = simp(mk_fn1("Together", expr_copy(c)));
        if (r && so_leaf_count(r) <= lc) { expr_free(c); return r; }
        if (r) expr_free(r);
    }
    return c;
}

/* Distribute-and-collect any radical-bearing coefficients in place, so they
 * stay compact (Sqrt[2]*(a+b Sqrt[2]) -> a Sqrt[2] + 2b) instead of nesting
 * deeper on every composition step (issue #41). Expand performs exactly the
 * distribution + like-radical collection that evaluation skips.
 *
 * Symbolic coefficients nest the same way without any radical: composing
 * E^(-x + x A Sqrt[w]/(A Sqrt[w] + w)) in w multiplied products of (x/A^k)
 * terms unexpanded, and order 1 took 39 s (Gruntz on thesis 8.11 / 8.17, 160 s
 * each).  So a coefficient past 128 leaves is expanded too: 2.2 s, and 3 s for
 * both limits.  Not lower: at 64 the psi tower Exp[Exp[PolyGamma[0, PolyGamma[0,
 * x]]]]/x stops declining in 0.6 s and answers (correctly) after 109 s of
 * Expand. */
static void so_normalize_radical_coefs(SeriesObj* s) {
    for (size_t i = 0; i < s->coef_count; i++) {
        if (so_leaf_count(s->coefs[i]) > 128 || expr_contains_radical(s->coefs[i])) {
            Expr* e = s->coefs[i];
            s->coefs[i] = so_canon_coef(simp(mk_fn1("Expand", e)), s->x);
        }
    }
}

/* Compose sum_k kernel[k] * u^k, where kernel[] is a length-N array of
 * Expr* scalar coefficients and u is a series with u.nmin >= 1. */
static SeriesObj* so_compose_scalar_kernel(Expr** kernel, size_t N, SeriesObj* u) {
    if (N == 0) {
        return so_from_constant(expr_new_integer(0), u->x, u->x0, u->order, u->den);
    }
    /* Normalize u's own coefficients so radicals introduced upstream (e.g.
     * by so_inv of a shifted radical at infinity) don't seed the nesting. */
    so_normalize_radical_coefs(u);
    /* Rational kernel and a rational MONOMIAL u = c t^e (e >= 1): the
     * composition is the kernel itself, rescaled -- K(u) = sum_k K_k c^k t^(k e)
     * -- which is what compose_series computes, at the cost of a Brent-Kung
     * composition and two Expr <-> fmpq conversions of every coefficient.  The
     * inner series of Sin[z], Exp[z/3], Cos[2 z^2] is a monomial, and the
     * composition was a quarter of an exact Series[(2 Sin[z])^20, {z, 0, 30}].
     * Exact rationals, so the coefficients are the compose_series ones. */
    if (u->nmin >= 1 && u->order > u->nmin) {
        size_t nz = 0, at = 0;
        bool rational = true;
        for (size_t i = 0; i < u->coef_count && rational; i++) {
            if (is_lit_zero(u->coefs[i])) continue;
            if (!srp_is_rational(u->coefs[i])) rational = false;
            nz++; at = i;
        }
        for (size_t k = 0; k < N && rational; k++)
            if (!srp_is_rational(kernel[k])) rational = false;
        if (rational && nz == 1) {
            int64_t e = u->nmin + (int64_t)at;
            Expr* c = u->coefs[at];
            bool unit = c->type == EXPR_INTEGER && c->data.integer == 1;
            SeriesObj* r = so_alloc(u->x, u->x0, 0, u->order, u->den);
            Expr* cpow = expr_new_integer(1);
            for (size_t k = 0; k < N && (int64_t)k * e < u->order; k++) {
                if ((k & 1023) == 1023 && so_poll_abort()) break;     /* flag poisons r */
                if (k > 0 && !unit) cpow = simp(mk_times(cpow, expr_copy(c)));
                if (is_lit_zero(kernel[k])) continue;
                Expr* v = unit ? expr_copy(kernel[k])
                               : simp(mk_times(expr_copy(kernel[k]), expr_copy(cpow)));
                so_set_coef(r, (size_t)((int64_t)k * e), v);
            }
            expr_free(cpow);
            return r;
        }
    }
    /* Rational kernel and rational u with u(x0) = 0 (nmin >= 1): one FLINT
     * compose_series in t = (x - x0)^(1/den), the Horner loop below done in
     * quasi-linear arithmetic.  The result is known to O(t^order), as the
     * Horner result is (a constant times u keeps u's order). */
    if (u->nmin >= 1 && u->order > u->nmin) {
        size_t n = (size_t)u->order;
        Expr** uu = malloc(n * sizeof(Expr*));
        Expr** out = malloc(n * sizeof(Expr*));
        if (uu && out) {
            Expr* zero = expr_new_integer(0);
            for (size_t j = 0; j < n; j++) {
                int64_t i = (int64_t)j - u->nmin;
                uu[j] = (i >= 0 && (size_t)i < u->coef_count) ? u->coefs[i] : zero;
            }
            int ok = srp_compose_series(kernel, N, uu, n, n, out);
            expr_free(zero);
            if (ok) {
                SeriesObj* r = so_alloc(u->x, u->x0, 0, u->order, u->den);
                for (size_t j = 0; j < n; j++) so_set_coef(r, j, out[j]);
                free(uu); free(out);
                return r;
            }
        }
        free(uu); free(out);
    }
    SeriesObj* result = so_from_constant(kernel[N - 1], u->x, u->x0, u->order, u->den);
    /* Iterate k = N-2, N-3, ..., 0 using a size_t-safe reverse loop. */
    for (size_t k = N - 1; k-- > 0; ) {
        if (so_poll_abort()) break;              /* the flag poisons result */
        SeriesObj* mul = so_mul(result, u);
        so_free(result);
        result = mul;
        SeriesObj* c = so_from_constant(kernel[k], u->x, u->x0, u->order, u->den);
        SeriesObj* sum = so_add(result, c);
        so_free(result); so_free(c);
        result = sum;
        /* Keep radical coefficients collected between steps so the next
         * so_mul multiplies compact expressions instead of ever-deeper
         * nested products (the O(N^2) -> exponential blow-up of issue #41). */
        so_normalize_radical_coefs(result);
    }
    return result;
}

/* F(u) for an elementary F with a FLINT series function (SRP_*), u a series
 * with u(x0) = 0 (nmin >= 1) and rational coefficients: one Newton-iteration
 * call in t = (x - x0)^(1/den), known to O(t^order) as the kernel composition
 * is.  A rational MONOMIAL u (Sin[x], Exp[x/3]) is left to the kernel path,
 * whose table is the answer rescaled -- cheaper than any series arithmetic.
 * NULL to fall through to the kernel composition (symbolic coefficients). */
static SeriesObj* so_elem_flint(int fn, SeriesObj* u) {
    if (u->nmin < 1 || u->order <= u->nmin || u->coef_count == 0) return NULL;
    size_t nz = 0;
    for (size_t i = 0; i < u->coef_count; i++) {
        if (is_lit_zero(u->coefs[i])) continue;
        if (!srp_is_rational(u->coefs[i])) return NULL;
        nz++;
    }
    if (nz <= 1) return NULL;
    size_t n = (size_t)u->order;
    Expr** uu = malloc(n * sizeof(Expr*));
    Expr** out = malloc(n * sizeof(Expr*));
    SeriesObj* r = NULL;
    if (uu && out) {
        Expr* zero = expr_new_integer(0);
        for (size_t j = 0; j < n; j++) {
            int64_t i = (int64_t)j - u->nmin;
            uu[j] = (i >= 0 && (size_t)i < u->coef_count) ? u->coefs[i] : zero;
        }
        if (srp_elem_series(fn, uu, n, n, out)) {
            r = so_alloc(u->x, u->x0, 0, u->order, u->den);
            for (size_t j = 0; j < n; j++) {
                if (j < r->coef_count) so_set_coef(r, j, out[j]);
                else expr_free(out[j]);
            }
        }
        expr_free(zero);
    }
    free(uu); free(out);
    return r;
}

/* Build the Taylor series coefficients of an elementary function f(u) at
 * u = 0, as scalar Expr* values, for u-powers 0..N-1.
 *   Exp:   1, 1, 1/2, 1/6, 1/24, ...          (1/k!)
 *   Log1p: 0, 1, -1/2, 1/3, -1/4, ...         ((-1)^(k-1)/k for k>=1)
 *   Sin:   0, 1, 0, -1/6, 0, 1/120, ...
 *   Cos:   1, 0, -1/2, 0, 1/24, ...
 *   Sinh:  0, 1, 0,  1/6, 0,  1/120, ...
 *   Cosh:  1, 0,  1/2, 0,  1/24, ...
 * Returns a newly allocated array of owned Expr*. */
static Expr** kernel_coefs(const char* name, size_t N) {
    Expr** c = calloc(N, sizeof(Expr*));
    /* Each table is one pass of N terms, polled for a cooperative stop: a
     * stop leaves the rest zero and the raised flag poisons the result. */
#define KC_POLL(k) \
    if (((k) & 63) == 0 && so_poll_abort()) { \
        for (size_t z_ = (k); z_ < N; z_++) if (!c[z_]) c[z_] = expr_new_integer(0); \
        break; \
    }
    if (strcmp(name, "Exp") == 0) {
        /* c[k] = 1/k! */
        Expr* fact = expr_new_integer(1);
        for (size_t k = 0; k < N; k++) {
            KC_POLL(k)
            if (k > 0) fact = simp(mk_times(fact, expr_new_integer((int64_t)k)));
            c[k] = simp(mk_power(expr_copy(fact), expr_new_integer(-1)));
        }
        expr_free(fact);
    } else if (strcmp(name, "EllipticK") == 0 || strcmp(name, "EllipticE") == 0) {
        /* The complete integrals at m = 0, with a_0 = 1 and
         * a_k = a_{k-1} ((2k-1)/(2k))^2 = ((2k-1)!!/(2k)!!)^2:
         *
         *   K(m) = (Pi/2) sum_{k>=0} a_k m^k
         *   E(m) = (Pi/2) sum_{k>=0} a_k m^k / (1 - 2k)
         *
         * so K is Pi/2 + Pi m/8 + 9 Pi m^2/128 + 25 Pi m^3/512 + ... and E is
         * Pi/2 - Pi m/8 - 3 Pi m^2/128 - 5 Pi m^3/512 - ..., both matching
         * Mathematica term for term.
         *
         * A dedicated kernel is the ONLY way to get these. The generic
         * Taylor-via-D path cannot: d/dm K is (E - (1-m)K)/(2m(1-m)), which at
         * m = 0 is (Pi/2 - Pi/2)/0 -> Times[0, ComplexInfinity] ->
         * Indeterminate, and has_infinity then abandons the whole expansion --
         * which is why Series[EllipticK[m], {m, 0, 1}] did not previously emit
         * even the leading Pi/2. */
        bool is_K = (strcmp(name, "EllipticK") == 0);
        Expr* half_pi = simp(mk_times(make_rational(1, 2), expr_new_symbol(SYM_Pi)));
        Expr* a = expr_new_integer(1);                      /* a_0 */
        for (size_t k = 0; k < N; k++) {
            KC_POLL(k)
            if (k > 0) {
                Expr* r = make_rational((int64_t)(2 * k - 1), (int64_t)(2 * k));
                a = simp(mk_times(a, simp(mk_power(r, expr_new_integer(2)))));
            }
            Expr* t = simp(mk_times(expr_copy(half_pi), expr_copy(a)));
            if (!is_K) {
                /* 1/(1 - 2k); k = 0 leaves it alone */
                if (k > 0) t = simp(mk_times(t, make_rational(1, 1 - 2 * (int64_t)k)));
            }
            c[k] = t;
        }
        expr_free(a);
        expr_free(half_pi);
    } else if (strcmp(name, "Log1p") == 0) {
        /* Log[1+u] = sum_{k>=1} (-1)^(k-1) u^k / k */
        c[0] = expr_new_integer(0);
        for (size_t k = 1; k < N; k++) {
            KC_POLL(k)
            int64_t sign = (k & 1) ? 1 : -1;
            c[k] = make_rational(sign, (int64_t)k);
        }
    } else if (strcmp(name, "Sin") == 0) {
        Expr* fact = expr_new_integer(1);
        for (size_t k = 0; k < N; k++) {
            KC_POLL(k)
            if (k > 0) fact = simp(mk_times(fact, expr_new_integer((int64_t)k)));
            if (k % 2 == 0) c[k] = expr_new_integer(0);
            else {
                int64_t sign = ((k / 2) & 1) ? -1 : 1;
                Expr* inv = simp(mk_power(expr_copy(fact), expr_new_integer(-1)));
                c[k] = simp(mk_times(expr_new_integer(sign), inv));
            }
        }
        expr_free(fact);
    } else if (strcmp(name, "Cos") == 0) {
        Expr* fact = expr_new_integer(1);
        for (size_t k = 0; k < N; k++) {
            KC_POLL(k)
            if (k > 0) fact = simp(mk_times(fact, expr_new_integer((int64_t)k)));
            if (k % 2 != 0) c[k] = expr_new_integer(0);
            else {
                int64_t sign = ((k / 2) & 1) ? -1 : 1;
                Expr* inv = simp(mk_power(expr_copy(fact), expr_new_integer(-1)));
                c[k] = simp(mk_times(expr_new_integer(sign), inv));
            }
        }
        expr_free(fact);
    } else if (strcmp(name, "Sinh") == 0) {
        Expr* fact = expr_new_integer(1);
        for (size_t k = 0; k < N; k++) {
            KC_POLL(k)
            if (k > 0) fact = simp(mk_times(fact, expr_new_integer((int64_t)k)));
            if (k % 2 == 0) c[k] = expr_new_integer(0);
            else c[k] = simp(mk_power(expr_copy(fact), expr_new_integer(-1)));
        }
        expr_free(fact);
    } else if (strcmp(name, "Cosh") == 0) {
        Expr* fact = expr_new_integer(1);
        for (size_t k = 0; k < N; k++) {
            KC_POLL(k)
            if (k > 0) fact = simp(mk_times(fact, expr_new_integer((int64_t)k)));
            if (k % 2 != 0) c[k] = expr_new_integer(0);
            else c[k] = simp(mk_power(expr_copy(fact), expr_new_integer(-1)));
        }
        expr_free(fact);
    } else if (strcmp(name, "ArcTan") == 0) {
        /* ArcTan[u] = sum_{k odd, k>=1} (-1)^((k-1)/2) u^k / k */
        for (size_t k = 0; k < N; k++) {
            KC_POLL(k)
            if ((k & 1) == 0) { c[k] = expr_new_integer(0); continue; }
            int64_t sign = (((k - 1) / 2) & 1) ? -1 : 1;
            c[k] = make_rational(sign, (int64_t)k);
        }
    } else if (strcmp(name, "ArcTanh") == 0) {
        /* ArcTanh[u] = sum_{k odd, k>=1} u^k / k */
        for (size_t k = 0; k < N; k++) {
            KC_POLL(k)
            if ((k & 1) == 0) c[k] = expr_new_integer(0);
            else c[k] = make_rational(1, (int64_t)k);
        }
    } else if (strcmp(name, "ArcSin") == 0) {
        /* ArcSin[u] coefficients via recurrence
         * c_{2m+1} = c_{2m-1} * (2m-1)^2 / (2m * (2m+1)), c_1 = 1. */
        c[0] = expr_new_integer(0);
        if (N > 1) c[1] = expr_new_integer(1);
        for (size_t k = 2; k < N; k++) {
            KC_POLL(k)
            if ((k & 1) == 0) { c[k] = expr_new_integer(0); continue; }
            int64_t m = (int64_t)(k - 1) / 2;
            int64_t num = (2*m - 1) * (2*m - 1);
            int64_t den = 2 * m * (2*m + 1);
            Expr* ratio = make_rational(num, den);
            c[k] = simp(mk_times(expr_copy(c[k - 2]), ratio));
        }
    } else if (strcmp(name, "ArcSinh") == 0) {
        /* Same magnitudes as ArcSin with alternating sign on odd k. */
        c[0] = expr_new_integer(0);
        if (N > 1) c[1] = expr_new_integer(1);
        for (size_t k = 2; k < N; k++) {
            KC_POLL(k)
            if ((k & 1) == 0) { c[k] = expr_new_integer(0); continue; }
            int64_t m = (int64_t)(k - 1) / 2;
            int64_t num = -(2*m - 1) * (2*m - 1);  /* flip sign */
            int64_t den = 2 * m * (2*m + 1);
            Expr* ratio = make_rational(num, den);
            c[k] = simp(mk_times(expr_copy(c[k - 2]), ratio));
        }
    } else if (strcmp(name, "SinIntegral") == 0) {
        /* Si[u] = sum_{m>=0} (-1)^m u^(2m+1) / ((2m+1)(2m+1)!).
         * Odd powers only; c_{2m+1} = c_{2m-1} * -(2m-1)/((2m)(2m+1)^2), c_1 = 1. */
        c[0] = expr_new_integer(0);
        if (N > 1) c[1] = expr_new_integer(1);
        for (size_t k = 2; k < N; k++) {
            KC_POLL(k)
            if ((k & 1) == 0) { c[k] = expr_new_integer(0); continue; }
            int64_t m = (int64_t)(k - 1) / 2;
            int64_t num = -(2*m - 1);
            int64_t den = (2*m) * (2*m + 1) * (2*m + 1);
            Expr* ratio = make_rational(num, den);
            c[k] = simp(mk_times(expr_copy(c[k - 2]), ratio));
        }
    } else if (strcmp(name, "SinhIntegral") == 0) {
        /* Shi[u] = sum_{m>=0} u^(2m+1) / ((2m+1)(2m+1)!).  Same as Si without the
         * alternating sign; c_{2m+1} = c_{2m-1} * (2m-1)/((2m)(2m+1)^2), c_1 = 1. */
        c[0] = expr_new_integer(0);
        if (N > 1) c[1] = expr_new_integer(1);
        for (size_t k = 2; k < N; k++) {
            KC_POLL(k)
            if ((k & 1) == 0) { c[k] = expr_new_integer(0); continue; }
            int64_t m = (int64_t)(k - 1) / 2;
            int64_t num = (2*m - 1);
            int64_t den = (2*m) * (2*m + 1) * (2*m + 1);
            Expr* ratio = make_rational(num, den);
            c[k] = simp(mk_times(expr_copy(c[k - 2]), ratio));
        }
    } else if (strcmp(name, "FresnelC") == 0) {
        /* C[u] = sum_{m>=0} (-1)^m (Pi/2)^(2m) u^(4m+1) / ((2m)!(4m+1)).
         * Powers 4m+1 only; c_1 = 1,
         * c_{4m+1} = c_{4m-3} * Pi^2 * -(4m-3)/(4(2m-1)(2m)(4m+1)). */
        c[0] = expr_new_integer(0);
        if (N > 1) c[1] = expr_new_integer(1);
        for (size_t k = 2; k < N; k++) {
            KC_POLL(k)
            if (k % 4 != 1) { c[k] = expr_new_integer(0); continue; }
            int64_t m = (int64_t)(k - 1) / 4;
            int64_t num = -(4*m - 3);
            int64_t den = 4 * (2*m - 1) * (2*m) * (4*m + 1);
            Expr* ratio = simp(mk_times(mk_power(mk_symbol("Pi"), expr_new_integer(2)),
                                        make_rational(num, den)));
            c[k] = simp(mk_times(expr_copy(c[k - 4]), ratio));
        }
    } else if (strcmp(name, "FresnelS") == 0) {
        /* S[u] = sum_{m>=0} (-1)^m (Pi/2)^(2m+1) u^(4m+3) / ((2m+1)!(4m+3)).
         * Powers 4m+3 only; c_3 = Pi/6,
         * c_{4m+3} = c_{4m-1} * Pi^2 * -(4m-1)/(4(2m)(2m+1)(4m+3)). */
        c[0] = expr_new_integer(0);
        if (N > 1) c[1] = expr_new_integer(0);
        if (N > 2) c[2] = expr_new_integer(0);
        if (N > 3) c[3] = simp(mk_times(make_rational(1, 6), mk_symbol("Pi")));
        for (size_t k = 4; k < N; k++) {
            KC_POLL(k)
            if (k % 4 != 3) { c[k] = expr_new_integer(0); continue; }
            int64_t m = (int64_t)(k - 3) / 4;
            int64_t num = -(4*m - 1);
            int64_t den = 4 * (2*m) * (2*m + 1) * (4*m + 3);
            Expr* ratio = simp(mk_times(mk_power(mk_symbol("Pi"), expr_new_integer(2)),
                                        make_rational(num, den)));
            c[k] = simp(mk_times(expr_copy(c[k - 4]), ratio));
        }
    } else {
        for (size_t i = 0; i < N; i++) c[i] = expr_new_integer(0);
    }
#undef KC_POLL
    return c;
}

static void kernel_coefs_free(Expr** c, size_t N) {
    if (!c) return;
    for (size_t i = 0; i < N; i++) if (c[i]) expr_free(c[i]);
    free(c);
}

/* Split s into constant part and non-constant-part.
 * On return, *c is the coefficient at (x-x0)^0 (or 0 if nmin > 0), and
 * *u is a new series equal to s minus that constant (nmin >= 1 after).
 *
 * Works on a trimmed copy of the input so spurious leading zeros (which
 * routinely arise from e.g. Sin[u]/u, whose so_mul output has coef[0]=0
 * at exp=-1 even though the true series starts at exp=0) don't look like
 * a Laurent input to the caller. */
static void so_split_constant(SeriesObj* s_in, Expr** c_out, SeriesObj** u_out) {
    SeriesObj* s = so_copy_trimmed(s_in);
    Expr* c = expr_new_integer(0);
    SeriesObj* u;
    if (s->nmin > 0 || s->coef_count == 0) {
        /* No constant term; u = s. */
        u = so_alloc(s->x, s->x0, s->nmin, s->order, s->den);
        for (size_t i = 0; i < s->coef_count; i++) so_set_coef(u, i, expr_copy(s->coefs[i]));
    } else if (s->nmin < 0) {
        /* True Laurent: splitting the constant is not meaningful. Return s
         * as u with c = 0 so the caller's `u->nmin < 1` check rejects it. */
        u = so_alloc(s->x, s->x0, s->nmin, s->order, s->den);
        for (size_t i = 0; i < s->coef_count; i++) so_set_coef(u, i, expr_copy(s->coefs[i]));
    } else {
        /* nmin == 0. */
        expr_free(c);
        c = expr_copy(s->coefs[0]);
        u = so_alloc(s->x, s->x0, s->nmin, s->order, s->den);
        for (size_t i = 0; i < s->coef_count; i++) {
            if (i == 0) so_set_coef(u, i, expr_new_integer(0));
            else        so_set_coef(u, i, expr_copy(s->coefs[i]));
        }
        so_trim_leading(u);
    }
    so_free(s);
    *c_out = c;
    *u_out = u;
}

/* Does any coefficient of s fall outside Q?  Then the FLINT compose arm of
 * so_compose_scalar_kernel cannot run and its Horner fallback costs N full
 * series products, each coefficient a product of sums that grows until
 * Expand collapses it. */
static bool so_has_symbolic_coefs(SeriesObj* s) {
    for (size_t i = 0; i < s->coef_count; i++)
        if (!srp_is_rational(s->coefs[i])) return true;
    return false;
}

/* One coefficient of a recurrence, expanded (the recurrences below feed
 * every coefficient back into the later ones, so an unexpanded one would
 * nest).  The raw sum of products is a polynomial over Q in its constant
 * atoms (Log[2], Pi, a parameter) whenever the series' coefficients are, and
 * then goes to FLINT in one packed expansion: neither evaluating the
 * unexpanded products nor the term-by-term distributor (which an Expand of
 * two 1000-term factors falls back to, past its size estimate) is paid.
 * Anything else is evaluated and Expanded. */
static Expr* so_recur_finish(Expr* sum) {
    Expr* fast = flint_expand_polynomial(sum);
    if (!fast) fast = flint_expand_polynomial_kernels(sum);
    if (fast) { expr_free(sum); return simp(fast); }
    Expr* v = simp(sum);
    if (so_leaf_count(v) > 48) v = simp(mk_fn1("Expand", v));
    return v;
}

/* exp(u), u(x0) = 0 (u->nmin >= 1), by the recurrence of E' = u' E:
 *     e_0 = 1,   e_n = (1/n) Sum_{j=1..n} j u_j e_{n-j}
 * (indices in units of t = (x - x0)^(1/den)): O(order^2) coefficient
 * products where composing the exponential kernel costs O(order^3).  Known
 * to O(t^order), as u is. */
static SeriesObj* so_exp_recurrence(SeriesObj* u) {
    SeriesObj* r = so_alloc(u->x, u->x0, 0, u->order, u->den);
    if (r->coef_count == 0) return r;
    so_set_coef(r, 0, expr_new_integer(1));
    for (size_t n = 1; n < r->coef_count; n++) {
        Expr* sum = expr_new_integer(0);
        for (size_t j = 1; j <= n; j++) {
            int64_t idx = (int64_t)j - u->nmin;
            if (idx < 0 || (size_t)idx >= u->coef_count) continue;
            Expr* uj = u->coefs[idx];
            Expr* ep = r->coefs[n - j];
            if (is_lit_zero(uj) || is_lit_zero(ep)) continue;
            sum = mk_plus(sum, mk_times(make_rational((int64_t)j, (int64_t)n),
                                        mk_times(expr_copy(uj), expr_copy(ep))));
        }
        so_set_coef(r, n, so_recur_finish(sum));
    }
    return r;
}

/* log(1 + v), v(x0) = 0 (v->nmin >= 1), by the recurrence of (1 + v) L' = v':
 *     L_0 = 0,   L_n = v_n - (1/n) Sum_{k=1..n-1} k L_k v_{n-k}. */
static SeriesObj* so_log1p_recurrence(SeriesObj* v) {
    SeriesObj* r = so_alloc(v->x, v->x0, 0, v->order, v->den);
    for (size_t n = 1; n < r->coef_count; n++) {
        int64_t vi = (int64_t)n - v->nmin;
        Expr* sum = (vi >= 0 && (size_t)vi < v->coef_count)
                  ? expr_copy(v->coefs[vi]) : expr_new_integer(0);
        for (size_t k = 1; k < n; k++) {
            int64_t idx = (int64_t)(n - k) - v->nmin;
            if (idx < 0 || (size_t)idx >= v->coef_count) continue;
            Expr* vk = v->coefs[idx];
            Expr* lk = r->coefs[k];
            if (is_lit_zero(vk) || is_lit_zero(lk)) continue;
            sum = mk_plus(sum, mk_times(make_rational(-(int64_t)k, (int64_t)n),
                                        mk_times(expr_copy(lk), expr_copy(vk))));
        }
        so_set_coef(r, n, so_recur_finish(sum));
    }
    return r;
}

/* Split the r Log[x - x0] part (r rational) off a constant term c: the
 * constant of a series of Log[f] about a zero of f carries it (Log[x] + x has
 * constant Log[x]).  Returns c minus those terms (owned; c is borrowed) and
 * r = *p / *q, 0/1 when there are none.  Only a plain Log[t] or a rational
 * multiple of one is peeled -- a Log[t] inside anything else (Log[t]^2) is
 * not a power of t and stays in the coefficient.  A rational overflowing
 * int64 is left in place. */
static Expr* so_peel_log_t_terms(Expr* c, Expr* t, int64_t* p, int64_t* q);

/* True iff e contains Log[t] anywhere. */
static bool so_has_log_of(const Expr* e, const Expr* t) {
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Log &&
        e->data.function.arg_count == 1 && expr_eq(e->data.function.args[0], (Expr*)t))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (so_has_log_of(e->data.function.args[i], t)) return true;
    return false;
}

static Expr* so_peel_log_t(Expr* c, Expr* x, Expr* x0, int64_t* p, int64_t* q) {
    *p = 0; *q = 1;
    if (c->type != EXPR_FUNCTION) return expr_copy(c);
    Expr* t = build_x_minus_x0(x, x0);
    if (!so_has_log_of(c, t)) { expr_free(t); return expr_copy(c); }
    Expr* rest = so_peel_log_t_terms(c, t, p, q);
    if (*p == 0) {
        /* (Log[2] + Log[x])/2: distribute, then peel. */
        expr_free(rest);
        Expr* ex = simp(mk_fn1("Expand", expr_copy(c)));
        rest = so_peel_log_t_terms(ex, t, p, q);
        if (*p == 0) { expr_free(rest); rest = expr_copy(c); }
        expr_free(ex);
    }
    expr_free(t);
    return rest;
}

/* so_peel_log_t on the top-level terms of c; t borrowed. */
static Expr* so_peel_log_t_terms(Expr* c, Expr* t, int64_t* p, int64_t* q) {
    *p = 0; *q = 1;
    if (c->type != EXPR_FUNCTION) return expr_copy(c);
    bool is_plus = c->data.function.head->type == EXPR_SYMBOL &&
                   c->data.function.head->data.symbol.name == SYM_Plus;
    size_t n = is_plus ? c->data.function.arg_count : 1;
    Expr** keep = malloc(n * sizeof(Expr*));
    size_t nk = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* term = is_plus ? c->data.function.args[i] : c;
        int64_t tp = 0, tq = 1;
        Expr* lg = NULL;
        if (term->type == EXPR_FUNCTION && term->data.function.head->type == EXPR_SYMBOL) {
            const char* h = term->data.function.head->data.symbol.name;
            if (h == SYM_Log && term->data.function.arg_count == 1) {
                lg = term; tp = 1;
            } else if (h == SYM_Times && term->data.function.arg_count == 2) {
                Expr* f0 = term->data.function.args[0];
                Expr* f1 = term->data.function.args[1];
                if (f1->type == EXPR_FUNCTION && f1->data.function.head->type == EXPR_SYMBOL &&
                    f1->data.function.head->data.symbol.name == SYM_Log &&
                    f1->data.function.arg_count == 1 && is_rational(f0, &tp, &tq))
                    lg = f1;
            }
        }
        int64_t np, nq, a1, a2;
        if (lg && expr_eq(lg->data.function.args[0], t) &&
            !ci_mul_i64(*p, tq, &a1) && !ci_mul_i64(tp, *q, &a2) &&
            !ci_add_i64(a1, a2, &np) && !ci_mul_i64(*q, tq, &nq)) {
            int64_t g = gcd_i64(abs_i64(np), abs_i64(nq));
            if (g) { np /= g; nq /= g; }
            *p = np; *q = nq;
        } else {
            keep[nk++] = term;
        }
    }
    Expr* rest;
    if (*p == 0) {
        *q = 1;
        rest = expr_copy(c);
    } else if (nk == 0) {
        rest = expr_new_integer(0);
    } else if (nk == 1) {
        rest = expr_copy(keep[0]);
    } else {
        Expr** args = malloc(nk * sizeof(Expr*));
        for (size_t i = 0; i < nk; i++) args[i] = expr_copy(keep[i]);
        rest = simp(expr_new_function(mk_symbol("Plus"), args, nk));
        free(args);
    }
    free(keep);
    return rest;
}

/* Apply Exp to a series. Exp[c + u] = Exp[c] * Exp[u], with an r Log[x - x0]
 * part of c applied as the shift (x - x0)^r: evaluating Exp[Log[x] + x]'s
 * Exp[Log[x]] to the scalar x left the variable inside the coefficients
 * (SeriesData[x, 0, {x, x, x/2, x/6}, 0, 4, 1], with a wrong O-term). */
static SeriesObj* so_apply_exp(SeriesObj* s) {
    Expr* c0; SeriesObj* u;
    so_split_constant(s, &c0, &u);
    if (u->nmin < 1) { expr_free(c0); so_free(u); return NULL; }
    int64_t lp, lq;
    Expr* c = so_peel_log_t(c0, u->x, u->x0, &lp, &lq);
    expr_free(c0);
    /* Kernel terms u^0 .. u^K with K nmin < order, i.e. K = floor((order - 1)
     * / nmin): (order - nmin)/nmin + 1 = floor(order/nmin) is one short when
     * nmin does not divide order -- Exp[x^2 + O[x]^3] lost its x^2 (and with
     * it SeriesData[x, 0, {1, 1, 0}, 0, 3, 1]^x, via Exp[x Log[base]]).
     * The +2 the sibling kernels use covers it; a spare term is truncated. */
    int64_t N = (u->order - u->nmin) / (u->nmin > 0 ? u->nmin : 1) + 2;
    if (N < 1) N = 1;
    SeriesObj* ex_u;
    if (so_has_symbolic_coefs(u)) {
        ex_u = so_exp_recurrence(u);
    } else if ((ex_u = so_elem_flint(SRP_EXP, u)) != NULL) {
        /* FLINT exp_series */
    } else {
        Expr** k = kernel_coefs("Exp", (size_t)N);
        ex_u = so_compose_scalar_kernel(k, (size_t)N, u);
        kernel_coefs_free(k, (size_t)N);
    }
    Expr* ex_c = simp(mk_fn1("Exp", c));
    SeriesObj* r = so_scalar_mul(ex_c, ex_u);
    expr_free(ex_c); so_free(u); so_free(ex_u);
    if (lp != 0) {
        SeriesObj* sh = so_shift_by_rational(r, lp, lq);
        so_free(r);
        r = sh;
    }
    return r;
}

/* Apply Log to a series. Log[c + u] = Log[c] + Log[1 + u/c] when c != 0. */
static SeriesObj* so_apply_log(SeriesObj* s) {
    Expr* c; SeriesObj* u;
    so_split_constant(s, &c, &u);
    if (is_lit_zero(c)) {
        /* Handled by the recursion above via the Power rewrite; here we
         * simply reject. */
        expr_free(c); so_free(u); return NULL;
    }
    if (u->nmin < 1) { expr_free(c); so_free(u); return NULL; }
    /* Log[c] is the principal value; for a negative real c with a non-real
     * tail it is Log[-c] + Pi E on the side E = +-I of the cut. */
    Expr* cut_unit = so_is_negative_real(c) ? so_cut_side_unit(u, 1, 0) : NULL;
    Expr* inv_c = simp(mk_power(expr_copy(c), expr_new_integer(-1)));
    SeriesObj* u_over_c = so_scalar_mul(inv_c, u);
    expr_free(inv_c);
    int64_t N = (u_over_c->order - u_over_c->nmin) / (u_over_c->nmin > 0 ? u_over_c->nmin : 1) + 2;
    if (N < 2) N = 2;
    SeriesObj* log_term;
    if (so_has_symbolic_coefs(u_over_c)) {
        log_term = so_log1p_recurrence(u_over_c);
    } else if ((log_term = so_elem_flint(SRP_LOG1P, u_over_c)) != NULL) {
        /* FLINT log_series of 1 + u/c */
    } else {
        Expr** k = kernel_coefs("Log1p", (size_t)N);
        log_term = so_compose_scalar_kernel(k, (size_t)N, u_over_c);
        kernel_coefs_free(k, (size_t)N);
    }
    so_free(u_over_c); so_free(u);
    Expr* log_c;
    if (cut_unit) {
        log_c = simp(mk_plus(mk_fn1("Log", mk_times(expr_new_integer(-1), c)),
                             mk_times(mk_symbol("Pi"), cut_unit)));
    } else {
        log_c = simp(mk_fn1("Log", c));
    }
    SeriesObj* c_series = so_from_constant(log_c, log_term->x, log_term->x0, log_term->order, log_term->den);
    expr_free(log_c);
    SeriesObj* r = so_add(c_series, log_term);
    so_free(c_series); so_free(log_term);
    return r;
}

/* Sin[c + u] = Sin[c] Cos[u] + Cos[c] Sin[u]. */
static SeriesObj* so_apply_sin_or_cos(SeriesObj* s, bool is_sin) {
    Expr* c; SeriesObj* u;
    so_split_constant(s, &c, &u);
    if (u->nmin < 1) { expr_free(c); so_free(u); return NULL; }
    int64_t N = (u->order - u->nmin) / (u->nmin > 0 ? u->nmin : 1) + 2;
    if (N < 2) N = 2;
    SeriesObj* su = so_elem_flint(SRP_SIN, u);
    SeriesObj* cu = su ? so_elem_flint(SRP_COS, u) : NULL;
    if (!su || !cu) {
        if (su) so_free(su);
        Expr** ks = kernel_coefs("Sin", (size_t)N);
        Expr** kc = kernel_coefs("Cos", (size_t)N);
        su = so_compose_scalar_kernel(ks, (size_t)N, u);
        cu = so_compose_scalar_kernel(kc, (size_t)N, u);
        kernel_coefs_free(ks, (size_t)N);
        kernel_coefs_free(kc, (size_t)N);
    }
    Expr* sinc = simp(mk_fn1("Sin", expr_copy(c)));
    Expr* cosc = simp(mk_fn1("Cos", c));
    SeriesObj* t1, *t2;
    if (is_sin) { t1 = so_scalar_mul(sinc, cu); t2 = so_scalar_mul(cosc, su); }
    else        { t1 = so_scalar_mul(cosc, cu); t2 = so_scalar_mul(sinc, su); }
    expr_free(sinc); expr_free(cosc); so_free(u); so_free(su); so_free(cu);
    SeriesObj* r;
    if (is_sin) { r = so_add(t1, t2); }
    else        { r = so_sub(t1, t2); }
    so_free(t1); so_free(t2);
    return r;
}

/* Apply any odd-series kernel whose series at 0 is known analytically
 * (ArcTan, ArcTanh, ArcSin, ArcSinh) to a series s with zero constant term.
 * These are all analytic at u=0 with the elementary function's value 0
 * there, and their series in u at c = s(x0) requires computing the value
 * and derivatives of f at c. For c != 0 we fall back to evaluating
 * f at c symbolically and using the chain rule via the D-based approach
 * (which the caller can do). Here we only handle c = 0 directly; for
 * c != 0 we return NULL so the dispatcher can pick another path.
 */
static SeriesObj* so_apply_kernel_at_zero(const char* name, SeriesObj* s) {
    Expr* c; SeriesObj* u;
    so_split_constant(s, &c, &u);
    bool c_is_zero = is_lit_zero(c);
    expr_free(c);
    if (!c_is_zero) { so_free(u); return NULL; }
    if (u->nmin < 1) { so_free(u); return NULL; }
    int fl = strcmp(name, "ArcTan") == 0 ? SRP_ATAN : strcmp(name, "ArcTanh") == 0 ? SRP_ATANH
           : strcmp(name, "ArcSin") == 0 ? SRP_ASIN : strcmp(name, "ArcSinh") == 0 ? SRP_ASINH : -1;
    SeriesObj* r = fl >= 0 ? so_elem_flint(fl, u) : NULL;
    if (r) { so_free(u); return r; }
    int64_t N = (u->order - u->nmin) / (u->nmin > 0 ? u->nmin : 1) + 2;
    if (N < 2) N = 2;
    Expr** k = kernel_coefs(name, (size_t)N);
    r = so_compose_scalar_kernel(k, (size_t)N, u);
    kernel_coefs_free(k, (size_t)N);
    so_free(u);
    return r;
}

/* Detect the constant term of `inner` being a literal integer +1 or -1.
 * Returns +1, -1, or 0 (none). Used to dispatch Puiseux branch-point
 * expansions for ArcSin / ArcCos when the at-zero kernel can't apply. */
static int so_branch_point_sign(SeriesObj* inner) {
    SeriesObj* t = so_copy_trimmed(inner);
    int result = 0;
    if (t->nmin == 0 && t->coef_count >= 1) {
        Expr* c = t->coefs[0];
        if (c->type == EXPR_INTEGER) {
            if (c->data.integer == 1) result = 1;
            else if (c->data.integer == -1) result = -1;
        }
    }
    so_free(t);
    return result;
}

/* Forward declarations for the shared branch-point helpers defined below
 * (after the so_apply_arccos block), used by the ArcSin / ArcCos core. */
static bool branch_check_linear_inner(SeriesObj* inner, int sign_c,
                                      bool at_imag, Expr** q_out);
static SeriesObj* family_a_alloc(SeriesCtx* ctx, int64_t user_order);

/* The branch radical of a Family A expansion: the square root of K t
 * (t = x - x0) written as P(t) t^(1/2), i.e.
 *
 *     P(t) = Sqrt[K t] / Sqrt[t].
 *
 * Each Family A head is f(x0) + Sqrt[K t] G(t) with G analytic, and the cut
 * of the principal Sqrt[K t] is exactly the head's own cut through x0 (see
 * so_apply_arc_branch_point and its callers).  Splitting the radical as
 * Sqrt[K] Sqrt[t] is wrong wherever Arg K + Arg t leaves (-Pi, Pi]: for
 * ArcSin at 1 (K = -2) that is the whole upper half-plane.  P(t) is constant
 * on every ray from x0, so it is carried as a coefficient (the series
 * algebra treats it as a constant, which it is locally), and it reduces to a
 * plain constant whenever that is exact:
 *   - K a positive real (or assumed positive): Sqrt[K];
 *   - t known positive (tsign = +1, e.g. the 1/x remap at +Infinity): Sqrt[K];
 *   - t known negative: Sqrt[-K]/Sqrt[-1] = -I Sqrt[-K];
 *   - a negative real K = -c: Sqrt[c] Sqrt[-t]/Sqrt[t].
 * Owned result; K is borrowed. */
static Expr* family_a_radical(Expr* K, const SeriesCtx* ctx) {
    int ks = so_real_number_sign(K);
    if (ks > 0 || ctx->tsign > 0 ||
        (ks == 0 && ctx->assume && assume_known_positive(ctx->assume, K)))
        return simp(mk_power(expr_copy(K), make_rational(1, 2)));
    if (ctx->tsign < 0)
        return simp(mk_times(make_imag_unit_signed(-1),
                    mk_power(simp(mk_times(expr_new_integer(-1), expr_copy(K))),
                             make_rational(1, 2))));
    Expr* t = build_x_minus_x0(ctx->x, ctx->x0);
    Expr* c;
    Expr* k1;
    if (ks < 0) {
        c = simp(mk_times(expr_new_integer(-1), expr_copy(K)));
        k1 = expr_new_integer(-1);
    } else {
        c = expr_new_integer(1);
        k1 = expr_copy(K);
    }
    Expr* rad = mk_times(mk_power(simp(mk_times(k1, expr_copy(t))), make_rational(1, 2)),
                         mk_power(t, make_rational(-1, 2)));
    return simp(mk_times(mk_power(c, make_rational(1, 2)), rad));
}

/* Puiseux branch-point expansion of ArcSin[c + q w] or ArcCos[c + q w]
 * (c = +-1, q != 0 free of w, w = x - x0), as a den-2 SeriesObj with the
 * value f(x0) at u^0 and the k-th Puiseux term at exponent (2k+1)/2.
 *
 * Derivation.  From the integral identity
 *   ArcCos[1-s] = Sqrt[2s] * sum_{k>=0} b_k / (2k+1) * s^k,
 *   b_k = (2k)! / (8^k (k!)^2),
 * which holds for every complex s off the cut s < 0 (both sides are analytic
 * there and agree on s > 0; the cut of the principal Sqrt[2s] is the cut
 * 1 - s > 1 of ArcCos), with ArcSin[z] = Pi/2 - ArcCos[z] and
 * ArcCos[-z] = Pi - ArcCos[z] (identities of the principal branches):
 *
 *   c=+1, s = -q w:  ArcCos[1+q w]  = Sqrt[-2q w] sum (-q)^k b_k/(2k+1) w^k
 *   c=-1, s =  q w:  ArcCos[-1+q w] = Pi - Sqrt[2q w] sum q^k b_k/(2k+1) w^k
 *
 * and ArcSin = Pi/2 - ArcCos.  The radical Sqrt[2 s] is family_a_radical
 * with K = 2 s / w, never Sqrt[K] Sqrt[w]. */
static SeriesObj* family_a_arccos_core(int sign_c, Expr* q, bool is_arcsin,
                                       int64_t user_order, SeriesCtx* ctx) {
    SeriesObj* r = family_a_alloc(ctx, user_order);

    /* s = -sign_c * q (per unit w), the series variable of the identity. */
    Expr* s_expr = (sign_c == 1)
        ? simp(mk_times(expr_new_integer(-1), expr_copy(q)))
        : expr_copy(q);
    Expr* two_s = simp(mk_times(expr_new_integer(2), expr_copy(s_expr)));
    Expr* sqrt_2s = family_a_radical(two_s, ctx);
    expr_free(two_s);
    /* sign_adj: -1 for ArcSin@+1 or ArcCos@-1, +1 otherwise. */
    int sign_adj = is_arcsin ? -sign_c : sign_c;
    Expr* prefactor = (sign_adj == -1)
        ? simp(mk_times(expr_new_integer(-1), sqrt_2s))
        : sqrt_2s;

    /* r_k = b_k / (2k+1) with b_0 = 1, b_{k+1}/b_k = (2k+1)(2k+2) / (8(k+1)^2).
     * Chained with the 1/(2k+1) factor: r_{k+1}/r_k = (2k+1)^2 / (4(k+1)(2k+3)). */
    Expr* s_pow = expr_new_integer(1);
    Expr* r_k   = expr_new_integer(1);
    int64_t max_k = (r->order - 1) / 2;
    for (int64_t k = 0; k <= max_k; k++) {
        size_t idx = (size_t)(2*k + 1);
        if (idx >= r->coef_count) break;
        Expr* inner_prod = simp(mk_times(expr_copy(s_pow), expr_copy(r_k)));
        Expr* coef = simp(mk_times(expr_copy(prefactor), inner_prod));
        so_set_coef(r, idx, coef);
        /* Advance the coefficient recurrence. */
        int64_t num = (2*k + 1) * (2*k + 1);
        int64_t den_val = 4 * (k + 1) * (2*k + 3);
        Expr* ratio = make_rational(num, den_val);
        r_k = simp(mk_times(r_k, ratio));
        /* Advance s_pow = s^k -> s^(k+1). */
        Expr* s_next = simp(mk_times(s_pow, expr_copy(s_expr)));
        s_pow = s_next;
    }
    expr_free(s_pow);
    expr_free(r_k);
    expr_free(s_expr);
    expr_free(prefactor);

    /* Constant at u^0: +-Pi/2 (ArcSin) or 0/Pi (ArcCos). */
    Expr* const_term;
    if (is_arcsin) {
        const_term = simp(mk_times(make_rational(sign_c, 2), mk_symbol("Pi")));
    } else {
        const_term = (sign_c == -1) ? mk_symbol("Pi") : expr_new_integer(0);
    }
    if (r->coef_count > 0) so_set_coef(r, 0, const_term);
    else                   expr_free(const_term);
    return r;
}

/* ArcSin / ArcCos at the branch points c = +-1 of a linear inner c + q w
 * (higher coefficients zero); see family_a_arccos_core. */
static SeriesObj* so_apply_arc_branch_point(SeriesObj* inner, int sign_c,
                                            bool is_arcsin, int64_t user_order,
                                            SeriesCtx* ctx) {
    Expr* q;
    if (!branch_check_linear_inner(inner, sign_c, /*at_imag=*/false, &q)) return NULL;
    SeriesObj* r = family_a_arccos_core(sign_c, q, is_arcsin, user_order, ctx);
    expr_free(q);
    return r;
}

/* ============================================================================
 * Branch-point expansion for inverse trig / hyperbolic functions
 *
 * Two mathematical families:
 *   Family A (square-root): derivative has 1/Sqrt[(x-x0)*linear]
 *      ArcSin / ArcCos at x0 = ±1, ArcSinh at x0 = ±I,  ArcCosh at x0 = ±1.
 *      Output is a Puiseux series with denom 2 (half-integer exponents).
 *   Family B (logarithmic):  derivative has a simple pole at x0
 *      ArcTan / ArcCot at x0 = ±I,  ArcTanh / ArcCoth at x0 = ±1.
 *      Output is `c_log * Log[x-x0] + regular_power_series`.
 *
 * Family A handlers return the whole expansion as one SeriesObj, the value
 * f(x0) at coef[0] and the branch radical Sqrt[K (x-x0)] carried in the
 * coefficients as Sqrt[K (x-x0)]/Sqrt[x-x0] (family_a_radical), which is
 * exact in every direction of approach and composes under other heads as it
 * stands.  Family B handlers operate in one of two modes, selected by
 * ctx->allow_branch_wrap:
 *   - Wrap mode (top-level call from do_series_single): stashes the additive
 *     constant and log coefficient into ctx->pending_* (discriminator 1),
 *     returns a SeriesObj with coef[0] = 0. The outermost epilogue builds
 *       Plus[add_const, log_coef*Log[x-x0], SeriesData[...]]
 *     around the returned SeriesData; the branch jump is additive and folded
 *     into add_const (family_b_assemble).
 *   - Inline mode (composed under another head): returns a SeriesObj with
 *     coef[0] = add_const + log_coef*Log[x-x0], the same branch correction
 *     included, so callers like so_apply_sin compose against the full value.
 * ========================================================================== */

/* Build the imaginary unit times an integer sign: Complex[0, sign]. */
static Expr* make_imag_unit_signed(int sign) {
    Expr* args[2] = { expr_new_integer(0), expr_new_integer(sign) };
    return expr_new_function(mk_symbol("Complex"), args, 2);
}

/* True iff e is structurally equal to sign * I (i.e. Complex[0, sign]
 * after canonicalisation). */
static bool is_imag_unit(Expr* e, int sign) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL) return false;
    if (e->data.function.head->data.symbol.name != SYM_Complex) return false;
    if (e->data.function.arg_count != 2) return false;
    Expr* re = e->data.function.args[0];
    Expr* im = e->data.function.args[1];
    if (!is_lit_zero(re)) return false;
    return im->type == EXPR_INTEGER && im->data.integer == sign;
}

/* Detect that the constant term of `inner` is ±I and return that sign.
 * Returns 0 if not a clean ±I literal. Mirror of so_branch_point_sign. */
static int so_branch_point_imag_sign(SeriesObj* inner) {
    SeriesObj* t = so_copy_trimmed(inner);
    int result = 0;
    if (t->nmin == 0 && t->coef_count >= 1) {
        Expr* c = t->coefs[0];
        if (is_imag_unit(c, 1))       result = 1;
        else if (is_imag_unit(c, -1)) result = -1;
    }
    so_free(t);
    return result;
}

/* Build x - x0 as a (simplified) Expr (caller owns). */
static Expr* build_x_minus_x0(Expr* x, Expr* x0) {
    if (is_lit_zero(x0)) return expr_copy(x);
    Expr* neg = simp(mk_times(expr_new_integer(-1), expr_copy(x0)));
    return simp(mk_plus(expr_copy(x), neg));
}

/* Build `factor * Log[x - x0]` as a (simplified) Expr (caller owns). */
static Expr* build_log_term(Expr* factor, Expr* x, Expr* x0) {
    Expr* base = build_x_minus_x0(x, x0);
    Expr* log_e = simp(mk_fn1("Log", base));
    return simp(mk_times(expr_copy(factor), log_e));
}

/* Stash branch-wrapper metadata onto ctx. Takes ownership of all three
 * Expr arguments (any of which may be NULL). Frees any previous stash. */
static void ctx_set_branch_meta(SeriesCtx* ctx,
                                Expr* add_const,
                                Expr* log_coef,
                                Expr* discriminator) {
    if (ctx->pending_add_const)     expr_free(ctx->pending_add_const);
    if (ctx->pending_log_coef)      expr_free(ctx->pending_log_coef);
    if (ctx->pending_discriminator) expr_free(ctx->pending_discriminator);
    ctx->pending_add_const     = add_const;
    ctx->pending_log_coef      = log_coef;
    ctx->pending_discriminator = discriminator;
}

/* Recursive series_expand call that does NOT inherit the parent's
 * allow_branch_wrap. Used by composition paths (Plus, Times, Power, Log,
 * elementary-head inner argument expansion) so that a nested branch-point
 * case is silently produced as a constant-inside SeriesObj (composition-
 * friendly) rather than corrupting the outer wrap state. */
static Expr* try_series_bessely_at_zero(Expr* f, Expr* x, int64_t n);

/* ----------------------------------------------------------------------------
 * Subexpression memo
 *
 * One expansion meets the same subexpression many times: Series[g[f[x]], ...]
 * with g a sum of twelve compositions expands the inner f twelve times, and
 * Tan[u] expands u for both its Sin and its Cos.  At high orders each repeat
 * is the dominant cost, so the nested expansions (series_expand_nested, where
 * no branch wrapper can be parked in the context) are memoised by
 * (expression, x, x0, internal order, target order, side, assumptions) for
 * the lifetime of one do_series_single_dense call: so_memo_push installs a
 * fresh table and so_memo_pop restores the caller's, so a nested Series
 * (a coefficient that is itself expanded) neither sees nor clobbers it.
 * Only completed expansions are stored -- never a NULL, and never one that
 * raised an overflow or abort flag -- so a hit is exactly what a recomputation
 * would return.  The table is an open-addressing hash on expr_hash, doubled
 * at half load; its entries share coefficients by reference.
 * -------------------------------------------------------------------------- */
typedef struct {
    Expr* e;                 /* owned reference */
    uint64_t h;
    Expr* x;                 /* borrowed: compared by pointer */
    Expr* x0;                /* owned reference */
    int64_t order, target;
    int tsign;
    const AssumeCtx* assume;
    SeriesObj* s;            /* owned */
} SoMemoEntry;

typedef struct {
    SoMemoEntry* tab;
    size_t cap, n;
} SoMemo;

static SoMemo* g_so_memo = NULL;

static SoMemo* so_memo_push(void) {
    SoMemo* saved = g_so_memo;
    g_so_memo = calloc(1, sizeof(SoMemo));
    return saved;
}

static void so_memo_pop(SoMemo* saved) {
    SoMemo* m = g_so_memo;
    if (m) {
        for (size_t i = 0; i < m->cap; i++) {
            SoMemoEntry* q = &m->tab[i];
            if (!q->e) continue;
            expr_free(q->e);
            expr_free(q->x0);
            so_free(q->s);
        }
        free(m->tab);
        free(m);
    }
    g_so_memo = saved;
}

static SoMemoEntry* so_memo_slot(SoMemo* m, Expr* e, uint64_t h, const SeriesCtx* ctx) {
    size_t mask = m->cap - 1;
    for (size_t k = (size_t)h & mask; ; k = (k + 1) & mask) {
        SoMemoEntry* q = &m->tab[k];
        if (!q->e) return q;
        if (q->h == h && q->x == ctx->x && q->order == ctx->order &&
            q->target == ctx->target_order && q->tsign == ctx->tsign &&
            q->assume == ctx->assume && expr_eq(q->x0, ctx->x0) && expr_eq(q->e, e))
            return q;
    }
}

static void so_memo_store(SoMemo* m, Expr* e, uint64_t h, const SeriesCtx* ctx, const SeriesObj* s) {
    if (2 * (m->n + 1) > m->cap) {
        size_t nc = m->cap ? 2 * m->cap : 64;
        SoMemoEntry* nt = calloc(nc, sizeof(SoMemoEntry));
        if (!nt) return;
        SoMemoEntry* old = m->tab;
        size_t oc = m->cap;
        m->tab = nt; m->cap = nc;
        for (size_t i = 0; i < oc; i++) {
            if (!old[i].e) continue;
            size_t k = (size_t)old[i].h & (nc - 1);
            while (nt[k].e) k = (k + 1) & (nc - 1);
            nt[k] = old[i];
        }
        free(old);
    }
    SoMemoEntry* q = so_memo_slot(m, e, h, ctx);
    if (q->e) return;                         /* already there */
    q->e = expr_copy(e);
    q->h = h;
    q->x = ctx->x;
    q->x0 = expr_copy(ctx->x0);
    q->order = ctx->order;
    q->target = ctx->target_order;
    q->tsign = ctx->tsign;
    q->assume = ctx->assume;
    q->s = so_copy(s);
    m->n++;
}

static SeriesObj* series_expand_nested(Expr* e, SeriesCtx* ctx) {
    bool saved = ctx->allow_branch_wrap;
    ctx->allow_branch_wrap = false;
    SoMemo* m = g_so_memo;
    bool memo = m && e->type == EXPR_FUNCTION && !g_so_overflow &&
                !ctx->pending_add_const && !ctx->pending_log_coef &&
                !ctx->pending_discriminator && !expr_free_of(e, ctx->x);
    uint64_t h = 0;
    if (memo) {
        h = expr_hash(e);
        if (m->cap) {
            SoMemoEntry* q = so_memo_slot(m, e, h, ctx);
            if (q->e) { ctx->allow_branch_wrap = saved; return so_copy(q->s); }
        }
    }
    int vanished_before = g_so_vanished;
    SeriesObj* r = series_expand(e, ctx);
    if (!r && !vanished_before && g_so_vanished && !g_so_vanish_node)
        g_so_vanish_node = expr_copy(e);      /* the deepest node that vanished */
    if (memo && r && !g_so_overflow && !ctx->pending_add_const && !ctx->pending_log_coef &&
        !ctx->pending_discriminator)
        so_memo_store(m, e, h, ctx, r);
    ctx->allow_branch_wrap = saved;
    return r;
}

/* Pre-flight check shared by all new branch-point handlers: `inner` must
 * decompose exactly as `sign_c*branch_val + q*w`, with all higher
 * coefficients zero. Returns true and yields q (caller owns) on success.
 * `branch_val` is either Integer 1 (real branch) or Complex[0, 1] (imag).
 * `inner` is consumed only for inspection; the original is left intact. */
static bool branch_check_linear_inner(SeriesObj* inner, int sign_c,
                                      bool at_imag, Expr** q_out) {
    *q_out = NULL;
    SeriesObj* t = so_copy_trimmed(inner);
    bool ok = (t->nmin == 0 && t->coef_count >= 2);
    if (ok) {
        Expr* c = t->coefs[0];
        if (at_imag) ok = is_imag_unit(c, sign_c);
        else         ok = (c->type == EXPR_INTEGER && c->data.integer == sign_c);
    }
    if (ok) {
        for (size_t i = 2; i < t->coef_count; i++) {
            if (!is_lit_zero(t->coefs[i])) { ok = false; break; }
        }
    }
    if (ok) *q_out = expr_copy(t->coefs[1]);
    so_free(t);
    if (ok && is_lit_zero(*q_out)) { expr_free(*q_out); *q_out = NULL; return false; }
    return ok;
}

/* Allocate a Puiseux SeriesObj for a Family A handler. nmin = 0, den = 2,
 * coef[0] = 0 (caller fills puiseux coefs at coef[1], coef[3], ...). */
static SeriesObj* family_a_alloc(SeriesCtx* ctx, int64_t user_order) {
    int64_t new_order = (user_order + 1) * 2;
    if (new_order < 2) new_order = 2;
    return so_alloc(ctx->x, ctx->x0, 0, new_order, 2);
}

/* Allocate a regular SeriesObj for a Family B handler. nmin = 0, den = 1,
 * coef[0] = 0 (caller fills regular coefs at coef[1], coef[2], ...). */
static SeriesObj* family_b_alloc(SeriesCtx* ctx, int64_t user_order) {
    int64_t new_order = user_order + 1;
    if (new_order < 1) new_order = 1;
    return so_alloc(ctx->x, ctx->x0, 0, new_order, 1);
}

/* ----------------------------------------------------------------------------
 * Family A — Puiseux at branch points
 * ---------------------------------------------------------------------------- */

/* Is every coefficient of s a real number (zero included)?  Literal
 * integers / rationals / reals are read structurally; anything else is
 * settled by its N value, and a symbolic coefficient answers false. */
static bool so_coefs_real_numbers(const SeriesObj* s) {
    for (size_t i = 0; i < s->coef_count; i++) {
        Expr* c = s->coefs[i];
        if (c->type == EXPR_INTEGER || c->type == EXPR_REAL || c->type == EXPR_BIGINT ||
            is_lit_zero(c))
            continue;
        if (c->type == EXPR_FUNCTION && c->data.function.head->type == EXPR_SYMBOL &&
            c->data.function.head->data.symbol.name == SYM_Rational)
            continue;
        if (so_real_number_sign(c) == 0) return false;
    }
    return true;
}

/* The factor F(z) = Sqrt[z - 1]/Sqrt[1 - z] of the identity
 *
 *     ArcCosh[z] = Sqrt[z - 1]/Sqrt[1 - z] ArcCos[z],
 *
 * which holds for every complex z (both sides are analytic off the real ray
 * z < 1 and agree for z > 1; on the ray F = I and ArcCosh[z] = I ArcCos[z]).
 * Near a point z0 < 1 of the real axis F is +I on and above the axis and -I
 * below it: constant on each side, so it is carried as a coefficient.  When
 * the series variable is real (tsign != 0) and z(x) has real coefficients,
 * z stays on the real axis and F is the constant I.  z is borrowed; zs is
 * z's series. Owned result. */
static Expr* arccosh_branch_factor(Expr* z, const SeriesObj* zs, const SeriesCtx* ctx) {
    if (ctx->tsign != 0 && so_coefs_real_numbers(zs)) return make_imag_unit_signed(1);
    Expr* zm1 = simp(mk_plus(expr_copy(z), expr_new_integer(-1)));
    Expr* omz = simp(mk_plus(expr_new_integer(1), mk_times(expr_new_integer(-1), expr_copy(z))));
    return simp(mk_times(mk_power(zm1, make_rational(1, 2)),
                         mk_power(omz, make_rational(-1, 2))));
}

/* ArcSinh at the branch points sign_c I of a linear inner sign_c I + q w.
 * ArcSinh[z] = -I ArcSin[I z] for every z (the cuts |Im z| > 1, Re z = 0
 * map onto ArcSin's |Re| > 1, Im = 0, and both sides agree near 0), and
 * I z = -sign_c + (I q) w is an ArcSin branch point, so
 *
 *     ArcSinh[sign_c I + q w] = -I family_a_arccos_core(-sign_c, I q),
 *
 * whose radical Sqrt[2 sign_c I q w] has its cut on ArcSinh's own cut. */
static SeriesObj* so_apply_arcsinh_branch_point(SeriesObj* inner, int sign_c,
                                                int64_t user_order,
                                                SeriesCtx* ctx) {
    Expr* q;
    if (!branch_check_linear_inner(inner, sign_c, /*at_imag=*/true, &q)) return NULL;
    Expr* iq = simp(mk_times(make_imag_unit_signed(1), q));
    SeriesObj* as = family_a_arccos_core(-sign_c, iq, /*is_arcsin=*/true, user_order, ctx);
    expr_free(iq);
    Expr* mi = make_imag_unit_signed(-1);
    SeriesObj* r = so_scalar_mul(mi, as);
    expr_free(mi);
    so_free(as);
    return r;
}

/* ArcCosh at the branch points sign_c = +-1 of a linear inner sign_c + q w.
 *
 *   sign_c = +1:  ArcCosh[1 + u] = 2 ArcSinh[Sqrt[u/2]] for every u: ArcSinh
 *                 is odd, so the right side is Sqrt[u/2] times a series in
 *                 u, and the cut u < 0 of the radical is ArcCosh's own cut
 *                 (-Infinity, 1).  Radical Sqrt[(q/2) w] (family_a_radical).
 *   sign_c = -1:  ArcCosh[z] = F(z) ArcCos[z] (arccosh_branch_factor) with
 *                 ArcCos at its branch point -1.  ArcCosh is cut along the
 *                 whole real line through -1 (the ray z < -1 and the segment
 *                 (-1, 1) alike), so no single radical can carry it: the
 *                 value is I (Pi - Sqrt[2 q w] ...) on and above the axis and
 *                 -I (Pi - Sqrt[2 q w] ...) below it.  The former
 *                 I Pi - ArcCosh[1 - u] used +I Pi on both sides. */
static SeriesObj* so_apply_arccosh_branch_point(SeriesObj* inner, int sign_c,
                                                int64_t user_order,
                                                SeriesCtx* ctx) {
    Expr* q;
    if (!branch_check_linear_inner(inner, sign_c, /*at_imag=*/false, &q)) return NULL;

    if (sign_c == -1) {
        SeriesObj* ac = family_a_arccos_core(-1, q, /*is_arcsin=*/false, user_order, ctx);
        Expr* z = simp(mk_plus(expr_new_integer(-1),
                               mk_times(expr_copy(q), build_x_minus_x0(ctx->x, ctx->x0))));
        Expr* F = arccosh_branch_factor(z, inner, ctx);
        expr_free(z);
        SeriesObj* r = so_scalar_mul(F, ac);
        expr_free(F); so_free(ac); expr_free(q);
        return r;
    }

    SeriesObj* r = family_a_alloc(ctx, user_order);
    int64_t max_k = (r->order - 1) / 2;
    size_t N = (size_t)(2 * max_k + 2);
    if (N < 2) N = 2;
    Expr** kc = kernel_coefs("ArcSinh", N);

    /* 2 ArcSinh[Sqrt[base w]] = 2 Sqrt[base w] sum_k a_{2k+1} base^k w^k,
     * base = q/2, a_j the ArcSinh kernel coefficients. */
    Expr* base = simp(mk_times(make_rational(1, 2), expr_copy(q)));
    Expr* prefactor = simp(mk_times(expr_new_integer(2), family_a_radical(base, ctx)));

    Expr* base_pow = expr_new_integer(1);
    for (int64_t k = 0; k <= max_k; k++) {
        size_t idx_in_r = (size_t)(2*k + 1);
        if (idx_in_r >= r->coef_count) break;
        Expr* ker = (2*(size_t)k + 1 < N) ? kc[2*k + 1] : expr_new_integer(0);
        Expr* coef = simp(mk_times(expr_copy(prefactor),
                          simp(mk_times(expr_copy(ker), expr_copy(base_pow)))));
        so_set_coef(r, idx_in_r, coef);
        Expr* next = simp(mk_times(base_pow, expr_copy(base)));
        base_pow = next;
    }
    expr_free(base_pow);
    expr_free(base);
    expr_free(prefactor);
    expr_free(q);
    kernel_coefs_free(kc, N);
    /* ArcCosh[1] = 0: coef[0] stays 0. */
    return r;
}

/* ----------------------------------------------------------------------------
 * Family B — Logarithmic at branch points
 *
 * Each function is rewritten near its branch point in the form
 *     H[x0 + u] = add_const + log_coef * Log[u] + (factor) * Log[1 ± k*u]
 * where the final Log[1 ± k*u] is expanded by the Log1p kernel. The first
 * two terms become the add_const / log_coef metadata; the last becomes the
 * regular power-series part with coef[0] = 0 by construction.
 * ---------------------------------------------------------------------------- */

/* Compose `factor * Log[1 + alpha*u]` as a regular power series in u
 * (truncated to user_order). u corresponds to (x - x0) with den = 1.
 * alpha can be any Expr (Integer, Complex, etc.) free of u.
 *
 * Returns a SeriesObj with nmin = 0, den = 1, coef[0] = 0, coef[k>=1] =
 * factor * (-1)^(k+1) * alpha^k / k. */
static SeriesObj* family_b_build_log1p_part(SeriesCtx* ctx, int64_t user_order,
                                            Expr* factor, Expr* alpha) {
    SeriesObj* r = family_b_alloc(ctx, user_order);
    Expr* alpha_pow = expr_new_integer(1);  /* alpha^0 */
    for (int64_t k = 1; k < r->order; k++) {
        Expr* next = simp(mk_times(alpha_pow, expr_copy(alpha)));
        alpha_pow = next;
        /* coef = factor * (-1)^(k+1) * alpha^k / k */
        int64_t sign = (k & 1) ? 1 : -1;
        Expr* sk = simp(mk_times(expr_new_integer(sign), expr_copy(alpha_pow)));
        Expr* over_k = simp(mk_times(sk, make_rational(1, k)));
        Expr* coef = simp(mk_times(expr_copy(factor), over_k));
        so_set_coef(r, (size_t)k, coef);
    }
    expr_free(alpha_pow);
    return r;
}

/* Family B in one place.  Near its branch point each head is, EXACTLY (the
 * principal-Log definitions the numeric kernels and the reference use, cuts
 * included -- ArcTanh[2.] = 0.549 - I Pi/2):
 *
 *   H[x0 + u] = base + L Log[X u] + reg_factor Log[1 + reg_alpha u],
 *
 * with u = q t, t = x - x0 (q the linear coefficient of the inner series):
 *
 *   ArcTanh[ 1 + u] = (Log[2 + u] - Log[-u])/2      base  Log2/2, L -1/2, X -1
 *   ArcTanh[-1 + u] = (Log[u] - Log[2 - u])/2       base -Log2/2, L  1/2, X  1
 *   ArcCoth[ 1 + u] = (Log[2 + u] - Log[u])/2       base  Log2/2, L -1/2, X  1
 *   ArcCoth[-1 + u] = (Log[-u] - Log[2 - u])/2      base -Log2/2, L  1/2, X -1
 *   ArcTan[ I + u]  = I/2 (Log[2 - I u] - Log[I u]) base I Log2/2, L -I/2, X I
 *   ArcTan[-I + u]  = I/2 (Log[-I u] - Log[2 + I u]) base -I Log2/2, L I/2, X -I
 *   ArcCot[ I + u]  = ArcTan[1/(I + u)] = I/2 (Log[-I u] - Log[2 - I u])
 *                                                   base -I Log2/2, L I/2, X -I
 *   ArcCot[-I + u]  = I/2 (Log[2 + I u] - Log[I u]) base I Log2/2, L -I/2, X I
 *
 * The singular log splits as Log[X q t] = Log[s X q] + Log[t] - Log[s] for a
 * real t of known sign s (ctx->tsign; +1 when unknown, the reference's
 * t > 0 sheet), so the constant is base + L (Log[s X q] - Log[s]).  The q
 * factor used to be dropped (ArcTanh[1 + 2 I t] lost -Log[2 I]/2, which made
 * Integrate[Log[t]/(1 + t^2)^2, {t, 0, 1}] off by Pi/4), and three of the q = 1
 * constants sat on the wrong sheet (ArcTanh at 1: +I Pi/2; ArcTan / ArcCot at
 * -I: -3 Pi/4 / 5 Pi/4).
 *
 * At the top level with the side unknown the series also carries the exact
 * branch correction for an arbitrary direction of approach, additively as the
 * reference writes it: Log[W t] - Log[W] - Log[t] = 2 Pi I K with
 * K = -Ceiling[(Arg[W] + Arg[t] - Pi)/(2 Pi)], W = X q.  (A multiplicative
 * (-1)^Floor[...] factor on the regular part, which this replaces, cannot
 * represent a jump of the constant.)  Composed (inline) expansions carry the
 * same correction in coef[0].  Takes ownership of base, L, X, q, reg_factor,
 * reg_alpha. */
static SeriesObj* family_b_assemble(SeriesCtx* ctx, int64_t user_order,
                                    Expr* base, Expr* L, Expr* X, Expr* q,
                                    Expr* reg_factor, Expr* reg_alpha) {
    SeriesObj* r = family_b_build_log1p_part(ctx, user_order, reg_factor, reg_alpha);
    expr_free(reg_factor); expr_free(reg_alpha);
    int s = ctx->tsign < 0 ? -1 : 1;
    Expr* W = simp(mk_times(X, q));
    Expr* c = simp(mk_plus(base,
                  simp(mk_times(expr_copy(L),
                       simp(mk_fn1("Log", simp(mk_times(expr_new_integer(s),
                                                        expr_copy(W)))))))));
    if (s < 0)      /* - L Log[-1] = - L I Pi */
        c = simp(mk_plus(c, simp(mk_times(expr_new_integer(-1),
                 simp(mk_times(expr_copy(L),
                      simp(mk_times(make_imag_unit_signed(1), mk_symbol("Pi")))))))));
    /* Collect the constant: L Log[-2] is L (I Pi + Log[2]), left undistributed
     * by evaluation, and its Log[2] cancels against base. */
    c = simp(mk_fn1("Expand", c));
    /* The branch correction is locally constant (a Ceiling of Args), so a
     * composed (inline) expansion carries it in coef[0] exactly as the
     * top-level one carries it in the additive constant: without it the
     * inline expansion sat on the t > 0 sheet, and 2 ArcTanh[x] at x = 1 was
     * off by 2 Pi I for x < 1. */
    if (ctx->tsign == 0) {
        Expr* sarg = mk_plus(mk_plus(mk_fn1("Arg", expr_copy(W)),
                                     mk_fn1("Arg", build_x_minus_x0(ctx->x, ctx->x0))),
                             mk_times(expr_new_integer(-1), mk_symbol("Pi")));
        Expr* ratio = mk_times(sarg, mk_power(mk_times(expr_new_integer(2),
                                                       mk_symbol("Pi")),
                                              expr_new_integer(-1)));
        Expr* K = mk_times(expr_new_integer(-1), mk_fn1("Ceiling", ratio));
        Expr* corr = mk_times(mk_times(expr_new_integer(2),
                                       mk_times(make_imag_unit_signed(1), mk_symbol("Pi"))),
                              mk_times(expr_copy(L), K));
        c = simp(mk_plus(c, simp(corr)));
    }
    expr_free(W);
    if (ctx->allow_branch_wrap) {
        ctx_set_branch_meta(ctx, c, L, expr_new_integer(1));
        return r;
    }
    /* Inline mode: coef[0] gets c + L * Log[x - x0]. */
    Expr* combined = simp(mk_plus(c, build_log_term(L, ctx->x, ctx->x0)));
    expr_free(L);
    if (r->coef_count > 0) so_set_coef(r, 0, combined);
    else                   expr_free(combined);
    return r;
}

static Expr* family_b_half_log2(int sign, bool imag) {
    Expr* h = simp(mk_times(make_rational(sign, 2), simp(mk_fn1("Log", expr_new_integer(2)))));
    return imag ? simp(mk_times(make_imag_unit_signed(1), h)) : h;
}

static Expr* family_b_unit(int sign, bool imag) {
    return imag ? make_imag_unit_signed(sign) : expr_new_integer(sign);
}

/* ArcTanh / ArcCoth at sign_c = +-1 (see family_b_assemble). */
static SeriesObj* so_apply_arctanh_branch_point(SeriesObj* inner, int sign_c,
                                                int64_t user_order,
                                                SeriesCtx* ctx) {
    Expr* q;
    if (!branch_check_linear_inner(inner, sign_c, /*at_imag=*/false, &q)) return NULL;
    /* +1: 1/2 Log[1 + q t/2];  -1: -1/2 Log[1 - q t/2]. */
    Expr* reg_factor = make_rational(sign_c, 2);
    Expr* reg_alpha  = simp(mk_times(make_rational(sign_c, 2), expr_copy(q)));
    return family_b_assemble(ctx, user_order, family_b_half_log2(sign_c, false),
                             make_rational(-sign_c, 2), family_b_unit(-sign_c, false),
                             q, reg_factor, reg_alpha);
}

static SeriesObj* so_apply_arccoth_branch_point(SeriesObj* inner, int sign_c,
                                                int64_t user_order,
                                                SeriesCtx* ctx) {
    Expr* q;
    if (!branch_check_linear_inner(inner, sign_c, /*at_imag=*/false, &q)) return NULL;
    Expr* reg_factor = make_rational(sign_c, 2);
    Expr* reg_alpha  = simp(mk_times(make_rational(sign_c, 2), expr_copy(q)));
    return family_b_assemble(ctx, user_order, family_b_half_log2(sign_c, false),
                             make_rational(-sign_c, 2), family_b_unit(sign_c, false),
                             q, reg_factor, reg_alpha);
}

/* ArcTan / ArcCot at sign_c I (see family_b_assemble). */
static SeriesObj* so_apply_arctan_branch_point(SeriesObj* inner, int sign_c,
                                               int64_t user_order,
                                               SeriesCtx* ctx) {
    Expr* q;
    if (!branch_check_linear_inner(inner, sign_c, /*at_imag=*/true, &q)) return NULL;
    /* +I: I/2 Log[1 - I q t/2];  -I: -I/2 Log[1 + I q t/2]. */
    Expr* reg_factor = simp(mk_times(make_rational(sign_c, 2), make_imag_unit_signed(1)));
    Expr* reg_alpha  = simp(mk_times(make_rational(1, 2),
                                     simp(mk_times(make_imag_unit_signed(-sign_c),
                                                   expr_copy(q)))));
    Expr* L = simp(mk_times(make_rational(-sign_c, 2), make_imag_unit_signed(1)));
    return family_b_assemble(ctx, user_order, family_b_half_log2(sign_c, true),
                             L, family_b_unit(sign_c, true), q, reg_factor, reg_alpha);
}

static SeriesObj* so_apply_arccot_branch_point(SeriesObj* inner, int sign_c,
                                               int64_t user_order,
                                               SeriesCtx* ctx) {
    Expr* q;
    if (!branch_check_linear_inner(inner, sign_c, /*at_imag=*/true, &q)) return NULL;
    /* +I: -I/2 Log[1 - I q t/2];  -I: I/2 Log[1 + I q t/2]. */
    Expr* reg_factor = simp(mk_times(make_rational(-sign_c, 2), make_imag_unit_signed(1)));
    Expr* reg_alpha  = simp(mk_times(make_rational(1, 2),
                                     simp(mk_times(make_imag_unit_signed(-sign_c),
                                                   expr_copy(q)))));
    Expr* L = simp(mk_times(make_rational(sign_c, 2), make_imag_unit_signed(1)));
    return family_b_assemble(ctx, user_order, family_b_half_log2(-sign_c, true),
                             L, family_b_unit(-sign_c, true), q, reg_factor, reg_alpha);
}

/* Apply ArcCos[s] = Pi/2 - ArcSin[s]. Requires ArcSin expansion at s(x0). */
static SeriesObj* so_apply_arccos(SeriesObj* s) {
    SeriesObj* as = so_apply_kernel_at_zero("ArcSin", s);
    if (!as) return NULL;
    /* Negate and add Pi/2 constant. */
    SeriesObj* neg = so_neg(as);
    so_free(as);
    Expr* halfpi = simp(mk_times(make_rational(1, 2), mk_symbol("Pi")));
    SeriesObj* k = so_from_constant(halfpi, neg->x, neg->x0, neg->order, neg->den);
    expr_free(halfpi);
    SeriesObj* r = so_add(k, neg);
    so_free(k); so_free(neg);
    return r;
}

/* Apply ArcCot[s] = Pi/2 - ArcTan[s]. */
/* The half-Pi constant of ArcCot[v] / ArcCoth[v] (equivalently ArcTan[1/v] /
 * ArcTanh[1/v]) for a VANISHING series v ~ lead t^r, t = x - x0, r > 0:
 *
 *   ArcCot[v]  = (Pi/2) v Sqrt[v^-2]    - ArcTan[v]    ((Pi/2) Sign[v] on reals)
 *   ArcCoth[v] = -(Pi/2) v Sqrt[-v^-2]  + ArcTanh[v]   (-(I Pi/2) Sign[v])
 *
 * The constant depends on the sign of the WHOLE leading monomial, not just
 * lead: ArcTan[1/x] is Pi/2 for x > 0 and -Pi/2 for x < 0. It used to be read
 * off lead alone (ArcTan: +Pi/2 unless lead < 0; ArcTanh/ArcCoth: +I Pi/2
 * always -- wrong for x > 0, where ArcTanh[1000.] = 0.001 - I Pi/2). Now:
 *   - the side is known (ctx->tsign, +1 at the +Infinity remap) or irrelevant
 *     (r an even integer): t -> +-1 and the sign of lead (t)^r is read off --
 *     numerically, or by the assumptions for a symbolic lead;
 *   - otherwise the reference system's symbolic form above, with v = lead t^r.
 * Returns an owned constant. */
static Expr* so_half_pi_branch_const(SeriesObj* v, bool hyperbolic,
                                     const SeriesCtx* ctx) {
    Expr* lead = NULL;
    int64_t k = 0;
    for (size_t i = 0; i < v->coef_count; i++)
        if (!is_lit_zero(v->coefs[i])) { lead = v->coefs[i]; k = (int64_t)i; break; }
    Expr* half_pi = simp(mk_times(make_rational(hyperbolic ? -1 : 1, 2), mk_symbol("Pi")));
    if (!lead) return half_pi;              /* degenerate: legacy +Pi/2 shape */
    int64_t num = v->nmin + k, den = v->den;
    int64_t g = gcd_i64(abs_i64(num), den);
    num /= g; den /= g;
    bool even = (den == 1) && (num % 2 == 0);
    int tsign = ctx ? ctx->tsign : 1;
    if (even && tsign == 0) tsign = 1;
    Expr* r = (den == 1) ? expr_new_integer(num) : make_rational(num, den);
    Expr* T = tsign ? expr_new_integer(tsign)
                    : series_build_xmx0(v->x, v->x0);
    Expr* M = simp(mk_times(expr_copy(lead),
                            mk_power(expr_copy(T), expr_copy(r))));   /* v's monomial */
    int sg = 0;
    if (tsign) sg = series_real_sign(M, ctx ? ctx->assume : NULL);
    Expr* phase;
    if (sg != 0) {
        /* v M^-1... on reals: Sign[M] (circular), I Sign[M] (hyperbolic). */
        phase = hyperbolic ? simp(mk_times(expr_new_integer(sg),
                                 expr_new_function(mk_symbol("Complex"),
                                     (Expr*[]){ expr_new_integer(0), expr_new_integer(1) }, 2)))
                           : expr_new_integer(sg);
    } else {
        /* A real-number lead of known sign s factors out of the radical:
         * M Sqrt[(+-) M^-2] = s t^r Sqrt[(+-) t^-2r]  (the reference's
         * -(Pi/2) w Sqrt[w^-2] for ArcTan[1/((1 - Sqrt[3]) w)]). */
        int ls = so_real_number_sign(lead);
        Expr* base = ls ? simp(mk_power(expr_copy(T), expr_copy(r))) : expr_copy(M);
        Expr* inv2 = mk_power(expr_copy(base), expr_new_integer(-2));
        if (hyperbolic) inv2 = mk_times(expr_new_integer(-1), inv2);
        phase = simp(mk_times(mk_times(expr_new_integer(ls ? ls : 1), base),
                              mk_fn1("Sqrt", inv2)));
        /* A nonzero numeric M (a complex lead on the real line) makes
         * M Sqrt[M^-2] exactly +-1 and M Sqrt[-M^-2] exactly +-I: read the
         * sign off and drop the unreduced radical. */
        if (expr_is_numeric_quantity(phase)) {
            Expr* re = hyperbolic ? simp(mk_times(make_imag_unit_signed(-1), expr_copy(phase)))
                                  : expr_copy(phase);
            int ps = so_real_number_sign(re);
            expr_free(re);
            if (ps != 0) {
                expr_free(phase);
                phase = hyperbolic ? make_imag_unit_signed(ps) : expr_new_integer(ps);
            }
        }
    }
    expr_free(M); expr_free(T); expr_free(r);
    return simp(mk_times(half_pi, phase));
}

/* ArcCot[s] = C - ArcTan[s] for a vanishing s, C from so_half_pi_branch_const
 * (also ArcTan[1/s]). */
static SeriesObj* so_apply_arccot(SeriesObj* s, const SeriesCtx* ctx) {
    SeriesObj* at = so_apply_kernel_at_zero("ArcTan", s);
    if (!at) return NULL;
    SeriesObj* neg = so_neg(at);
    so_free(at);
    Expr* c = so_half_pi_branch_const(s, false, ctx);
    SeriesObj* k = so_from_constant(c, neg->x, neg->x0, neg->order, neg->den);
    expr_free(c);
    SeriesObj* r = so_add(k, neg);
    so_free(k); so_free(neg);
    return r;
}

/* ArcCoth[s] = C + ArcTanh[s] for a vanishing s, C from so_half_pi_branch_const
 * (also ArcTanh[1/s]). */
static SeriesObj* so_apply_arccoth(SeriesObj* s, const SeriesCtx* ctx) {
    SeriesObj* at = so_apply_kernel_at_zero("ArcTanh", s);
    if (!at) return NULL;
    Expr* c = so_half_pi_branch_const(s, true, ctx);
    SeriesObj* k = so_from_constant(c, at->x, at->x0, at->order, at->den);
    expr_free(c);
    SeriesObj* r = so_add(k, at);
    so_free(k); so_free(at);
    return r;
}

/* True iff e contains a SeriesData node anywhere. */
static bool so_expr_has_seriesdata(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_SeriesData) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (so_expr_has_seriesdata(e->data.function.args[i])) return true;
    return false;
}

/* ArcCosh[s] for s(x0) = 0, from ArcCosh[s] = F(s) ArcCos[s] with the
 * locally constant F = Sqrt[s - 1]/Sqrt[1 - s] (arccosh_branch_factor).
 * ArcCosh is cut along the real axis through 0, so I ArcCos[s] alone (the
 * former answer) is right only for Im s >= 0: ArcCosh[-I x] at real x > 0
 * is -I ArcCos[-I x].  arg is the expression of s (borrowed), used for F
 * as it stands -- exact in every direction -- unless it holds a SeriesData,
 * when s's own truncation stands in. */
static SeriesObj* so_apply_arccosh(SeriesObj* s, Expr* arg, const SeriesCtx* ctx) {
    SeriesObj* acs = so_apply_arccos(s);
    if (!acs) return NULL;
    Expr* z = so_expr_has_seriesdata(arg) ? simp(mk_fn1("Normal", so_to_expr(s)))
                                          : expr_copy(arg);
    Expr* F = arccosh_branch_factor(z, s, ctx);
    expr_free(z);
    SeriesObj* r = so_scalar_mul(F, acs);
    expr_free(F); so_free(acs);
    return r;
}

/* Sinh[c + u] = Sinh[c] Cosh[u] + Cosh[c] Sinh[u].
 * Cosh[c + u] = Cosh[c] Cosh[u] + Sinh[c] Sinh[u]. */
static SeriesObj* so_apply_sinh_or_cosh(SeriesObj* s, bool is_sinh) {
    Expr* c; SeriesObj* u;
    so_split_constant(s, &c, &u);
    if (u->nmin < 1) { expr_free(c); so_free(u); return NULL; }
    /* A constant with an r Log[x - x0] part makes Sinh[c], Cosh[c] powers of
     * x - x0 (Sinh[Log[x]] = (x - 1/x)/2), not coefficients: go through
     * (Exp[s] +- Exp[-s])/2, where so_apply_exp applies the powers. */
    {
        int64_t lp, lq;
        Expr* rest = so_peel_log_t(c, u->x, u->x0, &lp, &lq);
        expr_free(rest);
        if (lp != 0) {
            expr_free(c); so_free(u);
            SeriesObj* ep = so_apply_exp(s);
            SeriesObj* ms = so_neg(s);
            SeriesObj* em = so_apply_exp(ms);
            so_free(ms);
            SeriesObj* r = NULL;
            if (ep && em) {
                SeriesObj* comb = is_sinh ? so_sub(ep, em) : so_add(ep, em);
                Expr* half = make_rational(1, 2);
                r = so_scalar_mul(half, comb);
                expr_free(half); so_free(comb);
            }
            if (ep) so_free(ep);
            if (em) so_free(em);
            return r;
        }
    }
    int64_t N = (u->order - u->nmin) / (u->nmin > 0 ? u->nmin : 1) + 2;
    if (N < 2) N = 2;
    SeriesObj* su = so_elem_flint(SRP_SINH, u);
    SeriesObj* cu = su ? so_elem_flint(SRP_COSH, u) : NULL;
    if (!su || !cu) {
        if (su) so_free(su);
        Expr** ks = kernel_coefs("Sinh", (size_t)N);
        Expr** kc = kernel_coefs("Cosh", (size_t)N);
        su = so_compose_scalar_kernel(ks, (size_t)N, u);
        cu = so_compose_scalar_kernel(kc, (size_t)N, u);
        kernel_coefs_free(ks, (size_t)N);
        kernel_coefs_free(kc, (size_t)N);
    }
    Expr* sinc = simp(mk_fn1("Sinh", expr_copy(c)));
    Expr* cosc = simp(mk_fn1("Cosh", c));
    SeriesObj* t1, *t2;
    if (is_sinh) { t1 = so_scalar_mul(sinc, cu); t2 = so_scalar_mul(cosc, su); }
    else         { t1 = so_scalar_mul(cosc, cu); t2 = so_scalar_mul(sinc, su); }
    expr_free(sinc); expr_free(cosc); so_free(u); so_free(su); so_free(cu);
    SeriesObj* r = so_add(t1, t2);
    so_free(t1); so_free(t2);
    return r;
}

/* ----------------------------------------------------------------------------
 * series_expand: recursive descent
 * -------------------------------------------------------------------------- */

/* SeriesCtx fields (full documentation; struct defined near SeriesObj):
 *   x, x0        - expansion variable & point (borrowed)
 *   order        - padded internal order; composite series arithmetic
 *                  (so_inv, so_compose_scalar_kernel, ...) needs headroom
 *                  beyond the user-facing order to survive cancellations.
 *   target_order - user-facing order (unpadded). Independent-coef paths
 *                  like series_taylor_via_D use this so they don't compute
 *                  derivatives they'll just truncate away again --
 *                  D[f, x, k=13] for ArcTan[x] at x=2 takes ~12s, versus
 *                  ~0.01s for k=3.
 *
 * Branch-point wrapper machinery (Family B logarithmic branch points; the
 * Family A square-root ones carry their branch in the coefficients):
 *   allow_branch_wrap     - true at the outermost call from do_series_single,
 *                           false in any nested composition (Plus/Times/Power
 *                           args, elementary-head inner). series_expand_nested
 *                           does the save/restore.
 *   pending_add_const     - H[x0] plus the branch correction; populated by a
 *                           branch-point handler in wrap mode.
 *   pending_log_coef      - coefficient of Log[x - x0].
 *   pending_discriminator - a multiplicative factor on the series (1 for
 *                           Family B); NULL means no wrapper was emitted. The outermost
 *                           do_series_single inspects this to assemble
 *                             Plus[ add_const,
 *                                   Times[log_coef, Log[x-x0]],
 *                                   Times[discriminator, SeriesData[...]] ]
 */

/* Detect Infinity / ComplexInfinity / Indeterminate / DirectedInfinity
 * anywhere inside e. Used to bail out of naive Taylor before it spins. */
static bool has_infinity(Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        return (s == SYM_Infinity ||
                s == SYM_ComplexInfinity ||
                s == SYM_Indeterminate);
    }
    if (e->type == EXPR_FUNCTION) {
        if (e->data.function.head->type == EXPR_SYMBOL) {
            const char* h = e->data.function.head->data.symbol.name;
            if (h == SYM_DirectedInfinity ||
                h == SYM_Indeterminate) return true;
        }
        if (has_infinity(e->data.function.head)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (has_infinity(e->data.function.args[i])) return true;
        }
    }
    return false;
}

/* Naive Taylor via D[]: used for heads we don't recognise and for the
 * canonical Series[f[x], {x, a, n}] output shape. Computes coefficients
 * a_k = (D^k f at x0) / k! for k = 0..order-1.
 *
 * Bails out (returns NULL) if the evaluated f(x0) -- or any of its
 * derivatives -- is no Taylor coefficient (series_coef_unusable): it contains
 * Infinity, ComplexInfinity or Indeterminate (a singularity of f), a
 * Derivative of a non-analytic head, or a Bessel function of symbolic order
 * left unevaluated at 0.  It computes every term the expansion asks for:
 * there is no iteration cap (one used to stop it at 20 terms and so return
 * fewer terms than requested for every head without a kernel); a head whose
 * derivatives grow fast is slow at a high order, and the loop polls the
 * cooperative abort, so TimeConstrained bounds it. */

/* Does g (an expression in x) vanish at x0?  The probe mutes arithmetic
 * warnings: a pole in our substitution is not the user's. */
static bool series_vanishes_at(Expr* g, Expr* x, Expr* x0) {
    if (expr_free_of(g, x)) return false;
    arith_warnings_mute_push();
    Expr* v = eval_and_free(replace_all_of(g, x, x0));
    arith_warnings_mute_pop();
    bool z = is_lit_zero(v);
    expr_free(v);
    return z;
}

/* The difference a - b of two relation sides vanishes at x0. */
static bool series_sides_meet_at(Expr* a, Expr* b, Expr* x, Expr* x0) {
    Expr* d = mk_plus(expr_copy(a), mk_times(expr_new_integer(-1), expr_copy(b)));
    bool z = series_vanishes_at(d, x, x0);
    expr_free(d);
    return z;
}

/* Is a condition (of Piecewise / If / Which / Boole) on its boundary at x0,
 * i.e. do the two sides of one of its relations meet there? */
static bool series_condition_boundary_at(Expr* c, Expr* x, Expr* x0) {
    if (!c || c->type != EXPR_FUNCTION || expr_free_of(c, x)) return false;
    const char* h = c->data.function.head->type == EXPR_SYMBOL
                        ? c->data.function.head->data.symbol.name : NULL;
    size_t n = c->data.function.arg_count;
    if (h == SYM_Less || h == SYM_LessEqual || h == SYM_Greater ||
        h == SYM_GreaterEqual || h == SYM_Equal || h == SYM_Unequal) {
        for (size_t i = 0; i + 1 < n; i++)
            if (series_sides_meet_at(c->data.function.args[i],
                                     c->data.function.args[i + 1], x, x0)) return true;
        return false;
    }
    if (h == SYM_Inequality) {
        for (size_t i = 0; i + 2 < n; i += 2)
            if (series_sides_meet_at(c->data.function.args[i],
                                     c->data.function.args[i + 2], x, x0)) return true;
        return false;
    }
    /* Only a boolean combination of relations is a condition whose truth is
     * locally constant off the points where its sides meet.  Any other
     * x-dependent predicate -- Element[x, Integers], an undefined p[x] -- may
     * flip arbitrarily close to x0 (Boole[Element[x, Integers]] is 1 at x0 = 1
     * and 0 beside it), so it is reported as a boundary and the caller
     * declines instead of reading the branch off its value at x0. */
    if (h != SYM_And && h != SYM_Or && h != SYM_Not && h != SYM_Xor &&
        h != SYM_Nand && h != SYM_Nor && h != SYM_Implies && h != SYM_Equivalent)
        return true;
    for (size_t i = 0; i < n; i++)
        if (series_condition_boundary_at(c->data.function.args[i], x, x0)) return true;
    return false;
}

/* Is the value of g (an expression in x) at x0 an exact number of the lattice
 * where a step function jumps?  `half` selects the half-integers (the jumps of
 * Round), otherwise the integers (Floor, Ceiling, IntegerPart, FractionalPart);
 * `m`, when given, scales the lattice to the multiples of m (Mod, Quotient).
 * A value that does not evaluate to an exact number is no jump we can see. */
static bool series_on_jump_lattice(Expr* g, Expr* m, bool half, Expr* x, Expr* x0) {
    if (expr_free_of(g, x)) return false;
    Expr* q = expr_copy(g);
    if (m) q = mk_times(q, mk_power(expr_copy(m), expr_new_integer(-1)));
    if (half) q = mk_times(expr_new_integer(2), q);
    arith_warnings_mute_push();
    Expr* v = eval_and_free(replace_all_of(q, x, x0));
    arith_warnings_mute_pop();
    expr_free(q);
    bool on = false;
    if (v && v->type == EXPR_INTEGER)
        on = !half || (v->data.integer % 2 != 0);
    else if (v && v->type == EXPR_BIGINT)
        on = !half || mpz_odd_p(v->data.bigint);
    expr_free(v);
    return on;
}

/* True iff e switches branch AT x0: a Sign / UnitStep / HeavisideTheta / Ramp /
 * Arg argument vanishing there, a Max / Min whose arguments meet there, or a
 * Piecewise / If / Which / Boole condition on its boundary there.  There the
 * function has no Taylor series -- Piecewise[{{x, x > 0}}, 0] is x on one side
 * and 0 on the other -- yet Taylor-via-D evaluates every derivative AT x0,
 * where each branch head picks one value, and built a series from them:
 * Series[Piecewise[{{x, x > 0}}, 0], {x, 0, 3}] was O[x]^4.  Off its branch
 * points such a function is locally one branch, and Taylor-via-D is right.
 * A step function (Floor, Ceiling, Round, IntegerPart, FractionalPart, Mod,
 * Quotient) whose argument is on a jump at x0 switches there too.  Abs is not
 * listed: it is not analytic anywhere off the real line, so series_expand never
 * hands it to Taylor-via-D (see series_resolve_nonholomorphic). */
static bool series_branch_switch_at(Expr* e, Expr* x, Expr* x0) {
    if (!e || e->type != EXPR_FUNCTION || expr_free_of(e, x)) return false;
    const char* h = e->data.function.head->type == EXPR_SYMBOL
                        ? e->data.function.head->data.symbol.name : NULL;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Sign || h == SYM_UnitStep ||
        h == SYM_HeavisideTheta || h == SYM_Ramp || h == SYM_Arg) {
        for (size_t i = 0; i < n; i++)
            if (series_vanishes_at(e->data.function.args[i], x, x0)) return true;
    } else if ((h == SYM_Floor || h == SYM_Ceiling || h == SYM_IntegerPart ||
                h == SYM_FractionalPart || h == SYM_Round) && n == 1) {
        /* A step function whose argument sits on one of its jumps at x0:
         * If[Floor[x] < 1/2, 1, 2] is 1 just left of x = 1 and 2 at and right
         * of it, though neither side of the relation meets the other there. */
        if (series_on_jump_lattice(e->data.function.args[0], NULL, h == SYM_Round, x, x0))
            return true;
    } else if ((h == SYM_Mod || h == SYM_Quotient) && n == 2 &&
               expr_free_of(e->data.function.args[1], x)) {
        /* Mod[g, m] and Quotient[g, m] jump where g crosses a multiple of m. */
        if (series_on_jump_lattice(e->data.function.args[0], e->data.function.args[1],
                                   false, x, x0))
            return true;
    } else if (h == SYM_Max || h == SYM_Min) {
        for (size_t i = 0; i < n; i++)
            for (size_t j = i + 1; j < n; j++)
                if (series_sides_meet_at(e->data.function.args[i],
                                         e->data.function.args[j], x, x0)) return true;
    } else if (h == SYM_Piecewise && n >= 1 &&
               has_symbol_head(e->data.function.args[0], "List")) {
        Expr* cl = e->data.function.args[0];
        for (size_t i = 0; i < cl->data.function.arg_count; i++) {
            Expr* p = cl->data.function.args[i];
            if (has_symbol_head(p, "List") && p->data.function.arg_count == 2 &&
                series_condition_boundary_at(p->data.function.args[1], x, x0))
                return true;
        }
    } else if ((h == SYM_If || h == SYM_Boole) && n >= 1) {
        if (series_condition_boundary_at(e->data.function.args[0], x, x0)) return true;
    } else if (h == SYM_Which) {
        for (size_t i = 0; i < n; i += 2)
            if (series_condition_boundary_at(e->data.function.args[i], x, x0)) return true;
    }
    if (series_branch_switch_at(e->data.function.head, x, x0)) return true;
    for (size_t i = 0; i < n; i++)
        if (series_branch_switch_at(e->data.function.args[i], x, x0)) return true;
    return false;
}

/* Heads with no derivative in the complex sense: nowhere holomorphic (Abs,
 * Sign, Re, Im, Conjugate, Arg), piecewise constant or piecewise smooth on the
 * real line (Max, Min, Clip, the step functions, Boole, If, Piecewise, the
 * relations a Boole or If differentiates through).  A Derivative of one of them
 * is not a Taylor coefficient: D[Abs[x], x] stays Derivative[1][Abs][x], and
 * Taylor-via-D used to emit Derivative[k][Abs][x0] as if it were one. */
static bool series_nonanalytic_head(const char* h) {
    return h == SYM_Abs || h == SYM_Sign || h == SYM_Re || h == SYM_Im ||
           h == SYM_Conjugate || h == SYM_Arg || h == SYM_Max || h == SYM_Min ||
           h == SYM_Clip || h == SYM_Floor || h == SYM_Ceiling || h == SYM_Round ||
           h == SYM_IntegerPart || h == SYM_FractionalPart || h == SYM_Mod ||
           h == SYM_Quotient || h == SYM_UnitStep || h == SYM_Boole ||
           h == SYM_Unitize || h == SYM_Ramp || h == SYM_KroneckerDelta ||
           h == SYM_If || h == SYM_Piecewise || h == SYM_Which ||
           h == SYM_Less || h == SYM_LessEqual || h == SYM_Greater ||
           h == SYM_GreaterEqual || h == SYM_Equal || h == SYM_Unequal;
}

/* A value f^(k)(x0) that cannot be a Taylor coefficient, found in one walk:
 *   - an infinity or Indeterminate (a pole or a 0/0 at x0, as has_infinity);
 *   - a Derivative of a non-analytic head (series_nonanalytic_head);
 *   - a Bessel-family function left unevaluated at argument 0.  A numeric
 *     order evaluates there (to 0, 1 or ComplexInfinity), so what survives is
 *     a symbolic order, whose value at 0 depends on that order: BesselJ[n, 0]
 *     and its derivatives made Series[BesselJ[n, x], {x, 0, 4}] a list of
 *     unevaluated BesselJ[n +- k, 0], Indeterminate as numbers.
 * The probe is purely structural, so the common path pays one tree walk, the
 * one has_infinity already made. */
static bool series_coef_unusable(const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        return s == SYM_Infinity || s == SYM_ComplexInfinity || s == SYM_Indeterminate;
    }
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* hd = e->data.function.head;
    if (hd->type == EXPR_SYMBOL) {
        const char* h = hd->data.symbol.name;
        if (h == SYM_DirectedInfinity || h == SYM_Indeterminate) return true;
        if ((h == SYM_BesselJ || h == SYM_BesselI || h == SYM_BesselY ||
             h == SYM_BesselK || h == SYM_HankelH1 || h == SYM_HankelH2) &&
            e->data.function.arg_count == 2 && is_lit_zero(e->data.function.args[1]))
            return true;
    } else if (hd->type == EXPR_FUNCTION && hd->data.function.head->type == EXPR_SYMBOL &&
               hd->data.function.head->data.symbol.name == SYM_Derivative &&
               e->data.function.arg_count == 1 &&
               e->data.function.args[0]->type == EXPR_SYMBOL &&
               series_nonanalytic_head(e->data.function.args[0]->data.symbol.name)) {
        /* e = Derivative[k...][f] with f non-analytic; the applied form
         * Derivative[k][f][x0] reaches this through its head below. */
        return true;
    }
    if (series_coef_unusable(hd)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (series_coef_unusable(e->data.function.args[i])) return true;
    return false;
}

static SeriesObj* series_taylor_via_D(Expr* e, SeriesCtx* ctx) {
    /* Taylor coefficients are computed independently, so there is no benefit
     * to running beyond the user's requested order -- the padding that
     * composite arithmetic (so_inv, so_compose_scalar_kernel) relies on is
     * discarded at the end. Cap at target_order + a couple of slack terms
     * in case a surrounding operation needs a touch more precision. */
    int64_t n_iter = ctx->target_order > 0 ? ctx->target_order + 2 : ctx->order;
    if (n_iter > ctx->order) n_iter = ctx->order;
    if (n_iter < 1) n_iter = 1;
    /* Quick singularity check before starting. The raw substitution
     * x -> x0 may leave an *unevaluated* pole (e.g. f[1/x] at x=0 becomes
     * f[1/0] = f[Power[0,-1]]), which has_infinity cannot see and which would
     * later spill a spurious `Power::infy: 1/0` to stderr once a coefficient
     * is simplified. Evaluate the probe (with arithmetic warnings muted, since
     * any 1/0 here is our exploratory substitution, not the user's) so the
     * pole collapses to ComplexInfinity / Indeterminate and is detected. */
    arith_warnings_mute_push();
    Expr* probe = eval_and_free(replace_all_of(e, ctx->x, ctx->x0));
    arith_warnings_mute_pop();
    bool bad = series_coef_unusable(probe);
    expr_free(probe);
    if (bad) return NULL;
    if (series_branch_switch_at(e, ctx->x, ctx->x0)) return NULL;

    SeriesObj* s = so_alloc(ctx->x, ctx->x0, 0, n_iter, 1);
    Expr* current = expr_copy(e);
    Expr* factorial = expr_new_integer(1);
    for (int64_t k = 0; k < n_iter; k++) {
        if (so_poll_abort()) break;              /* the flag poisons s */
        if (k > 0) factorial = simp(mk_times(factorial, expr_new_integer(k)));
        /* Evaluate f^(k)(x0) with warnings muted so an unevaluated pole in the
         * substitution collapses to ComplexInfinity / Indeterminate (detected
         * below) instead of leaking a spurious `Power::infy` when the
         * coefficient is later simplified. */
        arith_warnings_mute_push();
        Expr* at_x0 = eval_and_free(replace_all_of(current, ctx->x, ctx->x0));
        arith_warnings_mute_pop();
        if (series_coef_unusable(at_x0)) {
            expr_free(at_x0); expr_free(current); expr_free(factorial);
            so_free(s); return NULL;
        }
        Expr* inv_fact = simp(mk_power(expr_copy(factorial), expr_new_integer(-1)));
        Expr* coef = simp(mk_times(at_x0, inv_fact));
        so_set_coef(s, (size_t)k, coef);
        if (k + 1 < n_iter) {
            Expr* next = simp(mk_fn2("D", current, expr_copy(ctx->x)));
            current = next;
        }
    }
    expr_free(current);
    expr_free(factorial);
    return s;
}

/* The coefficient test of series_outer_taylor_compose, applied to f^(k) in the
 * slot placeholder and to its value f^(k)(g0): true iff e holds a head that
 * makes it no Taylor coefficient.  That is series_coef_unusable (an infinity,
 * a Derivative of a non-analytic head, a Bessel function of symbolic order at
 * 0), plus a Piecewise or DiracDelta (the derivatives of Floor, UnitStep,
 * HeavisideTheta, ...) and a Derivative of anything but a symbol.  A
 * Derivative[k...][f] of an analytic or undefined symbol f is accepted: it is
 * the formal coefficient Taylor-via-D also leaves for f[x] (issue #285). */
static bool series_outer_coef_walk(const Expr* e);
static bool series_outer_coef_unusable(const Expr* e) {
    if (!e) return true;
    if (series_coef_unusable(e)) return true;
    return series_outer_coef_walk(e);
}

/* The structural half of series_outer_coef_unusable (series_coef_unusable has
 * already walked the whole tree). */
static bool series_outer_coef_walk(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (n == SYM_Piecewise || n == SYM_DiracDelta) return true;
    } else if (h->type == EXPR_FUNCTION && h->data.function.head->type == EXPR_SYMBOL &&
               h->data.function.head->data.symbol.name == SYM_Derivative) {
        /* e = Derivative[k...][f]: f must be a symbol (a pure function's
         * derivative left unevaluated is no closed coefficient).  Its applied
         * form Derivative[k...][f][w] reaches here through its head. */
        return e->data.function.arg_count != 1 ||
               e->data.function.args[0]->type != EXPR_SYMBOL;
    } else if (series_outer_coef_walk(h)) {
        return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (series_outer_coef_walk(e->data.function.args[i])) return true;
    return false;
}

/* Outer-Taylor composition: f[a_1, ..., g(x), ..., a_n] with g(x) the ONLY
 * argument that depends on x, g's expansion a Taylor or Puiseux series
 * g = g0 + u (u -> 0, any exponent denominator), and f analytic in that slot
 * at g0:
 *
 *     f(g) = sum_k f^(k)(g0)/k! u^k,
 *
 * the coefficients f^(k)(g0) by differentiating f in the slot (a fresh
 * symbol w) and substituting w -> g0, and the sum by so_compose_scalar_kernel.
 *
 * This is what series_taylor_via_D computes when g itself is a Taylor series
 * (the chain rule then yields the same coefficients), but Taylor-via-D
 * differentiates the composite in x, and when g is Puiseux -- Sqrt[x] at 0,
 * Sqrt[c/(z - 1)] at z = Infinity -- the first x-derivative is already
 * infinite at x0, so every head without its own kernel was left unexpanded:
 * Erf[Sqrt[x]], Gamma[1 + Sqrt[x]], Zeta[2 + Sqrt[x]], EllipticF[Sqrt[x], m],
 * EllipticPi[n, Sqrt[x], m], and so Limit[EllipticF[ArcSin[Sqrt[c/(z - 1)]],
 * m], z -> Infinity] (a Newton-Leibniz boundary value of a Carlson-reduced
 * elliptic antiderivative) stayed unevaluated.
 *
 * Analyticity is read off the derivatives themselves: f^(k)(g0) must be finite
 * -- no infinity or Indeterminate (a pole or branch point at g0: Sqrt[w] at 0,
 * Gamma[w] at 0), no Derivative of a non-analytic head (Abs, Sign, Re, Arg,
 * Clip), no Piecewise or DiracDelta (Floor, Round, UnitStep, HeavisideTheta);
 * see series_outer_coef_unusable. Any of these declines, and the caller leaves
 * the Series unevaluated as before. A Derivative of any other symbol is a
 * formal Taylor coefficient, exactly as Taylor-via-D emits it for g[x]: so
 * Series[g[Sqrt[y]], {y, 0, 1}] is g[0] + g'[0] Sqrt[y] + g''[0]/2 y + O[y]^(3/2)
 * (issue #285), where the composite's first y-derivative is already infinite
 * at 0 and Taylor-via-D cannot. Every term the inner series' order calls for
 * is computed (no cap, as for Taylor-via-D). */
static SeriesObj* series_outer_taylor_compose(Expr* e, SeriesCtx* ctx) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    /* The head is a symbol f, or a formal derivative Derivative[k...][f] of
     * one (g'[Sqrt[y]], as Taylor-via-D expands g'[y]). */
    const Expr* hd = e->data.function.head;
    if (hd->type != EXPR_SYMBOL &&
        !(hd->type == EXPR_FUNCTION && hd->data.function.head->type == EXPR_FUNCTION &&
          has_symbol_head(hd->data.function.head, "Derivative") &&
          hd->data.function.arg_count == 1 &&
          hd->data.function.args[0]->type == EXPR_SYMBOL &&
          !series_nonanalytic_head(hd->data.function.args[0]->data.symbol.name)))
        return NULL;
    /* Not a function of its slot: a branch switch at x0, or a structural
     * argument (Piecewise's clause list) that a placeholder cannot stand for. */
    if (series_branch_switch_at(e, ctx->x, ctx->x0)) return NULL;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_symbol_head(e->data.function.args[i], "List")) return NULL;
    size_t n = e->data.function.arg_count, slot = n;
    for (size_t i = 0; i < n; i++) {
        if (expr_free_of(e->data.function.args[i], ctx->x)) continue;
        if (slot != n) return NULL;              /* two x-dependent slots */
        slot = i;
    }
    if (slot == n) return NULL;
    if (ctx->order < 1) return NULL;

    SeriesObj* inner = series_expand_nested(e->data.function.args[slot], ctx);
    if (!inner) return NULL;
    Expr* g0; SeriesObj* u;
    so_split_constant(inner, &g0, &u);
    so_free(inner);
    if (u->nmin < 1 || u->coef_count == 0 || has_infinity(g0) ||
        !expr_free_of(g0, ctx->x)) {
        expr_free(g0); so_free(u); return NULL;
    }
    /* As Taylor-via-D, the derivatives are independent of one another, so
     * they are taken to the TARGET order (+2), not through the Laurent pad:
     * a pad's worth of extra derivatives of EllipticPi costs seconds and is
     * truncated away.  Not a cap -- a widening round raises the target. */
    {
        int64_t want_t;
        if (!ci_add_i64(ctx->target_order, 2, &want_t) && !ci_mul_i64(want_t, u->den, &want_t) &&
            want_t > u->nmin && want_t < u->order) {
            SeriesObj* t = so_alloc(u->x, u->x0, u->nmin, want_t, u->den);
            for (size_t i = 0; i < t->coef_count && i < u->coef_count; i++)
                so_set_coef(t, i, expr_copy(u->coefs[i]));
            so_free(u);
            u = t;
        }
    }
    /* Terms needed: k u^k contributes from exponent k nmin on, so k < order/nmin. */
    int64_t K = (u->order - 1) / u->nmin + 1;

    Expr* w = mk_symbol("Series`OuterTaylor`w");
    Expr** args = malloc(n * sizeof(Expr*));
    if (!args) { expr_free(w); expr_free(g0); so_free(u); return NULL; }
    for (size_t i = 0; i < n; i++)
        args[i] = (i == slot) ? expr_copy(w) : expr_copy(e->data.function.args[i]);
    Expr* current = simp(mk_fn(expr_copy(e->data.function.head), args, n));
    free(args);

    Expr** kernel = calloc((size_t)K, sizeof(Expr*));
    bool ok = kernel != NULL;
    Expr* factorial = expr_new_integer(1);
    for (int64_t k = 0; ok && k < K; k++) {
        if (so_poll_abort()) { ok = false; break; }
        if (k > 0) factorial = simp(mk_times(factorial, expr_new_integer(k)));
        if (series_outer_coef_unusable(current)) { ok = false; break; }
        arith_warnings_mute_push();
        Expr* at = eval_and_free(replace_all_of(current, w, g0));
        arith_warnings_mute_pop();
        if (!at || has_infinity(at) || series_outer_coef_unusable(at) ||
            !expr_free_of(at, w)) {
            if (at) expr_free(at);
            ok = false; break;
        }
        kernel[k] = simp(mk_times(at, mk_power(expr_copy(factorial), expr_new_integer(-1))));
        if (k + 1 < K) current = simp(mk_fn2("D", current, expr_copy(w)));
    }
    expr_free(current);
    expr_free(factorial);
    /* kernel[0] = f(g0) lands at exponent 0 of the composition. */
    SeriesObj* r = ok ? so_compose_scalar_kernel(kernel, (size_t)K, u) : NULL;
    if (kernel) {
        for (int64_t k = 0; k < K; k++) if (kernel[k]) expr_free(kernel[k]);
        free(kernel);
    }
    expr_free(w);
    expr_free(g0);
    so_free(u);
    return r;
}

/* True iff `e` is an elementary head we have a direct kernel for. */
static bool is_known_elementary(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.arg_count != 1) return false;
    const char* names[] = {
        "Sin", "Cos", "Tan", "Exp", "Log",
        "Sinh", "Cosh", "Tanh",
        "ArcSin", "ArcCos", "ArcTan", "ArcCot",
        "ArcSinh", "ArcCosh", "ArcTanh", "ArcCoth",
        "SinIntegral", "SinhIntegral", "FresnelC", "FresnelS",
        /* The COMPLETE elliptic integrals. "Elementary" is already loose here
         * (SinIntegral and the Fresnels are not either); what the list really
         * selects is "has a known kernel series at 0 and composes through an
         * inner series". The arity-1 guard above is what keeps the INCOMPLETE
         * spellings EllipticE[phi, m] / EllipticF[phi, m] out. */
        "EllipticK", "EllipticE",
        NULL
    };
    for (int i = 0; names[i]; i++) if (has_symbol_head(e, names[i])) return true;
    return false;
}

/* Reciprocal rewrites. Covers:
 *   Forward-reciprocal trig/hyperbolic heads (Sec, Csc, Cot, Sech, Csch, Coth)
 *   which rewrite as 1/f[z] so the kernel path can handle them.
 *   Inverse-reciprocal heads (ArcSec, ArcCsc, ArcSech, ArcCsch) which rewrite
 *   via the identities
 *     ArcSec[z]  = ArcCos[1/z]
 *     ArcCsc[z]  = ArcSin[1/z]
 *     ArcSech[z] = ArcCosh[1/z]
 *     ArcCsch[z] = ArcSinh[1/z]
 *   so that composition with a blowing-up inner series (e.g. z = 1/x)
 *   collapses to a convergent kernel case rather than triggering naive
 *   Taylor's x=x0 probe (which would emit spurious `Power::infy: 1/0`
 *   warnings before the guard bails out).
 *
 * Returns a new expression (caller owns) or NULL if not applicable. */
static Expr* rewrite_reciprocal_head(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 1) return NULL;
    if (e->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* h = e->data.function.head->data.symbol.name;
    Expr* arg = expr_copy(e->data.function.args[0]);
    if (h == SYM_Sec) return mk_power(mk_fn1("Cos",  arg), expr_new_integer(-1));
    if (h == SYM_Csc) return mk_power(mk_fn1("Sin",  arg), expr_new_integer(-1));
    if (h == SYM_Cot) return mk_times(mk_fn1("Cos",  expr_copy(arg)),
                                                mk_power(mk_fn1("Sin",  arg), expr_new_integer(-1)));
    if (h == SYM_Sinc) return mk_times(mk_fn1("Sin", expr_copy(arg)),
                                                mk_power(arg, expr_new_integer(-1)));
    if (h == SYM_Sech) return mk_power(mk_fn1("Cosh", arg), expr_new_integer(-1));
    if (h == SYM_Csch) return mk_power(mk_fn1("Sinh", arg), expr_new_integer(-1));
    if (h == SYM_Coth) return mk_times(mk_fn1("Cosh", expr_copy(arg)),
                                                mk_power(mk_fn1("Sinh", arg), expr_new_integer(-1)));
    /* Inverse-reciprocal identities. simp() collapses 1/(1/x) back to x, so
     * e.g. ArcSec[1/x] becomes ArcCos[x] and dispatches to the ArcCos kernel. */
    if (h == SYM_ArcSec) return mk_fn1("ArcCos",  simp(mk_power(arg, expr_new_integer(-1))));
    if (h == SYM_ArcCsc) return mk_fn1("ArcSin",  simp(mk_power(arg, expr_new_integer(-1))));
    if (h == SYM_ArcSech) return mk_fn1("ArcCosh", simp(mk_power(arg, expr_new_integer(-1))));
    if (h == SYM_ArcCsch) return mk_fn1("ArcSinh", simp(mk_power(arg, expr_new_integer(-1))));
    expr_free(arg);
    return NULL;
}

/* Taylor coefficient c_k of Zeta about s = 0: closed forms for k = 0..3
 * (L = Log[2 Pi]; StieltjesGamma[k], Zeta[3], EulerGamma, Pi and L stay
 * symbolic) and the formal Derivative[k][Zeta][0]/k! beyond, which N
 * evaluates.  Returns an owned, evaluated Expr.  (Beyond k = 3 this returned
 * 0, and a Laurent caller reads those slots: Zeta[x]/x^5 needs c_4 and c_5
 * for its x^-1 and x^0 terms, and SeriesCoefficient[Zeta[x]/x^5, {x, 0, -1}]
 * was 0 instead of Zeta''''[0]/24 = -0.99988.) */
static Expr* series_zeta0_coef(int64_t k) {
    Expr* L = mk_fn1("Log", mk_times(expr_new_integer(2), mk_symbol("Pi")));
    switch (k) {
    case 0:
        expr_free(L);
        return make_rational(-1, 2);
    case 1:
        /* -1/2 L */
        return simp(mk_times(make_rational(-1, 2), L));
    case 2: {
        /* 1/2 ( 1/2 EulerGamma^2 - 1/24 Pi^2 - 1/2 L^2 + StieltjesGamma[1] ) */
        Expr* t1 = mk_times(make_rational(1, 2),
                            mk_power(mk_symbol("EulerGamma"), expr_new_integer(2)));
        Expr* t2 = mk_times(make_rational(-1, 24),
                            mk_power(mk_symbol("Pi"), expr_new_integer(2)));
        Expr* t3 = mk_times(make_rational(-1, 2),
                            mk_power(expr_copy(L), expr_new_integer(2)));
        Expr* t4 = mk_fn1("StieltjesGamma", expr_new_integer(1));
        expr_free(L);
        Expr* inner = mk_plus(mk_plus(t1, t2), mk_plus(t3, t4));
        return simp(mk_times(make_rational(1, 2), inner));
    }
    case 3: {
        /* 1/48 ( 8 EG^3 + 12 EG^2 L - Pi^2 L - 4 L^3
         *        + 24 EG SG1 + 24 L SG1 + 12 SG2 - 8 Zeta[3] ),  EG = EulerGamma. */
        Expr* a1 = mk_times(expr_new_integer(8),
                            mk_power(mk_symbol("EulerGamma"), expr_new_integer(3)));
        Expr* a2 = mk_times(expr_new_integer(12),
                            mk_times(mk_power(mk_symbol("EulerGamma"), expr_new_integer(2)),
                                     expr_copy(L)));
        Expr* a3 = mk_times(expr_new_integer(-1),
                            mk_times(mk_power(mk_symbol("Pi"), expr_new_integer(2)),
                                     expr_copy(L)));
        Expr* a4 = mk_times(expr_new_integer(-4),
                            mk_power(expr_copy(L), expr_new_integer(3)));
        Expr* a5 = mk_times(expr_new_integer(24),
                            mk_times(mk_symbol("EulerGamma"),
                                     mk_fn1("StieltjesGamma", expr_new_integer(1))));
        Expr* a6 = mk_times(expr_new_integer(24),
                            mk_times(expr_copy(L),
                                     mk_fn1("StieltjesGamma", expr_new_integer(1))));
        Expr* a7 = mk_times(expr_new_integer(12),
                            mk_fn1("StieltjesGamma", expr_new_integer(2)));
        Expr* a8 = mk_times(expr_new_integer(-8),
                            mk_fn1("Zeta", expr_new_integer(3)));
        expr_free(L);
        Expr* sum = mk_plus(mk_plus(mk_plus(a1, a2), mk_plus(a3, a4)),
                            mk_plus(mk_plus(a5, a6), mk_plus(a7, a8)));
        return simp(mk_times(make_rational(1, 48), sum));
    }
    default: {
        expr_free(L);
        Expr* d = mk_fn1("Derivative", expr_new_integer(k));
        Expr* dz = mk_fn(d, (Expr*[]){ mk_symbol("Zeta") }, 1);
        Expr* at0 = mk_fn(dz, (Expr*[]){ expr_new_integer(0) }, 1);
        return simp(mk_times(at0, mk_power(mk_fn1("Factorial", expr_new_integer(k)),
                                           expr_new_integer(-1))));
    }
    }
}

/* Custom series for Zeta[x] about x0 = 1 (the Laurent expansion that defines
 * the Stieltjes constants) and x0 = 0 (Taylor, closed-form coefficients up to
 * x^3). Returns NULL for any other expansion point, deferring to the generic
 * differentiation path. */
static SeriesObj* series_zeta_at(SeriesCtx* ctx) {
    Expr* x  = ctx->x;
    Expr* x0 = ctx->x0;
    int64_t order = ctx->order;

    /* x0 = 1:  zeta(s) = 1/(s-1) + Sum_{k>=0} ((-1)^k / k!) gamma_k (s-1)^k,
     *          gamma_0 = EulerGamma, gamma_k = StieltjesGamma[k] (k >= 1). */
    if (x0->type == EXPR_INTEGER && x0->data.integer == 1) {
        SeriesObj* s = so_alloc(x, x0, -1, order, 1);
        for (size_t i = 0; i < s->coef_count; i++) {
            int64_t expo = s->nmin + (int64_t)i;     /* -1, 0, 1, ... */
            Expr* c;
            if (expo == -1) {
                c = expr_new_integer(1);
            } else if (expo == 0) {
                c = mk_symbol("EulerGamma");
            } else {
                /* (-1)^expo / expo! * StieltjesGamma[expo] (Factorial keeps
                 * the coefficient exact for any order via BigInt). */
                Expr* sg   = mk_fn1("StieltjesGamma", expr_new_integer(expo));
                Expr* finv = mk_power(mk_fn1("Factorial", expr_new_integer(expo)),
                                      expr_new_integer(-1));
                Expr* sgn  = expr_new_integer((expo % 2 == 0) ? 1 : -1);
                c = simp(mk_times(sgn, mk_times(finv, sg)));
            }
            so_set_coef(s, i, c);
        }
        return s;
    }

    /* x0 = 0:  Taylor, every slot of the (padded) order filled honestly --
     * a caller dividing by a power of x reads the padding slots, so they can
     * never be stand-in zeros. */
    if (is_lit_zero(x0)) {
        SeriesObj* s = so_alloc(x, x0, 0, order, 1);
        for (size_t i = 0; i < s->coef_count; i++) {
            so_set_coef(s, i, series_zeta0_coef((int64_t)i));
        }
        return s;
    }

    return NULL;
}

/* The x-power of a monomial term c x^k of an expanded polynomial (c free of
 * x, k a nonnegative integer): sets *k and returns true, and *c (owned, NULL
 * for c = 1) when `c_out` is given.  False for any other shape. */
static bool poly_term_degree(Expr* t, Expr* x, int64_t* k, Expr** c_out) {
    if (c_out) *c_out = NULL;
    if (expr_free_of(t, x)) { *k = 0; if (c_out) *c_out = expr_copy(t); return true; }
    if (expr_eq(t, x)) { *k = 1; return true; }
    if (t->type != EXPR_FUNCTION || t->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = t->data.function.head->data.symbol.name;
    if (h == SYM_Power) {
        if (t->data.function.arg_count != 2 || !expr_eq(t->data.function.args[0], x)) return false;
        Expr* p = t->data.function.args[1];
        if (p->type != EXPR_INTEGER || p->data.integer < 0) return false;
        *k = p->data.integer;
        return true;
    }
    if (h != SYM_Times) return false;
    size_t n = t->data.function.arg_count;
    size_t xi = SIZE_MAX;
    for (size_t i = 0; i < n; i++) {
        if (expr_free_of(t->data.function.args[i], x)) continue;
        if (xi != SIZE_MAX) return false;            /* two x-factors */
        xi = i;
    }
    if (xi == SIZE_MAX) return false;
    if (!poly_term_degree(t->data.function.args[xi], x, k, NULL)) return false;
    if (c_out) {
        Expr** rest = malloc((n - 1 ? n - 1 : 1) * sizeof(Expr*));
        size_t m = 0;
        for (size_t i = 0; i < n; i++)
            if (i != xi) rest[m++] = expr_copy(t->data.function.args[i]);
        *c_out = m == 1 ? rest[0] : expr_new_function(mk_symbol("Times"), rest, m);
        free(rest);
    }
    return true;
}

/* An expanded polynomial in x (a Plus of monomials c x^k) about x0 = 0: its
 * series IS its coefficient list, read off directly.  Expanding term by term
 * instead builds one dense series per monomial and adds them pairwise --
 * O(terms * order) work, minutes for the degree-6000 numerator a rational
 * Residue expands.  NULL when `e` is not of that shape. */
static SeriesObj* so_from_expanded_polynomial(Expr* e, SeriesCtx* ctx) {
    size_t n = e->data.function.arg_count;
    for (size_t i = 0; i < n; i++) {
        int64_t k;
        if (!poly_term_degree(e->data.function.args[i], ctx->x, &k, NULL)) return NULL;
    }
    SeriesObj* r = so_alloc(ctx->x, ctx->x0, 0, ctx->order, 1);
    for (size_t i = 0; i < n; i++) {
        int64_t k; Expr* c;
        poly_term_degree(e->data.function.args[i], ctx->x, &k, &c);
        if (!c) c = expr_new_integer(1);
        if (k >= (int64_t)r->coef_count) { expr_free(c); continue; }
        Expr* old = r->coefs[k];
        Expr* q = srp_add2(old, c);
        so_set_coef(r, (size_t)k, q ? q : simp(mk_plus(expr_copy(old), expr_copy(c))));
        expr_free(c);
    }
    return r;
}

static int64_t series_max_power_den(const Expr* e, Expr* x);

/* Terms of a truncated sum Sum_k c_k u^k needed to reach the O-term, when
 * u(x0) = 0: u^k has valuation k v (v = the valuation of u, in powers of
 * x - x0), so the first dropped power must satisfy k_min v >= order.
 *
 * The rewrites below (Zeta at its pole, WeierstrassP, the Kelvin and
 * ExpIntegralE logarithmic series, BesselY) build a FINITE sum in u and expand
 * it as an expression -- no O-term rides along, so a term count derived from
 * the x-order alone silently drops the tail once u vanishes slower than x:
 * Series[ExpIntegralE[1, x^(1/4)], {x, 0, 10}] lost every term past x^(13/2)
 * and showed zeros in their place.
 *
 * Returns the factor 1/v = vd/vn (as vd and vn) by which a count in powers of
 * u must be scaled, or false when u could not be expanded or does not vanish.
 * Analytic u (no fractional power of an x-dependent base) vanishes to an
 * integer order >= 1, for which the callers' counts are already enough; only
 * a fractional power costs the expansion of u. */
static bool series_inner_valuation(Expr* u, SeriesCtx* ctx, int64_t* vn, int64_t* vd) {
    *vn = 1; *vd = 1;
    if (series_max_power_den(u, ctx->x) <= 1) return true;
    SeriesObj* s = series_expand_nested(u, ctx);
    if (!s) return false;
    so_trim_leading_exact(s);
    bool ok = s->coef_count > 0 && s->nmin > 0;
    if (ok) { *vn = s->nmin; *vd = s->den; }
    so_free(s);
    return ok;
}

/* ceil(order * vd / vn) for a positive valuation vn/vd, or -1 on overflow. */
static int64_t series_terms_for_valuation(int64_t order, int64_t vn, int64_t vd) {
    int64_t p;
    if (order <= 0) return 0;
    if (ci_mul_i64(order, vd, &p)) return -1;
    return (p + vn - 1) / vn;
}

/* Integer parameters of the special-function rewrites below (a Bessel order,
 * an ExpIntegralE index, a PolyGamma order, the position of a Gamma pole) are
 * accepted over this whole range: it only keeps p + N + 2 style arithmetic
 * inside int64.  (They were limited to |p| <= 64 / a pole >= -256.) */
#define SERIES_PARAM_RANGE (INT64_C(1) << 60)

/* The truncated-sum rewrites below (Zeta at its pole, WeierstrassP, BesselY,
 * KelvinKer/Kei, ExpIntegralE) take as many terms as the requested order and
 * the valuation of the inner argument call for -- there is no term cap; only
 * an int64 overflow of that count (need < 0) declines. */

/* Abs, Sign, Re, Im, Conjugate, Arg: not holomorphic at any point, so an
 * x-dependent argument gives no power series in x (Abs[x] at x0 = 1 is
 * Sqrt[x Conjugate[x]] off the real line). */
static bool series_nonholomorphic_head(const char* h) {
    return h == SYM_Abs || h == SYM_Sign || h == SYM_Re || h == SYM_Im ||
           h == SYM_Conjugate || h == SYM_Arg;
}

/* Sign of g on the expansion neighbourhood from the assumptions: +1 / -1 when
 * g is provably positive / negative there, or else when g(x0) has a provable
 * strict sign (g is continuous, so it keeps that sign near x0); 0 otherwise.
 * The value at x0 is probed with arithmetic warnings muted (a pole in our
 * substitution is not the user's), and the Reduce bridge signs a compound
 * value such as -a or a - b that the cheap prov_* layer does not. */
static int series_arg_sign(Expr* g, Expr* x, Expr* x0, const AssumeCtx* assume) {
    if (!assume) return 0;
    if (assume_known_positive(assume, g)) return 1;
    if (assume_known_negative(assume, g)) return -1;
    arith_warnings_mute_push();
    Expr* g0 = eval_and_free(replace_all_of(g, x, x0));
    arith_warnings_mute_pop();
    int sg = 0;
    if (g0 && !has_infinity(g0) && !is_lit_zero(g0)) {
        if      (assume_known_positive(assume, g0)) sg = 1;
        else if (assume_known_negative(assume, g0)) sg = -1;
        else {
            Expr* gt = mk_fn2("Greater", expr_copy(g0), expr_new_integer(0));
            Expr* lt = mk_fn2("Less",    expr_copy(g0), expr_new_integer(0));
            if      (assume_reduce_entails(assume, gt) == 1) sg = 1;
            else if (assume_reduce_entails(assume, lt) == 1) sg = -1;
            expr_free(gt);
            expr_free(lt);
        }
    }
    expr_free(g0);
    return sg;
}

/* The analytic expression a nowhere-holomorphic head h[g] equals on the
 * expansion neighbourhood, or NULL when there is none.  That needs g REAL
 * near x0 (from the assumptions): then Re[g] = Conjugate[g] = g and Im[g] = 0,
 * and with a known non-zero sign s of g, Abs[g] = s g, Sign[g] = s and
 * Arg[g] = 0 or Pi.  A sign alone is not enough when g need not be real --
 * Abs[1 + I x] at x = 0 is 1 + x^2/2 + ..., not 1 + I x, though its value at
 * 0 is positive; and under x < 0, Abs[1 + Sqrt[x]] is Sqrt[1 - x], not
 * 1 + Sqrt[x].  (A provably positive or negative g is real.)  Owned result. */
static Expr* series_resolve_nonholomorphic(const char* h, Expr* g, Expr* x, Expr* x0,
                                           const AssumeCtx* assume) {
    if (!assume) return NULL;
    int sg = 0;
    if (assume_known_positive(assume, g)) sg = 1;
    else if (assume_known_negative(assume, g)) sg = -1;
    if (sg == 0 && !assume_known_real(assume, g)) return NULL;
    if (h == SYM_Re || h == SYM_Conjugate) return expr_copy(g);
    if (h == SYM_Im) return expr_new_integer(0);
    if (sg == 0) sg = series_arg_sign(g, x, x0, assume);
    if (sg == 0) return NULL;
    if (h == SYM_Abs)
        return sg > 0 ? expr_copy(g) : simp(mk_times(expr_new_integer(-1), expr_copy(g)));
    if (h == SYM_Sign) return expr_new_integer(sg);
    if (h == SYM_Arg) return sg > 0 ? expr_new_integer(0) : mk_symbol("Pi");
    return NULL;
}

/* Value of g at x0 as a machine real, when it is a real number: true and
 * *out set; false for a complex, symbolic or non-finite value. */
static bool series_real_value_at(Expr* g, Expr* x, Expr* x0, double* out) {
    arith_warnings_mute_push();
    Expr* v = eval_and_free(mk_fn1("N", replace_all_of(g, x, x0)));
    arith_warnings_mute_pop();
    bool ok = false;
    if (v && v->type == EXPR_REAL && isfinite(v->data.real)) { *out = v->data.real; ok = true; }
    else if (v && v->type == EXPR_INTEGER) { *out = (double)v->data.integer; ok = true; }
    expr_free(v);
    return ok;
}

/* Strict order of two real values, with a relative margin far above the
 * rounding of N: a near tie is no decision (exact ties at x0 are caught
 * earlier by series_branch_switch_at). */
static bool series_strictly_less(double a, double b) {
    double scale = fabs(a) > fabs(b) ? fabs(a) : fabs(b);
    return b - a > 1e-10 * (1.0 + scale);
}

/* Does e hold a branch point at x0: a fractional power or a Log of an
 * x-dependent base that vanishes there?  Such an argument is not real on both
 * sides of x0 (1/2 + Sqrt[x] at 0 is complex for x < 0), so a piecewise-real
 * head of it has no branch to read off its value at x0. */
static bool series_branch_point_inside(Expr* e, Expr* x, Expr* x0) {
    if (!e || e->type != EXPR_FUNCTION || expr_free_of(e, x)) return false;
    if ((has_symbol_head(e, "Power") && e->data.function.arg_count == 2 &&
         !expr_free_of(e->data.function.args[0], x) &&
         has_symbol_head(e->data.function.args[1], "Rational")) ||
        (has_symbol_head(e, "Log") && e->data.function.arg_count == 1)) {
        if (series_vanishes_at(e->data.function.args[0], x, x0)) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (series_branch_point_inside(e->data.function.args[i], x, x0)) return true;
    return false;
}

/* The branch a piecewise-real head takes on a neighbourhood of x0 (owned), or
 * NULL when x0 is a branch point or the values cannot be compared:
 *   Max / Min[a1, ..., an]       the ai strictly largest / smallest at x0;
 *   Clip[g], Clip[g, {lo, hi}], Clip[g, {lo, hi}, {vlo, vhi}]
 *                                g strictly inside, else the bound (or the
 *                                replacement value) on the side g is on;
 *   Boole[c]                     1 or 0, by the truth of c at x0;
 *   Floor, Ceiling, Round, ...   see below.
 * Taylor-via-D differentiated these into Derivative[0, 1][Max][0, 1]. */
static Expr* series_piecewise_branch(Expr* e, Expr* x, Expr* x0) {
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (series_branch_switch_at(e, x, x0) || series_branch_point_inside(e, x, x0)) return NULL;
    if (h == SYM_Max || h == SYM_Min) {
        if (n == 0) return NULL;
        size_t best = 0;
        double bv = 0.0;
        for (size_t i = 0; i < n; i++) {
            double v;
            Expr* a = e->data.function.args[i];
            if (has_symbol_head(a, "List") || !series_real_value_at(a, x, x0, &v)) return NULL;
            bool better = h == SYM_Max ? series_strictly_less(bv, v)
                                       : series_strictly_less(v, bv);
            if (i == 0 || better) { best = i; bv = v; }
        }
        /* The winner must beat every other argument strictly. */
        for (size_t i = 0; i < n; i++) {
            double v;
            if (i == best) continue;
            series_real_value_at(e->data.function.args[i], x, x0, &v);
            if (h == SYM_Max ? !series_strictly_less(v, bv) : !series_strictly_less(bv, v))
                return NULL;
        }
        return expr_copy(e->data.function.args[best]);
    }
    if (h == SYM_Clip) {
        if (n < 1 || n > 3) return NULL;
        Expr* g = e->data.function.args[0];
        Expr* lo = NULL; Expr* hi = NULL; Expr* vlo = NULL; Expr* vhi = NULL;
        Expr* one = expr_new_integer(1);
        Expr* mone = expr_new_integer(-1);
        if (n >= 2) {
            Expr* b = e->data.function.args[1];
            if (!has_symbol_head(b, "List") || b->data.function.arg_count != 2) {
                expr_free(one); expr_free(mone); return NULL;
            }
            lo = b->data.function.args[0]; hi = b->data.function.args[1];
        } else { lo = mone; hi = one; }
        if (n == 3) {
            Expr* r = e->data.function.args[2];
            if (!has_symbol_head(r, "List") || r->data.function.arg_count != 2) {
                expr_free(one); expr_free(mone); return NULL;
            }
            vlo = r->data.function.args[0]; vhi = r->data.function.args[1];
        }
        Expr* out = NULL;
        double gv, lv, hv;
        if (expr_free_of(lo, x) && expr_free_of(hi, x) &&
            series_real_value_at(g, x, x0, &gv) && series_real_value_at(lo, x, x0, &lv) &&
            series_real_value_at(hi, x, x0, &hv)) {
            if (series_strictly_less(gv, lv))      out = expr_copy(vlo ? vlo : lo);
            else if (series_strictly_less(hv, gv)) out = expr_copy(vhi ? vhi : hi);
            else if (series_strictly_less(lv, gv) && series_strictly_less(gv, hv))
                out = expr_copy(g);
        }
        expr_free(one); expr_free(mone);
        return out;
    }
    if (h == SYM_Boole && n == 1) {
        arith_warnings_mute_push();
        Expr* v = eval_and_free(replace_all_of(e, x, x0));
        arith_warnings_mute_pop();
        if (v && v->type == EXPR_INTEGER && (v->data.integer == 0 || v->data.integer == 1))
            return v;
        expr_free(v);
        return NULL;
    }
    /* Step functions off their jumps (series_branch_switch_at has ruled the
     * jumps out): Floor, Ceiling, Round, IntegerPart and Quotient are the
     * integer they take at x0; FractionalPart[g] = g - IntegerPart[g(x0)] and
     * Mod[g, m] = g - m Floor[g(x0)/m].  The argument must be real at x0 --
     * these follow the real line. */
    bool step1 = (h == SYM_Floor || h == SYM_Ceiling || h == SYM_Round ||
                  h == SYM_IntegerPart || h == SYM_FractionalPart) && n == 1;
    bool step2 = (h == SYM_Mod || h == SYM_Quotient) && n == 2 &&
                 expr_free_of(e->data.function.args[1], x);
    if (step1 || step2) {
        Expr* g = e->data.function.args[0];
        double gv;
        if (!series_real_value_at(g, x, x0, &gv)) return NULL;
        Expr* k;
        if (step1) {
            const char* kh = h == SYM_FractionalPart ? "IntegerPart" : h;
            k = mk_fn1(kh, replace_all_of(g, x, x0));
        } else {
            Expr* m = e->data.function.args[1];
            double mv;
            if (!series_real_value_at(m, x, x0, &mv) || mv == 0.0) return NULL;
            k = mk_fn1("Floor", mk_times(replace_all_of(g, x, x0),
                                         mk_power(expr_copy(m), expr_new_integer(-1))));
        }
        arith_warnings_mute_push();
        k = eval_and_free(k);
        arith_warnings_mute_pop();
        if (!k || (k->type != EXPR_INTEGER && k->type != EXPR_BIGINT)) { expr_free(k); return NULL; }
        if (h == SYM_FractionalPart)
            return simp(mk_plus(expr_copy(g), mk_times(expr_new_integer(-1), k)));
        if (h == SYM_Mod)
            return simp(mk_plus(expr_copy(g), mk_times(mk_times(expr_new_integer(-1),
                                                                expr_copy(e->data.function.args[1])), k)));
        return k;
    }
    return NULL;
}

/* BesselJ[nu, u] / BesselI[nu, u] with nu free of x and not a literal integer,
 * u(x0) = 0, rewritten by the definition (owned), or NULL:
 *     2^-nu u^nu Hypergeometric0F1Regularized[nu + 1, -+u^2/4]. */
static Expr* series_bessel_0f1_rewrite(Expr* e, Expr* x, Expr* x0) {
    if (e->data.function.arg_count != 2) return NULL;
    Expr* nu = e->data.function.args[0];
    Expr* u = e->data.function.args[1];
    if (nu->type == EXPR_INTEGER || nu->type == EXPR_BIGINT || !expr_free_of(nu, x) ||
        expr_free_of(u, x) || !series_vanishes_at(u, x, x0))
        return NULL;
    bool is_j = e->data.function.head->data.symbol.name == SYM_BesselJ;
    Expr* w = mk_times(make_rational(is_j ? -1 : 1, 4), mk_power(expr_copy(u), expr_new_integer(2)));
    Expr* f = mk_fn2("Hypergeometric0F1Regularized",
                     mk_plus(expr_copy(nu), expr_new_integer(1)), w);
    Expr* pre = mk_times(mk_power(expr_new_integer(2), mk_times(expr_new_integer(-1), expr_copy(nu))),
                         mk_power(expr_copy(u), expr_copy(nu)));
    return mk_times(pre, f);
}

/* ----------------------------------------------------------------------------
 * Expression-level splitting (builtin_series, before the dense expansion)
 *
 * Two kinds of factor have no place in a SeriesObj, whose coefficients sit on
 * a grid of fixed rational exponents:
 *   - an OPAQUE subterm: a nowhere-holomorphic head (Abs, Sign, Re, Im,
 *     Conjugate, Arg) of an x-dependent argument that the assumptions do not
 *     resolve.  It is kept as it stands, outside the series: the whole
 *     expression when it depends on x only through such subterms
 *     (Series[Abs[x], {x, 0, 3}] = Abs[x]), a factor or summand of the series
 *     otherwise (Abs[x - 1] SeriesData[...], Abs[x - 1] + SeriesData[...]);
 *   - a SYMBOLIC POWER (a non-numeric exponent) of a base vanishing at
 *     x0 = 0, whose leading monomial c x^r is pulled out as x^(r alpha) (or
 *     (c x^r)^alpha, see below), the rest being an ordinary analytic power:
 *     Series[Sin[x]^a, {x, 0, 4}] = x^a (1 - a x^2/6 + ...).
 * Each returns the result, or NULL with *handled telling the caller whether to
 * leave the call unevaluated (true) or to go on with the dense expansion.
 * -------------------------------------------------------------------------- */

static Expr* do_series_single(Expr* f, Expr* x, Expr* x0, int64_t n, bool leading_only,
                              const AssumeCtx* assume);

/* Cheap structural pre-test: a nowhere-holomorphic head of an x-dependent
 * argument occurs in e.  Every Series call pays this one walk. */
static bool series_mentions_nonholomorphic(const Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* hd = e->data.function.head;
    if (hd->type == EXPR_SYMBOL && e->data.function.arg_count == 1 &&
        series_nonholomorphic_head(hd->data.symbol.name) &&
        !expr_free_of(e->data.function.args[0], x))
        return true;
    if (series_mentions_nonholomorphic(hd, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (series_mentions_nonholomorphic(e->data.function.args[i], x)) return true;
    return false;
}

/* e is an opaque node: h[g], h nowhere holomorphic, g x-dependent, and no
 * analytic resolution under the assumptions. */
static bool series_opaque_node(Expr* e, Expr* x, Expr* x0, const AssumeCtx* assume) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL ||
        e->data.function.arg_count != 1)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    Expr* g = e->data.function.args[0];
    if (!series_nonholomorphic_head(h) || expr_free_of(g, x)) return false;
    Expr* rep = series_resolve_nonholomorphic(h, g, x, x0, assume);
    if (!rep) return true;
    expr_free(rep);
    return false;
}

/* 1: e depends on x only inside opaque nodes (and does through one at least,
 * or not at all); 0: some x lies outside them; and *any set when an opaque
 * node was met. */
static bool series_opaque_only(Expr* e, Expr* x, Expr* x0, const AssumeCtx* assume, bool* any) {
    if (expr_free_of(e, x)) return true;
    if (expr_eq(e, x) || e->type != EXPR_FUNCTION) return false;
    if (series_opaque_node(e, x, x0, assume)) { *any = true; return true; }
    bool ok = series_opaque_only(e->data.function.head, x, x0, assume, any);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!series_opaque_only(e->data.function.args[i], x, x0, assume, any)) ok = false;
    return ok;
}

static Expr* series_split_opaque(Expr* f, Expr* x, Expr* x0, int64_t n, bool leading_only,
                                 const AssumeCtx* assume, bool* handled) {
    *handled = false;
    if (!series_mentions_nonholomorphic(f, x)) return NULL;
    bool any = false;
    bool only = series_opaque_only(f, x, x0, assume, &any);
    if (!any) return NULL;                       /* every such head resolves */
    *handled = true;
    if (only) return expr_copy(f);
    bool is_times = has_symbol_head(f, "Times");
    if (!is_times && !has_symbol_head(f, "Plus")) return NULL;
    /* Times / Plus: opaque-only parts are kept as they are, a part that mixes
     * an opaque subterm with x outside it is expanded on its own (and split
     * again), and the opaque-free parts are expanded together. */
    size_t m = f->data.function.arg_count;
    Expr** parts = calloc(m + 1, sizeof(Expr*));
    Expr** clean = calloc(m, sizeof(Expr*));
    size_t np = 0, nc = 0;
    bool ok = parts && clean;
    for (size_t i = 0; ok && i < m; i++) {
        Expr* a = f->data.function.args[i];
        bool a_any = false;
        bool a_only = series_opaque_only(a, x, x0, assume, &a_any);
        if (!a_any) { clean[nc++] = expr_copy(a); continue; }
        Expr* p = a_only ? expr_copy(a) : do_series_single(a, x, x0, n, leading_only, assume);
        if (!p) ok = false; else parts[np++] = p;
    }
    if (ok && nc > 0) {
        /* expr_new_function adopts the elements (not the array). */
        Expr* rest = nc == 1 ? clean[0]
                             : expr_new_function(mk_symbol(is_times ? "Times" : "Plus"), clean, nc);
        nc = 0;
        Expr* p = do_series_single(rest, x, x0, n, leading_only, assume);
        expr_free(rest);
        if (!p) ok = false; else parts[np++] = p;
    }
    for (size_t i = 0; i < nc; i++) expr_free(clean[i]);
    free(clean);
    if (!ok) {
        for (size_t i = 0; i < np; i++) expr_free(parts[i]);
        free(parts);
        return NULL;
    }
    Expr* out = simp(expr_new_function(mk_symbol(is_times ? "Times" : "Plus"), parts, np));
    free(parts);
    return out;
}

/* Power[g, alpha] with alpha free of x and not a number (a symbolic exponent),
 * g depending on x. */
static bool series_symbolic_power(const Expr* e, Expr* x) {
    if (!has_symbol_head((Expr*)e, "Power") || e->data.function.arg_count != 2) return false;
    const Expr* a = e->data.function.args[1];
    return !expr_free_of(e->data.function.args[0], x) && expr_free_of((Expr*)a, x) &&
           !expr_is_numeric_quantity(a);
}

/* Leading monomial c (x - 0)^(p/q) of g at x = 0 (c owned, nonzero, free of
 * x), from the leading-term expansion; false when g's expansion is not a
 * plain series. */
static bool series_leading_monomial(Expr* g, Expr* x, Expr* x0, const AssumeCtx* assume,
                                    Expr** c, int64_t* p, int64_t* q) {
    Expr* s = do_series_single(g, x, x0, 0, true, assume);
    bool ok = false;
    if (s && is_series_data(s) && s->data.function.arg_count == 6 &&
        has_symbol_head(s->data.function.args[2], "List") &&
        s->data.function.args[3]->type == EXPR_INTEGER &&
        s->data.function.args[5]->type == EXPR_INTEGER &&
        s->data.function.args[5]->data.integer > 0) {
        Expr* cl = s->data.function.args[2];
        for (size_t i = 0; i < cl->data.function.arg_count; i++) {
            Expr* ci = cl->data.function.args[i];
            if (is_lit_zero(ci)) continue;
            if (!expr_free_of(ci, x)) break;
            int64_t num = s->data.function.args[3]->data.integer + (int64_t)i;
            int64_t den = s->data.function.args[5]->data.integer;
            int64_t gg = gcd_i64(abs_i64(num), den);
            if (gg > 1) { num /= gg; den /= gg; }
            *c = expr_copy(ci); *p = num; *q = den;
            ok = true;
            break;
        }
    }
    if (s) expr_free(s);
    return ok;
}

/* Nesting depth of series_split_symbolic_powers (it recurses through the
 * expander, at most 4 deep).  File-scope so series_init can register it with
 * the TimeConstrained unwind registry: a deadline that fires inside the pass
 * skips the decrement, and a depth left raised disabled the pass for the rest
 * of the session. */
static int g_split_powers_depth = 0;

static Expr* series_split_symbolic_powers(Expr* f, Expr* x, Expr* x0, int64_t n,
                                          bool leading_only, const AssumeCtx* assume,
                                          bool* handled) {
    *handled = false;
    if (!is_lit_zero(x0) || g_split_powers_depth > 4) return NULL;
    bool is_times = has_symbol_head(f, "Times");
    size_t m = is_times ? f->data.function.arg_count : 1;
    Expr** fac = is_times ? f->data.function.args : &f;
    /* Only a symbolic power of a non-trivial base, or a Bessel function of
     * symbolic order, starts this; a bare x^a factor alone is the existing
     * prefactor pass's (try_factor_power_prefactor). */
    bool need = false;
    for (size_t i = 0; i < m && !need; i++) {
        Expr* a = fac[i];
        if (series_symbolic_power(a, x) && !expr_eq(a->data.function.args[0], x) &&
            series_vanishes_at(a->data.function.args[0], x, x0)) need = true;
        else if ((has_symbol_head(a, "BesselJ") || has_symbol_head(a, "BesselI")) &&
                 a->data.function.arg_count == 2 &&
                 !expr_is_numeric_quantity(a->data.function.args[0]) &&
                 expr_free_of(a->data.function.args[0], x) &&
                 !expr_free_of(a->data.function.args[1], x)) need = true;
    }
    if (!need) return NULL;
    /* Expand the Bessel factors into their (u/2)^nu 0F1~ form first. */
    size_t cap = 3 * m + 1;
    Expr** work = calloc(cap, sizeof(Expr*));
    size_t nw = 0;
    for (size_t i = 0; i < m; i++) {
        Expr* a = fac[i];
        Expr* rew = (has_symbol_head(a, "BesselJ") || has_symbol_head(a, "BesselI"))
                        ? series_bessel_0f1_rewrite(a, x, x0) : NULL;
        if (rew) {
            /* rew = Times[Times[2^-nu, u^nu], 0F1~]: three factors. */
            Expr* pre = rew->data.function.args[0];
            work[nw++] = expr_copy(pre->data.function.args[0]);
            work[nw++] = expr_copy(pre->data.function.args[1]);
            work[nw++] = expr_copy(rew->data.function.args[1]);
            expr_free(rew);
        } else {
            work[nw++] = expr_copy(a);
        }
    }
    Expr** pre = calloc(nw, sizeof(Expr*));
    Expr** rest = calloc(2 * nw, sizeof(Expr*));
    size_t npre = 0, nrest = 0;
    bool ok = true;
    g_split_powers_depth++;
    for (size_t i = 0; ok && i < nw; i++) {
        Expr* a = work[i];
        if (!series_symbolic_power(a, x)) { rest[nrest++] = expr_copy(a); continue; }
        Expr* g = a->data.function.args[0];
        Expr* alpha = a->data.function.args[1];
        if (expr_eq(g, x)) { pre[npre++] = expr_copy(a); continue; }
        /* A base that does not vanish at 0 is an ordinary analytic power. */
        if (!series_vanishes_at(g, x, x0)) { rest[nrest++] = expr_copy(a); continue; }
        Expr* c; int64_t p, q;
        if (!series_leading_monomial(g, x, x0, assume, &c, &p, &q)) { ok = false; break; }
        if (p == 0) { expr_free(c); rest[nrest++] = expr_copy(a); continue; }
        /* g = c x^r (1 + u), r = p/q.  g^alpha = (c x^r)^alpha (1 + u)^alpha;
         * (c x^r)^alpha splits as c^alpha x^(r alpha) exactly when c > 0 and
         * -1 < r <= 1 (Arg[c x^r] = r Arg[x] then stays in (-Pi, Pi]); else
         * it is kept whole -- (-x + x^2)^b = (-x)^b (1 - x)^b. */
        Expr* r = (q == 1) ? expr_new_integer(p) : make_rational(p, q);
        Expr* mono = simp(mk_times(expr_copy(c), mk_power(expr_copy(x), expr_copy(r))));
        if (so_real_number_sign(c) > 0 && p > -q && p <= q) {
            pre[npre++] = simp(mk_power(expr_copy(x), mk_times(expr_copy(r), expr_copy(alpha))));
            rest[nrest++] = simp(mk_power(expr_copy(c), expr_copy(alpha)));
        } else {
            pre[npre++] = mk_power(expr_copy(mono), expr_copy(alpha));
        }
        rest[nrest++] = mk_power(simp(mk_times(expr_copy(g), mk_power(mono, expr_new_integer(-1)))),
                                 expr_copy(alpha));
        expr_free(r);
        expr_free(c);
    }
    Expr* out = NULL;
    if (ok && npre > 0) {
        *handled = true;
        Expr* body = simp(expr_new_function(mk_symbol("Times"), rest, nrest));
        nrest = 0;
        Expr* s = do_series_single(body, x, x0, n, leading_only, assume);
        expr_free(body);
        if (s) {
            Expr* pf = simp(expr_new_function(mk_symbol("Times"), pre, npre));
            npre = 0;
            out = mk_times(pf, s);
        }
    }
    g_split_powers_depth--;
    for (size_t i = 0; i < npre; i++) expr_free(pre[i]);
    for (size_t i = 0; i < nrest; i++) expr_free(rest[i]);
    for (size_t i = 0; i < nw; i++) expr_free(work[i]);
    free(pre); free(rest); free(work);
    return out;
}

static SeriesObj* series_expand(Expr* e, SeriesCtx* ctx) {
    /* Early out: free of x => constant series. */
    if (expr_free_of(e, ctx->x)) {
        return so_from_constant(e, ctx->x, ctx->x0, ctx->order, 1);
    }
    /* e == x => identity series. */
    if (expr_eq(e, ctx->x)) {
        return so_from_variable(ctx->x, ctx->x0, ctx->order, 1);
    }

    /* e is itself a SeriesData about the same (x, x0): adopt it directly. This
     * lets expressions that embed a series flow through the expander -- notably
     * the Exp[exp*Log[base]] rewrite series_power uses for series exponents, and
     * Series[] of an expression that already contains a SeriesData. A series
     * about a different variable or point cannot be merged here, so we bail. */
    if (is_series_data(e)) {
        SeriesObj* s = so_from_seriesdata(e);
        if (!s) return NULL;
        if (!expr_eq(s->x, ctx->x) || !expr_eq(s->x0, ctx->x0)) {
            so_free(s);
            return NULL;
        }
        return s;
    }

    if (e->type == EXPR_FUNCTION) {
        const char* head = (e->data.function.head->type == EXPR_SYMBOL)
                               ? e->data.function.head->data.symbol.name : NULL;
        /* ---- Nowhere-holomorphic heads: Abs, Sign, Re, Im, Conjugate, Arg of
         * an x-dependent argument have no Taylor series in x.  They collapse
         * to an analytic expression only when the argument is real near x0
         * with a known sign there (series_resolve_nonholomorphic); otherwise
         * the expansion declines here, and builtin_series keeps such a factor
         * outside the series (series_split_opaque).  Taylor-via-D used to
         * expand them into Derivative[k][Abs][x0] "coefficients". ---- */
        if (head && e->data.function.arg_count == 1 && series_nonholomorphic_head(head)) {
            Expr* rep = series_resolve_nonholomorphic(head, e->data.function.args[0],
                                                      ctx->x, ctx->x0, ctx->assume);
            if (!rep) return NULL;
            SeriesObj* r = series_expand_nested(rep, ctx);
            expr_free(rep);
            return r;
        }
        /* UnitStep[g] under assumptions that sign g (on the neighbourhood, or
         * at x0 where g does not vanish): the constant 1 / 0.  With no such
         * assumption it falls through to Taylor-via-D, which reads the same
         * constant off the value at x0 away from a jump. */
        if (ctx->assume && head == SYM_UnitStep && e->data.function.arg_count == 1) {
            int sg = series_arg_sign(e->data.function.args[0], ctx->x, ctx->x0, ctx->assume);
            if (sg != 0) {
                Expr* c = expr_new_integer(sg > 0 ? 1 : 0);
                SeriesObj* r = so_from_constant(c, ctx->x, ctx->x0, ctx->order, 1);
                expr_free(c);
                return r;
            }
        }
        /* ---- Piecewise-real heads expanded on their branch: Max / Min pick
         * the argument that is strictly largest / smallest at x0, Clip the
         * branch its argument is strictly inside, Boole the constant its
         * condition takes, a step function the integer it takes at x0.
         * These follow the real line; at a branch point
         * (two arguments meeting, a clip bound or a condition boundary hit at
         * x0) or when the values cannot be compared they decline. ---- */
        if (head && (head == SYM_Max || head == SYM_Min || head == SYM_Clip ||
                     head == SYM_Boole || head == SYM_Floor || head == SYM_Ceiling ||
                     head == SYM_Round || head == SYM_IntegerPart ||
                     head == SYM_FractionalPart || head == SYM_Mod || head == SYM_Quotient)) {
            Expr* branch = series_piecewise_branch(e, ctx->x, ctx->x0);
            if (!branch) return NULL;
            SeriesObj* r = series_expand_nested(branch, ctx);
            expr_free(branch);
            return r;
        }
        /* Sqrt[g^2] == Abs[g]: when g's sign is known (a stronger fact than the
         * side of x0 the generic Power handler's phase uses) resolve it here,
         * mirroring the Abs kernel above. Only fires for a provably-signed g,
         * so Sqrt[g^2] = ±g holds identically. */
        if (ctx->assume && head && head == SYM_Power &&
            e->data.function.arg_count == 2) {
            Expr* b  = e->data.function.args[0];
            Expr* ex = e->data.function.args[1];
            if (has_symbol_head(b, "Power") && b->data.function.arg_count == 2 &&
                b->data.function.args[1]->type == EXPR_INTEGER &&
                b->data.function.args[1]->data.integer == 2 &&
                has_symbol_head(ex, "Rational") && ex->data.function.arg_count == 2 &&
                ex->data.function.args[0]->type == EXPR_INTEGER &&
                ex->data.function.args[0]->data.integer == 1 &&
                ex->data.function.args[1]->type == EXPR_INTEGER &&
                ex->data.function.args[1]->data.integer == 2) {
                Expr* g = b->data.function.args[0];
                if (assume_known_positive(ctx->assume, g))
                    return series_expand_nested(g, ctx);
                if (assume_known_negative(ctx->assume, g)) {
                    Expr* neg = simp(mk_times(expr_new_integer(-1), expr_copy(g)));
                    SeriesObj* r = series_expand_nested(neg, ctx);
                    expr_free(neg);
                    return r;
                }
            }
        }
        /* ---- Plus ---- */
        if (head && head == SYM_Plus) {
            if (is_lit_zero(ctx->x0)) {
                SeriesObj* poly = so_from_expanded_polynomial(e, ctx);
                if (poly) return poly;
            }
            {
                SeriesObj* viac = series_plus_via_carrier(e, ctx);
                if (viac) return viac;
            }
            SeriesObj* acc = NULL;
            for (size_t i = 0; i < e->data.function.arg_count; i++) {
                SeriesObj* t = series_expand_nested(e->data.function.args[i], ctx);
                if (!t) { if (acc) so_free(acc); return NULL; }
                if (!acc) acc = t;
                else { SeriesObj* sum = so_add(acc, t); so_free(acc); so_free(t); acc = sum; }
            }
            if (!acc) acc = so_from_constant(expr_new_integer(0), ctx->x, ctx->x0, ctx->order, 1);
            return acc;
        }
        /* ---- Times ---- */
        if (head && head == SYM_Times) {
            /* A factor 1/b^k with b's series sparse and rational (a short
             * polynomial: Sin[x]/(1 + x^2)) is divided out of the product of
             * the other factors by the long-division recurrence instead of
             * multiplying by its inverse (so_div_sparse) -- the same exact
             * coefficients, without a common denominator over all of them. */
            size_t na = e->data.function.arg_count;
            SeriesObj** dv = calloc(na ? na : 1, sizeof(SeriesObj*));
            int64_t* dk = calloc(na ? na : 1, sizeof(int64_t));
            size_t nd = 0;
            SeriesObj* acc = NULL;
            bool fail = false;
            for (size_t i = 0; i < na && !fail; i++) {
                Expr* fi = e->data.function.args[i];
                if (has_symbol_head(fi, "Power") && fi->data.function.arg_count == 2 &&
                    fi->data.function.args[1]->type == EXPR_INTEGER &&
                    fi->data.function.args[1]->data.integer < 0 &&
                    fi->data.function.args[1]->data.integer > INT64_MIN &&
                    !expr_free_of(fi->data.function.args[0], ctx->x)) {
                    SeriesObj* bs = series_expand_nested(fi->data.function.args[0], ctx);
                    int64_t nz = bs ? so_rational_nnz(bs) : -1;
                    if (bs && nz > 0 && nz <= SO_SPARSE_DIV_TERMS) {
                        dv[nd] = bs;
                        dk[nd++] = -fi->data.function.args[1]->data.integer;
                        continue;
                    }
                    if (bs) so_free(bs);
                }
                SeriesObj* t = series_expand_nested(fi, ctx);
                if (!t) { fail = true; break; }
                if (!acc) acc = t;
                else { SeriesObj* mul = so_mul(acc, t); so_free(acc); so_free(t); acc = mul; }
            }
            if (!fail && !acc) acc = so_from_constant(expr_new_integer(1), ctx->x, ctx->x0, ctx->order, 1);
            for (size_t j = 0; j < nd && !fail; j++) {
                for (int64_t m = 0; m < dk[j] && !fail; m++) {
                    SeriesObj* q = so_div_sparse(acc, dv[j]);
                    if (!q && so_poll_abort()) { fail = true; break; }
                    if (!q) {
                        /* the numerator is not rational: multiply by the inverse */
                        SeriesObj* inv = so_pow_int(dv[j], -(dk[j] - m));
                        if (!inv) { fail = true; break; }
                        q = so_mul(acc, inv);
                        so_free(inv);
                        m = dk[j];
                    }
                    so_free(acc);
                    acc = q;
                }
            }
            for (size_t j = 0; j < nd; j++) so_free(dv[j]);
            free(dv); free(dk);
            if (fail) { if (acc) so_free(acc); return NULL; }
            return acc;
        }
        /* ---- Power ---- */
        if (head && head == SYM_Power && e->data.function.arg_count == 2) {
            Expr* base = e->data.function.args[0];
            Expr* exp  = e->data.function.args[1];
            bool base_has_x = !expr_free_of(base, ctx->x);
            bool exp_has_x  = !expr_free_of(exp, ctx->x);
            if (!base_has_x && !exp_has_x) {
                return so_from_constant(e, ctx->x, ctx->x0, ctx->order, 1);
            }
            if (base_has_x && !exp_has_x) {
                SeriesObj* bs = series_expand_nested(base, ctx);
                if (!bs) return NULL;
                /* The branch phase of a vanishing base (Sqrt[x^2] = x Sqrt[x^2]/x)
                 * is resolved by ctx->tsign, or kept symbolic in x - x0. */
                SeriesObj* r = so_pow_expr(bs, exp, ctx->tsign, ctx->assume);
                so_free(bs);
                return r;
            }
            /* A constant base 0 or infinity has no Log: c^exp is locally
             * constant in exp (0 / ComplexInfinity / Infinity by the sign of
             * Re exp) and has no power series.  The rewrite below read 0^x
             * as Exp[x Log[0]] = 1 - Infinity x + ... (#151). */
            if (!base_has_x && (is_lit_zero(base) || has_infinity(base))) return NULL;
            /* Exponent depends on x: rewrite as Exp[exp * Log[base]] and recurse. */
            Expr* log_base = mk_fn1("Log", expr_copy(base));
            Expr* prod = mk_times(expr_copy(exp), log_base);
            Expr* rew = mk_fn1("Exp", prod);
            SeriesObj* r = series_expand_nested(rew, ctx);
            expr_free(rew);
            return r;
        }
        /* ---- Log[x]-at-x=0 symbolic coefficient ---- */
        if (head && head == SYM_Log && e->data.function.arg_count == 1) {
            Expr* arg = e->data.function.args[0];
            /* Log[c*(x-x0)^r * (1+u)] = r*Log[x-x0] + Log[c] + Log[1+u].
             * For x0 = 0 and arg = x, this is Log[x] -- keep symbolic. */
            if (expr_eq(arg, ctx->x) && is_lit_zero(ctx->x0)) {
                return so_from_constant(e, ctx->x, ctx->x0, ctx->order, 1);
            }
            /* Maxima-style sp2log fast path: if arg = a + b*x^(p/q) with a, b
             * both free of x and both non-zero, rewrite as
             *   Log[a] + Log[1 + (b/a)*x^(p/q)]
             * so the Log1p kernel sees a pure monomial inner and the monomial
             * binomial fast path kicks in. Only applies at x0 = 0 because the
             * rewrite needs x -> x - x0 translation otherwise. */
            if (is_lit_zero(ctx->x0)) {
                Expr* a; Expr* b; int64_t en, ed;
                if (series_split_two_term(arg, ctx->x, &a, &b, &en, &ed)) {
                    /* Guard against self-recursion: when a is already 1, the
                     * rewrite Log[1] + Log[1 + b*x^c] reduces back to the
                     * original Log[1 + b*x^c] and we'd loop. Require a != 1. */
                    bool a_is_one = (a->type == EXPR_INTEGER && a->data.integer == 1);
                    /* Log[a] + Log[1 + (b/a) x^c] takes the principal sheet:
                     * wrong for a negative real a and a non-real b, where
                     * the side of the cut moves with x (so_apply_log). */
                    bool cut = so_is_negative_real(a) && so_is_nonreal_number(b);
                    if (!a_is_one && !cut && !is_lit_zero(a) && !is_lit_zero(b)) {
                        Expr* inv_a = simp(mk_power(expr_copy(a), expr_new_integer(-1)));
                        Expr* b_over_a = simp(mk_times(b, inv_a));
                        Expr* exp_expr = (ed == 1) ? expr_new_integer(en) : make_rational(en, ed);
                        Expr* x_pow = simp(mk_power(expr_copy(ctx->x), exp_expr));
                        Expr* monom = simp(mk_times(b_over_a, x_pow));
                        Expr* inner = simp(mk_plus(expr_new_integer(1), monom));
                        Expr* log1pu = mk_fn1("Log", inner);
                        Expr* log_a = simp(mk_fn1("Log", a));
                        Expr* rewrite = simp(mk_plus(log_a, log1pu));
                        SeriesObj* r = series_expand_nested(rewrite, ctx);
                        expr_free(rewrite);
                        if (r) return r;
                        /* Fall through to the generic path on failure. */
                    } else {
                        expr_free(a); expr_free(b);
                    }
                }
            }
            /* General: expand arg, split leading monomial if vanishing. */
            SeriesObj* as = series_expand_nested(arg, ctx);
            if (!as) return NULL;
            so_trim_leading_exact(as);
            so_trim_leading_symbolic(as);
            if (as->coef_count == 0) { so_free(as); return NULL; }
            int64_t nmin = as->nmin;
            if (nmin == 0) {
                SeriesObj* r = so_apply_log(as);
                so_free(as);
                return r;
            }
            /* nmin != 0: arg vanishes (or blows up) at x0. Peel off
             * (x-x0)^(nmin/den) and treat its log as a symbolic constant. */
            Expr* a0 = expr_copy(as->coefs[0]);
            Expr* inv_a0 = simp(mk_power(expr_copy(a0), expr_new_integer(-1)));
            SeriesObj* a_scaled = so_scalar_mul(inv_a0, as);
            expr_free(inv_a0);
            SeriesObj* shifted = so_shift_by_rational(a_scaled, -nmin, as->den);
            so_free(a_scaled);
            SeriesObj* log_rest = so_apply_log(shifted);
            so_free(shifted); so_free(as);
            if (!log_rest) { expr_free(a0); return NULL; }
            /* Add the symbolic Log of the leading monomial, Log[a0 (x-x0)^r]. */
            Expr* extra = so_log_lead_const(a0, nmin, log_rest->den, ctx->x,
                                            ctx->x0, ctx->tsign, ctx->assume);
            expr_free(a0);
            SeriesObj* extras = so_from_constant(extra, log_rest->x, log_rest->x0, log_rest->order, log_rest->den);
            expr_free(extra);
            SeriesObj* r = so_add(extras, log_rest);
            so_free(extras); so_free(log_rest);
            return r;
        }
        /* ---- Zeta[x]: custom expansions about x0 = 1 (Laurent, introducing
         * the Stieltjes constants) and x0 = 0 (low-order Taylor). ---- */
        if (head && head == SYM_Zeta && e->data.function.arg_count == 1 &&
            expr_eq(e->data.function.args[0], ctx->x)) {
            SeriesObj* z = series_zeta_at(ctx);
            if (z) return z;
            /* unsupported point/order: fall through to generic differentiation */
        }
        /* ---- Zeta[u] with u(x0) = 1, u not the bare variable: the pole of
         * zeta composed through u.  Taylor-via-D cannot expand it (every
         * derivative is ComplexInfinity at the pole), so substitute the
         * Laurent expansion that defines the Stieltjes constants,
         *     zeta(u) = 1/w + Sum_{k>=0} (-1)^k gamma_k/k! w^k,  w = u - 1,
         * truncated where w^k (valuation >= k, as w(x0) = 0) falls below the
         * requested order.  Zeta[1 + 1/n] at n -> Infinity is this shape after
         * the 1/n remap. ---- */
        if (head && head == SYM_Zeta && e->data.function.arg_count == 1 &&
            !expr_eq(e->data.function.args[0], ctx->x) &&
            !expr_free_of(e->data.function.args[0], ctx->x) &&
            ctx->order >= 0) {
            Expr* u = e->data.function.args[0];
            arith_warnings_mute_push();
            Expr* u0 = simp(mk_fn2("ReplaceAll", expr_copy(u),
                                   mk_fn2("Rule", expr_copy(ctx->x), expr_copy(ctx->x0))));
            arith_warnings_mute_pop();
            bool at_pole = u0 && u0->type == EXPR_INTEGER && u0->data.integer == 1;
            if (u0) expr_free(u0);
            Expr* w = at_pole ? simp(mk_plus(expr_copy(u), expr_new_integer(-1))) : NULL;
            /* w^(M+1), the first dropped term, must lie past the O-term:
             * (M + 1) v_w >= order (series_inner_valuation). */
            int64_t M = ctx->order + 1, wn, wd;
            if (at_pole) {
                if (!series_inner_valuation(w, ctx, &wn, &wd)) M = -1;
                else {
                    int64_t need = series_terms_for_valuation(ctx->order, wn, wd);
                    if (need < 0) M = -1;
                    else if (need > M) M = need;
                }
            }
            if (at_pole && M < 0) { expr_free(w); w = NULL; at_pole = false; }
            if (at_pole) {
                Expr* rewrite = mk_power(expr_copy(w), expr_new_integer(-1));
                for (int64_t k = 0; k <= M; k++) {
                    Expr* c;
                    if (k == 0) c = mk_symbol("EulerGamma");
                    else c = mk_times(expr_new_integer((k % 2 == 0) ? 1 : -1),
                                 mk_times(mk_power(mk_fn1("Factorial", expr_new_integer(k)),
                                                   expr_new_integer(-1)),
                                          mk_fn1("StieltjesGamma", expr_new_integer(k))));
                    Expr* term = k == 0 ? c
                        : mk_times(c, mk_power(expr_copy(w), expr_new_integer(k)));
                    rewrite = mk_plus(rewrite, term);
                }
                expr_free(w);
                SeriesObj* r = series_expand_nested(rewrite, ctx);
                expr_free(rewrite);
                if (r) return r;
            }
        }
        /* ---- Gamma / PolyGamma / Beta at a pole.  Taylor-via-D cannot expand
         * them there (every derivative is ComplexInfinity), so shift the argument
         * off the pole with the functional equations, leaving a factor analytic
         * at x0 and an explicit rational part that carries the singularity:
         *     Gamma[u]       = Gamma[u + n + 1] / (u (u + 1) ... (u + n))
         *     PolyGamma[m,u] = PolyGamma[m, u + n + 1]
         *                        - (-1)^m m! Sum_{k=0..n} (u + k)^-(m+1)
         *     Beta[a, b]     = Gamma[a] Gamma[b] / Gamma[a + b]
         * where u(x0) = -n, n a non-negative integer (any n: a pole far out
         * builds a long product, which is slow, not refused).  The product / sum rules
         * then yield the Laurent series: Gamma[s] at 0 -> 1/s - EulerGamma + ...,
         * PolyGamma[s] at 0 -> -1/s - EulerGamma + ... ---- */
        if (head && (head == SYM_Gamma || head == SYM_PolyGamma) &&
            (e->data.function.arg_count == 1 || e->data.function.arg_count == 2)) {
            bool is_gamma = head == SYM_Gamma;
            Expr* m = NULL;                    /* PolyGamma order (borrowed) */
            Expr* u = NULL;                    /* argument (borrowed) */
            if (is_gamma && e->data.function.arg_count == 1) {
                u = e->data.function.args[0];
            } else if (!is_gamma && e->data.function.arg_count == 1) {
                u = e->data.function.args[0];  /* PolyGamma[u] = digamma */
            } else if (!is_gamma && e->data.function.args[0]->type == EXPR_INTEGER &&
                       e->data.function.args[0]->data.integer >= 0 &&
                       e->data.function.args[0]->data.integer < SERIES_PARAM_RANGE) {
                m = e->data.function.args[0];
                u = e->data.function.args[1];
            }
            if (u && !expr_free_of(u, ctx->x)) {
                arith_warnings_mute_push();
                Expr* u0 = simp(mk_fn2("ReplaceAll", expr_copy(u),
                                       mk_fn2("Rule", expr_copy(ctx->x), expr_copy(ctx->x0))));
                arith_warnings_mute_pop();
                bool pole = u0 && u0->type == EXPR_INTEGER &&
                            u0->data.integer <= 0 && u0->data.integer > -SERIES_PARAM_RANGE;
                int64_t n = pole ? -u0->data.integer : 0;
                if (u0) expr_free(u0);
                if (pole) {
                    Expr* shifted = mk_plus(expr_copy(u), expr_new_integer(n + 1));
                    Expr* rewrite;
                    if (is_gamma) {
                        Expr* den = expr_copy(u);
                        for (int64_t k = 1; k <= n; k++)
                            den = mk_times(den, mk_plus(expr_copy(u), expr_new_integer(k)));
                        rewrite = mk_times(mk_fn1("Gamma", shifted),
                                           mk_power(den, expr_new_integer(-1)));
                    } else {
                        int64_t mo = m ? m->data.integer : 0;
                        /* (-1)^m m! */
                        int64_t fact = 1;
                        for (int64_t k = 2; k <= mo; k++) fact *= k;   /* mo <= 20 safe */
                        Expr* coef = mo <= 20
                            ? expr_new_integer((mo % 2 ? -1 : 1) * fact)
                            : mk_times(mk_power(expr_new_integer(-1), expr_new_integer(mo)),
                                       mk_fn1("Factorial", expr_new_integer(mo)));
                        Expr* sum = expr_new_integer(0);
                        for (int64_t k = 0; k <= n; k++)
                            sum = mk_plus(sum, mk_power(
                                      mk_plus(expr_copy(u), expr_new_integer(k)),
                                      expr_new_integer(-(mo + 1))));
                        Expr* pg = m ? mk_fn2("PolyGamma", expr_copy(m), shifted)
                                     : mk_fn1("PolyGamma", shifted);
                        rewrite = mk_plus(pg, mk_times(expr_new_integer(-1),
                                                       mk_times(coef, sum)));
                    }
                    SeriesObj* r = series_expand_nested(rewrite, ctx);
                    expr_free(rewrite);
                    if (r) return r;
                }
            }
        }
        if (head && head == SYM_Beta && e->data.function.arg_count == 2 &&
            !expr_free_of(e, ctx->x)) {
            Expr* A = e->data.function.args[0];
            Expr* B = e->data.function.args[1];
            /* Only at a pole of a Gamma factor; elsewhere Taylor-via-D keeps
             * the Beta/PolyGamma spelling of the coefficients. */
            bool pole = false;
            for (int w = 0; w < 2 && !pole; w++) {
                arith_warnings_mute_push();
                Expr* v0 = simp(mk_fn2("ReplaceAll", expr_copy(w ? B : A),
                                       mk_fn2("Rule", expr_copy(ctx->x), expr_copy(ctx->x0))));
                arith_warnings_mute_pop();
                pole = v0 && v0->type == EXPR_INTEGER && v0->data.integer <= 0;
                if (v0) expr_free(v0);
            }
            if (pole) {
                Expr* rewrite = mk_times(mk_times(mk_fn1("Gamma", expr_copy(A)),
                                                  mk_fn1("Gamma", expr_copy(B))),
                                         mk_power(mk_fn1("Gamma", mk_plus(expr_copy(A), expr_copy(B))),
                                                  expr_new_integer(-1)));
                SeriesObj* r = series_expand_nested(rewrite, ctx);
                expr_free(rewrite);
                if (r) return r;
            }
        }
        /* ---- PolyLog[s, u] with u(x0) = 0: the defining series ----
         * Li_s(u) = Sum_{k>=1} u^k/k^s, composed through u's own series (the
         * order s free of x, any value).  Taylor-via-D cannot get here: the
         * derivative Li_(s-1)(u) u'/u is 0/0 at u = 0, so Series[PolyLog[2, t],
         * {t, 0, 3}] and every Limit of Log[t] PolyLog[2, t] at t = 0 (an
         * endpoint value of the polylogarithm ladder) used to stay unevaluated. */
        if (head && head == SYM_PolyLog && e->data.function.arg_count == 2 &&
            expr_free_of(e->data.function.args[0], ctx->x) &&
            !expr_free_of(e->data.function.args[1], ctx->x)) {
            SeriesObj* inner = series_expand_nested(e->data.function.args[1], ctx);
            if (inner) {
                Expr* c; SeriesObj* u;
                so_split_constant(inner, &c, &u);
                bool zero = is_lit_zero(c);
                expr_free(c);
                SeriesObj* r = NULL;
                if (zero && u->nmin >= 1) {
                    int64_t N = (u->order - u->nmin) / u->nmin + 2;
                    if (N < 2) N = 2;
                    Expr** k = calloc((size_t)N, sizeof(Expr*));
                    k[0] = expr_new_integer(0);
                    for (int64_t j = 1; j < N; j++)
                        k[j] = simp(mk_power(expr_new_integer(j),
                                    mk_times(expr_new_integer(-1),
                                             expr_copy(e->data.function.args[0]))));
                    r = so_compose_scalar_kernel(k, (size_t)N, u);
                    for (int64_t j = 0; j < N; j++) expr_free(k[j]);
                    free(k);
                }
                so_free(u);
                so_free(inner);
                if (r) return r;
            }
        }
        /* ---- LogGamma[u] with u(x0) = 0: the recurrence
         *     LogGamma[u] = LogGamma[1 + u] - Log[u],
         * exact for every u off the cut (-Infinity, 0] and on it as well,
         * where LogGamma and Log take their values from above alike (log
         * Gamma(-1/2) = log Gamma(1/2) - Log[-1/2]).  LogGamma[1 + u] is
         * analytic at 0 and Log[u] keeps its symbolic Log[x] term, so
         * Series[LogGamma[x], {x, 0, 3}] = -Log[x] - EulerGamma x + Pi^2/12 x^2
         * + ...; Taylor-via-D had every derivative infinite there. ---- */
        if (head == SYM_LogGamma && e->data.function.arg_count == 1 &&
            series_vanishes_at(e->data.function.args[0], ctx->x, ctx->x0)) {
            Expr* u = e->data.function.args[0];
            Expr* rew = mk_plus(mk_fn1("LogGamma", mk_plus(expr_new_integer(1), expr_copy(u))),
                                mk_times(expr_new_integer(-1), mk_fn1("Log", expr_copy(u))));
            SeriesObj* r = series_expand_nested(rew, ctx);
            expr_free(rew);
            if (r) return r;
        }
        /* ---- PolyLog[2, u] with u(x0) = 1: Euler's reflection
         *     Li2(u) = Pi^2/6 - Log[u] Log[1 - u] - Li2(1 - u),
         * which holds on the whole plane, the common cut [1, Infinity) of
         * Li2 and Log[1 - u] included (both take their values from below
         * there).  Li2(1 - u) then has its defining series and Log[1 - u]
         * its symbolic leading term: Series[PolyLog[2, x], {x, 1, 2}] =
         * Pi^2/6 + (1 - Log[1 - x]) (x - 1) + ... ---- */
        if (head == SYM_PolyLog && e->data.function.arg_count == 2 &&
            e->data.function.args[0]->type == EXPR_INTEGER &&
            e->data.function.args[0]->data.integer == 2 &&
            !expr_free_of(e->data.function.args[1], ctx->x)) {
            Expr* u = e->data.function.args[1];
            Expr* um1 = mk_plus(expr_copy(u), expr_new_integer(-1));
            bool at_one = series_vanishes_at(um1, ctx->x, ctx->x0);
            expr_free(um1);
            if (at_one) {
                Expr* omu = mk_plus(expr_new_integer(1), mk_times(expr_new_integer(-1), expr_copy(u)));
                Expr* rew = mk_plus(mk_times(make_rational(1, 6),
                                             mk_power(mk_symbol("Pi"), expr_new_integer(2))),
                            mk_plus(mk_times(expr_new_integer(-1),
                                             mk_times(mk_fn1("Log", expr_copy(u)),
                                                      mk_fn1("Log", expr_copy(omu)))),
                                    mk_times(expr_new_integer(-1),
                                             mk_fn2("PolyLog", expr_new_integer(2), omu))));
                SeriesObj* r = series_expand_nested(rew, ctx);
                expr_free(rew);
                if (r) return r;
            }
        }
        /* ---- LogIntegral[u] with u(x0) = 1: LogIntegral[u] = Ei(w), w = Log[u]
         * (the two cuts agree: (-Infinity, 1) for li, the image of Ei's
         * (-Infinity, 0) and of Log's), and about w = 0
         *     Ei(w) = EulerGamma + (Log[w] - Log[1/w])/2 + Sum_{k>=1} w^k/(k k!),
         * where (Log[w] - Log[1/w])/2 is Log[w] off the negative axis and the
         * real Log|w| on it -- Ei's value there.  The sum is composed through
         * w's series; the Log pair keeps its symbolic leading terms in x - x0,
         * as ExpIntegralEi does at 0. ---- */
        if (head == SYM_LogIntegral && e->data.function.arg_count == 1) {
            Expr* u = e->data.function.args[0];
            Expr* um1 = mk_plus(expr_copy(u), expr_new_integer(-1));
            bool at_one = series_vanishes_at(um1, ctx->x, ctx->x0);
            expr_free(um1);
            SeriesObj* ws = NULL;
            Expr* w = at_one ? mk_fn1("Log", expr_copy(u)) : NULL;
            if (w) ws = series_expand_nested(w, ctx);
            SeriesObj* r = NULL;
            if (ws) {
                Expr* c; SeriesObj* wu;
                so_split_constant(ws, &c, &wu);
                if (is_lit_zero(c) && wu->nmin >= 1) {
                    int64_t N = (wu->order - wu->nmin) / wu->nmin + 2;
                    if (N < 2) N = 2;
                    Expr** k = calloc((size_t)N, sizeof(Expr*));
                    k[0] = expr_new_integer(0);
                    for (int64_t j = 1; j < N; j++)
                        k[j] = simp(mk_power(mk_times(expr_new_integer(j),
                                                      mk_fn1("Factorial", expr_new_integer(j))),
                                             expr_new_integer(-1)));
                    SeriesObj* ein = so_compose_scalar_kernel(k, (size_t)N, wu);
                    for (int64_t j = 0; j < N; j++) expr_free(k[j]);
                    free(k);
                    Expr* lp = mk_plus(mk_symbol("EulerGamma"),
                                       mk_times(make_rational(1, 2),
                                                mk_plus(mk_fn1("Log", expr_copy(w)),
                                                        mk_times(expr_new_integer(-1),
                                                                 mk_fn1("Log", mk_power(expr_copy(w),
                                                                     expr_new_integer(-1)))))));
                    SeriesObj* ls = ein ? series_expand_nested(lp, ctx) : NULL;
                    expr_free(lp);
                    if (ein && ls) r = so_add(ls, ein);
                    if (ein) so_free(ein);
                    if (ls) so_free(ls);
                }
                expr_free(c);
                so_free(wu);
                so_free(ws);
            }
            if (w) expr_free(w);
            if (r) return r;
        }
        /* ---- Hypergeometric0F1[b, w] / Hypergeometric0F1Regularized[b, w],
         * b free of x, w(x0) = 0: the defining series
         *     0F1(; b; w) = Sum_k w^k / (k! (b)_k),
         *     0F1~(; b; w) = Sum_k w^k / (k! Gamma[b] (b)_k),
         * (b)_k spelled as the product b (b + 1) ... (b + k - 1), composed
         * through w's series.  Taylor-via-D only had the formal
         * Derivative[0, k][Hypergeometric0F1Regularized][b, 0]. ---- */
        if ((head == SYM_Hypergeometric0F1 || head == SYM_Hypergeometric0F1Regularized) &&
            e->data.function.arg_count == 2 && expr_free_of(e->data.function.args[0], ctx->x) &&
            !expr_free_of(e->data.function.args[1], ctx->x)) {
            SeriesObj* inner = series_expand_nested(e->data.function.args[1], ctx);
            SeriesObj* r = NULL;
            if (inner) {
                Expr* c; SeriesObj* u;
                so_split_constant(inner, &c, &u);
                Expr* b = e->data.function.args[0];
                bool reg = head == SYM_Hypergeometric0F1Regularized;
                /* b a non-positive integer: 0F1 has a pole there (declined);
                 * 0F1~ is entire, its terms 1/(k! Gamma[b + k]) vanishing
                 * while b + k <= 0, which the product form would read as
                 * 1/(ComplexInfinity 0). */
                bool b_pole = (b->type == EXPR_INTEGER && b->data.integer <= 0) ||
                              b->type == EXPR_BIGINT;
                if (is_lit_zero(c) && u->nmin >= 1 && (reg || !b_pole)) {
                    int64_t N = (u->order - u->nmin) / u->nmin + 2;
                    if (N < 2) N = 2;
                    Expr** k = calloc((size_t)N, sizeof(Expr*));
                    /* den_k = k! (b)_k [Gamma[b]], built incrementally. */
                    Expr* den = reg && !b_pole ? mk_fn1("Gamma", expr_copy(b)) : expr_new_integer(1);
                    for (int64_t j = 0; j < N; j++) {
                        if (j > 0)
                            den = mk_times(den, b_pole ? expr_new_integer(j)
                                : mk_times(expr_new_integer(j),
                                           mk_plus(expr_copy(b), expr_new_integer(j - 1))));
                        Expr* t = mk_power(expr_copy(den), expr_new_integer(-1));
                        if (b_pole)
                            t = mk_times(t, mk_power(mk_fn1("Gamma", mk_plus(expr_copy(b),
                                                     expr_new_integer(j))), expr_new_integer(-1)));
                        k[j] = simp(t);
                    }
                    expr_free(den);
                    r = so_compose_scalar_kernel(k, (size_t)N, u);
                    for (int64_t j = 0; j < N; j++) expr_free(k[j]);
                    free(k);
                }
                expr_free(c);
                so_free(u);
                so_free(inner);
            }
            if (r) return r;
        }
        /* ---- BesselJ[nu, u] / BesselI[nu, u], nu free of x and not a literal
         * integer (those have the kernel below), u(x0) = 0: the definition
         *     J_nu(u) = (u/2)^nu 0F1~(; nu + 1; -u^2/4),
         *     I_nu(u) = (u/2)^nu 0F1~(; nu + 1;  u^2/4),
         * with (u/2)^nu = 2^-nu u^nu exactly (dividing by 2 > 0 leaves Arg
         * unchanged).  A rational nu then expands through the Puiseux power;
         * a symbolic nu declines here (u^nu is no series in x) and is taken
         * by builtin_series, which keeps u^nu as a prefactor
         * (series_split_symbolic_powers).  Taylor-via-D had produced
         * BesselJ[n +- k, 0] "coefficients", Indeterminate as numbers. ---- */
        if ((head == SYM_BesselJ || head == SYM_BesselI) && e->data.function.arg_count == 2) {
            Expr* rew = series_bessel_0f1_rewrite(e, ctx->x, ctx->x0);
            if (rew) {
                SeriesObj* r = series_expand_nested(rew, ctx);
                expr_free(rew);
                if (r) return r;
            }
        }
        /* ---- BesselJ[n, u] / BesselI[n, u], n a literal integer, u(x0) = 0:
         * the defining power series composed through u's own series,
         *     J_n(u) = Sum_k (-1)^k (u/2)^(n+2k) / (k! (n+k)!),  n >= 0,
         *     I_n(u) = the same without (-1)^k,  J_-n = (-1)^n J_n, I_-n = I_n,
         * one composition of exact rational kernels where Taylor-via-D took a
         * derivative of the whole composite per padded order (2 BesselJ[1,
         * Sin[x]] - Sin[2 BesselJ[1, x]], which cancels to x^7). ---- */
        if (head && (head == SYM_BesselJ || head == SYM_BesselI) &&
            e->data.function.arg_count == 2 &&
            e->data.function.args[0]->type == EXPR_INTEGER &&
            e->data.function.args[0]->data.integer > -SERIES_PARAM_RANGE &&
            e->data.function.args[0]->data.integer < SERIES_PARAM_RANGE &&
            !expr_free_of(e->data.function.args[1], ctx->x)) {
            SeriesObj* inner = series_expand_nested(e->data.function.args[1], ctx);
            if (inner) {
                Expr* c; SeriesObj* u;
                so_split_constant(inner, &c, &u);
                bool zero = is_lit_zero(c);
                expr_free(c);
                SeriesObj* r = NULL;
                if (zero && u->nmin >= 1) {
                    int64_t nu = e->data.function.args[0]->data.integer;
                    bool is_j = head == SYM_BesselJ;
                    int64_t n = nu < 0 ? -nu : nu;
                    int64_t refl = (nu < 0 && is_j && (n % 2)) ? -1 : 1;
                    /* Kernel terms u^0 .. u^(N-1); a leading power u^n past them
                     * lies past the O-term and contributes nothing, so the
                     * kernel is NOT stretched to reach it (a large order n
                     * would size the table by n). */
                    int64_t N = (u->order - u->nmin) / u->nmin + 2;
                    Expr** k = calloc((size_t)N, sizeof(Expr*));
                    for (int64_t j = 0; j < N; j++) k[j] = expr_new_integer(0);
                    for (int64_t kk = 0; n + 2 * kk < N; kk++) {
                        int64_t m = n + 2 * kk;
                        int64_t sg = refl * ((is_j && (kk % 2)) ? -1 : 1);
                        Expr* den = mk_times(mk_power(expr_new_integer(2), expr_new_integer(m)),
                                     mk_times(mk_fn1("Factorial", expr_new_integer(kk)),
                                              mk_fn1("Factorial", expr_new_integer(n + kk))));
                        expr_free(k[m]);
                        k[m] = simp(mk_times(expr_new_integer(sg),
                                             mk_power(den, expr_new_integer(-1))));
                    }
                    r = so_compose_scalar_kernel(k, (size_t)N, u);
                    for (int64_t j = 0; j < N; j++) expr_free(k[j]);
                    free(k);
                }
                so_free(u);
                so_free(inner);
                if (r) return r;
            }
        }
        /* ---- WeierstrassP / WeierstrassPPrime[u, {g2, g3}], u(x0) = 0: the
         * Laurent series wp(u) = u^-2 + Sum_{k>=2} c_k u^(2k-2), c_2 = g2/20,
         * c_3 = g3/28, c_k = 3/((2k+1)(k-3)) Sum_{m=2}^{k-2} c_m c_(k-m)
         * (DLMF 23.9.2-3), and its derivative term by term, truncated past
         * the requested order (Series[WeierstrassPPrime[u, {g2, g3}], {u, 0, 3}]
         * = -2/u^3 + g2 u/10 + g3 u^2/7 + O[u]^4, WeierstrassPPrime#1). ---- */
        if (head && (head == SYM_WeierstrassP || head == SYM_WeierstrassPPrime) &&
            e->data.function.arg_count == 2 &&
            e->data.function.args[1]->type == EXPR_FUNCTION &&
            e->data.function.args[1]->data.function.arg_count == 2 &&
            expr_free_of(e->data.function.args[1], ctx->x) &&
            !expr_free_of(e->data.function.args[0], ctx->x) &&
            ctx->order >= 0) {
            Expr* u = e->data.function.args[0];
            Expr* u0 = replace_all_of(u, ctx->x, ctx->x0);
            bool zero = is_lit_zero(u0);
            expr_free(u0);
            if (zero) {
                bool prime = head == SYM_WeierstrassPPrime;
                Expr* g2 = e->data.function.args[1]->data.function.args[0];
                Expr* g3 = e->data.function.args[1]->data.function.args[1];
                /* The first dropped term is u^(2K) (u^(2K-1) for the
                 * derivative): 2K v >= order + v, v the valuation of u. */
                int64_t K = ctx->order / 2 + 4, vn, vd;
                int64_t need = series_inner_valuation(u, ctx, &vn, &vd)
                             ? series_terms_for_valuation(ctx->order, vn, vd) : -1;
                if (need < 0) goto weierstrass_decline;
                if (need / 2 + 2 > K) K = need / 2 + 2;
                Expr** c = calloc((size_t)(K + 1), sizeof(Expr*));
                c[2] = simp(mk_times(make_rational(1, 20), expr_copy(g2)));
                c[3] = simp(mk_times(make_rational(1, 28), expr_copy(g3)));
                for (int64_t k = 4; k <= K; k++) {
                    if (so_poll_abort()) { for (int64_t z = k; z <= K; z++) c[z] = expr_new_integer(0); break; }
                    Expr** pr = malloc((size_t)(k - 3) * sizeof(Expr*));
                    size_t np = 0;
                    for (int64_t m = 2; m <= k - 2; m++)
                        pr[np++] = mk_times(expr_copy(c[m]), expr_copy(c[k - m]));
                    Expr* sum = mk_fn(mk_symbol("Plus"), pr, np);
                    free(pr);
                    c[k] = simp(mk_fn1("Expand", mk_times(make_rational(3, (2 * k + 1) * (k - 3)), sum)));
                }
                Expr** t = malloc((size_t)(K + 1) * sizeof(Expr*));
                size_t nt = 0;
                t[nt++] = prime ? mk_times(expr_new_integer(-2), mk_power(expr_copy(u), expr_new_integer(-3)))
                                : mk_power(expr_copy(u), expr_new_integer(-2));
                for (int64_t k = 2; k <= K; k++) {
                    int64_t p = 2 * k - 2;
                    t[nt++] = prime
                        ? mk_times(mk_times(expr_new_integer(p), expr_copy(c[k])),
                                   mk_power(expr_copy(u), expr_new_integer(p - 1)))
                        : mk_times(expr_copy(c[k]), mk_power(expr_copy(u), expr_new_integer(p)));
                }
                for (int64_t k = 2; k <= K; k++) expr_free(c[k]);
                free(c);
                Expr* sum = simp(mk_fn(mk_symbol("Plus"), t, nt));
                free(t);
                SeriesObj* r = series_expand_nested(sum, ctx);
                expr_free(sum);
                if (r) return r;
            }
            weierstrass_decline: ;
        }
        /* ---- BesselY / HankelH1 / HankelH2[p, u], p a literal integer with
         * u(x0) = 0: Y's logarithmic series (DLMF 10.8.1, the one
         * the top-level BesselY expansion emits) in a fresh variable, put
         * back as an expression in u, and H = J +- I Y -- so the Hankel
         * functions and a composite argument expand (Series[HankelH2[0, x],
         * {x, 0, 1}], HankelH2#2). ---- */
        if (head && (head == SYM_BesselY || head == SYM_HankelH1 || head == SYM_HankelH2) &&
            e->data.function.arg_count == 2 &&
            e->data.function.args[0]->type == EXPR_INTEGER &&
            e->data.function.args[0]->data.integer > -SERIES_PARAM_RANGE &&
            e->data.function.args[0]->data.integer < SERIES_PARAM_RANGE &&
            !expr_free_of(e->data.function.args[1], ctx->x) &&
            ctx->order >= 0) {
            Expr* u = e->data.function.args[1];
            Expr* u0 = replace_all_of(u, ctx->x, ctx->x0);
            bool zero = is_lit_zero(u0);
            expr_free(u0);
            if (zero) {
                int64_t p = e->data.function.args[0]->data.integer;
                /* Order of the t-series: t^N must reach x^order once t = u,
                 * i.e. N v >= order (v the valuation of u). */
                int64_t N = ctx->order, vn, vd;
                int64_t need = series_inner_valuation(u, ctx, &vn, &vd)
                             ? series_terms_for_valuation(ctx->order, vn, vd) : -1;
                if (need < 0) goto bessely_decline;
                if (need > N) N = need;
                Expr* tv = mk_symbol("Series`BesselY`t");
                Expr* yf = mk_fn2("BesselY", expr_new_integer(p), expr_copy(tv));
                Expr* ys = try_series_bessely_at_zero(yf, tv, N + (p < 0 ? -p : p) + 2);
                expr_free(yf);
                SeriesObj* r = NULL;
                if (ys) {
                    Expr* yn = simp(mk_fn1("Normal", ys));
                    Expr* yu = replace_all_of(yn, tv, u);
                    expr_free(yn);
                    Expr* ex = yu;
                    if (head != SYM_BesselY) {
                        int s = head == SYM_HankelH1 ? 1 : -1;
                        ex = simp(mk_fn2("Plus",
                                  mk_fn2("BesselJ", expr_new_integer(p), expr_copy(u)),
                                  mk_times(make_complex(expr_new_integer(0), expr_new_integer(s)), yu)));
                    }
                    r = series_expand_nested(ex, ctx);
                    expr_free(ex);
                }
                expr_free(tv);
                if (r) return r;
            }
            bessely_decline: ;
        }
        /* ---- BesselY / HankelH1 / HankelH2[p, u], p a NON-integer rational,
         * u(x0) = 0: DLMF 10.2.3, Y_p = (J_p Cos[p Pi] - J_{-p})/Sin[p Pi],
         * exact for non-integer p, and H = J +- I Y; the J_{+-p} expand by
         * their Puiseux series (issue #289: Sqrt[x] BesselY[1/4, x^2/2], the
         * second solution of y'' + x^2 y == 0, had no series at 0, so the
         * initial conditions there could not be fitted and DSolve returned
         * {}). ---- */
        if (head && (head == SYM_BesselY || head == SYM_HankelH1 || head == SYM_HankelH2) &&
            e->data.function.arg_count == 2 &&
            head_is(e->data.function.args[0], SYM_Rational) &&
            !expr_free_of(e->data.function.args[1], ctx->x) &&
            ctx->order >= 0) {
            Expr* u = e->data.function.args[1];
            Expr* u0 = replace_all_of(u, ctx->x, ctx->x0);
            bool zero = is_lit_zero(u0);
            expr_free(u0);
            if (zero) {
                Expr* p = e->data.function.args[0];
                Expr* ppi = mk_times(expr_copy(p), mk_symbol("Pi"));
                Expr* y = mk_times(
                    mk_fn2("Plus",
                           mk_times(mk_fn2("BesselJ", expr_copy(p), expr_copy(u)),
                                    mk_fn1("Cos", expr_copy(ppi))),
                           mk_times(expr_new_integer(-1),
                                    mk_fn2("BesselJ", mk_times(expr_new_integer(-1), expr_copy(p)),
                                           expr_copy(u)))),
                    mk_power(mk_fn1("Sin", ppi), expr_new_integer(-1)));
                Expr* ex = y;
                if (head != SYM_BesselY) {
                    int sg = head == SYM_HankelH1 ? 1 : -1;
                    ex = mk_fn2("Plus", mk_fn2("BesselJ", expr_copy(p), expr_copy(u)),
                                mk_times(make_complex(expr_new_integer(0), expr_new_integer(sg)), y));
                }
                Expr* exs = simp(ex);
                SeriesObj* r = series_expand_nested(exs, ctx);
                expr_free(exs);
                if (r) return r;
            }
        }
        /* ---- KelvinKer / KelvinKei[0, u], u(x0) = 0: the logarithmic series
         * (DLMF 10.65.4), with t = u^2/4 and psi(n) = H_(n-1) - EulerGamma,
         *   ker u = -Log[u/2] ber u + Pi/4 bei u + Sum (-1)^k psi(2k+1) t^(2k)/((2k)!)^2
         *   kei u = -Log[u/2] bei u - Pi/4 ber u + Sum (-1)^k psi(2k+2) t^(2k+1)/((2k+1)!)^2
         * ber u = Sum (-1)^k t^(2k)/((2k)!)^2, bei u = Sum (-1)^k t^(2k+1)/((2k+1)!)^2
         * (Series[KelvinKei[x], {x, 0, 2}] = -Pi/4 + (1/4 - EulerGamma/4 +
         * Log[2]/4 - Log[x]/4) x^2 + O[x]^3, KelvinKei#2). ---- */
        if (head && (head == SYM_KelvinKer || head == SYM_KelvinKei) &&
            e->data.function.arg_count == 2 && is_lit_zero(e->data.function.args[0]) &&
            !expr_free_of(e->data.function.args[1], ctx->x) &&
            ctx->order >= 0) {
            Expr* u = e->data.function.args[1];
            Expr* u0 = replace_all_of(u, ctx->x, ctx->x0);
            bool zero = is_lit_zero(u0);
            expr_free(u0);
            if (zero) {
                bool kei = head == SYM_KelvinKei;
                /* The first dropped power of u is 4K + 4: (4K + 4) v >= order. */
                int64_t K = ctx->order / 4 + 2, vn, vd;
                int64_t need = series_inner_valuation(u, ctx, &vn, &vd)
                             ? series_terms_for_valuation(ctx->order, vn, vd) : -1;
                if (need < 0) goto kelvin_decline;
                if (need / 4 + 1 > K) K = need / 4 + 1;
                Expr** ber = malloc((size_t)(K + 1) * sizeof(Expr*));
                Expr** bei = malloc((size_t)(K + 1) * sizeof(Expr*));
                Expr** rest = malloc((size_t)(K + 1) * sizeof(Expr*));
                Expr* t = mk_times(make_rational(1, 4), mk_power(expr_copy(u), expr_new_integer(2)));
                for (int64_t k = 0; k <= K; k++) {
                    int64_t e0 = 2 * k, e1 = 2 * k + 1;
                    Expr* sg = expr_new_integer((k & 1) ? -1 : 1);
                    ber[k] = mk_times(expr_copy(sg), mk_times(mk_power(expr_copy(t), expr_new_integer(e0)),
                             mk_power(mk_fn1("Factorial", expr_new_integer(e0)), expr_new_integer(-2))));
                    bei[k] = mk_times(expr_copy(sg), mk_times(mk_power(expr_copy(t), expr_new_integer(e1)),
                             mk_power(mk_fn1("Factorial", expr_new_integer(e1)), expr_new_integer(-2))));
                    int64_t pe = kei ? e1 : e0;                     /* the power of t */
                    Expr* psi = mk_fn2("Plus", mk_fn1("HarmonicNumber", expr_new_integer(pe)),
                                       mk_times(expr_new_integer(-1), mk_symbol("EulerGamma")));
                    rest[k] = mk_times(sg, mk_times(psi, mk_times(mk_power(expr_copy(t), expr_new_integer(pe)),
                              mk_power(mk_fn1("Factorial", expr_new_integer(pe)), expr_new_integer(-2)))));
                }
                expr_free(t);
                Expr* BER = mk_fn(mk_symbol("Plus"), ber, (size_t)(K + 1));
                Expr* BEI = mk_fn(mk_symbol("Plus"), bei, (size_t)(K + 1));
                Expr* REST = mk_fn(mk_symbol("Plus"), rest, (size_t)(K + 1));
                free(ber); free(bei); free(rest);
                /* -Log[u/2] = Log[2] - Log[u] for every u != 0 (2 > 0) */
                Expr* mlog = mk_fn2("Plus", mk_fn1("Log", expr_new_integer(2)),
                                    mk_times(expr_new_integer(-1), mk_fn1("Log", expr_copy(u))));
                Expr* pi4 = mk_times(make_rational(kei ? -1 : 1, 4), mk_symbol("Pi"));
                Expr* sum = kei
                    ? mk_fn(mk_symbol("Plus"), (Expr*[]){ mk_times(mlog, BEI), mk_times(pi4, BER), REST }, 3)
                    : mk_fn(mk_symbol("Plus"), (Expr*[]){ mk_times(mlog, BER), mk_times(pi4, BEI), REST }, 3);
                sum = simp(sum);
                SeriesObj* r = series_expand_nested(sum, ctx);
                expr_free(sum);
                if (r) return r;
            }
            kelvin_decline: ;
        }
        /* ---- ExpIntegralE[n, u], n a positive literal integer, u(x0) = 0: the
         * logarithmic series (DLMF 8.19.8)
         *   E_n(u) = (-u)^(n-1)/(n-1)! (psi(n) - Log[u])
         *            - Sum_{k >= 0, k != n-1} (-u)^k / ((k - n + 1) k!),
         * psi(n) = -EulerGamma + H_(n-1), truncated past the requested order
         * and expanded as an ordinary expression (Series[ExpIntegralE[2, x],
         * {x, 0, 2}] = 1 + (-1 + EulerGamma + Log[x]) x - x^2/2 + O[x]^3,
         * ExpIntegralE#8). ---- */
        if (head && head == SYM_ExpIntegralE &&
            e->data.function.arg_count == 2 &&
            e->data.function.args[0]->type == EXPR_INTEGER &&
            e->data.function.args[0]->data.integer >= 1 &&
            e->data.function.args[0]->data.integer < SERIES_PARAM_RANGE &&
            !expr_free_of(e->data.function.args[1], ctx->x) &&
            ctx->order >= 0) {
            Expr* u = e->data.function.args[1];
            Expr* u0 = replace_all_of(u, ctx->x, ctx->x0);
            bool zero = is_lit_zero(u0);
            expr_free(u0);
            if (zero) {
                int64_t n = e->data.function.args[0]->data.integer;
                /* The first dropped power of u is K + 1: (K + 1) v >= order.
                 * (Powers past the O-term contribute nothing, so K does not
                 * grow with the index n.) */
                int64_t K = ctx->order + 2, vn, vd;
                int64_t need = series_inner_valuation(u, ctx, &vn, &vd)
                             ? series_terms_for_valuation(ctx->order, vn, vd) : -1;
                if (need < 0) goto expinte_decline;
                if (need + 2 > K) K = need + 2;
                Expr** t = calloc((size_t)(K + 2), sizeof(Expr*));
                size_t nt = 0;
                for (int64_t k = 0; k <= K; k++) {
                    if (k == n - 1) continue;
                    /* -(-u)^k / ((k - n + 1) k!) */
                    t[nt++] = mk_times(expr_new_integer(-1),
                              mk_times(mk_power(mk_times(expr_new_integer(-1), expr_copy(u)),
                                                expr_new_integer(k)),
                                       mk_power(mk_times(expr_new_integer(k - n + 1),
                                                         mk_fn1("Factorial", expr_new_integer(k))),
                                                expr_new_integer(-1))));
                }
                /* (-u)^(n-1)/(n-1)! (HarmonicNumber[n-1] - EulerGamma - Log[u]) */
                Expr* psi = mk_fn(mk_symbol("Plus"), (Expr*[]){
                    mk_fn1("HarmonicNumber", expr_new_integer(n - 1)),
                    mk_times(expr_new_integer(-1), mk_symbol("EulerGamma")),
                    mk_times(expr_new_integer(-1), mk_fn1("Log", expr_copy(u))) }, 3);
                t[nt++] = mk_times(mk_times(mk_power(mk_times(expr_new_integer(-1), expr_copy(u)),
                                                     expr_new_integer(n - 1)),
                                            mk_power(mk_fn1("Factorial", expr_new_integer(n - 1)),
                                                     expr_new_integer(-1))),
                                   psi);
                Expr* sum = simp(mk_fn(mk_symbol("Plus"), t, nt));
                free(t);
                SeriesObj* r = series_expand_nested(sum, ctx);
                expr_free(sum);
                if (r) return r;
            }
            expinte_decline: ;
        }
        /* ---- SphericalBesselY[n, u], n a non-negative literal integer: elementary
         * (FunctionExpand: y_0(u) = -Cos[u]/u, ...), expanded as such -- the
         * pole at u = 0 is then the Laurent series of Cos/u^k
         * (Series[SphericalBesselY[0, x], {x, 0, 2}] = -1/x + x/2 + O[x]^3,
         * SphericalBesselY#2). ---- */
        if (head && head == SYM_SphericalBesselY &&
            e->data.function.arg_count == 2 &&
            e->data.function.args[0]->type == EXPR_INTEGER &&
            e->data.function.args[0]->data.integer >= 0 &&
            e->data.function.args[0]->data.integer < SERIES_PARAM_RANGE &&
            !expr_free_of(e->data.function.args[1], ctx->x)) {
            Expr* fe = eval_and_free(mk_fn1("FunctionExpand", expr_copy(e)));
            SeriesObj* r = NULL;
            if (fe && !series_mentions_head(fe, SYM_SphericalBesselY) &&
                !series_mentions_head(fe, SYM_BesselY))
                r = series_expand_nested(fe, ctx);
            if (fe) expr_free(fe);
            if (r) return r;
        }
        /* ---- SphericalBesselJ[n, u], n a non-negative literal integer, u(x0) = 0:
         *     j_n(u) = Sum_k (-1)^k u^(n+2k) / (2^k k! (2n+2k+1)!!)
         * composed through u's series as BesselJ is above (Taylor-via-D hit
         * the 2/x j_1 recurrence term at 0 -- SphericalBesselJ#3 of the
         * 2026-11 audit). ---- */
        if (head && head == SYM_SphericalBesselJ &&
            e->data.function.arg_count == 2 &&
            e->data.function.args[0]->type == EXPR_INTEGER &&
            e->data.function.args[0]->data.integer >= 0 &&
            e->data.function.args[0]->data.integer < SERIES_PARAM_RANGE &&
            !expr_free_of(e->data.function.args[1], ctx->x)) {
            SeriesObj* inner = series_expand_nested(e->data.function.args[1], ctx);
            if (inner) {
                Expr* c; SeriesObj* u;
                so_split_constant(inner, &c, &u);
                bool zero = is_lit_zero(c);
                expr_free(c);
                SeriesObj* r = NULL;
                if (zero && u->nmin >= 1) {
                    int64_t n = e->data.function.args[0]->data.integer;
                    /* Kernel terms u^0 .. u^(N-1); a leading power u^n past them
                     * lies past the O-term and contributes nothing, so the
                     * kernel is NOT stretched to reach it (a large order n
                     * would size the table by n). */
                    int64_t N = (u->order - u->nmin) / u->nmin + 2;
                    Expr** k = calloc((size_t)N, sizeof(Expr*));
                    for (int64_t j = 0; j < N; j++) k[j] = expr_new_integer(0);
                    for (int64_t kk = 0; n + 2 * kk < N; kk++) {
                        int64_t m = n + 2 * kk;
                        Expr* den = mk_times(mk_power(expr_new_integer(2), expr_new_integer(kk)),
                                     mk_times(mk_fn1("Factorial", expr_new_integer(kk)),
                                              mk_fn1("Factorial2", expr_new_integer(2 * n + 2 * kk + 1))));
                        expr_free(k[m]);
                        k[m] = simp(mk_times(expr_new_integer((kk % 2) ? -1 : 1),
                                             mk_power(den, expr_new_integer(-1))));
                    }
                    r = so_compose_scalar_kernel(k, (size_t)N, u);
                    for (int64_t j = 0; j < N; j++) expr_free(k[j]);
                    free(k);
                }
                so_free(u);
                so_free(inner);
                if (r) return r;
            }
        }
        /* ---- Reciprocal heads (Sec, Csc, Cot, Sech, Csch, Coth) ---- */
        {
            Expr* rewrite = rewrite_reciprocal_head(e);
            if (rewrite) {
                SeriesObj* r = series_expand_nested(rewrite, ctx);
                expr_free(rewrite);
                return r;
            }
        }
        /* ---- Known elementary functions ---- */
        if (is_known_elementary(e)) {
            SeriesObj* inner = series_expand_nested(e->data.function.args[0], ctx);
            if (!inner) return NULL;
            SeriesObj* r = NULL;
            if (head == SYM_Exp)       r = so_apply_exp(inner);
            else if (head == SYM_Sin)  r = so_apply_sin_or_cos(inner, true);
            else if (head == SYM_Cos)  r = so_apply_sin_or_cos(inner, false);
            else if (head == SYM_Sinh) r = so_apply_sinh_or_cosh(inner, true);
            else if (head == SYM_Cosh) r = so_apply_sinh_or_cosh(inner, false);
            else if (head == SYM_Tan || head == SYM_Tanh) {
                /* Rational u vanishing at x0: FLINT tan_series / tanh_series
                 * directly, else Sin/Cos (Sinh/Cosh) and a division. */
                SeriesObj* tr = so_copy_trimmed(inner);
                r = so_elem_flint(head == SYM_Tan ? SRP_TAN : SRP_TANH, tr);
                so_free(tr);
                if (!r) {
                    bool tn = head == SYM_Tan;
                    SeriesObj* sn = tn ? so_apply_sin_or_cos(inner, true) : so_apply_sinh_or_cosh(inner, true);
                    SeriesObj* cs = tn ? so_apply_sin_or_cos(inner, false) : so_apply_sinh_or_cosh(inner, false);
                    if (sn && cs) r = so_div(sn, cs);
                    if (sn) so_free(sn);
                    if (cs) so_free(cs);
                }
            } else if (head == SYM_Log) {
                r = so_apply_log(inner);
            } else if (head == SYM_ArcTan) {
                r = so_apply_kernel_at_zero("ArcTan", inner);
                if (!r) {
                    int sc = so_branch_point_imag_sign(inner);
                    if (sc != 0) r = so_apply_arctan_branch_point(inner, sc, ctx->target_order, ctx);
                }
                /* If arg blows up at x0 (e.g. 1/x): ArcTan[u] = ArcCot[1/u] */
                if (!r && inner->nmin < 0) {
                    /* ArcTan[u] = ArcCot[1/u]: the half-Pi constant takes the
                     * sign of 1/u's whole leading monomial (lead t^r), read by
                     * so_half_pi_branch_const -- numerically for a radical lead
                     * such as 1/(1 - Sqrt[3]) (Mathar M6968), by the assumptions
                     * for a symbolic one, by the side of x0 for an odd power. */
                    SeriesObj* inv = so_inv(inner);
                    if (inv) { r = so_apply_arccot(inv, ctx); so_free(inv); }
                }
            }
            else if (head == SYM_SinIntegral) {
                /* Si is entire and odd (Si(0)=0), analytic at u=0 like ArcTan. */
                r = so_apply_kernel_at_zero("SinIntegral", inner);
            }
            else if (head == SYM_SinhIntegral) {
                /* Shi is entire and odd (Shi(0)=0), analytic at u=0 like Si. */
                r = so_apply_kernel_at_zero("SinhIntegral", inner);
            }
            else if (head == SYM_FresnelC) {
                /* FresnelC is entire and odd (C(0)=0), analytic at u=0. */
                r = so_apply_kernel_at_zero("FresnelC", inner);
            }
            else if (head == SYM_FresnelS) {
                /* FresnelS is entire and odd (S(0)=0), analytic at u=0. */
                r = so_apply_kernel_at_zero("FresnelS", inner);
            }
            else if (head == SYM_ArcTanh) {
                r = so_apply_kernel_at_zero("ArcTanh", inner);
                /* Branch points at ±1 first; then the at-infinity rewrite. */
                if (!r) {
                    int sc = so_branch_point_sign(inner);
                    if (sc != 0) r = so_apply_arctanh_branch_point(inner, sc, ctx->target_order, ctx);
                }
                /* Non-linear approach to a ±1 branch point (e.g. ArcTanh[Sqrt[1-a^2]]
                 * at a=0, where the inner is 1 + O(a^2), not 1 + O(a)): the linear
                 * handler above declines.  Rewrite ArcTanh[arg] = (Log[1+arg] -
                 * Log[1-arg])/2 at the Expr level and recurse -- series_expand's
                 * Log-of-a-vanishing-series handling extracts the Log[x-x0] term for
                 * whichever of 1±arg vanishes, for a leading correction of any order. */
                if (!r && so_branch_point_sign(inner) != 0 &&
                    e->data.function.arg_count == 1) {
                    Expr* arg = e->data.function.args[0];
                    Expr* lp = mk_fn1("Log", mk_plus(expr_new_integer(1), expr_copy(arg)));
                    Expr* lm = mk_fn1("Log", mk_plus(expr_new_integer(1),
                                        mk_times(expr_new_integer(-1), expr_copy(arg))));
                    Expr* rew = mk_times(make_rational(1, 2),
                                         mk_plus(lp, mk_times(expr_new_integer(-1), lm)));
                    r = series_expand(rew, ctx);
                    expr_free(rew);
                }
                /* If arg blows up at x0: ArcTanh[1/u] = ArcCoth[u], whose
                 * -(I Pi/2) Sign[u] constant so_apply_arccoth resolves. */
                if (!r && inner->nmin < 0) {
                    SeriesObj* inv = so_inv(inner);
                    if (inv) { r = so_apply_arccoth(inv, ctx); so_free(inv); }
                }
            }
            else if (head == SYM_EllipticK || head == SYM_EllipticE) {
                /* The COMPLETE integrals only: the incomplete spellings are
                 * EllipticE[phi, m] and EllipticF[phi, m], which have two
                 * arguments and never reach this single-argument chain. The
                 * kernel is valid only where the inner series has no constant
                 * term, i.e. the expansion really is around m = 0;
                 * so_apply_kernel_at_zero enforces that and returns NULL
                 * otherwise, so an expansion about any other point still falls
                 * through to Taylor-via-D (which works there -- it is only
                 * m = 0 where the m-derivative is 0/0). */
                r = so_apply_kernel_at_zero(head, inner);
            }
            else if (head == SYM_ArcSin) {
                r = so_apply_kernel_at_zero("ArcSin", inner);
                if (!r) {
                    int sc = so_branch_point_sign(inner);
                    if (sc != 0) r = so_apply_arc_branch_point(inner, sc, true, ctx->target_order, ctx);
                }
            }
            else if (head == SYM_ArcSinh) {
                r = so_apply_kernel_at_zero("ArcSinh", inner);
                /* Branch points at ±I (new): square-root Puiseux series. */
                if (!r) {
                    int sc = so_branch_point_imag_sign(inner);
                    if (sc != 0) r = so_apply_arcsinh_branch_point(inner, sc, ctx->target_order, ctx);
                }
                /* Identity at infinity: ArcSinh[1/v] = -Log[v] + Log[1 + Sqrt[1 + v^2]].
                 * Fire when inner actually blows up (nmin < 0); series_expand's
                 * Log-at-x branch absorbs the symbolic -Log[v]. */
                if (!r && inner->nmin < 0) {
                    Expr* arg = e->data.function.args[0];
                    Expr* v = simp(mk_power(expr_copy(arg), expr_new_integer(-1)));
                    Expr* v_sq = simp(mk_power(expr_copy(v), expr_new_integer(2)));
                    Expr* sqrt_term = simp(mk_power(
                        simp(mk_plus(expr_new_integer(1), v_sq)),
                        make_rational(1, 2)));
                    Expr* log2 = simp(mk_fn1("Log",
                                    simp(mk_plus(expr_new_integer(1), sqrt_term))));
                    /* The identity needs Re v > 0: for v < 0, Sqrt[1 + 1/v^2]
                     * is -Sqrt[1 + v^2]/v, and ArcSinh is odd, so there
                     * ArcSinh[1/v] = Log[-v] - Log[1 + Sqrt[1 + v^2]].  With
                     * no sign known the Re v > 0 form is the expansion (as for
                     * every one-sheet Log), but under v < 0 the former gave
                     * Series[ArcCsch[x], {x, 0, 1}, Assumptions -> x < 0] =
                     * -I Pi + Log[2] - Log[-x], not -Log[2] + Log[-x], and so
                     * Limit[ArcCsch[x], x -> 0, Direction -> "FromBelow"] was
                     * Infinity. */
                    bool vneg = ctx->assume && assume_known_negative(ctx->assume, v);
                    Expr* rewrite;
                    if (vneg) {
                        Expr* log_mv = simp(mk_fn1("Log", simp(mk_times(expr_new_integer(-1), v))));
                        rewrite = simp(mk_plus(log_mv, simp(mk_times(expr_new_integer(-1), log2))));
                    } else {
                        Expr* neg_log_v = simp(mk_times(expr_new_integer(-1),
                                           simp(mk_fn1("Log", v))));
                        rewrite = simp(mk_plus(neg_log_v, log2));
                    }
                    r = series_expand_nested(rewrite, ctx);
                    expr_free(rewrite);
                }
            }
            else if (head == SYM_ArcCos) {
                r = so_apply_arccos(inner);
                if (!r) {
                    int sc = so_branch_point_sign(inner);
                    if (sc != 0) r = so_apply_arc_branch_point(inner, sc, false, ctx->target_order, ctx);
                }
            }
            else if (head == SYM_ArcCosh) {
                r = so_apply_arccosh(inner, e->data.function.args[0], ctx);
                /* Branch points at ±1 (new): square-root Puiseux series. */
                if (!r) {
                    int sc = so_branch_point_sign(inner);
                    if (sc != 0) r = so_apply_arccosh_branch_point(inner, sc, ctx->target_order, ctx);
                }
                /* Identity at infinity: ArcCosh[1/v] = -Log[v] + Log[1 + Sqrt[1 - v^2]]. */
                if (!r && inner->nmin < 0) {
                    Expr* arg = e->data.function.args[0];
                    Expr* v = simp(mk_power(expr_copy(arg), expr_new_integer(-1)));
                    Expr* v_sq = simp(mk_power(expr_copy(v), expr_new_integer(2)));
                    Expr* one_minus_v2 = simp(mk_plus(expr_new_integer(1),
                                          simp(mk_times(expr_new_integer(-1), v_sq))));
                    Expr* sqrt_term = simp(mk_power(one_minus_v2, make_rational(1, 2)));
                    Expr* log2 = simp(mk_fn1("Log",
                                    simp(mk_plus(expr_new_integer(1), sqrt_term))));
                    /* The identity needs Re v > 0: for v < 0, Sqrt[1 + 1/v^2]
                     * is -Sqrt[1 + v^2]/v, and ArcSinh is odd, so there
                     * ArcSinh[1/v] = Log[-v] - Log[1 + Sqrt[1 + v^2]].  With
                     * no sign known the Re v > 0 form is the expansion (as for
                     * every one-sheet Log), but under v < 0 the former gave
                     * Series[ArcCsch[x], {x, 0, 1}, Assumptions -> x < 0] =
                     * -I Pi + Log[2] - Log[-x], not -Log[2] + Log[-x], and so
                     * Limit[ArcCsch[x], x -> 0, Direction -> "FromBelow"] was
                     * Infinity. */
                    bool vneg = ctx->assume && assume_known_negative(ctx->assume, v);
                    Expr* rewrite;
                    if (vneg) {
                        Expr* log_mv = simp(mk_fn1("Log", simp(mk_times(expr_new_integer(-1), v))));
                        rewrite = simp(mk_plus(log_mv, simp(mk_times(expr_new_integer(-1), log2))));
                    } else {
                        Expr* neg_log_v = simp(mk_times(expr_new_integer(-1),
                                           simp(mk_fn1("Log", v))));
                        rewrite = simp(mk_plus(neg_log_v, log2));
                    }
                    r = series_expand_nested(rewrite, ctx);
                    expr_free(rewrite);
                }
            }
            else if (head == SYM_ArcCot) {
                r = so_apply_arccot(inner, ctx);
                /* Branch points at ±I: logarithmic series. */
                if (!r) {
                    int sc = so_branch_point_imag_sign(inner);
                    if (sc != 0) r = so_apply_arccot_branch_point(inner, sc, ctx->target_order, ctx);
                }
                /* If arg blows up at x0 (e.g. 1/x), fall back to the
                 * at-infinity branch: ArcCot[u] = ArcTan[1/u]. */
                if (!r && inner->nmin < 0) {
                    SeriesObj* inv = so_inv(inner);
                    if (inv) { r = so_apply_kernel_at_zero("ArcTan", inv); so_free(inv); }
                }
            }
            else if (head == SYM_ArcCoth) {
                r = so_apply_arccoth(inner, ctx);
                /* Branch points at ±1: logarithmic series. */
                if (!r) {
                    int sc = so_branch_point_sign(inner);
                    if (sc != 0) r = so_apply_arccoth_branch_point(inner, sc, ctx->target_order, ctx);
                }
                /* If arg blows up at x0 (e.g. 1/x), use ArcCoth[u] = ArcTanh[1/u]. */
                if (!r && inner->nmin < 0) {
                    SeriesObj* inv = so_inv(inner);
                    if (inv) { r = so_apply_kernel_at_zero("ArcTanh", inv); so_free(inv); }
                }
            }
            so_free(inner);
            /* Fall back to naive Taylor-via-D when the kernel path can't
             * handle the expansion point -- e.g. ArcSin[x] at x = 1/2, where
             * the arg's constant term is non-zero so the at-zero kernels
             * return NULL. D-path still fails at true branch points
             * (ArcSin[x] at x = 1) because the derivative blows up there,
             * which Puiseux expansion would handle but is out of scope. */
            if (!r) r = series_taylor_via_D(e, ctx);
            if (!r) r = series_outer_taylor_compose(e, ctx);
            return r;
        }
    }

    /* The nine Jacobi quotient functions pq = (p part)/(q part), with s, c, d
     * the parts JacobiSN, JacobiCN, JacobiDN and n the unit: expanded as that
     * quotient, so a pole (JacobiNS, JacobiCS, JacobiDS at u = 0) gives its
     * Laurent series by series division instead of an unevaluated Series --
     * every derivative is ComplexInfinity there, so Taylor-via-D cannot. */
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.arg_count == 2) {
        const char* hn = e->data.function.head->data.symbol.name;
        if (strncmp(hn, "Jacobi", 6) == 0 && strlen(hn) == 8 &&
            strchr("SCDN", hn[6]) && strchr("SCDN", hn[7]) && hn[6] != hn[7] &&
            hn[7] != 'N') {
            static const char* const part[4] = { "JacobiSN", "JacobiCN", "JacobiDN", NULL };
            const char* letters = "SCDN";
            int pi = (int)(strchr(letters, hn[6]) - letters);
            int qi = (int)(strchr(letters, hn[7]) - letters);
            Expr* u = e->data.function.args[0];
            Expr* m = e->data.function.args[1];
            Expr* num = part[pi] ? mk_fn2(part[pi], expr_copy(u), expr_copy(m)) : expr_new_integer(1);
            Expr* den = mk_fn2(part[qi], expr_copy(u), expr_copy(m));
            Expr* rewrite = mk_times(num, mk_power(den, expr_new_integer(-1)));
            SeriesObj* r = series_expand_nested(rewrite, ctx);
            expr_free(rewrite);
            if (r) return r;
        }
    }

    /* Fallback: naive Taylor via D, then -- for a Puiseux argument, where the
     * composite's x-derivatives are infinite at x0 -- the outer-Taylor
     * composition in the one x-dependent argument slot. */
    SeriesObj* td = series_taylor_via_D(e, ctx);
    if (!td) td = series_outer_taylor_compose(e, ctx);
    return td;
}

/* ----------------------------------------------------------------------------
 * Normal
 * -------------------------------------------------------------------------- */

static Expr* series_build_xmx0(Expr* x, Expr* x0) {
    if ((x0->type == EXPR_INTEGER && x0->data.integer == 0) ||
        (x0->type == EXPR_REAL && x0->data.real == 0.0)) {
        return expr_copy(x);
    }
    /* A series about +-Infinity is in powers of 1/x: x - Infinity is no
     * expansion variable (Normal[SeriesData[x, Infinity, {1, 2}, 1, 3, 1]] was
     * Indeterminate; audit SeriesData#4). */
    {
        InfDir d = infinity_direction(x0, NULL);
        if (d == INF_DIR_POS || d == INF_DIR_NEG)
            return mk_power(expr_copy(x), expr_new_integer(-1));
    }
    Expr* neg = simp(mk_times(expr_new_integer(-1), expr_copy(x0)));
    return simp(mk_plus(expr_copy(x), neg));
}

/* Convert a single validated SeriesData[x, x0, coefs, nmin, nmax, den] node
 * into an ordinary sum, dropping the O-term. Returns NULL if the node is
 * malformed (so the caller can leave it untouched). */
/* ----------------------------------------------------------------------------
 * Calculus on SeriesData (term-by-term differentiation / integration)
 * -------------------------------------------------------------------------- */

/* Read a validated SeriesData[x, x0, {coefs}, nmin, nmax, den] Expr into a
 * fresh SeriesObj. Returns NULL if the shape is unsupported (non-integer
 * nmin/nmax/den, missing List of coefficients, zero denominator); the caller
 * then leaves the enclosing expression unevaluated. */
static SeriesObj* so_from_seriesdata(Expr* sd) {
    if (sd->type != EXPR_FUNCTION ||
        !has_symbol_head(sd, "SeriesData") ||
        sd->data.function.arg_count != 6) return NULL;
    Expr** a = sd->data.function.args;
    Expr* coefs = a[2];
    if (!has_symbol_head(coefs, "List") ||
        a[3]->type != EXPR_INTEGER ||
        a[4]->type != EXPR_INTEGER ||
        a[5]->type != EXPR_INTEGER ||
        a[5]->data.integer <= 0) return NULL;
    int64_t nmin  = a[3]->data.integer;
    int64_t order = a[4]->data.integer;
    int64_t den   = a[5]->data.integer;
    size_t  k     = coefs->data.function.arg_count;
    /* The coefficient list covers at most order - nmin terms; a shorter one
     * leaves the trailing coefficients implicitly zero, as SeriesData[x, 0,
     * {2, 1}, 0, 3, 1] is 2 + x + O[x]^3 (audit SeriesData#3: its
     * arithmetic stayed unevaluated). so_alloc fills those zeros. */
    if ((int64_t)k > order - nmin) return NULL;
    SeriesObj* s = so_alloc(a[0], a[1], nmin, order, den);
    for (size_t i = 0; i < k && i < s->coef_count; i++) {
        so_set_coef(s, i, expr_copy(coefs->data.function.args[i]));
    }
    return s;
}

/* ----------------------------------------------------------------------------
 * The expansion variable t of a SeriesData, for its calculus.
 *
 * A series about a finite x0 is in t = x - x0; one about +-Infinity is in
 * t = 1/x, written either SeriesData[x^-1, 0, ...] (the form Series builds) or
 * SeriesData[x, Infinity, ...] (a literal).  Its coefficients may still depend
 * on x through logarithms -- x Log[x] is SeriesData[x, 0, {Log[x]}, 1, ..] --
 * so D and Integrate must treat a coefficient as a function of x too.  The one
 * dependence handled is through "log atoms" Log[g] with g = K t^kappa (K free
 * of x): then d Log[g] = kappa dt / t, so the derivative of a log atom lands on
 * the same power grid as the derivative of the power t^e itself.  A coefficient
 * that depends on x in any other way declines (NULL: the call stays as it is).
 * -------------------------------------------------------------------------- */

static bool sc_is_infinite_point(const Expr* x0);
static Expr* series_subst_structural(const Expr* e, const Expr* from, const Expr* to);
static Expr* series_base_var(Expr* x);

/* The log atoms of a coefficient table, in growable arrays: a coefficient may
 * carry any number of distinct Log[g] atoms (each g a power of t times a
 * constant), and the product rule handles every one of them. */
typedef struct {
    Expr*  bv;                         /* borrowed: the symbol x */
    bool   inf;                        /* t = 1/x */
    size_t natoms, cap;
    Expr** atom;                       /* owned: Log[g] */
    Expr** kappa;                      /* owned: Log[g] = kappa Log[t] + const */
    Expr** ph;                         /* owned: placeholder symbol for atom */
} SdCalcVar;

static void sdc_free(SdCalcVar* v) {
    for (size_t j = 0; j < v->natoms; j++) {
        expr_free(v->atom[j]); expr_free(v->kappa[j]); expr_free(v->ph[j]);
    }
    free(v->atom); free(v->kappa); free(v->ph);
    v->atom = v->kappa = v->ph = NULL;
    v->natoms = v->cap = 0;
}

/* Room for one more atom (doubling); false only when memory runs out. */
static bool sdc_reserve(SdCalcVar* v) {
    if (v->natoms < v->cap) return true;
    size_t nc = v->cap ? 2 * v->cap : 4;
    Expr** a = realloc(v->atom,  nc * sizeof(Expr*));
    if (a) v->atom = a;
    Expr** k = a ? realloc(v->kappa, nc * sizeof(Expr*)) : NULL;
    if (k) v->kappa = k;
    Expr** h = k ? realloc(v->ph, nc * sizeof(Expr*)) : NULL;
    if (h) v->ph = h;
    if (!a || !k || !h) return false;
    v->cap = nc;
    return true;
}

/* Read the variable shape of s into v (atoms empty).  False when the series
 * variable is neither a symbol nor Power[symbol, -1] at 0. */
static bool sdc_init(SeriesObj* s, SdCalcVar* v) {
    memset(v, 0, sizeof *v);
    if (s->x->type == EXPR_SYMBOL) {
        v->bv = s->x;
        v->inf = sc_is_infinite_point(s->x0);
        return true;
    }
    Expr* bv = series_base_var(s->x);
    if (bv && bv != s->x && is_lit_zero(s->x0)) {
        Expr* p = s->x->data.function.args[1];
        if (p->type == EXPR_INTEGER && p->data.integer == -1) {
            v->bv = bv;
            v->inf = true;
            return true;
        }
    }
    return false;
}

/* t as an expression in x: x - x0, or 1/x at infinity. */
static Expr* sdc_t_expr(SeriesObj* s, const SdCalcVar* v) {
    if (v->inf) return mk_power(expr_copy(v->bv), expr_new_integer(-1));
    return series_build_xmx0(s->x, s->x0);
}

/* Register Log[g] (g depending on x) as a log atom: kappa with
 * g = K t^kappa, i.e. x g'/g = -kappa at infinity and (x - x0) g'/g = kappa
 * at a finite point, must come out free of x.  False when it does not. */
static bool sdc_add_atom(SeriesObj* s, SdCalcVar* v, Expr* lg) {
    for (size_t j = 0; j < v->natoms; j++)
        if (expr_eq(v->atom[j], lg)) return true;
    if (!sdc_reserve(v)) return false;
    Expr* g = lg->data.function.args[0];
    Expr* T = v->inf ? mk_times(expr_new_integer(-1), expr_copy(v->bv)) : sdc_t_expr(s, v);
    Expr* k = simp(mk_fn1("Together",
                          mk_times(mk_times(mk_fn2("D", expr_copy(g), expr_copy(v->bv)), T),
                                   mk_power(expr_copy(g), expr_new_integer(-1)))));
    if (!expr_free_of(k, v->bv) || is_lit_zero(k)) { expr_free(k); return false; }
    char name[48];
    snprintf(name, sizeof name, "Series`Private`log%zu", v->natoms + 1);
    v->atom[v->natoms] = expr_copy(lg);
    v->kappa[v->natoms] = k;
    v->ph[v->natoms] = mk_symbol(name);
    v->natoms++;
    return true;
}

/* Collect every Log[g] with g depending on x in e.  False on an atom that is
 * not a power of t (see sdc_add_atom). */
static bool sdc_collect_atoms(SeriesObj* s, SdCalcVar* v, Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || expr_free_of(e, v->bv)) return true;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Log &&
        e->data.function.arg_count == 1)
        return sdc_add_atom(s, v, e);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!sdc_collect_atoms(s, v, e->data.function.args[i])) return false;
    return true;
}

/* The coefficients of s with every log atom replaced by its placeholder, in
 * a fresh array (owned), or NULL when one still depends on x afterwards. */
static Expr** sdc_abstract_coefs(SeriesObj* s, SdCalcVar* v) {
    for (size_t i = 0; i < s->coef_count; i++)
        if (!sdc_collect_atoms(s, v, s->coefs[i])) return NULL;
    Expr** P = calloc(s->coef_count ? s->coef_count : 1, sizeof(Expr*));
    for (size_t i = 0; i < s->coef_count; i++) {
        Expr* c = expr_copy(s->coefs[i]);
        for (size_t j = 0; j < v->natoms && !expr_free_of(c, v->bv); j++) {
            Expr* r = series_subst_structural(c, v->atom[j], v->ph[j]);
            expr_free(c);
            c = r;
        }
        if (!expr_free_of(c, v->bv)) {
            expr_free(c);
            for (size_t k = 0; k < i; k++) expr_free(P[k]);
            free(P);
            return NULL;
        }
        P[i] = c;
    }
    return P;
}

static void sdc_free_coefs(Expr** P, size_t n) {
    if (!P) return;
    for (size_t i = 0; i < n; i++) expr_free(P[i]);
    free(P);
}

/* Undo sdc_abstract_coefs on one coefficient (consumed). */
static Expr* sdc_restore(const SdCalcVar* v, Expr* c) {
    for (size_t j = 0; j < v->natoms; j++) {
        if (expr_free_of(c, v->ph[j])) continue;
        Expr* r = replace_all_of(c, v->ph[j], v->atom[j]);
        expr_free(c);
        c = r;
    }
    return c;
}

/* r->coefs[idx] += t (t consumed); out-of-range contributions sit past the
 * O-term and are dropped. */
static void sdc_accumulate(SeriesObj* r, int64_t idx, Expr* t) {
    if (idx < 0 || (uint64_t)idx >= (uint64_t)r->coef_count) { expr_free(t); return; }
    if (is_lit_zero(r->coefs[idx])) so_set_coef(r, (size_t)idx, t);
    else so_set_coef(r, (size_t)idx, simp(mk_plus(expr_copy(r->coefs[idx]), t)));
}

/* D[SeriesData[...], var] -- term-by-term differentiation.
 *
 * With t the expansion variable, dt/dvar = c t^s: c = D[x - x0, var], s = 0 at
 * a finite point (a moving point x0(var) included: D[Series[f, {x, a, n}], a]);
 * c = -D[x, var], s = 2 at infinity (t = 1/x, dt/dx = -t^2).  Each term
 * a_i t^e, a_i a function of var and of the log atoms L_j (d L_j / dvar =
 * kappa_j c t^(s-1)), differentiates by the product rule to
 *
 *     (da_i/dvar) t^e  +  c (e a_i + sum_j kappa_j da_i/dL_j) t^(e + s - 1),
 *
 * the first part taken with t and the L_j held fixed.  The O-term O(t^N)
 * moves with the second part, to O(t^(N + s - 1)), when c != 0.  When var
 * does not move t (c == 0) only the coefficients are differentiated, and they
 * may depend on x in any way.  NULL when the shape is unsupported; D then
 * stays unevaluated. */
static Expr* series_differentiate_impl(Expr* sd, Expr* var) {
    if (!var) return NULL;
    SeriesObj* s = so_from_seriesdata(sd);
    if (!s) return NULL;
    SdCalcVar v;
    if (!sdc_init(s, &v)) { so_free(s); return NULL; }
    bool wrt_x = expr_eq(v.bv, var);
    /* A compound var (D[s, f[y]]) is held like a symbol when it does not
     * involve x; one that does (D[s, Log[x]]) is no variable of the series. */
    if (!wrt_x && var->type != EXPR_SYMBOL && !expr_free_of(var, v.bv)) {
        so_free(s);
        return NULL;
    }

    /* dt/dvar = c t^s. */
    Expr* c = NULL;
    int64_t sh = 0;                                    /* s - 1, in units */
    if (v.inf) {
        if (wrt_x) { c = expr_new_integer(-1); sh = 1; }
    } else if (wrt_x || !expr_free_of(s->x0, var)) {
        Expr* dx0 = expr_free_of(s->x0, var) ? expr_new_integer(0)
                  : simp(mk_fn2("D", expr_copy(s->x0), expr_copy(var)));
        c = simp(mk_plus(expr_new_integer(wrt_x ? 1 : 0), mk_times(expr_new_integer(-1), dx0)));
        if (!expr_free_of(c, v.bv)) { expr_free(c); so_free(s); return NULL; }
        sh = -1;
    }
    if (c && is_lit_zero(c)) { expr_free(c); c = NULL; }

    /* var does not move t: thread D into the coefficients (powers unchanged).
     * No trimming here: the SeriesData evaluator drops a coefficient that
     * became zero at either end (the canonical form, builtin_seriesdata),
     * exactly as it does for Series[D[f, a]], so D[Series[f], a] ==
     * Series[D[f, a]] holds. */
    if (!c) {
        SeriesObj* r = so_alloc(s->x, s->x0, s->nmin, s->order, s->den);
        for (size_t i = 0; i < s->coef_count; i++)
            so_set_coef(r, i, simp(mk_fn2("D", expr_copy(s->coefs[i]), expr_copy(var))));
        Expr* out = so_to_expr(r);
        so_free(s); so_free(r);
        return out;
    }

    Expr** P = sdc_abstract_coefs(s, &v);
    int64_t shift, lo, hi;
    bool atoms_ok = P != NULL;
    /* A moving point: each atom must depend on var only through t, so that
     * d L_j/dvar = kappa_j c / t (Log[x - a] does; Log[a (x - a)] does not). */
    for (size_t j = 0; atoms_ok && !wrt_x && j < v.natoms; j++) {
        Expr* g = v.atom[j]->data.function.args[0];
        Expr* chk = simp(mk_fn1("Together", mk_plus(
            mk_times(mk_times(mk_fn2("D", expr_copy(g), expr_copy(var)), sdc_t_expr(s, &v)),
                     mk_power(expr_copy(g), expr_new_integer(-1))),
            mk_times(expr_new_integer(-1), mk_times(expr_copy(v.kappa[j]), expr_copy(c))))));
        atoms_ok = is_lit_zero(chk);
        expr_free(chk);
    }
    if (!atoms_ok || ci_mul_i64(sh, s->den, &shift)) {
        expr_free(c); sdc_free(&v); sdc_free_coefs(P, s->coef_count); so_free(s);
        return NULL;
    }
    /* The coefficients are free of x once the atoms are abstracted, so the
     * held-t part da_i/dvar vanishes for var == x. */
    bool explicit_part = !wrt_x;
    if (ci_add_i64(s->nmin, shift, &lo) || ci_add_i64(s->order, shift, &hi)) {
        expr_free(c); sdc_free(&v); sdc_free_coefs(P, s->coef_count); so_free(s);
        return NULL;
    }
    if (explicit_part) {
        if (s->nmin < lo) lo = s->nmin;
        if (s->order < hi) hi = s->order;
    }
    SeriesObj* r = so_alloc(s->x, s->x0, lo, hi, s->den);
    for (size_t i = 0; i < s->coef_count; i++) {
        if (is_lit_zero(P[i])) continue;
        int64_t num = s->nmin + (int64_t)i;            /* e = num/den */
        Expr* t = mk_times(make_rational(num, s->den), expr_copy(P[i]));
        for (size_t j = 0; j < v.natoms; j++)
            if (!expr_free_of(P[i], v.ph[j]))
                t = mk_plus(t, mk_times(expr_copy(v.kappa[j]),
                                        mk_fn2("D", expr_copy(P[i]), expr_copy(v.ph[j]))));
        sdc_accumulate(r, num + shift - lo, simp(mk_times(expr_copy(c), t)));
        if (explicit_part)
            sdc_accumulate(r, num - lo, simp(mk_fn2("D", expr_copy(P[i]), expr_copy(var))));
    }
    for (size_t i = 0; i < r->coef_count; i++)
        if (!is_lit_zero(r->coefs[i])) r->coefs[i] = sdc_restore(&v, r->coefs[i]);
    so_trim_leading(r);
    Expr* out = so_to_expr(r);
    expr_free(c);
    sdc_free_coefs(P, s->coef_count);
    sdc_free(&v);
    so_free(s); so_free(r);
    return out;
}

/* The antiderivative of P(L) t^e in t, P a function of the single log atom L
 * (dL = kappa dt/t), as the coefficient of t^(e+1) (owned), or NULL.
 *   e != -1:  sum_r (-kappa/(e+1))^r P^(r)(L) / (e+1), by repeated
 *             integration by parts; P must be a polynomial in L (the
 *             derivatives must reach 0, at most 64 of them);
 *   e == -1:  (Integrate[P, L]) / kappa, the coefficient of t^0. */
static Expr* sdc_integrate_term(Expr* P, int64_t num, int64_t den, Expr* L, Expr* kappa) {
    if (num == -den) {
        if (!L) return NULL;
        Expr* q = simp(mk_fn2("Integrate", expr_copy(P), expr_copy(L)));
        if (series_mentions_head(q, SYM_Integrate)) { expr_free(q); return NULL; }
        return simp(mk_times(q, mk_power(expr_copy(kappa), expr_new_integer(-1))));
    }
    int64_t ep1;                                       /* (e + 1) den */
    if (ci_add_i64(num, den, &ep1)) return NULL;
    Expr* inv = make_rational(den, ep1);               /* 1/(e+1) */
    if (!L || expr_free_of(P, L))
        return simp(mk_times(inv, expr_copy(P)));
    Expr* step = simp(mk_times(mk_times(expr_new_integer(-1), expr_copy(kappa)), expr_copy(inv)));
    Expr* sum = expr_new_integer(0);
    Expr* dr = expr_copy(P);
    Expr* w = expr_copy(inv);                          /* (-kappa/(e+1))^r/(e+1) */
    int r;
    for (r = 0; r < 64 && !is_lit_zero(dr); r++) {
        sum = mk_plus(sum, mk_times(expr_copy(w), expr_copy(dr)));
        Expr* nd = simp(mk_fn2("D", dr, expr_copy(L)));
        dr = nd;
        w = simp(mk_times(w, expr_copy(step)));
    }
    bool done = is_lit_zero(dr);
    expr_free(dr); expr_free(w); expr_free(step); expr_free(inv);
    if (!done) { expr_free(sum); return NULL; }
    return simp(sum);
}

/* Integrate[SeriesData[...], var] -- term-by-term integration, constant of
 * integration 0.
 *
 * var other than x: integrate the coefficients (powers unchanged); NULL when
 * the expansion point depends on var.  var == x: with t = x - x0 the term
 * a(L) t^e integrates in t; at infinity (t = 1/x, dx = -dt/t^2) it is
 * -a(L) t^(e-2) integrated in t.  A t^-1 term gives a logarithm, the
 * coefficient of t^0: Log[t] (Log[x - x0], or Log[x] at infinity, where
 * Log[x] = -Log[t]) when the series has no log atom yet.  At most one log
 * atom; a coefficient that is not a polynomial in it, or depends on x in any
 * other way, declines.  The O-term moves with the powers: O(t^(N+1)), or
 * O(t^(N-1)) at infinity. */
static Expr* series_integrate_impl(Expr* sd, Expr* var) {
    if (!var || var->type != EXPR_SYMBOL) return NULL;
    SeriesObj* s = so_from_seriesdata(sd);
    if (!s) return NULL;
    SdCalcVar v;
    if (!sdc_init(s, &v)) { so_free(s); return NULL; }

    if (!expr_eq(v.bv, var)) {
        if (!expr_free_of(s->x0, var)) { so_free(s); return NULL; }
        SeriesObj* r = so_alloc(s->x, s->x0, s->nmin, s->order, s->den);
        for (size_t i = 0; i < s->coef_count; i++) {
            so_set_coef(r, i, simp(mk_fn2("Integrate", expr_copy(s->coefs[i]), expr_copy(var))));
        }
        Expr* out = so_to_expr(r);
        so_free(s); so_free(r);
        return out;
    }

    Expr** P = sdc_abstract_coefs(s, &v);
    if (!P || v.natoms > 1) {
        sdc_free_coefs(P, s->coef_count); sdc_free(&v); so_free(s);
        return NULL;
    }
    /* A t^-1 term with no log atom in sight introduces Log[t] (kappa 1), or
     * Log[x] (kappa -1) at infinity. */
    int64_t eoff = v.inf ? -2 * s->den : 0;            /* e' = e - 2 at infinity */
    bool need_log = false;
    for (size_t i = 0; i < s->coef_count; i++)
        if (!is_lit_zero(P[i]) && s->nmin + (int64_t)i + eoff == -s->den) need_log = true;
    if (need_log && v.natoms == 0) {
        if (!sdc_reserve(&v)) {
            sdc_free_coefs(P, s->coef_count); sdc_free(&v); so_free(s);
            return NULL;
        }
        v.atom[0] = mk_fn1("Log", v.inf ? expr_copy(v.bv) : sdc_t_expr(s, &v));
        v.kappa[0] = expr_new_integer(v.inf ? -1 : 1);
        v.ph[0] = mk_symbol("Series`Private`log1");
        v.natoms = 1;
    }
    Expr* L = v.natoms ? v.ph[0] : NULL;
    Expr* kappa = v.natoms ? v.kappa[0] : NULL;
    int64_t shift = v.inf ? -s->den : s->den, lo, hi;
    if (ci_add_i64(s->nmin, shift, &lo) || ci_add_i64(s->order, shift, &hi)) {
        sdc_free_coefs(P, s->coef_count); sdc_free(&v); so_free(s);
        return NULL;
    }
    SeriesObj* r = so_alloc(s->x, s->x0, lo, hi, s->den);
    bool ok = true;
    for (size_t i = 0; i < s->coef_count && ok; i++) {
        if (is_lit_zero(P[i])) continue;
        int64_t num = s->nmin + (int64_t)i + eoff;
        Expr* q = sdc_integrate_term(P[i], num, s->den, L, kappa);
        if (!q) { ok = false; break; }
        if (v.inf) q = simp(mk_times(expr_new_integer(-1), q));
        sdc_accumulate(r, s->nmin + (int64_t)i + shift - lo, q);
    }
    Expr* out = NULL;
    if (ok) {
        for (size_t i = 0; i < r->coef_count; i++)
            if (!is_lit_zero(r->coefs[i])) r->coefs[i] = sdc_restore(&v, r->coefs[i]);
        so_trim_leading(r);
        out = so_to_expr(r);
    }
    sdc_free_coefs(P, s->coef_count);
    sdc_free(&v);
    so_free(s); so_free(r);
    return out;
}

/* ----------------------------------------------------------------------------
 * SeriesData arithmetic (Plus / Times / Power dispatch targets)
 *
 * The strategy is uniform: convert every operand to a SeriesObj about the
 * common (x, x0), then drive the existing so_add / so_mul / so_pow_* algebra.
 * A non-series operand is expanded with the full series engine, so constants,
 * the bare variable, polynomials, and transcendental functions all combine the
 * way Mathematica does. Incompatible operands (different x or x0, or something
 * the engine cannot expand) yield NULL so the caller leaves the node alone.
 * -------------------------------------------------------------------------- */

/* Convert a single Plus/Times operand to a SeriesObj about (x, x0), expanding
 * to O-term exponent order_num/den. On an incompatible operand (a SeriesData
 * about a different point, or an expression the engine cannot expand) sets
 * *incompatible and returns NULL. */
/* True iff `e` depends on the series variable `x` through a piecewise-constant
 * / non-analytic head (Floor, Arg, Sign, ...). Such a factor has no power-series
 * expansion about a generic point, and Mathematica keeps it as a symbolic
 * coefficient OUTSIDE the SeriesData rather than folding it in -- e.g. the
 * branch-point wrappers emit Times[(-1)^Floor[(Pi/2 - Arg[x])/(2 Pi)], series].
 * series_combine must detect these and bail to a symbolic Plus/Times: feeding
 * one to series_expand below otherwise loops forever (it never reduces). */
static bool expr_nonanalytic_in(const Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (expr_free_of((Expr*)e, x)) return false;   /* no dependence -> safe */
    Expr* h = e->data.function.head;
    if (h && h->type == EXPR_SYMBOL && h->data.symbol.name) {
        static const char* const bad[] = {
            "Floor", "Ceiling", "Round", "IntegerPart", "FractionalPart",
            "Mod", "Quotient", "Sign", "Abs", "Arg", "UnitStep",
            "KroneckerDelta", "Boole", "Max", "Min", NULL };
        for (size_t i = 0; bad[i]; i++)
            if (strcmp(h->data.symbol.name, bad[i]) == 0) return true;
    }
    if (expr_nonanalytic_in(h, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (expr_nonanalytic_in(e->data.function.args[i], x)) return true;
    return false;
}

/* The underlying expansion variable behind a (possibly compound) formal series
 * variable. Series about a finite point uses an atomic symbol; series at
 * Infinity uses Power[var, -k] (e.g. Power[x,-1] = 1/x). Returns the base symbol
 * (`x`) so callers can tell a genuine constant (free of `x`) from a factor that
 * is structurally free of the formal variable 1/x yet still depends on x -- such
 * as E^x in Times[E^x, SeriesData[1/x, ...]], which must NOT fold into the
 * coefficients. Returns NULL for an unrecognised shape (treated as no base). */
static Expr* series_base_var(Expr* x) {
    if (!x) return NULL;
    if (x->type == EXPR_SYMBOL) return x;
    if (x->type == EXPR_FUNCTION &&
        x->data.function.head->type == EXPR_SYMBOL &&
        x->data.function.head->data.symbol.name == SYM_Power &&
        x->data.function.arg_count == 2 &&
        x->data.function.args[0]->type == EXPR_SYMBOL)
        return x->data.function.args[0];
    return NULL;
}

static SeriesObj* operand_to_series(Expr* op, Expr* x, Expr* x0,
                                    int64_t order_num, int64_t den,
                                    int64_t min_nmin,
                                    bool* incompatible) {
    SeriesObj* s = NULL;
    Expr* op_bv = series_base_var(x);
    if (is_series_data(op) && !expr_eq(op->data.function.args[0], x) &&
        expr_free_of(op, op_bv ? op_bv : x)) {
        /* A series in another variable (Sin[y] + O[y]^4 next to a series in x)
         * is a constant of the x-series: it becomes a coefficient, as in the
         * reference -- a multivariate series is a series in x whose
         * coefficients are series in y. */
        int64_t const_order;
        if (ci_sub_i64(order_num, min_nmin < 0 ? min_nmin : 0, &const_order)) {
            *incompatible = true;
            return NULL;
        }
        s = so_from_constant(op, x, x0, const_order, den);
    } else if (is_series_data(op)) {
        s = so_from_seriesdata(op);
        if (!s) { *incompatible = true; return NULL; }
        if (!expr_eq(s->x, x) || !expr_eq(s->x0, x0)) {
            so_free(s);
            *incompatible = true;
            return NULL;
        }
        if (s->den != den) {
            SeriesObj* r = so_rescale(s, lcm_i64(s->den, den));
            so_free(s);
            s = r;
        }
    } else if (expr_free_of(op, x)) {
        /* Free of the formal series variable. For a compound variable (series at
         * Infinity, where x is 1/var), an operand that still depends on the
         * underlying var is not a genuine constant and must not fold into the
         * coefficients -- e.g. Times[E^x, SeriesData[1/x, ...]] stays symbolic. */
        Expr* bv = series_base_var(x);
        if (bv && bv != x && !expr_free_of(op, bv)) {
            *incompatible = true;
            return NULL;
        }
        /* Constant: folds into the a0 term. Fast path for the common
         * `series + scalar` / `scalar * series` shapes.  A constant is EXACT (no
         * truncation), so its coefficient span must reach far enough that
         * `scalar * series` does not lose precision: so_mul's order is
         * min(const.order + series.nmin, series.order + const.nmin=0), so when the
         * series is Laurent (nmin < 0) a const.order == order_num would truncate the
         * product to order_num + nmin.  Extend the constant by |min_nmin| in that
         * case (never shrink it) so the product keeps the series's own order --
         * fixes `C[k] * SeriesData[.., nmin<0, ..]` dropping O by |nmin|. */
        int64_t const_order;
        if (ci_sub_i64(order_num, min_nmin < 0 ? min_nmin : 0, &const_order)) {
            *incompatible = true;
            return NULL;
        }
        s = so_from_constant(op, x, x0, const_order, den);
    } else if (expr_nonanalytic_in(op, x)) {
        /* Piecewise-constant / non-analytic dependence on x (Floor, Arg, ...):
         * no power-series expansion exists. Bail so the node stays symbolic,
         * matching Mathematica's branch-point wrapper output. */
        *incompatible = true;
        return NULL;
    } else {
        /* Anything else: expand it as a series about (x, x0). Pad the internal
         * order the same way builtin_series does so Laurent/Puiseux operands
         * survive. */
        /* A concrete number -- including Complex[num, num] (every UHP pole) and
         * Rational -- keeps so_inv's convolution coefficients numeric and
         * bounded, so it earns the full Laurent pad. Only a free/symbolic x0
         * risks the O(N^2) symbolic-coefficient blow-up the tight pad guards. */
        bool x0_is_numeric = expr_is_numeric_like(x0);
        int64_t target = order_num > 0 ? order_num : 1;
        int64_t pad = x0_is_numeric ? 12 : 2;
        /* A series at infinity is in t = 1/x, the formal variable Power[x, -1]:
         * the operand, an expression in x, is expanded in a fresh u = 1/x about
         * u = 0, as Series does at Infinity.  Handed to the expander with the
         * compound variable directly, Log[1/x - 1/x^2] came back with
         * coefficients that still depended on x. */
        Expr* inv_u = NULL;
        Expr* op_use = op;
        Expr* x_use = x;
        if (op_bv && op_bv != x) {
            if (!(is_lit_zero(x0) && x->data.function.args[1]->type == EXPR_INTEGER &&
                  x->data.function.args[1]->data.integer == -1)) {
                *incompatible = true;            /* another compound variable */
                return NULL;
            }
            inv_u = mk_symbol("Series`Private`invvar");
            Expr* r = mk_power(expr_copy(inv_u), expr_new_integer(-1));
            op_use = replace_all_of(op, op_bv, r);
            expr_free(r);
            x_use = inv_u;
        }
        /* The pad is a guess: a pole of high order eats it, and the expansion
         * comes back short of the O-term the other operands carry
         * ((1 + O[x]^3) + 1/Sin[x]^20 was O[x]^-6).  As Series does, re-expand
         * with the pad widened by the measured shortfall -- numeric centres
         * only (a symbolic centre keeps the tight pad, see builtin_series).
         * No round limit: each round must gain on the last (a pole order is
         * a fixed loss, so one widening normally suffices), and a round that
         * gains nothing ends the loop with the honest O-term. */
        int64_t prev_have = INT64_MIN;
        for (;;) {
            SeriesCtx ctx = {
                x_use, x0, target + pad, target,
                /* allow_branch_wrap */ true,
                /* pending_add_const  */ NULL,
                /* pending_log_coef   */ NULL,
                /* pending_discriminator */ NULL,
                /* assume */ NULL,  /* SeriesData arithmetic layer carries no option. */
                /* tsign */ (x->type == EXPR_SYMBOL) ? 0 : 1,  /* 1/x: +Infinity */
            };
            s = series_expand(op_use, &ctx);
            /* A branch-point handler that parked an additive constant, a Log
             * coefficient or a (-1)^Floor[..] phase in the context wrote only
             * part of the operand into s: the rest has no place in a
             * SeriesData (O[x]^3 + ArcSin[1 - x] lost its Pi/2).  Decline. */
            bool parked = ctx.pending_add_const || ctx.pending_log_coef ||
                          ctx.pending_discriminator;
            if (ctx.pending_add_const) expr_free(ctx.pending_add_const);
            if (ctx.pending_log_coef) expr_free(ctx.pending_log_coef);
            if (ctx.pending_discriminator) expr_free(ctx.pending_discriminator);
            if (parked) { so_free(s); s = NULL; break; }
            if (!s || !x0_is_numeric || g_so_overflow || so_poll_abort()) break;
            int64_t have, want, deficit, dd;
            if (ci_mul_i64(s->order, den, &have) || ci_mul_i64(order_num, s->den, &want) ||
                have >= want || have <= prev_have || ci_mul_i64(den, s->den, &dd))
                break;
            prev_have = have;
            /* exponent units, rounded up */
            deficit = (want - have + dd - 1) / dd;
            if (deficit <= 0 || ci_add_i64(pad, deficit, &deficit)) break;
            deficit -= pad;
            so_free(s);
            s = NULL;
            pad += deficit;
        }
        if (inv_u) {
            if (s) {
                /* Back from u to the formal variable 1/x; a coefficient that
                 * mentions u (Log[u]) takes u -> 1/x too. */
                expr_free(s->x);
                s->x = expr_copy(x);
                for (size_t i = 0; i < s->coef_count; i++)
                    if (!expr_free_of(s->coefs[i], inv_u)) {
                        Expr* c = replace_all_of(s->coefs[i], inv_u, x);
                        expr_free(s->coefs[i]);
                        s->coefs[i] = c;
                    }
            }
            expr_free(op_use);
            expr_free(inv_u);
        }
        if (!s) { *incompatible = true; return NULL; }
    }

    /* Trim leading zeros so nmin reflects the true leading exponent. so_mul's
     * order tracking (min(a.order+b.nmin, b.order+a.nmin)) depends on accurate
     * nmin: an untrimmed identity series for `x` (nmin 0, coef0 = 0) would
     * otherwise pull the product's O-term one power too low. */
    so_trim_leading(s);
    return s;
}

/* Shared core for Plus and Times: gather the SeriesData operands to find the
 * controlling (x, x0, den) and minimum order, convert every operand, then fold
 * with `combine` (so_add or so_mul). */
static Expr* series_combine(Expr* const* args, size_t n,
                            SeriesObj* (*combine)(SeriesObj*, SeriesObj*)) {
    /* The controlling (x, x0) come from the first SeriesData operand; borrow
     * them straight out of the live argument tree (no copy) so they stay valid
     * for the whole call. The common denominator is the lcm of all SeriesData
     * denominators, and the controlling O-term order is the minimum order over
     * the SeriesData operands, rescaled to that denominator. */
    Expr* x = NULL;
    Expr* x0 = NULL;
    int64_t den = 1;
    int64_t order_num = INT64_MAX;
    /* Series in different variables nest, the canonically first variable
     * outermost (x before y, as the reference orders them). */
    Expr* xv = NULL;
    for (size_t i = 0; i < n; i++) {
        if (!is_series_data(args[i])) continue;
        Expr* v = args[i]->data.function.args[0];
        if (!xv || expr_compare(v, xv) < 0) xv = v;
    }
    for (size_t i = 0; i < n; i++) {
        if (!is_series_data(args[i])) continue;
        Expr** sa = args[i]->data.function.args;
        if (sa[3]->type != EXPR_INTEGER || sa[4]->type != EXPR_INTEGER ||
            sa[5]->type != EXPR_INTEGER || sa[5]->data.integer <= 0) return NULL;
        if (!x && expr_eq(sa[0], xv)) {
            x = sa[0]; x0 = sa[1]; den = sa[5]->data.integer;
        }
    }
    for (size_t i = 0; i < n && x; i++) {
        if (!is_series_data(args[i])) continue;
        Expr** sa = args[i]->data.function.args;
        if (!expr_eq(sa[0], x)) {
            /* Another variable: a coefficient (operand_to_series), when it does
             * not involve x at all. */
            Expr* bv = series_base_var(x);
            if (!expr_free_of(args[i], bv ? bv : x)) return NULL;
        } else {
            if (!expr_eq(sa[1], x0)) return NULL;
            den = lcm_i64(den, sa[5]->data.integer);
        }
    }
    if (!x) return NULL;                      /* no (well-formed) SeriesData */

    /* Second pass: now that den is known, fold in each operand's order and the
     * most-negative (den-aligned) nmin -- the latter tells the constant path how
     * far a Laurent operand reaches, so `scalar * SeriesData[nmin<0]` is not
     * truncated to order_num + nmin (see operand_to_series constant branch). */
    int64_t min_nmin = 0;
    for (size_t i = 0; i < n; i++) {
        if (!is_series_data(args[i]) || !expr_eq(args[i]->data.function.args[0], x)) continue;
        Expr** sa = args[i]->data.function.args;
        int64_t scale = den / sa[5]->data.integer;
        int64_t o, nm;
        /* An exponent past int64 on the common grid: no dense series exists
         * there (see SO_OVF_GRID); the operation stays unevaluated. */
        if (ci_mul_i64(sa[4]->data.integer, scale, &o) ||
            ci_mul_i64(sa[3]->data.integer, scale, &nm)) return NULL;
        if (o < order_num) order_num = o;
        if (nm < min_nmin) min_nmin = nm;
    }
    if (order_num == INT64_MAX) order_num = 1;

    bool incompatible = false;
    SeriesObj* acc = NULL;
    for (size_t i = 0; i < n; i++) {
        SeriesObj* t = operand_to_series(args[i], x, x0, order_num, den, min_nmin, &incompatible);
        if (!t) {
            if (acc) so_free(acc);
            return NULL;                     /* incompatible -> stays symbolic */
        }
        if (!acc) {
            acc = t;
        } else {
            /* Presentation: a common grid that would spread the operands' few
             * coefficients over a vast run of zero slots keeps the operation
             * unevaluated (see SO_GRID_PEEL_FIRST) -- the product of a
             * monomial x^(1/10^6) with a short series reads better, and
             * costs nothing, as written. */
            int64_t d = lcm_i64(acc->den, t->den), ca, ct;
            if (!ci_mul_i64((int64_t)acc->coef_count, d / acc->den, &ca) &&
                !ci_mul_i64((int64_t)t->coef_count, d / t->den, &ct)) {
                int64_t cnt = ca > ct ? ca : ct;
                int64_t nnz = (int64_t)(so_nonzero_count(acc) + so_nonzero_count(t)) + 1;
                if (cnt > SO_GRID_PEEL_FIRST && cnt / 64 > nnz) {
                    so_free(acc); so_free(t);
                    return NULL;
                }
            }
            SeriesObj* r = combine(acc, t);
            so_free(acc); so_free(t);
            acc = r;
        }
    }
    if (!acc) return NULL;
    so_trim_leading(acc);
    Expr* out = so_to_expr(acc);
    so_free(acc);
    return out;
}

/* The SeriesData entry points each run with a clear dense-grid flag (see
 * SO_OVF_*): an operand whose grid cannot be held densely (two series on
 * coprime denominators whose product passes int64, or more slots than memory
 * holds) leaves the call unevaluated, never a truncated series.  The caller's flag is restored on the way out. */
Expr* series_combine_plus(Expr* const* args, size_t n) {
    int saved = so_guard_enter();
    Expr* r = series_combine(args, n, so_add);
    so_guard_leave(saved);
    return r;
}

Expr* series_combine_times(Expr* const* args, size_t n) {
    int saved = so_guard_enter();
    Expr* r = series_combine(args, n, so_mul);
    so_guard_leave(saved);
    return r;
}

static Expr* sc_compose_template(Expr* fz, Expr* sd, const char* fname);

/* (c t^v (1 + w))^a for a non-rational a (symbol, machine real) and v != 0:
 * the power of the leading monomial stays outside, t^(v a) times the series
 * c^a (1 + w)^a -- the reference's x^a SeriesData[x, 0, {1, 0, -a/6, ..}, 0, 5,
 * 1] for (x - x^3/6 + O[x]^6)^a.  t is x - x0 (x for x0 = 0, and the formal
 * variable itself, 1/x, for a series at infinity).  b is trimmed. */
static Expr* series_power_split_lead(SeriesObj* b, Expr* a) {
    Expr* c = b->coefs[0];
    SeriesObj* W = so_alloc(b->x, b->x0, 0, b->order - b->nmin, b->den);
    for (size_t i = 0; i < b->coef_count && i < W->coef_count; i++)
        so_set_coef(W, i, i == 0 ? expr_new_integer(1)
                                 : simp(mk_times(expr_copy(b->coefs[i]),
                                                 mk_power(expr_copy(c), expr_new_integer(-1)))));
    int tsign = (b->x->type == EXPR_SYMBOL) ? 0 : 1;
    SeriesObj* R = so_pow_expr(W, a, tsign, NULL);
    so_free(W);
    if (!R) return NULL;
    Expr* ca = simp(mk_power(expr_copy(c), expr_copy(a)));
    if (!(ca->type == EXPR_INTEGER && ca->data.integer == 1))
        for (size_t i = 0; i < R->coef_count; i++)
            if (!is_lit_zero(R->coefs[i]))
                so_set_coef(R, i, simp(mk_times(expr_copy(ca), expr_copy(R->coefs[i]))));
    expr_free(ca);
    so_trim_leading(R);
    Expr* rs = so_to_expr(R);
    so_free(R);
    if (!rs) return NULL;
    Expr* t = is_lit_zero(b->x0) ? expr_copy(b->x)
            : mk_plus(expr_copy(b->x), mk_times(expr_new_integer(-1), expr_copy(b->x0)));
    Expr* lead = mk_power(t, mk_times(make_rational(b->nmin, b->den), expr_copy(a)));
    return simp(mk_times(lead, rs));
}

static Expr* series_power_impl(Expr* base, Expr* exp) {
    bool base_series = is_series_data(base);
    bool exp_series  = is_series_data(exp);
    if (!base_series && !exp_series) return NULL;

    /* Direct path: SeriesData base raised to a scalar (free of the series
     * variable) exponent. Integer exponents go through so_pow_int (which
     * handles negative powers via so_inv); other scalars through so_pow_expr. */
    if (base_series) {
        SeriesObj* b = so_from_seriesdata(base);
        if (!b) return NULL;
        if (expr_free_of(exp, b->x)) {
            so_trim_leading(b);
            int64_t p, q;
            bool rat = is_rational(exp, &p, &q) && q > 0;
            /* A series with no coefficient (O[x]^n): O[x]^(n p/q), the
             * reference's reading -- O[x]^-2 is O[x]^-2, with Series::sbyc. */
            if (b->coef_count == 0) {
                Expr* out = NULL;
                int64_t nd, no;
                if (rat && !ci_mul_i64(b->den, q, &nd) && !ci_mul_i64(b->order, p, &no)) {
                    if (p < 0) {
                        char* shown = expr_to_string(base);
                        mth_message("Series", "sbyc",
                                    "Division by a series with no coefficients in %s.",
                                    shown ? shown : "?");
                        free(shown);
                    }
                    SeriesObj* r = so_alloc(b->x, b->x0, no, no, nd);
                    out = so_to_expr(r);
                    so_free(r);
                }
                so_free(b);
                return out;
            }
            if (!rat && b->nmin != 0) {
                Expr* out = series_power_split_lead(b, exp);
                so_free(b);
                return out;
            }
            /* A symbol variable is a finite-point series whose side is
             * unknown here (phase kept symbolic); a compound one (1/x) is the
             * +Infinity form, where t = 1/x > 0. */
            int tsign = (b->x->type == EXPR_SYMBOL) ? 0 : 1;
            SeriesObj* r = so_pow_expr(b, exp, tsign, NULL);
            so_free(b);
            if (!r) return NULL;
            so_trim_leading(r);
            Expr* out = so_to_expr(r);
            so_free(r);
            return out;
        }
        so_free(b);
    }

    Expr* sd = base_series ? base : exp;
    Expr* x   = sd->data.function.args[0];
    Expr* x0  = sd->data.function.args[1];
    SeriesObj* probe = so_from_seriesdata(sd);
    if (!probe) return NULL;
    /* A constant raised to a divergent series (E^(1/x + O[x]^4)) has an
     * essential singularity, no Laurent series: it stays, as in the
     * reference.  Expanding the Exp[exp Log[base]] rewrite instead re-entered
     * this function through Power[E, SeriesData] until $RecursionLimit. */
    if (!base_series) {
        so_trim_leading(probe);
        if (probe->coef_count > 0 && probe->nmin < 0) { so_free(probe); return NULL; }
    }
    int64_t order_num = probe->order;
    int64_t den = probe->den;
    so_free(probe);

    Expr* bv = series_base_var(x);
    if (!base_series && expr_free_of(base, bv ? bv : x)) {
        /* A constant base, b^S: the series of b^z composed with S. */
        Expr* r = sc_compose_template(mk_power(expr_copy(base), mk_symbol("$SeriesComposeVar")),
                                      exp, NULL);
        if (r) return r;
    } else {
        /* The exponent depends on x: base^exp = E^(exp Log[base]), each step
         * through the SeriesData arithmetic, so the O-term is the one the
         * product exp Log[base] really has ((1 + x + O[x]^5)^(x + O[x]^5) is
         * known to O[x]^6, not to the operands' O[x]^5). */
        Expr* t = simp(mk_times(expr_copy(exp), mk_fn1("Log", expr_copy(base))));
        if (is_series_data(t)) {
            Expr* r = sc_compose_template(mk_power(mk_symbol("E"), mk_symbol("$SeriesComposeVar")),
                                          t, NULL);
            expr_free(t);
            if (r) return r;
        } else {
            expr_free(t);
        }
    }

    /* Otherwise rewrite base^exp = Exp[exp * Log[base]] and re-expand. The
     * controlling (x, x0, order, den) comes from whichever operand is the
     * series. */
    Expr* rewrite = mk_fn1("Exp",
        mk_times(expr_copy(exp), mk_fn1("Log", expr_copy(base))));
    bool incompatible = false;
    SeriesObj* r = operand_to_series(rewrite, x, x0, order_num, den, 0, &incompatible);
    expr_free(rewrite);
    if (!r) return NULL;
    so_trim_leading(r);
    Expr* out = so_to_expr(r);
    so_free(r);
    return out;
}

/* f[s] for a numeric function f of one argument and a SeriesData s: the
 * composition, as a series about s's (x, x0) -- Sin[x + O[x]^4] is
 * x - x^3/6 + O[x]^4.  This is the expander route, taken where composition
 * (series_apply_unary_by_composition) declines: f with a branch point or a
 * logarithm at s's constant term (Log[x + x^2 + O[x]^4], Sqrt[...]), Log of
 * a Laurent series, a head whose series keeps unevaluated derivatives
 * (Zeta at 0).  NULL when f has no series there: the call stays as it is.
 *
 * The series is never handed to the expander itself.  With S = P + O(t^N)
 * (P = Normal[S], t the expansion variable), f[S] is expanded as
 * f[P + lambda t^N] for a fresh symbol lambda: the expansion of a plain
 * expression, so no SeriesData reaches the Taylor-via-D fallback (which
 * differentiated f[SeriesData] into Derivative[k][Re][0] coefficients and
 * $RecursionLimit), and the O-term is read off it.  For any perturbation
 * d = O(t^N) of P, f(P + d) - f(P) = d f'(P) + d^2 f''(P)/2 + ...; its
 * leading exponent is exactly where lambda first appears in f(P + lambda t^N),
 * so the coefficients below that exponent are f[S]'s and the O-term goes
 * there: O(t^N) for f analytic with f'(s0) != 0, O(t^(N - v)) for
 * Log[c t^v (1 + ..)], O(t^(N - v/2)) for Sqrt, and never past what the
 * expansion itself computed (Zeta[x + O[x]^6] was claimed to O[x]^8). */
static Expr* series_apply_unary_impl(Expr* call) {
    if (call->type != EXPR_FUNCTION || call->data.function.arg_count != 1 ||
        call->data.function.head->type != EXPR_SYMBOL) return NULL;
    Expr* sd = call->data.function.args[0];
    if (!is_series_data(sd)) return NULL;
    SeriesObj* S = so_from_seriesdata(sd);
    if (!S) return NULL;
    so_trim_leading(S);
    /* f[O[x]^n]: no term of the argument is known, nothing to expand. */
    if (S->coef_count == 0) { so_free(S); return NULL; }
    int64_t target = S->order;
    if (S->nmin < 0 && ci_sub_i64(S->order, S->nmin, &target)) { so_free(S); return NULL; }
    Expr* P = simp(mk_fn1("Normal", expr_copy(sd)));
    Expr* lam = mk_symbol("Series`Private`lambda");
    Expr* pert = mk_times(expr_copy(lam),
                          mk_power(series_build_xmx0(S->x, S->x0), make_rational(S->order, S->den)));
    Expr* g = simp(mk_fn1(call->data.function.head->data.symbol.name, simp(mk_plus(P, pert))));
    bool incompatible = false;
    SeriesObj* r = NULL;
    /* At infinity (variable Power[x, -1]) the expansion runs in a fresh
     * u = 1/x about 0, as Series does there, and maps back: a coefficient
     * that mentions u (Log[u]) takes u -> 1/x. */
    Expr* bv = series_base_var(S->x);
    Expr* u = NULL;
    if (bv && bv != S->x) {
        if (is_lit_zero(S->x0) && S->x->data.function.args[1]->type == EXPR_INTEGER &&
            S->x->data.function.args[1]->data.integer == -1) {
            u = mk_symbol("Series`Private`invvar");
            Expr* inv = mk_power(expr_copy(u), expr_new_integer(-1));
            Expr* gu = replace_all_of(g, bv, inv);
            expr_free(inv);
            expr_free(g);
            g = gu;
        } else {
            expr_free(g);
            g = NULL;
        }
    }
    if (g && !series_mentions_head(g, SYM_SeriesData))
        r = operand_to_series(g, u ? u : S->x, S->x0, target, S->den, 0, &incompatible);
    if (r && u) {
        expr_free(r->x);
        r->x = expr_copy(S->x);
        for (size_t i = 0; i < r->coef_count; i++)
            if (!expr_free_of(r->coefs[i], u)) {
                Expr* c = replace_all_of(r->coefs[i], u, S->x);
                expr_free(r->coefs[i]);
                r->coefs[i] = c;
            }
    }
    if (u) expr_free(u);
    if (g) expr_free(g);
    so_free(S);
    Expr* out = NULL;
    if (r) {
        size_t keep = r->coef_count;
        for (size_t i = 0; i < r->coef_count; i++)
            if (!expr_free_of(r->coefs[i], lam)) { keep = i; break; }
        if (keep < r->coef_count) {
            SeriesObj* c = so_alloc(r->x, r->x0, r->nmin, r->nmin + (int64_t)keep, r->den);
            for (size_t i = 0; i < keep; i++) so_set_coef(c, i, expr_copy(r->coefs[i]));
            so_free(r);
            r = c;
        }
        so_trim_leading(r);
        out = so_to_expr(r);
        so_free(r);
    }
    expr_free(lam);
    return out;
}

/* Public faces of the SeriesData operations above, each under its own
 * dense-grid scope (see SO_OVF_* and series_combine_plus). */
Expr* series_differentiate(Expr* sd, Expr* var) {
    int saved = so_guard_enter();
    Expr* r = series_differentiate_impl(sd, var);
    so_guard_leave(saved);
    return r;
}

Expr* series_integrate(Expr* sd, Expr* var) {
    int saved = so_guard_enter();
    Expr* r = series_integrate_impl(sd, var);
    so_guard_leave(saved);
    return r;
}

Expr* series_power(Expr* base, Expr* exp) {
    int saved = so_guard_enter();
    Expr* r = series_power_impl(base, exp);
    so_guard_leave(saved);
    return r;
}

static Expr* series_compose_impl(Expr* outer, Expr* inner, int* st);

/* f[S] by composition: the series of f[z] about S's constant term s0, to the
 * order S's accuracy calls for, composed with S (series_compose_impl).  This
 * is the route that cannot recurse: series_expand's Taylor-via-D fallback,
 * handed f[S] itself, differentiates the composite, and every derivative
 * (PolyGamma[0, S] Gamma[S], ...) is again a function of a SeriesData that
 * eval sends back here -- Gamma[1 + x + O[x]^4] ran into $RecursionLimit and
 * never returned.  Taken only where it is exact: S not Laurent, f[z] a
 * Taylor/Laurent series about s0 (denominator 1) with coefficients free of z,
 * so no branch convention is involved (Sqrt, Log at a branch point keep the
 * expander, which writes their phase).  NULL to fall through. */
/* True when e contains Derivative[...][f] for the head named f: a Taylor
 * series written with unevaluated derivatives of f itself (Abs, Sign at 0,
 * where no derivative exists) is not a series f has. */
static bool sc_mentions_derivative_of(const Expr* e, const char* f) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_FUNCTION && h->data.function.head->type == EXPR_SYMBOL &&
        h->data.function.head->data.symbol.name == SYM_Derivative) {
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            const Expr* a = e->data.function.args[i];
            if (a->type == EXPR_SYMBOL && a->data.symbol.name == f) return true;
        }
    }
    if (sc_mentions_derivative_of(h, f)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (sc_mentions_derivative_of(e->data.function.args[i], f)) return true;
    return false;
}

/* g(S) for g given as an expression in the reserved symbol $SeriesComposeVar
 * (fz, consumed): the series of g about S's constant term, composed with S.
 * `fname`, when not NULL, is the head whose unevaluated derivatives disqualify
 * the series (see sc_mentions_derivative_of). */
static Expr* sc_compose_template(Expr* fz, Expr* sd, const char* fname) {
    SeriesObj* S = so_from_seriesdata(sd);
    if (!S) { expr_free(fz); return NULL; }
    so_trim_leading(S);
    if (S->order <= 0 || (S->coef_count > 0 && S->nmin < 0)) { so_free(S); expr_free(fz); return NULL; }
    Expr* s0 = (S->coef_count > 0 && S->nmin == 0) ? expr_copy(S->coefs[0]) : expr_new_integer(0);
    bool s_empty = S->coef_count == 0;
    /* Valuation of S - s0 (q-grid steps); O(z^(K+1)) must reach S's order. */
    int64_t v = S->order;
    for (size_t i = 0; i < S->coef_count; i++) {
        int64_t e = S->nmin + (int64_t)i;
        if (e > 0 && !is_lit_zero(S->coefs[i])) { v = e; break; }
    }
    /* g's series about s0 needs the K terms with K v < order: as many as S's
     * own accuracy calls for, however many that is (an O-term K = 10^4 deep
     * is a long composition, not a refusal). */
    int64_t K = (S->order + v - 1) / v;
    so_free(S);
    if (K < 1) K = 1;
    Expr* z = mk_symbol("$SeriesComposeVar");
    Expr* spec_args[3] = { expr_copy(z), expr_copy(s0), expr_new_integer(K) };
    Expr* spec = mk_fn(mk_symbol("List"), spec_args, 3);
    Expr* F = simp(mk_fn2("Series", fz, spec));
    Expr* out = NULL;
    if (is_series_data(F) && expr_eq(F->data.function.args[0], z) &&
        expr_eq(F->data.function.args[1], s0) &&
        F->data.function.args[5]->type == EXPR_INTEGER && F->data.function.args[5]->data.integer == 1 &&
        expr_free_of(F->data.function.args[2], z) &&
        !(fname && sc_mentions_derivative_of(F->data.function.args[2], fname)) &&
        /* g Laurent at s0 and S = O(t^m) with no term known (Gamma[O[x]^3]):
         * 1/u for u = O(t^m) is unbounded, so no O-term bounds it. */
        !(s_empty && F->data.function.args[3]->type == EXPR_INTEGER &&
          F->data.function.args[3]->data.integer < 0)) {
        int st;
        out = series_compose_impl(F, sd, &st);
    }
    expr_free(F);
    expr_free(z);
    expr_free(s0);
    return out;
}

static Expr* series_apply_unary_by_composition(Expr* call) {
    Expr* head = call->data.function.head;
    if (head->type != EXPR_SYMBOL || head->data.symbol.name == SYM_Power) return NULL;
    Expr* fz = mk_fn1(head->data.symbol.name, mk_symbol("$SeriesComposeVar"));
    return sc_compose_template(fz, call->data.function.args[0], head->data.symbol.name);
}

/* Re-entry guard for the expander path of f[S] (see above): a nested f'[S]
 * met while it runs is left alone instead of recursing. */
static int g_apply_unary_depth = 0;

/* Heads that are not holomorphic (Re, Conjugate, Abs, ...) or are piecewise
 * constant: a function of a complex series variable built from them has no
 * power series, whatever the argument's terms.  f[SeriesData] stays as it is
 * for these.  Re[I x + O[x]^3] otherwise went through Taylor-via-D into
 * Derivative[1][Re][0] coefficients, a wrong O-term and message spam. */
static bool series_head_not_holomorphic(const Expr* h) {
    if (!h || h->type != EXPR_SYMBOL) return false;
    static const char* const bad[] = {
        "Re", "Im", "Conjugate", "Abs", "Arg", "Sign", "RealAbs", "RealSign",
        "Floor", "Ceiling", "Round", "IntegerPart", "FractionalPart", "Mod",
        "Quotient", "UnitStep", "HeavisideTheta", "KroneckerDelta", "Boole",
        "Max", "Min", "Ramp", "Clip", "UnitBox", "UnitTriangle", "Chop", NULL };
    for (size_t i = 0; bad[i]; i++)
        if (strcmp(h->data.symbol.name, bad[i]) == 0) return true;
    return false;
}

Expr* series_apply_unary(Expr* call) {
    if (call->type == EXPR_FUNCTION && series_head_not_holomorphic(call->data.function.head))
        return NULL;
    int saved = so_guard_enter();
    Expr* r = NULL;
    /* f[a, S] with a parameter a free of the series (BesselJ[0, S],
     * PolyGamma[1, S]): composition only. */
    if (call->type == EXPR_FUNCTION && call->data.function.arg_count == 2) {
        Expr* a = call->data.function.args[0];
        Expr* sd = call->data.function.args[1];
        Expr* h = call->data.function.head;
        Expr* bv = is_series_data(sd) ? series_base_var(sd->data.function.args[0]) : NULL;
        if (bv && h->type == EXPR_SYMBOL && h->data.symbol.name != SYM_Power &&
            !series_mentions_head(a, SYM_SeriesData) && expr_free_of(a, bv)) {
            Expr* fz = mk_fn2(h->data.symbol.name, expr_copy(a), mk_symbol("$SeriesComposeVar"));
            r = sc_compose_template(fz, sd, h->data.symbol.name);
        }
        so_guard_leave(saved);
        return r;
    }
    if (call->type == EXPR_FUNCTION && call->data.function.arg_count == 1 &&
        is_series_data(call->data.function.args[0]))
        r = series_apply_unary_by_composition(call);
    /* f of a divergent series (Sin[1/x + O[x]^4], Gamma[...]) has no series
     * unless f itself is logarithmic at infinity: only Log expands there, as in
     * the reference.  The expander's Taylor-via-D fallback otherwise
     * differentiated the composite at the pole for a minute. */
    bool laurent = false;
    if (!r && call->type == EXPR_FUNCTION && call->data.function.arg_count == 1 &&
        is_series_data(call->data.function.args[0])) {
        SeriesObj* S = so_from_seriesdata(call->data.function.args[0]);
        if (S) {
            so_trim_leading(S);
            laurent = S->coef_count > 0 && S->nmin < 0;
            so_free(S);
        }
        Expr* h = call->data.function.head;
        if (laurent && !(h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Log)) {
            so_guard_leave(saved);
            return NULL;
        }
    }
    if (!r && g_apply_unary_depth == 0) {
        g_so_overflow = 0;
        g_apply_unary_depth++;
        r = series_apply_unary_impl(call);
        g_apply_unary_depth--;
    }
    so_guard_leave(saved);
    return r;
}

/* ----------------------------------------------------------------------------
 * Composition: SeriesData[S, x0, {c_k}, nmin, N, d] with S itself a SeriesData
 *
 * Substituting a series S (in t about t0) for the variable of a series F (in x
 * about x0) -- Series[Sin[x], {x, 0, 5}] /. x -> Series[t + t^2, {t, 0, 5}],
 * or ComposeSeries[F, S] -- must give the composed series in t, not a series
 * nested inside a series (issue #158).  With u = S - x0 (u = 1/S when x0 is
 * infinite, the series variable then being 1/x):
 *
 *     F(S) = sum_k c_k u^((nmin + k)/d) + O(u^(N/d)).
 *
 * u must vanish at t0: its constant term has to match x0 (SeriesData::scmp
 * otherwise) and it may not be a Laurent series (SeriesData::scmn), the two
 * conditions under which the reference leaves the nested form alone.
 *
 * Puiseux exponents: with u = c t^v (1 + w), the d-th root is taken with the
 * t-power split off, y = c^(1/d) t^(v/d) (1 + w)^(1/d) -- the reference's
 * convention ((t^2 + t^3 + O[t]^6) composed with Sqrt gives t + ..., not
 * Sqrt[t^2] + ...).  Then F = y^nmin P(y) with P a power series in y, which is
 * evaluated by Horner's rule through the SeriesData arithmetic of Plus, Times
 * and Power.  That arithmetic carries the O-term (the relative accuracy of u
 * propagates term by term, so a Laurent leading term y^nmin moves it down), it
 * keeps symbolic coefficients, and a coefficient that is itself a series in t
 * (a Log[x] coefficient after the substitution) combines with the rest instead
 * of nesting.  The outer O-term contributes O(t^(v N/d)).
 *
 * The exponent denominator of the result is lcm(q, den(v/d)), q being S's.
 * ------------------------------------------------------------------------- */

typedef enum { SC_OK, SC_DECLINE, SC_MISMATCH, SC_NEGATIVE } SeriesComposeStatus;

static bool sc_is_infinite_point(const Expr* x0) {
    if (!x0) return false;
    if (x0->type == EXPR_SYMBOL)
        return x0->data.symbol.name == SYM_Infinity || x0->data.symbol.name == SYM_ComplexInfinity;
    return x0->type == EXPR_FUNCTION && x0->data.function.head->type == EXPR_SYMBOL &&
           x0->data.function.head->data.symbol.name == SYM_DirectedInfinity;
}

/* a == b as expansion points: structurally, or because Together[a - b] is 0. */
static bool sc_same_point(Expr* a, Expr* b) {
    if (expr_eq(a, b)) return true;
    Expr* d = simp(mk_fn1("Together",
                          mk_plus(expr_copy(a), mk_times(expr_new_integer(-1), expr_copy(b)))));
    bool z = is_lit_zero(d);
    expr_free(d);
    return z;
}

/* Reduce a series on denominator s->den to the coarser denominator new_den
 * (which divides s->den).  Every nonzero coefficient must sit on the coarse
 * grid (it does by construction for the callers); the O-term is floored onto
 * it, which only weakens the claim.  NULL if a coefficient is off the grid. */
static SeriesObj* sc_coarsen(SeriesObj* s, int64_t new_den) {
    int64_t r = s->den / new_den;
    if (r <= 1) return so_rescale(s, s->den);
    if (s->coef_count > 0 && s->nmin % r != 0) return NULL;
    for (size_t i = 0; i < s->coef_count; i++)
        if ((int64_t)i % r != 0 && !is_lit_zero(s->coefs[i])) return NULL;
    int64_t nmin = s->coef_count > 0 ? s->nmin / r : 0;
    int64_t ord = s->order >= 0 ? s->order / r : -((-s->order + r - 1) / r);
    if (s->coef_count == 0) nmin = ord;
    SeriesObj* c = so_alloc(s->x, s->x0, nmin, ord, new_den);
    for (size_t i = 0; i < s->coef_count; i += (size_t)r) {
        int64_t at = (s->nmin + (int64_t)i) / r - nmin;
        if (at >= 0 && (size_t)at < c->coef_count) so_set_coef(c, (size_t)at, expr_copy(s->coefs[i]));
    }
    return c;
}

/* y = u^(1/d) for u = c t^v (1 + w) with u.coef_count > 0, on the grid of
 * denominator q d, then coarsened to D = lcm(q, den(v/(q d))). */
static SeriesObj* sc_root(SeriesObj* u, int64_t d) {
    int64_t q = u->den, dw;
    if (ci_mul_i64(q, d, &dw)) return NULL;
    int64_t D = lcm_i64(q, dw / gcd_i64(u->nmin, dw));
    if (d == 1) return so_rescale(u, u->den);
    /* W = 1 + w = u / (c t^v), on denominator q. */
    Expr* c = u->coefs[0];
    SeriesObj* W = so_alloc(u->x, u->x0, 0, u->order - u->nmin, q);
    if (W->coef_count > 0) so_set_coef(W, 0, expr_new_integer(1));
    for (size_t i = 1; i < u->coef_count && i < W->coef_count; i++)
        if (!is_lit_zero(u->coefs[i]))
            so_set_coef(W, i, simp(mk_times(expr_copy(u->coefs[i]),
                                            mk_power(expr_copy(c), expr_new_integer(-1)))));
    Expr* we = so_to_expr(W);
    so_free(W);
    if (!we) return NULL;
    Expr* wd = simp(mk_power(we, make_rational(1, d)));
    SeriesObj* R = is_series_data(wd) ? so_from_seriesdata(wd) : NULL;
    expr_free(wd);
    if (!R || dw % R->den != 0) { so_free(R); return NULL; }
    SeriesObj* Rs = so_rescale(R, dw);
    so_free(R);
    /* Shift by t^(v/(q d)) -- v grid steps of 1/(q d) -- and scale by c^(1/d). */
    int64_t lo, hi;
    if (ci_add_i64(Rs->nmin, u->nmin, &lo) || ci_add_i64(Rs->order, u->nmin, &hi)) {
        so_free(Rs);
        return NULL;
    }
    SeriesObj* Y = so_alloc(u->x, u->x0, lo, hi, dw);
    Expr* cr = simp(mk_power(expr_copy(c), make_rational(1, d)));
    for (size_t i = 0; i < Rs->coef_count && i < Y->coef_count; i++)
        if (!is_lit_zero(Rs->coefs[i]))
            so_set_coef(Y, i, simp(mk_times(expr_copy(cr), expr_copy(Rs->coefs[i]))));
    expr_free(cr);
    so_free(Rs);
    SeriesObj* out = sc_coarsen(Y, D);
    so_free(Y);
    return out;
}

/* F(u) when u = O(t^m) carries no coefficient: each term c_k u^e (e != 0) is
 * O(t^(e m)), the constant term survives below that.  The reference's reading
 * (Sin[x] + .. /. x -> O[t]^2 is O[t]^2, x^-1 + .. gives O[t]^-2). */
static Expr* sc_compose_empty(Expr* const* cf, size_t n, int64_t nmin, int64_t N, int64_t d,
                              SeriesObj* u) {
    int64_t q = u->den, dw, m = u->order;
    if (ci_mul_i64(q, d, &dw)) return NULL;
    int64_t D = lcm_i64(q, dw / gcd_i64(m, dw));
    int64_t ord;                                 /* on the dw grid */
    if (ci_mul_i64(N, m, &ord)) return NULL;
    Expr* c0 = NULL;
    for (size_t k = 0; k < n; k++) {
        if (is_lit_zero(cf[k])) continue;
        int64_t e = nmin + (int64_t)k, eo;
        if (e == 0) { c0 = cf[k]; continue; }
        if (ci_mul_i64(e, m, &eo)) return NULL;
        if (eo < ord) ord = eo;
    }
    bool keep = c0 && ord > 0;
    SeriesObj* r = so_alloc(u->x, u->x0, keep ? 0 : ord, ord, dw);
    if (keep && r->coef_count > 0) so_set_coef(r, 0, expr_copy(c0));
    SeriesObj* rc = sc_coarsen(r, D);
    so_free(r);
    if (!rc) return NULL;
    Expr* out = so_to_expr(rc);
    so_free(rc);
    return out;
}

static Expr* series_compose_impl(Expr* outer, Expr* inner, int* st) {
    *st = SC_DECLINE;
    if (!is_series_data(outer) || !is_series_data(inner)) return NULL;
    Expr** oa = outer->data.function.args;
    if (!has_symbol_head(oa[2], "List") || oa[3]->type != EXPR_INTEGER ||
        oa[4]->type != EXPR_INTEGER || oa[5]->type != EXPR_INTEGER || oa[5]->data.integer <= 0)
        return NULL;
    Expr* x0 = oa[1];
    int64_t nmin = oa[3]->data.integer, N = oa[4]->data.integer, d = oa[5]->data.integer;
    /* Coefficients past the O-term carry no information. */
    size_t n = oa[2]->data.function.arg_count;
    if (N - nmin < (int64_t)n) n = N > nmin ? (size_t)(N - nmin) : 0;
    Expr* const* cf = oa[2]->data.function.args;

    SeriesObj* S = so_from_seriesdata(inner);
    if (!S) return NULL;
    so_trim_leading(S);

    SeriesObj* u = NULL;
    if (sc_is_infinite_point(x0)) {
        /* The variable of a series at infinity is 1/x: S must diverge. */
        if (S->coef_count == 0 || S->nmin >= 0) { so_free(S); *st = SC_MISMATCH; return NULL; }
        u = so_inv(S);
        so_free(S);
        if (!u) return NULL;
        so_trim_leading(u);
    } else {
        if (S->order < 0 || (S->coef_count > 0 && S->nmin < 0)) {
            so_free(S);
            *st = SC_NEGATIVE;
            return NULL;
        }
        if (S->order > 0) {
            Expr* s0 = (S->coef_count > 0 && S->nmin == 0) ? S->coefs[0] : NULL;
            Expr* zero = expr_new_integer(0);
            bool same = sc_same_point(s0 ? s0 : zero, x0);
            expr_free(zero);
            if (!same) { so_free(S); *st = SC_MISMATCH; return NULL; }
            if (s0) so_set_coef(S, 0, expr_new_integer(0));
            so_trim_leading(S);
        }
        u = S;
    }

    /* A coefficient may itself depend on the outer variable x -- the Log[x]
     * of x Log[x] = SeriesData[x, 0, {Log[x]}, 1, ..] -- and F(S) then needs
     * S substituted there as well: c_k(x) becomes c_k(S), evaluated through
     * the SeriesData arithmetic (Log[S] composes into Log[t^2] + t - .. for
     * S = t^2 + t^3 + ..).  Left as it was, Log[x] stayed in a series in t.
     * A coefficient that does not come out as a series in t, or as a
     * constant, declines.  The variable replaced by S is the formal one:
     * x itself, or 1/x for Power[x, -1] (a series at infinity in the form
     * Series builds), where x is then 1/S. */
    Expr* xb = series_base_var(oa[0]);
    Expr* xval = NULL;                           /* the value of xb, owned */
    if (xb == oa[0]) xval = expr_copy(inner);
    else if (xb && oa[0]->data.function.args[1]->type == EXPR_INTEGER &&
             oa[0]->data.function.args[1]->data.integer == -1)
        xval = mk_power(expr_copy(inner), expr_new_integer(-1));
    Expr** cfs = NULL;                           /* owned substituted copies */
    bool cf_ok = true;
    for (size_t k = 0; k < n && cf_ok; k++) {
        if (!xb || expr_free_of(cf[k], xb)) continue;
        if (!xval) { cf_ok = false; break; }
        if (!cfs) {
            cfs = calloc(n, sizeof(Expr*));
            for (size_t j = 0; j < n; j++) cfs[j] = expr_copy(cf[j]);
        }
        Expr* r = replace_all_of(cf[k], xb, xval);
        if (!is_series_data(r) && series_mentions_head(r, SYM_SeriesData)) cf_ok = false;
        expr_free(cfs[k]);
        cfs[k] = r;
    }
    if (xval) expr_free(xval);
    if (!cf_ok || (cfs && u->coef_count == 0)) {
        /* (an x-dependent coefficient of an empty u, Log[O[t]^2], is
         * unbounded) */
        if (cfs) { for (size_t j = 0; j < n; j++) expr_free(cfs[j]); free(cfs); }
        so_free(u);
        return NULL;
    }
    if (cfs) cf = cfs;

    Expr* out = NULL;
    if (u->coef_count == 0) {
        out = sc_compose_empty(cf, n, nmin, N, d, u);
        so_free(u);
        if (out) *st = SC_OK;
        return out;
    }

    SeriesObj* Y = sc_root(u, d);
    so_free(u);
    int64_t cap = 0;                             /* the outer O-term, O(y^(N - 0)) */
    bool ovf = !Y || ci_mul_i64(N, Y->nmin, &cap);
    Expr* ye = ovf ? NULL : so_to_expr(Y);
    if (!ye) {
        so_free(Y);
        if (cfs) { for (size_t j = 0; j < n; j++) expr_free(cfs[j]); free(cfs); }
        return NULL;
    }

    /* P(y) = sum_k c_k y^k by Horner, through the SeriesData arithmetic. */
    Expr* acc = NULL;
    for (size_t k = n; k-- > 0;) {
        if (!acc) {
            if (!is_lit_zero(cf[k])) acc = expr_copy(cf[k]);
            continue;
        }
        acc = simp(mk_plus(expr_copy(cf[k]), mk_times(expr_copy(ye), acc)));
    }
    if (acc && nmin != 0)
        acc = simp(mk_times(mk_power(expr_copy(ye), expr_new_integer(nmin)), acc));
    SeriesObj* O = so_alloc(Y->x, Y->x0, cap, cap, Y->den);
    Expr* oterm = so_to_expr(O);
    so_free(O);
    so_free(Y);
    expr_free(ye);
    if (cfs) { for (size_t j = 0; j < n; j++) expr_free(cfs[j]); free(cfs); }
    if (!oterm) { if (acc) expr_free(acc); return NULL; }
    out = acc ? simp(mk_plus(acc, oterm)) : oterm;
    if (!is_series_data(out)) { expr_free(out); return NULL; }
    *st = SC_OK;
    return out;
}

static void sc_warn(int st, Expr* outer, Expr* inner) {
    if (st != SC_MISMATCH && st != SC_NEGATIVE) return;
    char* si = expr_to_string(inner);
    if (st == SC_NEGATIVE) {
        mth_message("SeriesData", "scmn", "Order of series %s is negative.", si ? si : "?");
    } else {
        char* so = expr_to_string(outer);
        mth_message("SeriesData", "scmp",
                    "The constant term of series %s does not match the expansion point of %s.",
                    si ? si : "?", so ? so : "?");
        free(so);
    }
    free(si);
}

/* Public face: outer with its variable replaced by the series inner.  NULL
 * (and a SeriesData::scmp / ::scmn message) when the two do not compose. */
Expr* series_compose(Expr* outer, Expr* inner) {
    int saved = so_guard_enter();
    int st;
    Expr* r = series_compose_impl(outer, inner, &st);
    so_guard_leave(saved);
    if (!r) sc_warn(st, outer, inner);
    return r;
}

/* A series evaluated at a number (SeriesData[2, 0, ...], what `/. x -> 2` makes).
 * The reference answers only where the truncation does not matter: at the
 * expansion point (h = x - x0 = 0: the leading behaviour) and at h = 1, where
 * every O(h^n) is the same and the sum of the coefficients is returned;
 * anywhere else the value is unknown, SeriesData::ssdn and Indeterminate.
 * `a` is the already-normalized argument vector. */
static Expr* sd_at_number(Expr* const* a) {
    Expr* h = simp(mk_plus(expr_copy(a[0]), mk_times(expr_new_integer(-1), expr_copy(a[1]))));
    Expr* coefs = a[2];
    size_t n = coefs->data.function.arg_count;
    int64_t nmin = a[3]->data.integer;
    Expr* out = NULL;
    if (is_lit_zero(h) && h->type != EXPR_REAL) {
        if (n == 0 || nmin > 0) out = expr_new_integer(0);
        else if (nmin == 0) out = expr_copy(coefs->data.function.args[0]);
        else out = mk_symbol("Infinity");
    } else if (h->type == EXPR_INTEGER && h->data.integer == 1) {
        Expr* sum = expr_new_integer(0);
        for (size_t i = 0; i < n; i++) sum = mk_plus(sum, expr_copy(coefs->data.function.args[i]));
        out = simp(sum);
    } else {
        char* shown = expr_to_string(a[0]);
        mth_message("SeriesData", "ssdn",
                    "Attempt to evaluate a series at the number %s. Returning Indeterminate.",
                    shown ? shown : "?");
        free(shown);
        out = mk_symbol("Indeterminate");
    }
    expr_free(h);
    return out;
}

/* A coefficient SeriesData drops at either end: an exact or inexact numeric
 * zero (0, 0., an arbitrary-precision 0``45), as the reference does. */
static bool sd_coef_is_zero(Expr* c) {
    if (is_lit_zero(c)) return true;
#ifdef USE_MPFR
    return c && c->type == EXPR_MPFR && mpfr_zero_p(c->data.mpfr);
#else
    return false;
#endif
}

/* SeriesData[x, x0, coefs, nmin, nmax, den].
 *
 *  - A series whose variable has been replaced by another series composes
 *    (series_compose, issue #158).
 *  - The canonical form, the reference's: coefficients at or past the O-term
 *    are dropped (and nmax < nmin is the empty series O[x]^nmax), trailing zero
 *    coefficients are dropped, leading ones advance nmin, and a series with no
 *    coefficient has nmin == nmax.  Every producer -- Series, the arithmetic, a
 *    literal typed by the user -- therefore yields one form, so SameQ, Part,
 *    InputForm and the O-term bookkeeping of the arithmetic (which reads the
 *    leading exponent from nmin) agree with the reference.  Only literal zeros
 *    (0, 0., 0``n) are dropped; a coefficient that is zero only after simplification
 *    stays, as in the reference.
 *  - A series at a number: see sd_at_number.
 * Already-canonical input returns NULL (no rebuild), the common case. */
static Expr* builtin_seriesdata(Expr* res) {
    if (res->data.function.arg_count != 6) return NULL;
    Expr** a = res->data.function.args;
    if (is_series_data(a[0])) return series_compose(res, a[0]);
    if (!has_symbol_head(a[2], "List") || a[3]->type != EXPR_INTEGER ||
        a[4]->type != EXPR_INTEGER || a[5]->type != EXPR_INTEGER || a[5]->data.integer <= 0)
        return NULL;
    Expr* coefs = a[2];
    size_t n = coefs->data.function.arg_count;
    int64_t nmin = a[3]->data.integer, nmax = a[4]->data.integer;
    size_t lo = 0, hi = n;                       /* kept coefficient range [lo, hi) */
    if (nmax <= nmin) hi = 0;
    else if ((uint64_t)(nmax - nmin) < (uint64_t)n) hi = (size_t)(nmax - nmin);
    while (hi > 0 && sd_coef_is_zero(coefs->data.function.args[hi - 1])) hi--;
    while (lo < hi && sd_coef_is_zero(coefs->data.function.args[lo])) lo++;
    int64_t new_nmin = lo < hi ? nmin + (int64_t)lo : nmax;
    bool numeric_var = expr_is_numeric_like(a[0]) && a[0]->type != EXPR_SYMBOL;
    if (lo == 0 && hi == n && new_nmin == nmin) {
        if (!numeric_var) return NULL;
        return sd_at_number(a);
    }
    Expr** kept = hi > lo ? malloc(sizeof(Expr*) * (hi - lo)) : NULL;
    for (size_t i = lo; i < hi; i++) kept[i - lo] = expr_copy(coefs->data.function.args[i]);
    Expr* list = expr_new_function(mk_symbol("List"), kept, hi - lo);
    free(kept);
    Expr* args[6] = { expr_copy(a[0]), expr_copy(a[1]), list,
                      expr_new_integer(new_nmin), expr_new_integer(nmax), expr_copy(a[5]) };
    Expr* out = mk_fn(mk_symbol("SeriesData"), args, 6);
    if (numeric_var) {
        Expr* v = sd_at_number(out->data.function.args);
        expr_free(out);
        return v;
    }
    return out;
}

/* InverseSeries of s = a0 + c t^(p/q) (1 + w), t = x - x0, when the leading
 * exponent p/q is not 1 (x^2 + x^3, Sqrt[x] + x): the inverse is a Puiseux
 * series in y - a0.  With tau = t^(1/q), r = (s - a0)^(1/p) = c^(1/p) tau (1 +
 * w)^(1/p) is a power series in tau of valuation 1 (sc_root splits the
 * t-power off, so r is real for real t > 0, the reference's branch).  Its
 * reversion tau = R(r) (the ordinary InverseSeries) gives t = R(u)^q at
 * u = r = (y - a0)^(1/p): the coefficients of R(u)^q with every exponent
 * divided by p.  The O-term is the one these steps carry,
 * (q + N - p)/p for s known to O(t^(N/q)).  NULL to decline. */
Expr* series_inverse_puiseux(Expr* sd, Expr* y) {
    if (!is_series_data(sd)) return NULL;
    int saved = so_guard_enter();
    Expr* out = NULL;
    SeriesObj* S = so_from_seriesdata(sd);
    if (!S) goto done;
    so_trim_leading(S);
    Expr* a0 = (S->coef_count > 0 && S->nmin == 0) ? expr_copy(S->coefs[0]) : expr_new_integer(0);
    if (S->coef_count > 0 && S->nmin == 0) { so_set_coef(S, 0, expr_new_integer(0)); so_trim_leading(S); }
    int64_t p = S->nmin, q = S->den;
    if (S->coef_count == 0 || p <= 0 || (p == 1 && q == 1) || sc_is_infinite_point(S->x0)) {
        so_free(S); expr_free(a0); goto done;
    }
    {
        int64_t g = gcd_i64(p, q);
        SeriesObj* R = sc_root(S, p);          /* den q, valuation 1 grid step */
        if (!R || R->den != q || R->coef_count == 0 || R->nmin != 1 || g < 1) {
            so_free(R); so_free(S); expr_free(a0); goto done;
        }
        /* R as a power series in tau: same coefficients, denominator 1. */
        Expr* tau = mk_symbol("$SeriesInverseVar");
        Expr** cl = malloc(sizeof(Expr*) * R->coef_count);
        for (size_t i = 0; i < R->coef_count; i++) cl[i] = expr_copy(R->coefs[i]);
        Expr* list = expr_new_function(mk_symbol("List"), cl, R->coef_count);
        free(cl);
        Expr* rargs[6] = { expr_copy(tau), expr_new_integer(0), list, expr_new_integer(R->nmin),
                           expr_new_integer(R->order), expr_new_integer(1) };
        Expr* Rsd = mk_fn(mk_symbol("SeriesData"), rargs, 6);
        so_free(R);
        Expr* inv = simp(mk_fn2("InverseSeries", Rsd, expr_copy(tau)));
        Expr* T = is_series_data(inv) ? simp(mk_power(inv, expr_new_integer(q))) : inv;
        SeriesObj* Ts = is_series_data(T) && expr_eq(T->data.function.args[0], tau)
                      ? so_from_seriesdata(T) : NULL;
        expr_free(T);
        expr_free(tau);
        if (Ts && Ts->den == 1) {
            Expr** tl = malloc(sizeof(Expr*) * (Ts->coef_count ? Ts->coef_count : 1));
            for (size_t i = 0; i < Ts->coef_count; i++) tl[i] = expr_copy(Ts->coefs[i]);
            Expr* tlist = expr_new_function(mk_symbol("List"), tl, Ts->coef_count);
            free(tl);
            Expr* oargs[6] = { expr_copy(y), expr_copy(a0), tlist, expr_new_integer(Ts->nmin),
                               expr_new_integer(Ts->order), expr_new_integer(p) };
            out = simp(mk_fn(mk_symbol("SeriesData"), oargs, 6));
            if (!is_lit_zero(S->x0)) out = simp(mk_plus(out, expr_copy(S->x0)));
        }
        so_free(Ts);
        so_free(S);
        expr_free(a0);
    }
done:
    so_guard_leave(saved);
    if (out && !is_series_data(out)) { expr_free(out); out = NULL; }
    return out;
}

/* O[x] / O[x, x0]: the order term (x - x0)^1, a series with no coefficient,
 * SeriesData[x, x0, {}, 1, 1, 1], so that O[x]^3, x + O[x]^3 and
 * Series[...] + O[x]^n combine through the SeriesData arithmetic.  At an
 * infinite point the series variable is 1/x (Mathilda's form of a series at
 * Infinity), and O[1/x] reads the same way. */
static Expr* builtin_O(Expr* res) {
    size_t n = res->data.function.arg_count;
    if (n != 1 && n != 2) return NULL;
    Expr* x = res->data.function.args[0];
    Expr* bv = series_base_var(x);
    if (!bv || expr_is_numeric_like(x)) return NULL;
    Expr* x0 = n == 2 ? res->data.function.args[1] : NULL;
    Expr* var;
    Expr* point;
    if (x0 && sc_is_infinite_point(x0)) {
        if (x->type != EXPR_SYMBOL) return NULL;
        var = mk_power(expr_copy(x), expr_new_integer(-1));
        point = expr_new_integer(0);
    } else {
        var = expr_copy(x);
        point = x0 ? expr_copy(x0) : expr_new_integer(0);
    }
    Expr* args[6] = { var, point, expr_new_function(mk_symbol("List"), NULL, 0),
                      expr_new_integer(1), expr_new_integer(1), expr_new_integer(1) };
    return mk_fn(mk_symbol("SeriesData"), args, 6);
}

/* ComposeSeries[s1, s2, ...]: s1 with its variable replaced by s2, whose
 * variable is replaced by s3, ... */
static Expr* builtin_composeseries(Expr* res) {
    size_t n = res->data.function.arg_count;
    if (n < 2) return NULL;
    for (size_t i = 0; i < n; i++)
        if (!is_series_data(res->data.function.args[i])) return NULL;
    Expr* acc = expr_copy(res->data.function.args[n - 1]);
    for (size_t i = n - 1; i-- > 0;) {
        Expr* r = series_compose(res->data.function.args[i], acc);
        expr_free(acc);
        if (!r) return NULL;
        acc = r;
    }
    return acc;
}

static Expr* seriesdata_to_normal(Expr* arg) {
    Expr* x      = arg->data.function.args[0];
    Expr* x0     = arg->data.function.args[1];
    Expr* coefs  = arg->data.function.args[2];
    Expr* nmin_e = arg->data.function.args[3];
    Expr* den_e  = arg->data.function.args[5];

    if (!has_symbol_head(coefs, "List") ||
        nmin_e->type != EXPR_INTEGER ||
        den_e->type  != EXPR_INTEGER ||
        den_e->data.integer == 0) return NULL;

    int64_t nmin = nmin_e->data.integer;
    int64_t den  = den_e->data.integer;
    size_t k     = coefs->data.function.arg_count;

    Expr* base = series_build_xmx0(x, x0);
    Expr** terms = calloc(k + 1, sizeof(Expr*));
    size_t tc = 0;
    for (size_t i = 0; i < k; i++) {
        Expr* coef = coefs->data.function.args[i];
        if (is_lit_zero(coef)) continue;
        int64_t num = nmin + (int64_t)i;
        Expr* exp_e = (den == 1) ? expr_new_integer(num) : make_rational(num, den);
        /* A coefficient that is a series in another variable (a multivariate
         * series) is made normal first: multiplied by (x - x0)^k as a series it
         * would absorb the power and turn the nesting inside out
         * (x - x^3/6 + (-x/2 + x^3/12) y^2 for the reference's
         * x (1 - y^2/2) + x^3 (-1/6 + y^2/12)). */
        Expr* cn = series_mentions_head(coef, SYM_SeriesData)
                 ? simp(mk_fn1("Normal", expr_copy(coef))) : expr_copy(coef);
        Expr* term;
        if (is_lit_zero(exp_e)) { expr_free(exp_e); term = cn; }
        else {
            Expr* p = simp(mk_power(expr_copy(base), exp_e));
            term = simp(mk_times(cn, p));
        }
        terms[tc++] = term;
    }
    expr_free(base);

    Expr* sum;
    if (tc == 0)      sum = expr_new_integer(0);
    else if (tc == 1) sum = terms[0];
    else              sum = expr_new_function(mk_symbol("Plus"), terms, tc);
    /* expr_new_function memcpy's the pointer array into its own storage, so we
     * always own (and must free) `terms` itself -- only its element ownership
     * transfers into `sum`. */
    free(terms);

    return simp(sum);
}

/* Recursively replace every SeriesData subexpression (at any depth) with its
 * O-term-free sum. Series expansions around +-Infinity wrap their SeriesData
 * inside Plus/Times (e.g. the trig-prefactored asymptotic forms of BesselJ,
 * AiryAi, ...), so Normal must see through the wrapping rather than only
 * handling a top-level SeriesData. Returns a freshly allocated tree. */
static Expr* normal_recurse(Expr* e) {
    MTH_STACK_CHECK();   /* allocates before it descends: the shared depth guard */
    if (e->type == EXPR_FUNCTION &&
        has_symbol_head(e, "SeriesData") &&
        e->data.function.arg_count == 6) {
        Expr* n = seriesdata_to_normal(e);
        if (n) {
            /* The coefficients of a multivariate series are series in the
             * next variable: drop their O-terms too, before the sum is
             * re-evaluated and the SeriesData arithmetic absorbs the
             * polynomial back into them (audit Normal#1). */
            Expr* n2 = normal_recurse(n);
            expr_free(n);
            return n2;
        }
        /* Malformed SeriesData: fall through to a structural copy. */
    }
    if (e->type == EXPR_SPARSE) {
        Expr* dense = sp_normal(e->data.sparse);
        if (dense) return dense;
    }
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    /* ConditionalExpression[v, cond] is its value v: Normal drops the
     * condition, as it drops a series' order term. */
    if (has_symbol_head(e, "ConditionalExpression") && e->data.function.arg_count == 2)
        return normal_recurse(e->data.function.args[0]);

    Expr* head = normal_recurse(e->data.function.head);
    size_t n = e->data.function.arg_count;
    Expr** args = n ? calloc(n, sizeof(Expr*)) : NULL;
    for (size_t i = 0; i < n; i++) {
        args[i] = normal_recurse(e->data.function.args[i]);
    }
    Expr* out = expr_new_function(head, args, n);
    if (args) free(args);
    return out;
}

Expr* builtin_normal(Expr* res) {
    /* Normal#3: Normal[expr, SeriesData] converts only the SeriesData objects
     * (drop the O-terms); other heads keep their own two-argument path. */
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count == 2) {
        Expr* h = res->data.function.args[1];
        if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_SeriesData)
            return normal_recurse(res->data.function.args[0]);
        return NULL;
    }
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 1) return NULL;
    Expr* arg = res->data.function.args[0];

    /* Normal[Dispatch[rules]] is the rule list it was built from. */
    if (arg->type == EXPR_FUNCTION && arg->data.function.head->type == EXPR_SYMBOL &&
        arg->data.function.head->data.symbol.name == SYM_Dispatch && arg->data.function.arg_count == 1)
        return expr_copy(arg->data.function.args[0]);

    /* Normal[SparseArray / LinkedList / NDArray] materialises through the ds_ops
     * row: the dense array, the element List (packed when the storage is typed),
     * or the nested List. */
    {
        bool handled = false;
        Expr* r = ds_to_list(arg, &handled);
        if (handled) return r;
    }

    /* Normal[assoc] converts an association to its list of rules. */
    if (arg->type == EXPR_FUNCTION && arg->data.function.head->type == EXPR_SYMBOL &&
        arg->data.function.head->data.symbol.name == SYM_Association) {
        size_t n = arg->data.function.arg_count;
        Expr** rules = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++) rules[i] = expr_copy(arg->data.function.args[i]);
        Expr* list = expr_new_function(expr_new_symbol(SYM_List), rules, n);
        free(rules);
        return list;
    }

    /* Drop the O-term from every SeriesData, including those nested inside the
     * Plus/Times wrappers produced by expansions at +-Infinity. The rebuilt
     * tree is re-evaluated by the evaluator, which recombines the factors. */
    return normal_recurse(arg);
}

/* ----------------------------------------------------------------------------
 * Series builtin
 * -------------------------------------------------------------------------- */

/* Build the effective AssumeCtx for a Series call, mirroring
 * limit_effective_assumptions (limit.c). The Assumptions option (when present
 * and not Automatic) overrides the ambient $Assumptions; otherwise the ambient
 * assumptions -- set by an enclosing Assuming[...] or a direct $Assumptions
 * assignment -- are used. The option RHS is evaluated before parsing: Series no
 * longer holds its arguments, so it normally arrives evaluated already, but the
 * builtin is re-entered DIRECTLY (bypassing the evaluator) from
 * internal_rationalize_then_numericalize with rebuilt args, so the evaluation
 * stays. The ambient $Assumptions is read unevaluated (per
 * read_dollar_assumptions's contract, since its own
 * Element evaluator would recurse). Returns NULL when the assumption set is
 * non-informative (True / Automatic / empty) or inconsistent, so a NULL ctx
 * reproduces the legacy path byte-for-byte. Caller owns the result. */
static AssumeCtx* series_effective_assumptions(Expr* assm_option) {
    Expr* effective;
    if (assm_option && !(assm_option->type == EXPR_SYMBOL &&
                         assm_option->data.symbol.name == SYM_Automatic)) {
        effective = eval_and_free(expr_copy(assm_option));   /* held option: evaluate */
    } else {
        effective = read_dollar_assumptions();               /* owned; True when unset */
    }
    if (!effective) return NULL;
    if (effective->type == EXPR_SYMBOL &&
        (effective->data.symbol.name == SYM_True ||
         effective->data.symbol.name == SYM_Automatic)) {
        expr_free(effective);
        return NULL;
    }
    AssumeCtx* ctx = assume_ctx_from_expr(effective);
    expr_free(effective);
    if (!ctx) return NULL;
    if (ctx->inconsistent || ctx->count == 0) {
        assume_ctx_free(ctx);
        return NULL;
    }
    return ctx;
}

/* Report that a series specification's variable is not a symbol.  Mirrors
 * Mathematica's General::ivar, and solve.c's warn_ivar in routing through the
 * message funnel so Quiet[] silences it and Check[] sees it.
 *
 * THROTTLED, for a reason solve.c does not have to worry about.  The iterator
 * heads are HoldAll (Table, Plot, NIntegrate, Do, ...), so they bind a DIFFERENT
 * value of the variable on every step:
 *
 *     Plot[Normal[Series[Sin[x], {x, 0, 5}]], {x, 0, 1}]
 *
 * hands this function {0.01, 0, 5}, {0.02, 0, 5}, ... -- one complaint per sample
 * point, each a distinct form, so deduplicating on the form alone would not help.
 * Mathematica prints such a message three times and then General::stop; the
 * Mathilda funnel has no repeat limiter, so the cap lives here.  It is per head
 * (a swallowed SeriesCoefficient::ivar behind a Series::ivar would be a lie) and
 * is RE-ARMED by the next well-formed call (series_ivar_rearm), so a throttled
 * expression cannot mute a later, unrelated one. The above spelling stays wrong
 * either way -- as in Mathematica, it needs Plot[Evaluate[...], ...]. */
#define SERIES_IVAR_MAX 3
enum { SERIES_IVAR_SERIES = 0, SERIES_IVAR_COEFF = 1, SERIES_IVAR_SLOTS = 2 };
static int g_series_ivar_fired[SERIES_IVAR_SLOTS];

static void series_ivar_rearm(void) {
    for (int i = 0; i < SERIES_IVAR_SLOTS; i++) g_series_ivar_fired[i] = 0;
}

static void series_warn_ivar(int slot, const char* head, const Expr* var) {
    if (!var) return;
    /* The budget counts what the user SAW, so a Quiet[] region neither prints nor
     * spends it -- but the message is still emitted there, because the funnel
     * notes a firing BEFORE the suppression check and that is exactly how an
     * enclosing Check[] detects a silenced diagnostic. */
    int quiet = mth_msg_suppressed();
    if (!quiet) {
        if (g_series_ivar_fired[slot] >= SERIES_IVAR_MAX) return;
        g_series_ivar_fired[slot]++;
    }
    char* shown = expr_to_string((Expr*)var);
    mth_message(head, "ivar", "%s is not a valid variable.", shown ? shown : "?");
    free(shown);
}

/* A series specification's expansion variable must be a Symbol.
 *
 * Series and SeriesCoefficient evaluate their arguments (they are Protected
 * only, as in Mathematica), so a variable carrying an OwnValue arrives already
 * substituted: `x = 5; Series[Sin[x], {x, 0, 3}]` reaches the builtin as
 * `Series[Sin[5], {5, 0, 3}]`.  That is exactly the resolution a .m routine
 * expanding in a `Unique[]` symbol needs -- `w = Unique["w"]` makes the spec
 * `{w11, 0, 4}` and the body `Sqrt[1 + w11^4]`, so the two agree and the
 * expansion is real rather than the silently-constant input (the A25 class).
 * But nothing downstream type-checks the variable: expr_free_of is purely
 * structural, so do_series_single's "f is free of x" early-out does NOT fire for
 * a literal that occurs in the body, and the Taylor engine would go on to
 * compute replace_all_of(f, 5, 0) and D[Sin[5], 5] -- nonsense dressed as a
 * series (`5 - 1/6 5^3 + O[5]^4`).  So reject it here, with a message, as
 * NSeries already does (numerical_calculus/nseries.c) and as Mathematica's
 * General::ivar does.
 *
 * Only the shapes parse_series_spec accepts are examined: a List of two or more
 * elements, or a two-element Rule.  Anything else (`Series[f, x]`) is not a spec
 * at all and must stay SILENTLY unevaluated, as before.  A trailing
 * `Assumptions -> assm` option is a Rule whose LHS is a symbol, so it passes and
 * the option separation in builtin_series still claims it; option NAMES are not
 * validated here (an unrecognised one is treated as a leading-order spec, as it
 * was before this check existed).
 *
 * Returns false after emitting the message; the caller then returns NULL and the
 * call is left unevaluated.  A pass re-arms the message throttle. */
static bool series_spec_vars_ok(const Expr* res, size_t first_spec,
                                int slot, const char* head) {
    if (!res || res->type != EXPR_FUNCTION) return true;
    size_t n = res->data.function.arg_count;
    for (size_t i = first_spec; i < n; i++) {
        Expr* s = res->data.function.args[i];
        if (s->type != EXPR_FUNCTION) continue;
        size_t ac = s->data.function.arg_count;
        bool is_spec = (has_symbol_head(s, "List") && ac >= 2) ||
                       (has_symbol_head(s, "Rule") && ac == 2);
        if (!is_spec) continue;
        if (s->data.function.args[0]->type == EXPR_SYMBOL) continue;
        series_warn_ivar(slot, head, s->data.function.args[0]);
        return false;
    }
    series_ivar_rearm();
    return true;
}

/* Parse a single spec argument, accepting either `{x, x0, n}` (full form)
 * or `x -> x0` (leading-term form). Returns true on success and populates
 * *x_out / *x0_out / *n_out (borrowed Expr pointers into the spec) and
 * sets *leading_only accordingly. */
static bool parse_series_spec(Expr* spec, Expr** x_out, Expr** x0_out,
                              int64_t* n_out, bool* leading_only) {
    if (has_symbol_head(spec, "List") && spec->data.function.arg_count == 3) {
        Expr* n_e = spec->data.function.args[2];
        if (n_e->type != EXPR_INTEGER) {
            /* Evaluate in case the user passed a computable expression. */
            Expr* ev = eval_and_free(expr_copy(n_e));
            if (ev->type != EXPR_INTEGER) { expr_free(ev); return false; }
            /* Replace into the spec's own slot for the caller to read back;
             * but we just populate outputs and leak the eval? Easier: we
             * return the integer value directly. */
            *x_out         = spec->data.function.args[0];
            *x0_out        = spec->data.function.args[1];
            *n_out         = ev->data.integer;
            *leading_only  = false;
            expr_free(ev);
            return true;
        }
        *x_out         = spec->data.function.args[0];
        *x0_out        = spec->data.function.args[1];
        *n_out         = n_e->data.integer;
        *leading_only  = false;
        return true;
    }
    if (has_symbol_head(spec, "Rule") && spec->data.function.arg_count == 2) {
        *x_out         = spec->data.function.args[0];
        *x0_out        = spec->data.function.args[1];
        *n_out         = 0;
        *leading_only  = true;
        return true;
    }
    return false;
}

/* Detect a single Times-factor of the form Power[x, alpha] where alpha is
 * free of x and is NOT an integer/rational (so the series machinery can't
 * absorb it into the exponent of the monomial). If found, returns a
 * freshly allocated Power[x, alpha] and sets *body_out to the product of
 * the remaining factors (also freshly allocated). Returns NULL otherwise.
 *
 * Mathematica prints Series[x^a Exp[x], {x, 0, 5}] as
 *   x^a (1 + x + x^2/2 + ... + O[x]^6)
 * i.e. the symbolic power is factored out verbatim. We mimic this by
 * expanding `body_out` as an ordinary series and wrapping the SeriesData
 * result in a Times with the pre-factor at the end. */
static Expr* try_factor_power_prefactor(Expr* f, Expr* x, Expr** body_out) {
    if (f->type != EXPR_FUNCTION || !has_symbol_head(f, "Times")) return NULL;
    size_t n = f->data.function.arg_count;
    Expr* prefactor = NULL;
    size_t found_idx = n;
    for (size_t i = 0; i < n; i++) {
        Expr* a = f->data.function.args[i];
        if (!has_symbol_head(a, "Power") || a->data.function.arg_count != 2) continue;
        Expr* base = a->data.function.args[0];
        Expr* exp  = a->data.function.args[1];
        if (!expr_eq(base, x)) continue;
        if (!expr_free_of(exp, x)) continue;
        if (exp->type == EXPR_INTEGER) continue;
        int64_t pp, qq;
        if (is_rational(exp, &pp, &qq)) continue;
        prefactor = expr_copy(a);
        found_idx = i;
        break;
    }
    if (!prefactor) return NULL;
    /* Build the rest of the factors as a new Times (or a single Expr). */
    size_t rc = n > 0 ? n - 1 : 0;
    Expr** rest = rc ? calloc(rc, sizeof(Expr*)) : NULL;
    size_t k = 0;
    for (size_t i = 0; i < n; i++) {
        if (i == found_idx) continue;
        rest[k++] = expr_copy(f->data.function.args[i]);
    }
    Expr* body;
    if (rc == 0)      { body = expr_new_integer(1); if (rest) free(rest); }
    else if (rc == 1) { body = rest[0]; free(rest); }
    else {
        /* expr_new_function copies the pointers out of `rest` into its own
         * args buffer; we must still free the caller-owned array. */
        body = expr_new_function(mk_symbol("Times"), rest, rc);
        free(rest);
    }
    *body_out = body;
    return prefactor;
}

/* True iff `e` contains a Power[g(x), k] subterm where g involves x and
 * k is a negative integer. A cheap conservative test used to decide whether
 * it's worth calling Apart on the input. */
static bool has_negative_power_in(Expr* e, Expr* x) {
    if (!e) return false;
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* exp  = e->data.function.args[1];
        if (!expr_free_of(base, x) && exp->type == EXPR_INTEGER &&
            exp->data.integer < 0) {
            return true;
        }
    }
    if (has_negative_power_in(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (has_negative_power_in(e->data.function.args[i], x)) return true;
    }
    return false;
}

/* True iff every Power[base, negative_integer] subterm of `e` with `base`
 * depending on `x` has `base` as a polynomial in `x`. Non-polynomial
 * denominators (e.g. Exp[x] - 1 - x) would confuse Apart, whose semantics
 * are only well-defined for rational functions. Conservative: if any
 * suspicious subterm fails the polynomial test, return false. */
static bool all_negative_powers_polynomial(Expr* e, Expr* x) {
    if (!e) return true;
    if (e->type != EXPR_FUNCTION) return true;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* exp  = e->data.function.args[1];
        if (!expr_free_of(base, x) && exp->type == EXPR_INTEGER &&
            exp->data.integer < 0) {
            Expr* vars[1] = { x };
            if (!is_polynomial(base, vars, 1)) return false;
        }
    }
    if (!all_negative_powers_polynomial(e->data.function.head, x)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (!all_negative_powers_polynomial(e->data.function.args[i], x)) return false;
    }
    return true;
}

/* Maxima-style rational-function preprocessing. If `f` contains a negative
 * integer power of an x-dependent subexpression (the marker of a rational
 * function in x), call Apart[f, x] to decompose it into partial fractions.
 * Returns a newly owned expression on success (caller must free), or NULL
 * when Apart either couldn't help or returned something equal to the input.
 *
 * The payoff: each partial-fraction term is easier for the series machinery
 * to expand. Terms like c/(a + b*x)^m route through the monomial binomial
 * fast path and produce closed-form coefficients instead of a full Newton
 * inversion over the composite polynomial denominator. */
/* True iff `e` contains a `Power[base, exp]` with base involving x and
 * exp that is neither an integer nor a literal rational. Apart does not
 * handle such subterms (they turn the input into a non-rational
 * function) and yields 0 for some shapes -- catch them here before
 * preprocessing. */
static bool has_non_rational_power_in(Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Power &&
        e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* exp  = e->data.function.args[1];
        if (!expr_free_of(base, x)) {
            if (exp->type != EXPR_INTEGER) {
                int64_t p, q;
                if (!is_rational(exp, &p, &q)) return true;
            }
        }
    }
    if (has_non_rational_power_in(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (has_non_rational_power_in(e->data.function.args[i], x)) return true;
    }
    return false;
}

/* True iff `e` contains an irrational algebraic NUMBER: a radical of a
 * literal number (Sqrt[3], (-1)^(1/3), 2^(1/4)) or a Root / AlgebraicNumber
 * object.  Apart works over the coefficient field Q(params), and reads such a
 * constant as one more independent transcendental: its partial-fraction
 * linear solve (fraction-free elimination plus PolynomialGCD over that field)
 * never applies Sqrt[3]^2 = 3, and the coefficient degrees grow with the
 * denominator's degree.  On the w-shifted denominator of a double pole at a
 * root of unity, w^2 (6 - 6 I Sqrt[3] + ...) of degree 8, Apart took over
 * 120 s where the Newton inversion it was meant to replace costs
 * milliseconds. */
static bool has_irrational_number(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* s = h->data.symbol.name;
        if (s == SYM_Root || strcmp(s, "AlgebraicNumber") == 0) return true;
        if (s == SYM_Power && e->data.function.arg_count == 2) {
            const Expr* b = e->data.function.args[0];
            const Expr* p = e->data.function.args[1];
            bool num_base = b->type == EXPR_INTEGER || b->type == EXPR_BIGINT ||
                (b->type == EXPR_FUNCTION &&
                 b->data.function.head->type == EXPR_SYMBOL &&
                 (b->data.function.head->data.symbol.name == SYM_Rational ||
                  b->data.function.head->data.symbol.name == SYM_Complex));
            bool frac_exp = p->type == EXPR_FUNCTION &&
                p->data.function.head->type == EXPR_SYMBOL &&
                p->data.function.head->data.symbol.name == SYM_Rational;
            if (num_base && frac_exp) return true;
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_irrational_number(e->data.function.args[i])) return true;
    return false;
}

/* True iff `e` is built from x, rational numbers, Plus, Times and integer
 * Powers: a rational function of x over Q.  Every series coefficient of such
 * an `e` is rational, so the whole expansion runs in the exact FLINT arm
 * (so_mul / so_inv / so_pow_int), where inverting the denominator is a
 * quasi-linear Newton iteration -- cheaper than the Apart that would
 * otherwise split it (a partial-fraction decomposition factors the
 * denominator and divides the numerator by it: for a degree-6000 numerator
 * over x^3001 that division alone took minutes). */
#ifdef USE_FLINT
static bool is_rational_function_over_q(const Expr* e, const Expr* x) {
    if (srp_is_rational(e)) return true;
    if (e->type == EXPR_SYMBOL) return expr_eq(e, x);
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Power) {
        return n == 2 && e->data.function.args[1]->type == EXPR_INTEGER &&
               is_rational_function_over_q(e->data.function.args[0], x);
    }
    if (h != SYM_Plus && h != SYM_Times) return false;
    for (size_t i = 0; i < n; i++)
        if (!is_rational_function_over_q(e->data.function.args[i], x)) return false;
    return true;
}
#endif

/* True iff `e` contains Power[base, p/q] (q > 1) with base involving x. */
static bool has_fractional_power_of_x(Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (has_symbol_head(e, "Power") && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type != EXPR_INTEGER &&
        !expr_free_of(e->data.function.args[0], x)) {
        int64_t p, q;
        if (is_rational(e->data.function.args[1], &p, &q) && q != 1) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_fractional_power_of_x(e->data.function.args[i], x)) return true;
    return false;
}

static Expr* try_apart_preprocess(Expr* f, Expr* x) {
    if (!has_negative_power_in(f, x)) return NULL;
#ifdef USE_FLINT
    /* Over Q the exact series arithmetic beats the decomposition. */
    if (is_rational_function_over_q(f, x)) return NULL;
#endif
    /* Algebraic-number coefficients: Apart is slower than the inversion it
     * replaces, by orders of magnitude (see has_irrational_number). */
    if (has_irrational_number(f)) return NULL;
    /* Apart is only defined for rational functions. If any negative-power
     * subterm has a non-polynomial base (e.g. 1/(Exp[x] - 1 - x), which has
     * a transcendental denominator), bail out rather than risk feeding
     * Apart something it can't cleanly handle. */
    if (!all_negative_powers_polynomial(f, x)) return NULL;
    /* Also refuse when any `Power[base, symbolic_exp]` with x in base has
     * a non-integer, non-rational exponent (e.g. x^a). Apart collapses
     * such inputs to 0 in Mathilda; better to skip preprocessing. */
    if (has_non_rational_power_in(f, x)) return NULL;
    Expr* args[2] = { expr_copy(f), expr_copy(x) };
    Expr* call = expr_new_function(mk_symbol("Apart"), args, 2);
    Expr* result = eval_and_free(call);
    if (!result) return NULL;
    if (expr_eq(result, f)) { expr_free(result); return NULL; }
    /* With a radical of x in f (Sqrt[1 - 4 x]), Apart reads it as one more
     * coefficient and, finding nothing to split, can only merge the factors
     * over one denominator: 1/(Sqrt[1 - 4 x] (1 - x)) came back as
     * 1/(Sqrt[1 - 4 x] - x Sqrt[1 - 4 x]), whose dense series then had to be
     * inverted -- 3/4 of SeriesCoefficient[..., {x, 0, 1500}].  Only a sum is
     * a decomposition worth expanding instead of the input. */
    if (has_fractional_power_of_x(f, x) && !has_symbol_head(result, "Plus")) {
        expr_free(result);
        return NULL;
    }
    return result;
}

/* Scan coefs of s for the first non-zero entry at or beyond exponent
 * `from_exp`. Returns the exponent of that entry, or INT64_MAX if none. */
static int64_t so_first_nonzero_exp(SeriesObj* s, int64_t from_exp) {
    int64_t start_i = from_exp - s->nmin;
    if (start_i < 0) start_i = 0;
    for (size_t i = (size_t)start_i; i < s->coef_count; i++) {
        if (!is_lit_zero(s->coefs[i])) return s->nmin + (int64_t)i;
    }
    return INT64_MAX;
}

/* Asymptotic expansion of ArcTan[x] at x = Infinity (x -> +oo):
 *
 *   ArcTan(x) ~ Pi/2 - 1/x + 1/(3 x^3) - 1/(5 x^5) + ...
 *             = Pi/2 + Sum_{k>=0} (-1)^{k+1} / ((2k+1) x^(2k+1)).
 *
 * Unlike ArcCot/ArcCsc/ArcSec/ArcCoth (whose reciprocal-argument value at the
 * singular point is finite, so the generic x -> 1/u Taylor path handles them),
 * ArcTan[1/u] probes ArcTan[ComplexInfinity] = Indeterminate at u = 0, so the
 * has_infinity guard bails. Emit the known series directly. Result form matches
 * Mathematica: `Pi/2 - 1/x + 1/(3 x^3) + O[1/x]^(n+1)` (the constant Pi/2 folds
 * into the x^0 coefficient of the SeriesData when the caller evaluates it).
 *
 * Returns NULL unless f is exactly ArcTan[x] in the expansion variable. */
static Expr* try_series_arctan_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "ArcTan") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    /* Coefficients at 1/x exponents 1 .. n; odd exponents 2k+1 carry
     * (-1)^{k+1}/(2k+1), even exponents are zero. */
    size_t nc = (size_t)n;
    Expr** cf = calloc(nc, sizeof(Expr*));
    for (size_t i = 0; i < nc; i++) cf[i] = expr_new_integer(0);
    for (int64_t k = 0; ; k++) {
        int64_t p = 2 * k + 1;                 /* 1/x exponent */
        if (p > n) break;
        int64_t sign = (k % 2 == 0) ? -1 : 1;  /* (-1)^{k+1} */
        expr_free(cf[(size_t)(p - 1)]);
        cf[(size_t)(p - 1)] = make_rational(sign, p);
    }
    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1)); /* expansion var 1/x */
    sd[1] = expr_new_integer(0);                          /* x0 (in 1/x)       */
    sd[2] = expr_new_function(mk_symbol("List"), cf, nc); /* coefficients      */
    sd[3] = expr_new_integer(1);                          /* nmin = 1          */
    sd[4] = expr_new_integer(n + 1);                      /* nmax (O-term)     */
    sd[5] = expr_new_integer(1);                          /* denominator       */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd); free(cf);

    Expr* halfpi = simp(mk_times(make_rational(1, 2), mk_symbol("Pi")));
    return mk_plus(halfpi, series);
}

/* Asymptotic expansion of ExpIntegralEi[x] at x = Infinity (DLMF 6.12.2):
 *
 *   Ei(x) ~ E^x * Sum_{k>=0} k! / x^(k+1)
 *         = E^x ( 1/x + 1/x^2 + 2/x^3 + 6/x^4 + ... ).
 *
 * The leading E^x is an essential singularity and cannot live inside a
 * power series, so it stays as a symbolic prefactor (matching Mathematica,
 * which returns `E^x (1/x + 1/x^2 + 2/x^3 + O[1/x]^4)`) while the bracket is
 * a clean Laurent series in 1/x. We build the result expression directly:
 *
 *   Times[ Exp[x],
 *          SeriesData[1/x, 0, {0!, 1!, ..., (n-1)!}, 1, n+1, 1] ].
 *
 * Returns NULL (so the caller falls through) unless f is exactly
 * ExpIntegralEi[x] in the expansion variable. */
static Expr* try_series_ei_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "ExpIntegralEi") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    /* Coefficients k! for k = 0 .. n-1, placed at 1/x exponents 1 .. n. */
    Expr** coefs = calloc((size_t)n, sizeof(Expr*));
    for (int64_t k = 0; k < n; k++)
        coefs[k] = eval_and_free(mk_fn1("Factorial", expr_new_integer(k)));
    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, (size_t)n);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1)); /* expansion var 1/x */
    sd[1] = expr_new_integer(0);                          /* x0 (in 1/x)       */
    sd[2] = coef_list;                                    /* coefficients      */
    sd[3] = expr_new_integer(1);                          /* nmin              */
    sd[4] = expr_new_integer(n + 1);                      /* nmax (O-term)     */
    sd[5] = expr_new_integer(1);                          /* denominator       */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);

    return mk_times(mk_fn1("Exp", expr_copy(x)), series);
}

/* Asymptotic expansion of the exponential integral of the first kind
 * ExpIntegralE[1, x] = E_1(x) at x = Infinity (DLMF 6.12.1):
 *
 *   E_1(x) ~ E^(-x) * Sum_{k>=0} (-1)^k k! / x^(k+1)
 *          = E^(-x) ( 1/x - 1/x^2 + 2/x^3 - 6/x^4 + ... ).
 *
 * The decaying E^(-x) is an essential factor kept symbolic, as for Ei; the
 * bracket is a Laurent series in 1/x. Returns NULL unless f is exactly
 * ExpIntegralE[1, x] in the expansion variable. */
static Expr* try_series_expintegralE1_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "ExpIntegralE") || f->data.function.arg_count != 2)
        return NULL;
    Expr* ord = f->data.function.args[0];
    if (!(ord->type == EXPR_INTEGER && ord->data.integer == 1)) return NULL;
    if (!expr_eq(f->data.function.args[1], x)) return NULL;

    /* Coefficients (-1)^k k! for k = 0 .. n-1, at 1/x exponents 1 .. n. */
    Expr** coefs = calloc((size_t)n, sizeof(Expr*));
    for (int64_t k = 0; k < n; k++) {
        Expr* fk = eval_and_free(mk_fn1("Factorial", expr_new_integer(k)));
        if (k & 1) fk = simp(mk_times(expr_new_integer(-1), fk));
        coefs[k] = fk;
    }
    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, (size_t)n);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1));
    sd[1] = expr_new_integer(0);
    sd[2] = coef_list;
    sd[3] = expr_new_integer(1);
    sd[4] = expr_new_integer(n + 1);
    sd[5] = expr_new_integer(1);
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);

    Expr* negx = simp(mk_times(expr_new_integer(-1), expr_copy(x)));
    return mk_times(mk_fn1("Exp", negx), series);
}

/* Asymptotic expansion of SinIntegral[x] at x = Infinity (DLMF 6.12.3):
 *
 *   Si(x) ~ Pi/2 - cos(x) f(x) - sin(x) g(x),
 *     f(x) = Sum_{k>=0} (-1)^k (2k)!   / x^(2k+1),
 *     g(x) = Sum_{k>=0} (-1)^k (2k+1)! / x^(2k+2).
 *
 * cos(x)/sin(x) are essential-singularity prefactors that stay symbolic while
 * each bracket is a Laurent series in 1/x. Folding the leading minus signs in,
 * the result (matching Mathematica's Series[SinIntegral[x],{x,Infinity,k}]) is
 *
 *   Pi/2
 *   + Cos[x] SeriesData[1/x, 0, { (-1)^{k+1}(2k)!   at 1/x^(2k+1) }, 1, .., 1]
 *   + Sin[x] SeriesData[1/x, 0, { (-1)^{k+1}(2k+1)! at 1/x^(2k+2) }, 2, .., 1].
 *
 * Returns NULL unless f is exactly SinIntegral[x] in the expansion variable. */
static Expr* try_series_sinintegral_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "SinIntegral") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    /* f-part: powers 2k+1 (k>=0), populated at 1/x exponents 1, 3, 5, ...
     * coefficient (-1)^{k+1}(2k)!. nmin = 1. */
    size_t ncf = (size_t)n;                       /* 1/x exponents 1 .. n */
    Expr** cf = calloc(ncf, sizeof(Expr*));
    for (size_t i = 0; i < ncf; i++) cf[i] = expr_new_integer(0);
    for (int64_t k = 0; ; k++) {
        int64_t p = 2 * k + 1;                    /* 1/x exponent */
        if (p > n) break;
        Expr* fact = eval_and_free(mk_fn1("Factorial", expr_new_integer(2 * k)));
        int64_t sign = (k % 2 == 0) ? -1 : 1;     /* (-1)^{k+1} */
        expr_free(cf[(size_t)(p - 1)]);
        cf[(size_t)(p - 1)] = simp(mk_times(expr_new_integer(sign), fact));
    }
    Expr** sdf = calloc(6, sizeof(Expr*));
    sdf[0] = mk_power(expr_copy(x), expr_new_integer(-1));
    sdf[1] = expr_new_integer(0);
    sdf[2] = expr_new_function(mk_symbol("List"), cf, ncf);
    sdf[3] = expr_new_integer(1);                 /* nmin = 1 */
    sdf[4] = expr_new_integer(n + 1);             /* O-term  */
    sdf[5] = expr_new_integer(1);
    Expr* seriesF = expr_new_function(mk_symbol("SeriesData"), sdf, 6);
    free(sdf); free(cf);

    Expr* halfpi = simp(mk_times(make_rational(1, 2), mk_symbol("Pi")));
    Expr* result = mk_plus(halfpi, mk_times(mk_fn1("Cos", expr_copy(x)), seriesF));

    /* g-part: powers 2k+2 (k>=0) at 1/x exponents 2, 4, 6, ...; nmin = 2.
     * Only emitted if any g-term fits within order n. */
    if (n >= 2) {
        size_t ncg = (size_t)(n - 1);             /* 1/x exponents 2 .. n, index p-2 */
        Expr** cg = calloc(ncg, sizeof(Expr*));
        for (size_t i = 0; i < ncg; i++) cg[i] = expr_new_integer(0);
        for (int64_t k = 0; ; k++) {
            int64_t p = 2 * k + 2;                /* 1/x exponent */
            if (p > n) break;
            Expr* fact = eval_and_free(mk_fn1("Factorial", expr_new_integer(2 * k + 1)));
            int64_t sign = (k % 2 == 0) ? -1 : 1; /* (-1)^{k+1} */
            expr_free(cg[(size_t)(p - 2)]);
            cg[(size_t)(p - 2)] = simp(mk_times(expr_new_integer(sign), fact));
        }
        Expr** sdg = calloc(6, sizeof(Expr*));
        sdg[0] = mk_power(expr_copy(x), expr_new_integer(-1));
        sdg[1] = expr_new_integer(0);
        sdg[2] = expr_new_function(mk_symbol("List"), cg, ncg);
        sdg[3] = expr_new_integer(2);             /* nmin = 2 */
        sdg[4] = expr_new_integer(n + 1);
        sdg[5] = expr_new_integer(1);
        Expr* seriesG = expr_new_function(mk_symbol("SeriesData"), sdg, 6);
        free(sdg); free(cg);
        result = mk_plus(result, mk_times(mk_fn1("Sin", expr_copy(x)), seriesG));
    }
    return result;
}

/* Asymptotic expansion of CosIntegral[x] at x = Infinity (DLMF 6.12.4):
 *
 *   Ci(x) ~ sin(x) f(x) - cos(x) g(x),
 *     f(x) = Sum_{k>=0} (-1)^k (2k)!   / x^(2k+1),
 *     g(x) = Sum_{k>=0} (-1)^k (2k+1)! / x^(2k+2).
 *
 * There is no constant term (unlike Si's Pi/2). Matching Mathematica's
 * Series[CosIntegral[x],{x,Infinity,k}]:
 *
 *   Sin[x] SeriesData[1/x, 0, { (-1)^k (2k)!     at 1/x^(2k+1) }, 1, .., 1]
 *   + Cos[x] SeriesData[1/x, 0, { (-1)^{k+1}(2k+1)! at 1/x^(2k+2) }, 2, .., 1].
 *
 * Returns NULL unless f is exactly CosIntegral[x] in the expansion variable. */
static Expr* try_series_cosintegral_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "CosIntegral") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    /* f-part (attached to Sin): powers 2k+1 at 1/x exponents 1, 3, 5, ...
     * coefficient (-1)^k (2k)!. nmin = 1. */
    size_t ncf = (size_t)n;                       /* 1/x exponents 1 .. n */
    Expr** cf = calloc(ncf, sizeof(Expr*));
    for (size_t i = 0; i < ncf; i++) cf[i] = expr_new_integer(0);
    for (int64_t k = 0; ; k++) {
        int64_t p = 2 * k + 1;                    /* 1/x exponent */
        if (p > n) break;
        Expr* fact = eval_and_free(mk_fn1("Factorial", expr_new_integer(2 * k)));
        int64_t sign = (k % 2 == 0) ? 1 : -1;     /* (-1)^k */
        expr_free(cf[(size_t)(p - 1)]);
        cf[(size_t)(p - 1)] = simp(mk_times(expr_new_integer(sign), fact));
    }
    Expr** sdf = calloc(6, sizeof(Expr*));
    sdf[0] = mk_power(expr_copy(x), expr_new_integer(-1));
    sdf[1] = expr_new_integer(0);
    sdf[2] = expr_new_function(mk_symbol("List"), cf, ncf);
    sdf[3] = expr_new_integer(1);                 /* nmin = 1 */
    sdf[4] = expr_new_integer(n + 1);             /* O-term  */
    sdf[5] = expr_new_integer(1);
    Expr* seriesF = expr_new_function(mk_symbol("SeriesData"), sdf, 6);
    free(sdf); free(cf);

    Expr* result = mk_times(mk_fn1("Sin", expr_copy(x)), seriesF);

    /* g-part (attached to Cos): powers 2k+2 at 1/x exponents 2, 4, 6, ...;
     * coefficient (-1)^{k+1}(2k+1)!. nmin = 2. Only if it fits within order n. */
    if (n >= 2) {
        size_t ncg = (size_t)(n - 1);             /* 1/x exponents 2 .. n, index p-2 */
        Expr** cg = calloc(ncg, sizeof(Expr*));
        for (size_t i = 0; i < ncg; i++) cg[i] = expr_new_integer(0);
        for (int64_t k = 0; ; k++) {
            int64_t p = 2 * k + 2;                /* 1/x exponent */
            if (p > n) break;
            Expr* fact = eval_and_free(mk_fn1("Factorial", expr_new_integer(2 * k + 1)));
            int64_t sign = (k % 2 == 0) ? -1 : 1; /* (-1)^{k+1} */
            expr_free(cg[(size_t)(p - 2)]);
            cg[(size_t)(p - 2)] = simp(mk_times(expr_new_integer(sign), fact));
        }
        Expr** sdg = calloc(6, sizeof(Expr*));
        sdg[0] = mk_power(expr_copy(x), expr_new_integer(-1));
        sdg[1] = expr_new_integer(0);
        sdg[2] = expr_new_function(mk_symbol("List"), cg, ncg);
        sdg[3] = expr_new_integer(2);             /* nmin = 2 */
        sdg[4] = expr_new_integer(n + 1);
        sdg[5] = expr_new_integer(1);
        Expr* seriesG = expr_new_function(mk_symbol("SeriesData"), sdg, 6);
        free(sdg); free(cg);
        result = mk_plus(result, mk_times(mk_fn1("Cos", expr_copy(x)), seriesG));
    }
    return result;
}

/* Build the -I Pi/2 Stokes constant shared by the Shi/Chi asymptotic
 * expansions: Times[Complex[0,-1], Rational[1,2], Pi]. */
static Expr* si_hyper_stokes_const(void) {
    return simp(mk_times(make_complex(expr_new_integer(0), expr_new_integer(-1)),
                         mk_times(make_rational(1, 2), mk_symbol("Pi"))));
}

/* Asymptotic expansion of SinhIntegral[x] at x = Infinity:
 *
 *   Shi(x) ~ -I Pi/2 + cosh(x) F(x) + sinh(x) G(x),
 *     F(x) = Sum_{k>=0} (2k)!   / x^(2k+1),
 *     G(x) = Sum_{k>=0} (2k+1)! / x^(2k+2).
 *
 * F, G are Si's f, g without the (-1)^k (all coefficients positive), and the
 * combination pairs cosh with F, sinh with G. Matching Mathematica's
 * Series[SinhIntegral[x],{x,Infinity,k}]:
 *
 *   -I Pi/2
 *   + Cosh[x] SeriesData[1/x, 0, { (2k)!   at 1/x^(2k+1) }, 1, .., 1]
 *   + Sinh[x] SeriesData[1/x, 0, { (2k+1)! at 1/x^(2k+2) }, 2, .., 1].
 *
 * Returns NULL unless f is exactly SinhIntegral[x] in the expansion variable. */
static Expr* try_series_sinhintegral_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "SinhIntegral") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    /* F-part (attached to Cosh): powers 2k+1 at 1/x exponents 1, 3, 5, ...
     * coefficient (2k)!. nmin = 1. */
    size_t ncf = (size_t)n;                       /* 1/x exponents 1 .. n */
    Expr** cf = calloc(ncf, sizeof(Expr*));
    for (size_t i = 0; i < ncf; i++) cf[i] = expr_new_integer(0);
    for (int64_t k = 0; ; k++) {
        int64_t p = 2 * k + 1;                    /* 1/x exponent */
        if (p > n) break;
        Expr* fact = eval_and_free(mk_fn1("Factorial", expr_new_integer(2 * k)));
        expr_free(cf[(size_t)(p - 1)]);
        cf[(size_t)(p - 1)] = fact;
    }
    Expr** sdf = calloc(6, sizeof(Expr*));
    sdf[0] = mk_power(expr_copy(x), expr_new_integer(-1));
    sdf[1] = expr_new_integer(0);
    sdf[2] = expr_new_function(mk_symbol("List"), cf, ncf);
    sdf[3] = expr_new_integer(1);                 /* nmin = 1 */
    sdf[4] = expr_new_integer(n + 1);             /* O-term  */
    sdf[5] = expr_new_integer(1);
    Expr* seriesF = expr_new_function(mk_symbol("SeriesData"), sdf, 6);
    free(sdf); free(cf);

    Expr* result = mk_plus(si_hyper_stokes_const(),
                           mk_times(mk_fn1("Cosh", expr_copy(x)), seriesF));

    /* G-part (attached to Sinh): powers 2k+2 at 1/x exponents 2, 4, 6, ...;
     * coefficient (2k+1)!. nmin = 2. Only emitted if any g-term fits order n. */
    if (n >= 2) {
        size_t ncg = (size_t)(n - 1);             /* 1/x exponents 2 .. n, index p-2 */
        Expr** cg = calloc(ncg, sizeof(Expr*));
        for (size_t i = 0; i < ncg; i++) cg[i] = expr_new_integer(0);
        for (int64_t k = 0; ; k++) {
            int64_t p = 2 * k + 2;                /* 1/x exponent */
            if (p > n) break;
            Expr* fact = eval_and_free(mk_fn1("Factorial", expr_new_integer(2 * k + 1)));
            expr_free(cg[(size_t)(p - 2)]);
            cg[(size_t)(p - 2)] = fact;
        }
        Expr** sdg = calloc(6, sizeof(Expr*));
        sdg[0] = mk_power(expr_copy(x), expr_new_integer(-1));
        sdg[1] = expr_new_integer(0);
        sdg[2] = expr_new_function(mk_symbol("List"), cg, ncg);
        sdg[3] = expr_new_integer(2);             /* nmin = 2 */
        sdg[4] = expr_new_integer(n + 1);
        sdg[5] = expr_new_integer(1);
        Expr* seriesG = expr_new_function(mk_symbol("SeriesData"), sdg, 6);
        free(sdg); free(cg);
        result = mk_plus(result, mk_times(mk_fn1("Sinh", expr_copy(x)), seriesG));
    }
    return result;
}

/* Asymptotic expansion of CoshIntegral[x] at x = Infinity:
 *
 *   Chi(x) ~ -I Pi/2 + sinh(x) F(x) + cosh(x) G(x),
 *     F(x) = Sum_{k>=0} (2k)!   / x^(2k+1),
 *     G(x) = Sum_{k>=0} (2k+1)! / x^(2k+2).
 *
 * Same F, G as SinhIntegral; only the combination differs (sinh with F, cosh
 * with G). Matching Mathematica's Series[CoshIntegral[x],{x,Infinity,k}]:
 *
 *   -I Pi/2
 *   + Sinh[x] SeriesData[1/x, 0, { (2k)!   at 1/x^(2k+1) }, 1, .., 1]
 *   + Cosh[x] SeriesData[1/x, 0, { (2k+1)! at 1/x^(2k+2) }, 2, .., 1].
 *
 * Returns NULL unless f is exactly CoshIntegral[x] in the expansion variable. */
static Expr* try_series_coshintegral_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "CoshIntegral") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    /* F-part (attached to Sinh): powers 2k+1 at 1/x exponents 1, 3, 5, ...
     * coefficient (2k)!. nmin = 1. */
    size_t ncf = (size_t)n;                       /* 1/x exponents 1 .. n */
    Expr** cf = calloc(ncf, sizeof(Expr*));
    for (size_t i = 0; i < ncf; i++) cf[i] = expr_new_integer(0);
    for (int64_t k = 0; ; k++) {
        int64_t p = 2 * k + 1;                    /* 1/x exponent */
        if (p > n) break;
        Expr* fact = eval_and_free(mk_fn1("Factorial", expr_new_integer(2 * k)));
        expr_free(cf[(size_t)(p - 1)]);
        cf[(size_t)(p - 1)] = fact;
    }
    Expr** sdf = calloc(6, sizeof(Expr*));
    sdf[0] = mk_power(expr_copy(x), expr_new_integer(-1));
    sdf[1] = expr_new_integer(0);
    sdf[2] = expr_new_function(mk_symbol("List"), cf, ncf);
    sdf[3] = expr_new_integer(1);                 /* nmin = 1 */
    sdf[4] = expr_new_integer(n + 1);             /* O-term  */
    sdf[5] = expr_new_integer(1);
    Expr* seriesF = expr_new_function(mk_symbol("SeriesData"), sdf, 6);
    free(sdf); free(cf);

    Expr* result = mk_plus(si_hyper_stokes_const(),
                           mk_times(mk_fn1("Sinh", expr_copy(x)), seriesF));

    /* G-part (attached to Cosh): powers 2k+2 at 1/x exponents 2, 4, 6, ...;
     * coefficient (2k+1)!. nmin = 2. Only emitted if any g-term fits order n. */
    if (n >= 2) {
        size_t ncg = (size_t)(n - 1);             /* 1/x exponents 2 .. n, index p-2 */
        Expr** cg = calloc(ncg, sizeof(Expr*));
        for (size_t i = 0; i < ncg; i++) cg[i] = expr_new_integer(0);
        for (int64_t k = 0; ; k++) {
            int64_t p = 2 * k + 2;                /* 1/x exponent */
            if (p > n) break;
            Expr* fact = eval_and_free(mk_fn1("Factorial", expr_new_integer(2 * k + 1)));
            expr_free(cg[(size_t)(p - 2)]);
            cg[(size_t)(p - 2)] = fact;
        }
        Expr** sdg = calloc(6, sizeof(Expr*));
        sdg[0] = mk_power(expr_copy(x), expr_new_integer(-1));
        sdg[1] = expr_new_integer(0);
        sdg[2] = expr_new_function(mk_symbol("List"), cg, ncg);
        sdg[3] = expr_new_integer(2);             /* nmin = 2 */
        sdg[4] = expr_new_integer(n + 1);
        sdg[5] = expr_new_integer(1);
        Expr* seriesG = expr_new_function(mk_symbol("SeriesData"), sdg, 6);
        free(sdg); free(cg);
        result = mk_plus(result, mk_times(mk_fn1("Cosh", expr_copy(x)), seriesG));
    }
    return result;
}

/* One Laurent 1/x part of a Fresnel asymptotic expansion. Builds
 *   SeriesData[1/x, 0, {coefs}, nmin, n+1, 1]
 * whose coefficient at 1/x^p (p = 4j + nmin, j = 0, 1, ...) is
 *   base_sign * (-1)^j * D_j / Pi^(2j + (nmin+1)/2),
 * where D_j is (4j-1)!! for the f-series (use_R = 0) or (4j+1)!! for the
 * g-series (use_R = 1). Returns NULL if no term fits within order n. */
static Expr* fresnel_inf_part(Expr* x, int64_t n, int64_t nmin, int use_R,
                              int base_sign) {
    if (n < nmin) return NULL;
    size_t len = (size_t)(n - nmin + 1);
    Expr** c = calloc(len, sizeof(Expr*));
    for (size_t i = 0; i < len; i++) c[i] = expr_new_integer(0);
    int64_t pi_base = (nmin + 1) / 2;          /* 1 for nmin=1, 2 for nmin=3 */
    Expr* dfact = expr_new_integer(1);         /* D_0 = (-1)!! = 1!! = 1 */
    for (int64_t j = 0; ; j++) {
        int64_t p = 4 * j + nmin;
        if (p > n) break;
        int64_t sgn = base_sign * ((j % 2 == 0) ? 1 : -1);
        Expr* pipow = mk_power(mk_symbol("Pi"), expr_new_integer(-(2 * j + pi_base)));
        Expr* coef = simp(mk_times(mk_times(expr_new_integer(sgn), expr_copy(dfact)),
                                   pipow));
        expr_free(c[(size_t)(p - nmin)]);
        c[(size_t)(p - nmin)] = coef;
        /* Advance D_j -> D_{j+1}. */
        int64_t jn = j + 1;
        int64_t mult = use_R ? (4 * jn + 1) * (4 * jn - 1)
                             : (4 * jn - 1) * (4 * jn - 3);
        dfact = simp(mk_times(dfact, expr_new_integer(mult)));
    }
    expr_free(dfact);
    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1));
    sd[1] = expr_new_integer(0);
    sd[2] = expr_new_function(mk_symbol("List"), c, len);
    sd[3] = expr_new_integer(nmin);
    sd[4] = expr_new_integer(n + 1);
    sd[5] = expr_new_integer(1);
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd); free(c);
    return series;
}

/* phi = Pi x^2 / 2, the essential-singularity phase of the Fresnel integrals. */
static Expr* fresnel_inf_phase(Expr* x) {
    return simp(mk_times(make_rational(1, 2),
               mk_times(mk_symbol("Pi"), mk_power(expr_copy(x), expr_new_integer(2)))));
}

/* Asymptotic expansion of FresnelC[x] at x = Infinity (DLMF 7.12):
 *   C(x) ~ 1/2 + Sin[Pi x^2/2] f(x) - Cos[Pi x^2/2] g(x),
 *     f(x) = (1/(Pi x))    Sum_j (-1)^j (4j-1)!! / (Pi x^2)^(2j),
 *     g(x) = (1/(Pi^2 x^3)) Sum_j (-1)^j (4j+1)!! / (Pi x^2)^(2j).
 * Sin/Cos of the quadratic phase stay symbolic prefactors on Laurent series in
 * 1/x. Returns NULL unless f is exactly FresnelC[x] in the expansion variable. */
static Expr* try_series_fresnelc_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "FresnelC") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    Expr* result = make_rational(1, 2);
    Expr* fpart = fresnel_inf_part(x, n, 1, 0, +1);   /* +Sin * f */
    if (fpart) result = mk_plus(result, mk_times(mk_fn1("Sin", fresnel_inf_phase(x)), fpart));
    Expr* gpart = fresnel_inf_part(x, n, 3, 1, -1);   /* -Cos * g */
    if (gpart) result = mk_plus(result, mk_times(mk_fn1("Cos", fresnel_inf_phase(x)), gpart));
    return result;
}

/* Asymptotic expansion of FresnelS[x] at x = Infinity (DLMF 7.12):
 *   S(x) ~ 1/2 - Cos[Pi x^2/2] f(x) - Sin[Pi x^2/2] g(x),
 * with the same auxiliary f, g. Returns NULL unless f is exactly FresnelS[x]. */
static Expr* try_series_fresnels_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "FresnelS") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    Expr* result = make_rational(1, 2);
    Expr* fpart = fresnel_inf_part(x, n, 1, 0, -1);   /* -Cos * f */
    if (fpart) result = mk_plus(result, mk_times(mk_fn1("Cos", fresnel_inf_phase(x)), fpart));
    Expr* gpart = fresnel_inf_part(x, n, 3, 1, -1);   /* -Sin * g */
    if (gpart) result = mk_plus(result, mk_times(mk_fn1("Sin", fresnel_inf_phase(x)), gpart));
    return result;
}

/* Shared multiplier for the error-function asymptotic expansions at x = Infinity
 * (DLMF 7.12.1). Each of Erf/Erfc/Erfi is  prefactor(Exp[±x^2]) times a series
 *
 *   Sum_{k>=0} a_k / x^(2k+1),   a_0 = lead_sign / Sqrt[Pi],
 *   a_k = a_{k-1} * ratio_sign * (2k-1)/2.
 *
 * Only the odd 1/x powers (2k+1) are populated; the even slots are 0. The result
 * is a Laurent series in 1/x, matching Mathilda's Infinity convention (expansion
 * variable Power[x,-1], x0 = 0). Order n fills 1/x exponents 1..n with an O-term
 * at n+1, mirroring the ExpIntegralEi hook above. */
static Expr* erf_family_series(Expr* x, int64_t n, int lead_sign, int ratio_sign) {
    if (n < 1) n = 1;
    size_t ncoef = (size_t)n;                 /* 1/x exponents 1 .. n */
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    for (size_t i = 0; i < ncoef; i++) coefs[i] = expr_new_integer(0);

    /* a_0 = lead_sign * Pi^(-1/2), living at 1/x exponent 1 (index 0). */
    Expr* ak = eval_and_free(mk_times(expr_new_integer(lead_sign),
                                      mk_power(mk_symbol("Pi"), make_rational(-1, 2))));
    for (int64_t k = 0; ; k++) {
        size_t idx = (size_t)(2 * k + 1 - 1); /* exponent 2k+1, nmin = 1 */
        if (idx >= ncoef) { expr_free(ak); break; }
        expr_free(coefs[idx]);
        coefs[idx] = expr_copy(ak);
        /* a_{k+1} = a_k * ratio_sign * (2(k+1)-1)/2 = a_k * ratio_sign*(2k+1)/2. */
        ak = eval_and_free(mk_times(ak, make_rational(ratio_sign * (2 * k + 1), 2)));
    }

    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, ncoef);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1)); /* expansion var 1/x */
    sd[1] = expr_new_integer(0);                          /* x0 (in 1/x)       */
    sd[2] = coef_list;                                    /* coefficients      */
    sd[3] = expr_new_integer(1);                          /* nmin              */
    sd[4] = expr_new_integer(n + 1);                      /* nmax (O-term)     */
    sd[5] = expr_new_integer(1);                          /* denominator       */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);
    return series;
}

/* Build the Exp[±x^2] essential-singularity prefactor. */
static Expr* erf_exp_prefactor(Expr* x, int sign) {
    Expr* xsq = mk_power(expr_copy(x), expr_new_integer(2));
    if (sign < 0) xsq = mk_times(expr_new_integer(-1), xsq);
    return mk_fn1("Exp", xsq);
}

/* Asymptotic expansion of Erf[x] at x = Infinity (DLMF 7.12.1):
 *
 *   Erf(x) ~ 1 - E^(-x^2)/Sqrt[Pi] (1/x - 1/(2x^3) + 3/(4x^5) - ...).
 *
 * The constant 1 is the limit; the E^(-x^2) essential singularity stays a
 * symbolic prefactor multiplying a Laurent series in 1/x, so the result is
 *   Plus[1, Times[Exp[-x^2], SeriesData[1/x, 0, {-1/Sqrt[Pi], 0, ...}, 1, n+1, 1]]].
 * Returns NULL unless f is exactly Erf[x] in the expansion variable. */
static Expr* try_series_erf_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "Erf") || f->data.function.arg_count != 1) return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;
    Expr* mult = erf_family_series(x, n, -1, -1);   /* -1/Sqrt[Pi], alternating */
    return mk_plus(expr_new_integer(1),
                   mk_times(erf_exp_prefactor(x, -1), mult));
}

/* Erfc(x) = 1 - Erf(x) ~ E^(-x^2)/Sqrt[Pi] (1/x - 1/(2x^3) + ...). No constant
 * term (Erfc -> 0); the multiplier is the negation of Erf's. */
static Expr* try_series_erfc_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "Erfc") || f->data.function.arg_count != 1) return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;
    Expr* mult = erf_family_series(x, n, +1, -1);   /* +1/Sqrt[Pi], alternating */
    return mk_times(erf_exp_prefactor(x, -1), mult);
}

/* Erfi(x) = -I Erf(I x) ~ E^(x^2)/Sqrt[Pi] (1/x + 1/(2x^3) + 3/(4x^5) + ...).
 * All-positive coefficients, growing prefactor Exp[+x^2] (Erfi -> Infinity). */
static Expr* try_series_erfi_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "Erfi") || f->data.function.arg_count != 1) return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;
    Expr* mult = erf_family_series(x, n, +1, +1);   /* +1/Sqrt[Pi], all positive */
    return mk_times(erf_exp_prefactor(x, +1), mult);
}

/* Stirling asymptotic expansion of LogGamma[x] at x = Infinity (DLMF 5.11.1):
 *
 *   LogGamma(x) ~ (x - 1/2) Log[x] - x + Log[2 Pi]/2
 *                 + Sum_{k>=1} B_{2k} / (2k (2k-1)) x^-(2k-1)
 *               = (x-1/2) Log[x] - x + Log[2Pi]/2 + 1/(12x) - 1/(360x^3) + ...
 *
 * The (x-1/2)Log[x] - x + Log[2Pi]/2 head carries the growth (LogGamma ->
 * Infinity) and stays symbolic, exactly as the Exp[x] prefactor does for
 * ExpIntegralEi; the Bernoulli tail is a Laurent series in 1/x. `n` counts the
 * 1/x tail terms (exponents 1..n, O-term at n+1). Returns NULL unless f is
 * exactly LogGamma[x] in the expansion variable. */
static Expr* try_series_loggamma_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "LogGamma") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    size_t ncoef = (size_t)n;                 /* 1/x exponents 1 .. n */
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    for (size_t i = 0; i < ncoef; i++) coefs[i] = expr_new_integer(0);
    /* Nonzero only at odd exponents m = 2k-1: coef = B_{2k} / (2k(2k-1)). */
    for (int64_t k = 1; ; k++) {
        int64_t m = 2 * k - 1;                /* exponent */
        if (m > n) break;
        Expr* b2k = eval_and_free(mk_fn1("BernoulliB", expr_new_integer(2 * k)));
        Expr* coef = eval_and_free(
            mk_times(b2k, make_rational(1, (int64_t)(2 * k) * (int64_t)(2 * k - 1))));
        expr_free(coefs[m - 1]);
        coefs[m - 1] = coef;
    }
    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, ncoef);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1)); /* expansion var 1/x */
    sd[1] = expr_new_integer(0);
    sd[2] = coef_list;
    sd[3] = expr_new_integer(1);                          /* nmin              */
    sd[4] = expr_new_integer(n + 1);                      /* nmax (O-term)     */
    sd[5] = expr_new_integer(1);
    Expr* tail = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);

    /* head = (x - 1/2) Log[x] - x + Log[2 Pi]/2 */
    Expr* head = mk_times(mk_plus(expr_copy(x), make_rational(-1, 2)),
                          mk_fn1("Log", expr_copy(x)));
    head = mk_plus(head, mk_times(expr_new_integer(-1), expr_copy(x)));
    head = mk_plus(head, mk_times(make_rational(1, 2),
                    mk_fn1("Log", mk_times(expr_new_integer(2), mk_symbol("Pi")))));
    return mk_plus(head, tail);
}

/* Build a bare Laurent SeriesData in 1/x from a coefficient array covering
 * exponents nmin..(nmin+len-1), with O-term at exponent (n+1). Adopts the
 * coefs[] entries (caller allocated them) and frees the array. */
static Expr* build_recip_seriesdata(Expr* x, Expr** coefs, size_t len,
                                    int64_t nmin, int64_t n) {
    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, len);
    free(coefs);
    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1)); /* expansion var 1/x */
    sd[1] = expr_new_integer(0);
    sd[2] = coef_list;
    sd[3] = expr_new_integer(nmin);
    sd[4] = expr_new_integer(n + 1);                      /* nmax (O-term) */
    sd[5] = expr_new_integer(1);
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);
    return series;
}

/* Tanh[x] at x = Infinity: Tanh(x) = 1 - 2/(1 + E^(2x)), and the remainder is
 * O(E^(-2x)), smaller than every power of 1/x.  So the asymptotic power series
 * in 1/x is exactly 1 + 0/x + 0/x^2 + ..., and 1 + O[1/x]^(n+1) is the honest
 * answer -- a bare 1 would claim the expansion is exact.  (The exponential
 * tail itself is a series in E^(-2x), not in 1/x, so it has no place in the
 * SeriesData.)  Returns NULL unless f is exactly Tanh[x]. */
static Expr* try_series_tanh_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 0) n = 0;
    if (!has_symbol_head(f, "Tanh") || f->data.function.arg_count != 1) return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;
    Expr** coefs = calloc(1, sizeof(Expr*));
    coefs[0] = expr_new_integer(1);
    return build_recip_seriesdata(x, coefs, 1, 0, n);
}

/* Asymptotic (Stirling) expansion of PolyGamma[m, x] at x = Infinity
 * (DLMF 5.11.2). Digamma (m = 0):
 *
 *   psi(x) ~ Log[x] - 1/(2x) - Sum_{k>=1} B_{2k}/(2k) x^-(2k)
 *          = Log[x] - 1/(2x) - 1/(12 x^2) + 1/(120 x^4) - ...
 *
 * a Log[x] growth head (kept symbolic, as LogGamma's does) plus a Laurent tail.
 * For m >= 1 it is a pure Laurent series in 1/x (leading power x^-m, decays to
 * 0):
 *
 *   psi^(m)(x) ~ (-1)^(m-1) [ (m-1)!/x^m + m!/(2 x^(m+1))
 *                             + Sum_{k>=1} B_{2k} (2k+m-1)!/(2k)! x^-(2k+m) ].
 *
 * `n` is the requested order (largest 1/x power kept). Returns NULL unless f is
 * PolyGamma[m, x] (or PolyGamma[x] = digamma) with m a literal non-negative
 * integer and the argument the expansion variable. */
static Expr* try_series_polygamma_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (!has_symbol_head(f, "PolyGamma")) return NULL;
    size_t ac = f->data.function.arg_count;
    int64_t m;
    Expr* arg;
    if (ac == 1) { m = 0; arg = f->data.function.args[0]; }
    else if (ac == 2) {
        Expr* mo = f->data.function.args[0];
        if (mo->type != EXPR_INTEGER || mo->data.integer < 0) return NULL;
        m = mo->data.integer;
        arg = f->data.function.args[1];
    } else return NULL;
    if (!expr_eq(arg, x)) return NULL;
    if (n < 1) n = 1;

    if (m == 0) {
        /* Digamma: Log[x] head + tail (exponents 1..n). */
        size_t ncoef = (size_t)n;
        Expr** coefs = calloc(ncoef, sizeof(Expr*));
        for (size_t i = 0; i < ncoef; i++) coefs[i] = expr_new_integer(0);
        expr_free(coefs[0]);
        coefs[0] = make_rational(-1, 2);                  /* x^-1: -1/2 */
        for (int64_t k = 1; ; k++) {
            int64_t p = 2 * k;                            /* exponent 2k */
            if (p > n) break;
            Expr* b2k = eval_and_free(mk_fn1("BernoulliB", expr_new_integer(2 * k)));
            Expr* coef = eval_and_free(mk_times(b2k, make_rational(-1, 2 * k)));
            expr_free(coefs[(size_t)(p - 1)]);
            coefs[(size_t)(p - 1)] = coef;
        }
        Expr* tail = build_recip_seriesdata(x, coefs, ncoef, 1, n);
        return mk_plus(mk_fn1("Log", expr_copy(x)), tail);
    }

    /* m >= 1: pure Laurent, leading power x^-m. */
    int64_t sgn = (m % 2 == 1) ? 1 : -1;
    if (n < m) {
        /* Whole series is beyond the requested order: pure O[1/x]^(n+1).
         * len == 0, so no coefficient array is needed; build_recip_seriesdata
         * ignores the pointer (free(NULL) is a no-op). */
        return build_recip_seriesdata(x, NULL, 0, n + 1, n);
    }
    size_t ncoef = (size_t)(n - m + 1);                   /* exponents m..n */
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    for (size_t i = 0; i < ncoef; i++) coefs[i] = expr_new_integer(0);
    /* x^-m: (m-1)! * sgn */
    expr_free(coefs[0]);
    coefs[0] = eval_and_free(mk_times(expr_new_integer(sgn),
                    mk_fn1("Factorial", expr_new_integer(m - 1))));
    /* x^-(m+1): m!/2 * sgn */
    if (m + 1 <= n) {
        expr_free(coefs[1]);
        coefs[1] = eval_and_free(mk_times(make_rational(sgn, 2),
                        mk_fn1("Factorial", expr_new_integer(m))));
    }
    /* x^-(m+2k): B_{2k} (2k+m-1)!/(2k)! * sgn, k >= 1 */
    for (int64_t k = 1; ; k++) {
        int64_t p = m + 2 * k;
        if (p > n) break;
        Expr* b2k = eval_and_free(mk_fn1("BernoulliB", expr_new_integer(2 * k)));
        Expr* ratio = mk_times(mk_fn1("Factorial", expr_new_integer(2 * k + m - 1)),
                        mk_power(mk_fn1("Factorial", expr_new_integer(2 * k)),
                                 expr_new_integer(-1)));
        Expr* coef = eval_and_free(mk_times(expr_new_integer(sgn),
                        mk_times(b2k, ratio)));
        expr_free(coefs[(size_t)(p - m)]);
        coefs[(size_t)(p - m)] = coef;
    }
    return build_recip_seriesdata(x, coefs, ncoef, m, n);
}

/* Asymptotic expansion of HarmonicNumber[x] at x = Infinity.  H_x =
 * psi(x + 1) + EulerGamma = psi(x) + 1/x + EulerGamma, so (DLMF 5.11.2)
 *
 *   H_x ~ Log[x] + EulerGamma + 1/(2x) - Sum_{k>=1} B_{2k}/(2k) x^-(2k)
 *       = Log[x] + EulerGamma + 1/(2x) - 1/(12 x^2) + 1/(120 x^4) - ...
 *
 * the digamma tail with its 1/x coefficient raised by 1.  Returns NULL unless
 * f is exactly HarmonicNumber[x] in the expansion variable. */
static Expr* try_series_harmonicnumber_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (!has_symbol_head(f, "HarmonicNumber") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;
    if (n < 1) n = 1;
    size_t ncoef = (size_t)n;
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    for (size_t i = 0; i < ncoef; i++) coefs[i] = expr_new_integer(0);
    expr_free(coefs[0]);
    coefs[0] = make_rational(1, 2);                       /* x^-1: +1/2 */
    for (int64_t k = 1; ; k++) {
        int64_t p = 2 * k;
        if (p > n) break;
        Expr* b2k = eval_and_free(mk_fn1("BernoulliB", expr_new_integer(2 * k)));
        Expr* coef = eval_and_free(mk_times(b2k, make_rational(-1, 2 * k)));
        expr_free(coefs[(size_t)(p - 1)]);
        coefs[(size_t)(p - 1)] = coef;
    }
    Expr* tail = build_recip_seriesdata(x, coefs, ncoef, 1, n);
    return mk_plus(mk_plus(mk_fn1("Log", expr_copy(x)), mk_symbol("EulerGamma")), tail);
}

/* Asymptotic form of Zeta[x] at x = Infinity. Zeta[x] = Sum_{k>=1} k^-x, and as
 * x -> +oo the tail collapses onto its leading terms: Zeta[x] = 1 + 2^-x + 3^-x
 * + ..., each k^-x = Exp[-x Log[k]] exponentially smaller than the previous.
 * The natural scale is exponential (2^-x), not a power of 1/x, so there is no
 * Laurent SeriesData; we return the truncated exp-log Dirichlet sum
 *
 *   1 + Sum_{k=2}^{n+1} k^-x
 *
 * directly (a plain Plus of Powers). `n` counts the correction terms kept
 * (bases 2..n+1); the leading 1 is always present. This is exactly the form the
 * Gruntz mrv engine consumes (via Normal[Series[...]]), letting it resolve
 * limits like (Zeta[x]-1) 2^x -> 1 and Log[Zeta[x]-1]/x -> -Log[2]. Returns
 * NULL unless f is exactly Zeta[x] in the expansion variable. */
static Expr* try_series_zeta_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "Zeta") || f->data.function.arg_count != 1) return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;
    Expr* sum = expr_new_integer(1);
    for (int64_t k = 2; k <= n + 1; k++) {
        Expr* term = mk_power(expr_new_integer(k),
                        mk_times(expr_new_integer(-1), expr_copy(x)));
        sum = mk_plus(sum, term);
    }
    return simp(sum);
}

/* Asymptotic expansion of AiryAi[x] at x = Infinity (DLMF 9.7.5):
 *
 *   Ai(x) ~ E^(-zeta) / (2 Sqrt[Pi] x^(1/4)) Sum_{k>=0} (-1)^k u_k / zeta^k,
 *           zeta = (2/3) x^(3/2),  u_k = (6k-5)(6k-3)(6k-1)/(216 k) u_{k-1}.
 *
 * Since zeta^(-k) = (3/2)^k x^(-3k/2), term k contributes
 *   (-1)^k u_k (3/2)^k / (2 Sqrt[Pi]) * x^(-(1+6k)/4),
 * a Puiseux series in (1/x) with denominator 4 (powers 1/4, 7/4, 13/4, ...).
 * The exponential E^(-zeta) is an essential singularity and stays a symbolic
 * prefactor (matching Mathematica), so the result is built directly as
 *
 *   Times[ Exp[-(2/3) x^(3/2)],
 *          SeriesData[1/x, 0, {coefs}, 1, 6(K+1)+1, 4] ],
 *
 * where K is the largest k whose power numerator 1+6k does not exceed 4n.
 * Returns NULL unless f is exactly AiryAi[x] in the expansion variable. */
static Expr* try_series_airyai_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "AiryAi") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    /* Largest k with x-power numerator (1 + 6k) <= 4n. */
    int64_t K = (4 * n - 1) / 6;
    if (K < 0) K = 0;

    size_t ncoef = (size_t)(6 * K + 1);     /* positions 0..6K, nonzero at 6k */
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    for (size_t i = 0; i < ncoef; i++) coefs[i] = expr_new_integer(0);

    Expr* uk = expr_new_integer(1);          /* u_0 = 1 (kept as an evaluated rational) */
    for (int64_t k = 0; k <= K; k++) {
        /* coef_k = (-1)^k u_k (3/2)^k / 2 * Pi^(-1/2). */
        Expr* c = mk_times(expr_new_integer((k % 2 == 0) ? 1 : -1), expr_copy(uk));
        c = mk_times(c, mk_power(make_rational(3, 2), expr_new_integer(k)));
        c = mk_times(c, make_rational(1, 2));
        c = mk_times(c, mk_power(mk_symbol("Pi"), make_rational(-1, 2)));
        expr_free(coefs[(size_t)(6 * k)]);
        coefs[(size_t)(6 * k)] = eval_and_free(c);

        /* u_{k+1} = u_k (6m-5)(6m-3)(6m-1)/((2m-1) 216 m),  m = k+1 (DLMF 9.7.2). */
        if (k < K) {
            int64_t m = k + 1;
            Expr* num = expr_new_integer((6 * m - 5) * (6 * m - 3) * (6 * m - 1));
            Expr* den = mk_power(expr_new_integer((2 * m - 1) * 216 * m), expr_new_integer(-1));
            Expr* nxt = mk_times(uk, mk_times(num, den));
            uk = eval_and_free(nxt);
        } else {
            expr_free(uk);
        }
    }

    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, ncoef);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1)); /* expansion var 1/x */
    sd[1] = expr_new_integer(0);                          /* x0 (in 1/x)       */
    sd[2] = coef_list;                                    /* coefficients      */
    sd[3] = expr_new_integer(1);                          /* nmin (x^(-1/4))   */
    sd[4] = expr_new_integer(6 * (K + 1) + 1);            /* nmax (O-term)     */
    sd[5] = expr_new_integer(4);                          /* denominator       */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);

    /* Prefactor Exp[-(2/3) x^(3/2)]. */
    Expr* zeta = mk_times(make_rational(-2, 3), mk_power(expr_copy(x), make_rational(3, 2)));
    return mk_times(mk_fn1("Exp", zeta), series);
}

/* Asymptotic expansion of AiryAiPrime[x] at x = Infinity (DLMF 9.7.6):
 *
 *   Ai'(x) ~ -x^(1/4) E^(-zeta) / (2 Sqrt[Pi]) Sum_{k>=0} (-1)^k v_k / zeta^k,
 *            zeta = (2/3) x^(3/2),  v_k = -(6k+1)/(6k-1) u_k,
 *   with u_k the DLMF 9.7.2 coefficients (v_0 = 1).
 *
 * Since zeta^(-k) = (3/2)^k x^(-3k/2), term k contributes
 *   -(-1)^k v_k (3/2)^k / (2 Sqrt[Pi]) * x^((1-6k)/4),
 * a Puiseux series in (1/x) with denominator 4 and powers 1/4, -5/4, -11/4, ...
 * i.e. numerators 1-6k = -1+6m (starting at +1, then descending). Relative to
 * the AiryAi expansion the leading power is x^(+1/4) (nmin = -1, vs +1 for Ai)
 * and the coefficients use v_k. The result is built as
 *
 *   Times[ Exp[-(2/3) x^(3/2)],
 *          SeriesData[1/x, 0, {coefs}, -1, 6(K+1)-1, 4] ].
 *
 * Coefficient at position 6k is -(1/(2 Sqrt[Pi])) (-1)^k v_k (3/2)^k, matching
 * the reference values -1/(2 Sqrt[Pi]), -7/(96 Sqrt[Pi]), 455/(9216 Sqrt[Pi]).
 * Returns NULL unless f is exactly AiryAiPrime[x] in the expansion variable. */
static Expr* try_series_airyaiprime_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "AiryAiPrime") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    /* Largest k whose x-power numerator (6k-1) <= 4n. */
    int64_t K = (4 * n + 1) / 6;
    if (K < 0) K = 0;

    size_t ncoef = (size_t)(6 * K + 1);     /* positions 0..6K, nonzero at 6k */
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    for (size_t i = 0; i < ncoef; i++) coefs[i] = expr_new_integer(0);

    Expr* uk = expr_new_integer(1);          /* u_0 = 1 (kept as an evaluated rational) */
    for (int64_t k = 0; k <= K; k++) {
        /* v_k = -(6k+1)/(6k-1) u_k; coef_k = -(-1)^k v_k (3/2)^k / 2 * Pi^(-1/2). */
        Expr* vk = mk_times(make_rational(-(6 * k + 1), 6 * k - 1), expr_copy(uk));
        Expr* c = mk_times(expr_new_integer((k % 2 == 0) ? -1 : 1), vk);  /* -(-1)^k v_k */
        c = mk_times(c, mk_power(make_rational(3, 2), expr_new_integer(k)));
        c = mk_times(c, make_rational(1, 2));
        c = mk_times(c, mk_power(mk_symbol("Pi"), make_rational(-1, 2)));
        expr_free(coefs[(size_t)(6 * k)]);
        coefs[(size_t)(6 * k)] = eval_and_free(c);

        /* u_{k+1} = u_k (6m-5)(6m-3)(6m-1)/((2m-1) 216 m),  m = k+1 (DLMF 9.7.2). */
        if (k < K) {
            int64_t m = k + 1;
            Expr* num = expr_new_integer((6 * m - 5) * (6 * m - 3) * (6 * m - 1));
            Expr* den = mk_power(expr_new_integer((2 * m - 1) * 216 * m), expr_new_integer(-1));
            Expr* nxt = mk_times(uk, mk_times(num, den));
            uk = eval_and_free(nxt);
        } else {
            expr_free(uk);
        }
    }

    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, ncoef);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1)); /* expansion var 1/x   */
    sd[1] = expr_new_integer(0);                          /* x0 (in 1/x)         */
    sd[2] = coef_list;                                    /* coefficients        */
    sd[3] = expr_new_integer(-1);                         /* nmin (x^(+1/4))     */
    sd[4] = expr_new_integer(6 * (K + 1) - 1);            /* nmax (O-term)       */
    sd[5] = expr_new_integer(4);                          /* denominator         */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);

    /* Prefactor Exp[-(2/3) x^(3/2)]. */
    Expr* zeta = mk_times(make_rational(-2, 3), mk_power(expr_copy(x), make_rational(3, 2)));
    return mk_times(mk_fn1("Exp", zeta), series);
}

/* Asymptotic expansion of AiryBi[x] at x = Infinity (DLMF 9.7.7):
 *
 *   Bi(x) ~ E^(zeta) / (Sqrt[Pi] x^(1/4)) Sum_{k>=0} u_k / zeta^k,
 *           zeta = (2/3) x^(3/2),  u_k as in DLMF 9.7.2.
 *
 * Same Puiseux structure as the Ai expansion above, but the dominant Bi series
 * carries no (-1)^k sign, a prefactor 1/Sqrt[Pi] (not 1/(2 Sqrt[Pi])), and the
 * exponential E^(+zeta). Term k contributes
 *   u_k (3/2)^k / Sqrt[Pi] * x^(-(1+6k)/4),
 * a Puiseux series in (1/x) with denominator 4. The result is built as
 *
 *   Times[ Exp[(2/3) x^(3/2)],
 *          SeriesData[1/x, 0, {coefs}, 1, 6(K+1)+1, 4] ].
 *
 * Returns NULL unless f is exactly AiryBi[x] in the expansion variable. */
static Expr* try_series_airybi_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "AiryBi") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    /* Largest k with x-power numerator (1 + 6k) <= 4n. */
    int64_t K = (4 * n - 1) / 6;
    if (K < 0) K = 0;

    size_t ncoef = (size_t)(6 * K + 1);     /* positions 0..6K, nonzero at 6k */
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    for (size_t i = 0; i < ncoef; i++) coefs[i] = expr_new_integer(0);

    Expr* uk = expr_new_integer(1);          /* u_0 = 1 (kept as an evaluated rational) */
    for (int64_t k = 0; k <= K; k++) {
        /* coef_k = u_k (3/2)^k * Pi^(-1/2)  (no (-1)^k, full 1/Sqrt[Pi]). */
        Expr* c = expr_copy(uk);
        c = mk_times(c, mk_power(make_rational(3, 2), expr_new_integer(k)));
        c = mk_times(c, mk_power(mk_symbol("Pi"), make_rational(-1, 2)));
        expr_free(coefs[(size_t)(6 * k)]);
        coefs[(size_t)(6 * k)] = eval_and_free(c);

        /* u_{k+1} = u_k (6m-5)(6m-3)(6m-1)/((2m-1) 216 m),  m = k+1 (DLMF 9.7.2). */
        if (k < K) {
            int64_t m = k + 1;
            Expr* num = expr_new_integer((6 * m - 5) * (6 * m - 3) * (6 * m - 1));
            Expr* den = mk_power(expr_new_integer((2 * m - 1) * 216 * m), expr_new_integer(-1));
            Expr* nxt = mk_times(uk, mk_times(num, den));
            uk = eval_and_free(nxt);
        } else {
            expr_free(uk);
        }
    }

    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, ncoef);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1)); /* expansion var 1/x */
    sd[1] = expr_new_integer(0);                          /* x0 (in 1/x)       */
    sd[2] = coef_list;                                    /* coefficients      */
    sd[3] = expr_new_integer(1);                          /* nmin (x^(-1/4))   */
    sd[4] = expr_new_integer(6 * (K + 1) + 1);            /* nmax (O-term)     */
    sd[5] = expr_new_integer(4);                          /* denominator       */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);

    /* Prefactor Exp[(2/3) x^(3/2)]. */
    Expr* zeta = mk_times(make_rational(2, 3), mk_power(expr_copy(x), make_rational(3, 2)));
    return mk_times(mk_fn1("Exp", zeta), series);
}

/* Asymptotic expansion of AiryBiPrime[x] at x = Infinity (DLMF 9.7.8):
 *
 *   Bi'(x) ~ x^(1/4) E^(zeta) / Sqrt[Pi] Sum_{k>=0} v_k / zeta^k,
 *            zeta = (2/3) x^(3/2),  v_k = -(6k+1)/(6k-1) u_k,  v_0 = 1,
 *   with u_k the DLMF 9.7.2 coefficients.
 *
 * The dominant Bi' series is the AiryBi expansion above but with coefficient
 * v_k (not u_k) and a leading power x^(+1/4) (vs x^(-1/4) for Bi): no (-1)^k,
 * prefactor 1/Sqrt[Pi], exponential E^(+zeta). Since zeta^(-k) = (3/2)^k
 * x^(-3k/2), term k contributes
 *   v_k (3/2)^k / Sqrt[Pi] * x^((1-6k)/4),
 * a Puiseux series in (1/x) with denominator 4 and powers 1/4, -5/4, -11/4, ...
 * i.e. numerators 1-6k = -1+6m (starting at +1, then descending, nmin = -1).
 * The result is built as
 *
 *   Times[ Exp[(2/3) x^(3/2)],
 *          SeriesData[1/x, 0, {coefs}, -1, 6(K+1)-1, 4] ].
 *
 * Coefficient at position 6k is (1/Sqrt[Pi]) v_k (3/2)^k, matching the
 * reference values 1/Sqrt[Pi], -7/(48 Sqrt[Pi]), -455/(4608 Sqrt[Pi]).
 * Returns NULL unless f is exactly AiryBiPrime[x] in the expansion variable. */
static Expr* try_series_airybiprime_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "AiryBiPrime") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    /* Largest k whose x-power numerator (6k-1) <= 4n. */
    int64_t K = (4 * n + 1) / 6;
    if (K < 0) K = 0;

    size_t ncoef = (size_t)(6 * K + 1);     /* positions 0..6K, nonzero at 6k */
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    for (size_t i = 0; i < ncoef; i++) coefs[i] = expr_new_integer(0);

    Expr* uk = expr_new_integer(1);          /* u_0 = 1 (kept as an evaluated rational) */
    for (int64_t k = 0; k <= K; k++) {
        /* v_k = -(6k+1)/(6k-1) u_k; coef_k = v_k (3/2)^k / Sqrt[Pi]. */
        Expr* vk = mk_times(make_rational(-(6 * k + 1), 6 * k - 1), expr_copy(uk));
        Expr* c = mk_times(vk, mk_power(make_rational(3, 2), expr_new_integer(k)));
        c = mk_times(c, mk_power(mk_symbol("Pi"), make_rational(-1, 2)));
        expr_free(coefs[(size_t)(6 * k)]);
        coefs[(size_t)(6 * k)] = eval_and_free(c);

        /* u_{k+1} = u_k (6m-5)(6m-3)(6m-1)/((2m-1) 216 m),  m = k+1 (DLMF 9.7.2). */
        if (k < K) {
            int64_t m = k + 1;
            Expr* num = expr_new_integer((6 * m - 5) * (6 * m - 3) * (6 * m - 1));
            Expr* den = mk_power(expr_new_integer((2 * m - 1) * 216 * m), expr_new_integer(-1));
            Expr* nxt = mk_times(uk, mk_times(num, den));
            uk = eval_and_free(nxt);
        } else {
            expr_free(uk);
        }
    }

    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, ncoef);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1)); /* expansion var 1/x   */
    sd[1] = expr_new_integer(0);                          /* x0 (in 1/x)         */
    sd[2] = coef_list;                                    /* coefficients        */
    sd[3] = expr_new_integer(-1);                         /* nmin (x^(+1/4))     */
    sd[4] = expr_new_integer(6 * (K + 1) - 1);            /* nmax (O-term)       */
    sd[5] = expr_new_integer(4);                          /* denominator         */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);

    /* Prefactor Exp[(2/3) x^(3/2)]. */
    Expr* zeta = mk_times(make_rational(2, 3), mk_power(expr_copy(x), make_rational(3, 2)));
    return mk_times(mk_fn1("Exp", zeta), series);
}

/* Asymptotic expansion of BesselJ[nu, x] at x = Infinity (DLMF 10.17.3):
 *
 *   J_nu(x) ~ sqrt(2/(pi x)) [ cos(w0) P(1/x) + sin(w0) Q(1/x) ],
 *     w0 = (2 nu + 1) pi/4 - x,
 *     P  = Sum_{k>=0} (-1)^k a_{2k} / x^{2k},
 *     Q  = Sum_{k>=0} (-1)^k a_{2k+1} / x^{2k+1},
 *     a_0 = 1,  a_j = a_{j-1} (mu - (2j-1)^2) / (8 j),  mu = 4 nu^2.
 *
 * Folding sqrt(2/(pi x)) in, the two oscillatory parts become Puiseux series
 * in 1/x with half-integer powers (denominator 2):
 *   P-part powers  1/2, 5/2, 9/2, ...  (nmin = 1, nonzero at index 4k)
 *   Q-part powers  3/2, 7/2, 11/2,...  (nmin = 3, nonzero at index 4k)
 * with coefficient sqrt(2/pi) (-1)^k a_{2k} (resp. a_{2k+1}). The result is
 *
 *   Cos[w0] SeriesData[1/x, 0, {Pcoefs}, 1, ..., 2]
 *   + Sin[w0] SeriesData[1/x, 0, {Qcoefs}, 3, ..., 2].
 *
 * The coefficients are polynomials in nu (via mu), so this works for symbolic
 * order too, matching Mathematica's Series[BesselJ[n,x],{x,Infinity,k}].
 * Returns NULL unless f is exactly BesselJ[nu, x] in the expansion variable. */
static Expr* try_series_besselj_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "BesselJ") || f->data.function.arg_count != 2)
        return NULL;
    Expr* nu = f->data.function.args[0];
    /* The order must be a constant: the coefficients below are built from nu,
     * so an order that depends on x (BesselJ[x, x], BesselJ[1/x, x]) would put
     * x inside them -- not an expansion at all. Such a call stays unevaluated. */
    if (!expr_eq(f->data.function.args[1], x) || !expr_free_of(nu, x)) return NULL;

    /* Largest k with the relevant power <= n: P power (1+4k)/2, Q power (3+4k)/2. */
    int64_t kP_max = -1, kQ_max = -1;
    while (1 + 4 * (kP_max + 1) <= 2 * n) kP_max++;
    while (3 + 4 * (kQ_max + 1) <= 2 * n) kQ_max++;

    int64_t maxidx = 2 * kP_max;               /* highest a-index needed */
    if (kQ_max >= 0 && 2 * kQ_max + 1 > maxidx) maxidx = 2 * kQ_max + 1;

    /* mu = 4 nu^2 (symbolic if nu is). */
    Expr* mu = simp(mk_times(expr_new_integer(4),
                             mk_power(expr_copy(nu), expr_new_integer(2))));
    Expr* sqrt2pi = simp(mk_power(mk_times(expr_new_integer(2),
                             mk_power(mk_symbol("Pi"), expr_new_integer(-1))),
                             make_rational(1, 2)));   /* Sqrt[2/Pi] */

    /* a-sequence a_0..a_maxidx, evaluated. */
    Expr** a = calloc((size_t)maxidx + 1, sizeof(Expr*));
    a[0] = expr_new_integer(1);
    for (int64_t j = 1; j <= maxidx; j++) {
        int64_t odd = 2 * j - 1;
        Expr* num = mk_plus(expr_copy(mu), expr_new_integer(-(odd * odd)));
        Expr* den = mk_power(expr_new_integer(8 * j), expr_new_integer(-1));
        a[j] = simp(mk_times(expr_copy(a[j - 1]), mk_times(num, den)));
    }

    /* P coefficients (positions 4k, k = 0..kP_max). */
    size_t ncoefP = (size_t)(4 * kP_max + 1);
    Expr** coefP = calloc(ncoefP, sizeof(Expr*));
    for (size_t i = 0; i < ncoefP; i++) coefP[i] = expr_new_integer(0);
    for (int64_t k = 0; k <= kP_max; k++) {
        Expr* c = mk_times(expr_new_integer((k % 2 == 0) ? 1 : -1),
                           expr_copy(a[2 * k]));
        c = mk_times(c, expr_copy(sqrt2pi));
        expr_free(coefP[(size_t)(4 * k)]);
        coefP[(size_t)(4 * k)] = simp(c);
    }
    Expr** sdP = calloc(6, sizeof(Expr*));
    sdP[0] = mk_power(expr_copy(x), expr_new_integer(-1));   /* 1/x */
    sdP[1] = expr_new_integer(0);
    sdP[2] = expr_new_function(mk_symbol("List"), coefP, ncoefP);
    sdP[3] = expr_new_integer(1);                            /* nmin = 1 */
    sdP[4] = expr_new_integer(1 + 4 * (kP_max + 1));         /* nmax */
    sdP[5] = expr_new_integer(2);                            /* den  */
    Expr* seriesP = expr_new_function(mk_symbol("SeriesData"), sdP, 6);
    free(sdP); free(coefP);

    /* w0 = (2 nu + 1) pi/4 - x. */
    Expr* twonu1 = mk_plus(mk_times(expr_new_integer(2), expr_copy(nu)),
                           expr_new_integer(1));
    Expr* w0 = simp(mk_plus(mk_times(make_rational(1, 4),
                                     mk_times(twonu1, mk_symbol("Pi"))),
                            mk_times(expr_new_integer(-1), expr_copy(x))));

    Expr* result = mk_times(mk_fn1("Cos", expr_copy(w0)), seriesP);

    /* Q part (Sin).  Emitted even when it carries no term (kQ_max < 0, order
     * 1): its first term is O(x^(-3/2)), so dropping the whole part would let
     * the P series' O-term claim O(x^(-5/2)) accuracy the sum does not have.
     * An empty SeriesData with nmax 3/2 carries the true truncation error. */
    {
        size_t ncoefQ = kQ_max >= 0 ? (size_t)(4 * kQ_max + 1) : 0;
        Expr** coefQ = calloc(ncoefQ ? ncoefQ : 1, sizeof(Expr*));
        for (size_t i = 0; i < ncoefQ; i++) coefQ[i] = expr_new_integer(0);
        for (int64_t k = 0; k <= kQ_max; k++) {
            Expr* c = mk_times(expr_new_integer((k % 2 == 0) ? 1 : -1),
                               expr_copy(a[2 * k + 1]));
            c = mk_times(c, expr_copy(sqrt2pi));
            expr_free(coefQ[(size_t)(4 * k)]);
            coefQ[(size_t)(4 * k)] = simp(c);
        }
        Expr** sdQ = calloc(6, sizeof(Expr*));
        sdQ[0] = mk_power(expr_copy(x), expr_new_integer(-1));
        sdQ[1] = expr_new_integer(0);
        sdQ[2] = expr_new_function(mk_symbol("List"), coefQ, ncoefQ);
        sdQ[3] = expr_new_integer(3);                       /* nmin = 3 */
        sdQ[4] = expr_new_integer(3 + 4 * (kQ_max + 1));    /* nmax */
        sdQ[5] = expr_new_integer(2);
        Expr* seriesQ = expr_new_function(mk_symbol("SeriesData"), sdQ, 6);
        free(sdQ); free(coefQ);
        result = mk_plus(result, mk_times(mk_fn1("Sin", expr_copy(w0)), seriesQ));
    }

    expr_free(w0);
    expr_free(mu);
    expr_free(sqrt2pi);
    for (int64_t j = 0; j <= maxidx; j++) expr_free(a[j]);
    free(a);
    return result;
}

/* Asymptotic expansion of HermiteH[nu, x] (physicists') at x = Infinity:
 *
 *   H_nu(x) ~ (2x)^nu 2F0(-nu/2, (1-nu)/2; ; -1/x^2)
 *           = (2x)^nu Sum_{j>=0} c_j x^{-2j},
 *     c_j = (-1)^j (-nu/2)_j ((1-nu)/2)_j / j!.
 *
 * The coefficients are rational in nu (via Pochhammer), so this covers symbolic
 * order, matching Mathematica's Series[HermiteH[n,x],{x,Infinity,k}]. The result
 * is the symbolic prefactor (2x)^nu times a SeriesData in 1/x carrying only the
 * even powers:
 *   (2 x)^nu SeriesData[1/x, 0, {c_0, 0, c_1, 0, ...}, 0, nmax, 1].
 * Returns NULL unless f is exactly HermiteH[nu, x] in the expansion variable.
 *
 * Only the algebraic (2x)^nu branch is produced; the subdominant e^(x^2) term of
 * the full two-sided asymptotics (recessive on the positive real axis) is not. */
static Expr* try_series_hermiteh_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 0) n = 0;
    if (!has_symbol_head(f, "HermiteH") || f->data.function.arg_count != 2)
        return NULL;
    Expr* nu = f->data.function.args[0];
    /* The order must be a constant: the coefficients below are built from nu,
     * so an order that depends on x (BesselJ[x, x], BesselJ[1/x, x]) would put
     * x inside them -- not an expansion at all. Such a call stays unevaluated. */
    if (!expr_eq(f->data.function.args[1], x) || !expr_free_of(nu, x)) return NULL;

    int64_t J = n / 2;                          /* keep c_0..c_J (powers x^{-2j}) */

    /* Pochhammer bases a = -nu/2, b = (1-nu)/2. */
    Expr* aPoch = simp(mk_times(make_rational(-1, 2), expr_copy(nu)));
    Expr* bPoch = simp(mk_times(make_rational(1, 2),
                        mk_plus(expr_new_integer(1),
                                mk_times(expr_new_integer(-1), expr_copy(nu)))));

    /* SeriesData coefficient list: index 2j carries c_j, odd indices 0. */
    size_t ncoef = (size_t)(2 * J + 1);
    Expr** coef = calloc(ncoef, sizeof(Expr*));
    for (size_t i = 0; i < ncoef; i++) coef[i] = expr_new_integer(0);
    for (int64_t j = 0; j <= J; j++) {
        /* c_j = (-1)^j Pochhammer[a, j] Pochhammer[b, j] / j! */
        Expr* pa = expr_new_function(mk_symbol("Pochhammer"),
                       (Expr*[]){ expr_copy(aPoch), expr_new_integer(j) }, 2);
        Expr* pb = expr_new_function(mk_symbol("Pochhammer"),
                       (Expr*[]){ expr_copy(bPoch), expr_new_integer(j) }, 2);
        Expr* fac = mk_fn1("Factorial", expr_new_integer(j));
        Expr* c = mk_times(expr_new_integer((j % 2 == 0) ? 1 : -1),
                           mk_times(mk_times(pa, pb),
                                    mk_power(fac, expr_new_integer(-1))));
        expr_free(coef[(size_t)(2 * j)]);
        coef[(size_t)(2 * j)] = simp(c);
    }

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1));   /* 1/x        */
    sd[1] = expr_new_integer(0);
    sd[2] = expr_new_function(mk_symbol("List"), coef, ncoef);
    sd[3] = expr_new_integer(0);                            /* nmin = 0           */
    sd[4] = expr_new_integer(2 * J + 2);                    /* O at next even power */
    sd[5] = expr_new_integer(1);                            /* den  = 1           */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd); free(coef);

    /* prefactor (2 x)^nu */
    Expr* pref = mk_power(mk_times(expr_new_integer(2), expr_copy(x)), expr_copy(nu));
    Expr* result = mk_times(pref, series);

    expr_free(aPoch);
    expr_free(bPoch);
    return result;
}

/* Asymptotic expansion of BesselY[nu, x] at x = Infinity (DLMF 10.17.4):
 *
 *   Y_nu(x) ~ sqrt(2/(pi x)) [ sin(w0) P(1/x) + cos(w0) Q(1/x) ],
 *     w0 = (2 nu + 1) pi/4 - x,
 * with the SAME P, Q, a_j as BesselJ (try_series_besselj_at_infinity); only
 * the trig prefactors swap (J uses cos P - ...; Y uses sin P + cos Q). Returns
 * NULL unless f is exactly BesselY[nu, x] in the expansion variable. */
static Expr* try_series_bessely_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "BesselY") || f->data.function.arg_count != 2)
        return NULL;
    Expr* nu = f->data.function.args[0];
    /* The order must be a constant: the coefficients below are built from nu,
     * so an order that depends on x (BesselJ[x, x], BesselJ[1/x, x]) would put
     * x inside them -- not an expansion at all. Such a call stays unevaluated. */
    if (!expr_eq(f->data.function.args[1], x) || !expr_free_of(nu, x)) return NULL;

    /* Largest k with the relevant power <= n: P power (1+4k)/2, Q power (3+4k)/2. */
    int64_t kP_max = -1, kQ_max = -1;
    while (1 + 4 * (kP_max + 1) <= 2 * n) kP_max++;
    while (3 + 4 * (kQ_max + 1) <= 2 * n) kQ_max++;

    int64_t maxidx = 2 * kP_max;               /* highest a-index needed */
    if (kQ_max >= 0 && 2 * kQ_max + 1 > maxidx) maxidx = 2 * kQ_max + 1;

    /* mu = 4 nu^2 (symbolic if nu is). */
    Expr* mu = simp(mk_times(expr_new_integer(4),
                             mk_power(expr_copy(nu), expr_new_integer(2))));
    Expr* sqrt2pi = simp(mk_power(mk_times(expr_new_integer(2),
                             mk_power(mk_symbol("Pi"), expr_new_integer(-1))),
                             make_rational(1, 2)));   /* Sqrt[2/Pi] */

    /* a-sequence a_0..a_maxidx, evaluated. */
    Expr** a = calloc((size_t)maxidx + 1, sizeof(Expr*));
    a[0] = expr_new_integer(1);
    for (int64_t j = 1; j <= maxidx; j++) {
        int64_t odd = 2 * j - 1;
        Expr* num = mk_plus(expr_copy(mu), expr_new_integer(-(odd * odd)));
        Expr* den = mk_power(expr_new_integer(8 * j), expr_new_integer(-1));
        a[j] = simp(mk_times(expr_copy(a[j - 1]), mk_times(num, den)));
    }

    /* P coefficients (positions 4k, k = 0..kP_max). */
    size_t ncoefP = (size_t)(4 * kP_max + 1);
    Expr** coefP = calloc(ncoefP, sizeof(Expr*));
    for (size_t i = 0; i < ncoefP; i++) coefP[i] = expr_new_integer(0);
    for (int64_t k = 0; k <= kP_max; k++) {
        Expr* c = mk_times(expr_new_integer((k % 2 == 0) ? 1 : -1),
                           expr_copy(a[2 * k]));
        c = mk_times(c, expr_copy(sqrt2pi));
        expr_free(coefP[(size_t)(4 * k)]);
        coefP[(size_t)(4 * k)] = simp(c);
    }
    Expr** sdP = calloc(6, sizeof(Expr*));
    sdP[0] = mk_power(expr_copy(x), expr_new_integer(-1));   /* 1/x */
    sdP[1] = expr_new_integer(0);
    sdP[2] = expr_new_function(mk_symbol("List"), coefP, ncoefP);
    sdP[3] = expr_new_integer(1);                            /* nmin = 1 */
    sdP[4] = expr_new_integer(1 + 4 * (kP_max + 1));         /* nmax */
    sdP[5] = expr_new_integer(2);                            /* den  */
    Expr* seriesP = expr_new_function(mk_symbol("SeriesData"), sdP, 6);
    free(sdP); free(coefP);

    /* w0 = (2 nu + 1) pi/4 - x. */
    Expr* twonu1 = mk_plus(mk_times(expr_new_integer(2), expr_copy(nu)),
                           expr_new_integer(1));
    Expr* w0 = simp(mk_plus(mk_times(make_rational(1, 4),
                                     mk_times(twonu1, mk_symbol("Pi"))),
                            mk_times(expr_new_integer(-1), expr_copy(x))));

    /* DLMF 10.17.4: Y_nu ~ sqrt(2/(pi x))[sin(w) P + cos(w) Q], w = x-(2nu+1)pi/4.
     * With w0 = (2nu+1)pi/4 - x = -w: sin(w) = -sin(w0), cos(w) = cos(w0), so
     * the P term carries a leading minus: Y = -sin(w0) P + cos(w0) Q. (For J the
     * P term used cos(w0) = cos(w), so no sign flip was needed there.) */
    Expr* result = mk_times(expr_new_integer(-1),
                            mk_times(mk_fn1("Sin", expr_copy(w0)), seriesP));

    /* Q part (Cos).  Emitted even when it carries no term (kQ_max < 0, order
     * 1): its first term is O(x^(-3/2)), so dropping the whole part would let
     * the P series' O-term claim O(x^(-5/2)) accuracy the sum does not have.
     * An empty SeriesData with nmax 3/2 carries the true truncation error. */
    {
        size_t ncoefQ = kQ_max >= 0 ? (size_t)(4 * kQ_max + 1) : 0;
        Expr** coefQ = calloc(ncoefQ ? ncoefQ : 1, sizeof(Expr*));
        for (size_t i = 0; i < ncoefQ; i++) coefQ[i] = expr_new_integer(0);
        for (int64_t k = 0; k <= kQ_max; k++) {
            Expr* c = mk_times(expr_new_integer((k % 2 == 0) ? 1 : -1),
                               expr_copy(a[2 * k + 1]));
            c = mk_times(c, expr_copy(sqrt2pi));
            expr_free(coefQ[(size_t)(4 * k)]);
            coefQ[(size_t)(4 * k)] = simp(c);
        }
        Expr** sdQ = calloc(6, sizeof(Expr*));
        sdQ[0] = mk_power(expr_copy(x), expr_new_integer(-1));
        sdQ[1] = expr_new_integer(0);
        sdQ[2] = expr_new_function(mk_symbol("List"), coefQ, ncoefQ);
        sdQ[3] = expr_new_integer(3);                       /* nmin = 3 */
        sdQ[4] = expr_new_integer(3 + 4 * (kQ_max + 1));    /* nmax */
        sdQ[5] = expr_new_integer(2);
        Expr* seriesQ = expr_new_function(mk_symbol("SeriesData"), sdQ, 6);
        free(sdQ); free(coefQ);
        result = mk_plus(result, mk_times(mk_fn1("Cos", expr_copy(w0)), seriesQ));
    }

    expr_free(w0);
    expr_free(mu);
    expr_free(sqrt2pi);
    for (int64_t j = 0; j <= maxidx; j++) expr_free(a[j]);
    free(a);
    return result;
}

/* Generalized asymptotic series of LogIntegral[x] at x = 0.
 *
 * li(x) = Ei(Log[x]). With L = Log[x] -> -Infinity as x -> 0+, the function
 * lands in Ei's asymptotic regime (DLMF 6.12.2), giving
 *
 *   li(x) ~ E^L * Sum_{k>=0} k!/L^(k+1)
 *         = x * ( 1/L + 1/L^2 + 2/L^3 + 6/L^4 + ... )
 *
 * since E^L = x. The ONLY x-dependence is the prefactor E^L = x, so every
 * term carries exactly x^1: there is no ordinary power series here -- the x^1
 * coefficient is itself a (divergent, asymptotic) series in 1/Log[x]. We keep
 * 2n+2 terms of that 1/L series (k = 0 .. 2n+1), which reproduces
 * Mathematica's Series[LogIntegral[x], {x, 0, n}] output in its
 * Assumptions -> x > 0 form, e.g. for n = 2:
 *
 *   ((120 + 24 Log[x] + 6 Log[x]^2 + 2 Log[x]^3 + Log[x]^4 + Log[x]^5) x)
 *     / Log[x]^6 + O[x]^3.
 *
 * Result shape (only the x^1 slot is non-zero):
 *
 *   SeriesData[x, 0, {Together[Sum k!/Log[x]^(k+1)], 0, ..., 0}, 1, n+1, 1].
 *
 * Mathematica's no-assumptions form wraps this in a Floor[Arg[...]] branch
 * discriminator; we always emit the principal (x > 0) form. Returns NULL
 * unless f is exactly LogIntegral[x] in the expansion variable. */
static Expr* try_series_logintegral_at_zero(Expr* f, Expr* x, int64_t n, int x_sign) {
    if (!has_symbol_head(f, "LogIntegral") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;
    if (n < 1) n = 1;

    /* On the principal (x > 0) branch the log argument is x; when the
     * Assumptions option forces x < 0, li(x) = Ei(Log[x]) picks up the
     * I*Pi from Log[x] = Log[-x] + I*Pi: every Log[x] becomes Log[-x] and
     * an additive I*Pi (the x^0 term) appears in front of the series. */
    bool neg = (x_sign < 0);

    /* x^1 coefficient: Sum_{k=0}^{2n+1} k! / Log[.]^(k+1).
     *
     * Build and Together the sum over a neutral placeholder kernel rather than
     * the real log argument. For x < 0 the kernel is Log[-x] = Log[Times[-1,x]],
     * and Together's rational-normaliser expands that to I*Pi + Log[x] (via
     * Log[-1] = I*Pi), combining the sum over (I*Pi + Log[x])^(2n+2) and
     * producing a Pi/Log[x] mess instead of MMA's clean Log[-x]^(-(2n+2)) form.
     * Combining over an opaque symbol keeps the kernel atomic; we substitute the
     * real log back afterward (ReplaceAll leaves Log[-x] atomic, no re-expand). */
    int64_t kmax = 2 * n + 1;
    Expr* logx = neg ? mk_fn1("Log", mk_times(expr_new_integer(-1), expr_copy(x)))
                     : mk_fn1("Log", expr_copy(x));
    Expr* ker = mk_symbol("$LiLogKernel$");
    Expr** terms = calloc((size_t)kmax + 1, sizeof(Expr*));
    for (int64_t k = 0; k <= kmax; k++) {
        Expr* fact = eval_and_free(mk_fn1("Factorial", expr_new_integer(k)));
        Expr* logpow = mk_power(expr_copy(ker), expr_new_integer(-(k + 1)));
        terms[k] = mk_times(fact, logpow);
    }
    Expr* sum = expr_new_function(mk_symbol("Plus"), terms, (size_t)kmax + 1);
    free(terms);
    /* Combine over a common kernel^(2n+2) denominator to match MMA's form;
     * Together falls through to the raw sum if it cannot combine. */
    Expr* coef1_ker = eval_and_free(mk_fn1("Together", sum));
    /* Restore the real log argument (ker -> Log[x] or Log[-x]). */
    Expr* coef1 = eval_and_free(
        mk_fn2("ReplaceAll", coef1_ker, mk_fn2("Rule", ker, logx)));

    /* Principal branch: coefficients span exponents 1 .. n (length n, leading
     * x^1). For x < 0 the additive I*Pi is an x^0 term, so the series starts
     * at exponent 0: coefs = {I*Pi, coef1, 0, ..., 0}, length n + 1. */
    int64_t nmin = neg ? 0 : 1;
    size_t ncoef = neg ? (size_t)n + 1 : (size_t)n;
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    size_t slot = 0;
    if (neg) coefs[slot++] = simp(mk_times(mk_symbol("I"), mk_symbol("Pi")));
    coefs[slot++] = coef1;
    for (size_t i = slot; i < ncoef; i++) coefs[i] = expr_new_integer(0);
    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, ncoef);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = expr_copy(x);            /* expansion var      */
    sd[1] = expr_new_integer(0);     /* x0                 */
    sd[2] = coef_list;               /* coefficients       */
    sd[3] = expr_new_integer(nmin);  /* nmin               */
    sd[4] = expr_new_integer(n + 1); /* nmax (O-term)      */
    sd[5] = expr_new_integer(1);     /* denominator        */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);
    return series;
}

/* Logarithmic series of ExpIntegralEi[x] at x = 0 (DLMF 6.6.2):
 *
 *   Ei(x) = EulerGamma + Log[x] + Sum_{k>=1} x^k / (k * k!)
 *         = EulerGamma + Log[x] + x + x^2/4 + x^3/18 + ...
 *
 * This is a convergent series with a single logarithmic term. The branch
 * term Log[x] (and the additive EulerGamma) is baked into the x^0
 * coefficient; the remaining coefficients are the regular Taylor
 * coefficients 1/(k*k!). Naive Taylor-via-D cannot produce it because
 * f(0) = Ei(0) = -Infinity. Result:
 *
 *   SeriesData[x, 0, {EulerGamma + Log[x], 1, 1/4, ...}, 0, n+1, 1].
 *
 * Returns NULL unless f is exactly ExpIntegralEi[x] in the expansion var. */
static Expr* try_series_ei_at_zero(Expr* f, Expr* x, int64_t n, int x_sign) {
    if (!has_symbol_head(f, "ExpIntegralEi") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;
    if (n < 0) n = 0;

    size_t ncoef = (size_t)n + 1;            /* exponents 0 .. n */
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    /* x^0 coefficient.  Ei is REAL on the negative axis (Ei(x) for x < 0 is
     * -E1(-x)), so EulerGamma + Log[x] is its expansion only for x > 0; for
     * x < 0 it carries a spurious I Pi.  With the side known the log is
     * Log[x] or Log[-x]; otherwise the expansion valid on both sides and off
     * the axis is EulerGamma + (Log[x] - Log[1/x])/2 (= Log[x] off the
     * negative axis, Log[Abs[x]] on it).  Before, Limit[F, x -> x0] for an
     * antiderivative carrying Ei[g] - g-scaled Log[g] picked up -I Pi from
     * above the zero of g (G&R 4.229.5). */
    Expr* logpart;
    if (x_sign < 0)
        logpart = mk_fn1("Log", mk_times(expr_new_integer(-1), expr_copy(x)));
    else if (x_sign > 0)
        logpart = mk_fn1("Log", expr_copy(x));
    else
        logpart = mk_times(make_rational(1, 2),
                    mk_plus(mk_fn1("Log", expr_copy(x)),
                            mk_times(expr_new_integer(-1),
                                     mk_fn1("Log", mk_power(expr_copy(x), expr_new_integer(-1))))));
    coefs[0] = simp(mk_plus(mk_symbol("EulerGamma"), logpart));
    /* x^k coefficient: 1/(k*k!), exact rational via the bigint Factorial. */
    for (int64_t k = 1; k <= n; k++) {
        Expr* kfact = eval_and_free(mk_fn1("Factorial", expr_new_integer(k)));
        Expr* denom = eval_and_free(mk_times(expr_new_integer(k), kfact));
        coefs[k] = eval_and_free(mk_power(denom, expr_new_integer(-1)));
    }
    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, ncoef);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = expr_copy(x);            /* expansion var */
    sd[1] = expr_new_integer(0);     /* x0            */
    sd[2] = coef_list;               /* coefficients  */
    sd[3] = expr_new_integer(0);     /* nmin          */
    sd[4] = expr_new_integer(n + 1); /* nmax (O-term) */
    sd[5] = expr_new_integer(1);     /* denominator   */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);
    return series;
}

/* Logarithm of c x for a constant c, written so that a known sign of x or of c
 * separates the singular Log of the variable from the constant:
 *
 *   x > 0 known:        Log[c] + Log[x]      (arg x = 0, so the args add)
 *   x < 0 known:        Log[-c] + Log[-x]    (-x > 0, same reason)
 *   c > 0 (number or assumed), side unknown:  Log[c] + Log[x]
 *   otherwise:          Log[c x]             (principal, valid everywhere)
 *
 * Splitting Log[c x] = Log[c] + Log[x] with nothing known is wrong whenever
 * arg c + arg x leaves (-Pi, Pi]: CosIntegral[-x] at x < 0, or c = -1 + I/10.
 * A difference CosIntegral[a x] - CosIntegral[b x] still cancels its Log[x]
 * syntactically whenever the side is known, as it is under Limit. */
static Expr* series_log_of_scaled_var(Expr* c, Expr* x, int x_sign,
                                      const AssumeCtx* assume) {
    bool unit = c->type == EXPR_INTEGER && c->data.integer == 1;
    if (x_sign > 0)
        return unit ? mk_fn1("Log", expr_copy(x))
                    : mk_plus(mk_fn1("Log", expr_copy(c)), mk_fn1("Log", expr_copy(x)));
    if (x_sign < 0)
        return mk_plus(mk_fn1("Log", simp(mk_times(expr_new_integer(-1), expr_copy(c)))),
                       mk_fn1("Log", mk_times(expr_new_integer(-1), expr_copy(x))));
    if (unit) return mk_fn1("Log", expr_copy(x));
    if (so_real_number_sign(c) > 0 || (assume && assume_known_positive(assume, c)))
        return mk_plus(mk_fn1("Log", expr_copy(c)), mk_fn1("Log", expr_copy(x)));
    return mk_fn1("Log", simp(mk_times(expr_copy(c), expr_copy(x))));
}

/* CosIntegral[c x] at x = 0: Ci(0) = -Infinity blocks naive Taylor. Emit the
 * DLMF 6.6.2 logarithmic series directly:
 *
 *   Ci(z) = EulerGamma + Log[z] + Sum_{m>=1} (-1)^m z^(2m) / (2m (2m)!),
 *
 * with the principal Log, valid on the whole cut plane (the sum is entire), so
 * the x^0 coefficient is EulerGamma + Log[c x] arranged by
 * series_log_of_scaled_var, and only even powers appear thereafter. */
static Expr* try_series_cosintegral_at_zero(Expr* f, Expr* x, int64_t n, int x_sign,
                                            const AssumeCtx* assume) {
    if (!has_symbol_head(f, "CosIntegral") || f->data.function.arg_count != 1)
        return NULL;
    /* Accept CosIntegral[c x] for any c free of x (the argument must vanish
     * linearly at x = 0).  Extract c = arg/x; a non-linear or non-pure-scaling
     * argument (x^2, a + x, ...) leaves an x-dependent ratio and is declined.
     * Ci(c x) = EulerGamma + Log[c x] + Sum_{m>=1} (-1)^m (c x)^(2m)/(2m (2m)!),
     * so each x^(2m) coefficient carries the factor c^(2m) and the log leading
     * term expands as Log[c] + Log[x]. */
    Expr* arg = f->data.function.args[0];
    Expr* c = NULL;
    if (expr_eq(arg, x)) {
        c = expr_new_integer(1);
    } else {
        Expr* ratio = eval_and_free(mk_times(expr_copy(arg),
                                             mk_power(expr_copy(x), expr_new_integer(-1))));
        if (ratio && expr_free_of(ratio, x)) {
            c = ratio;
        } else {
            if (ratio) expr_free(ratio);
            return NULL;
        }
    }
    if (n < 0) n = 0;

    size_t ncoef = (size_t)n + 1;            /* exponents 0 .. n */
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    /* Leading term EulerGamma + Log[c x] (see series_log_of_scaled_var). */
    coefs[0] = eval_and_free(mk_plus(mk_symbol("EulerGamma"),
                                     series_log_of_scaled_var(c, x, x_sign, assume)));
    for (int64_t k = 1; k <= n; k++) {
        if (k % 2 != 0) { coefs[k] = expr_new_integer(0); continue; }
        int64_t m = k / 2;                   /* x^(2m) coefficient (-1)^m c^(2m)/(2m (2m)!) */
        Expr* kfact = eval_and_free(mk_fn1("Factorial", expr_new_integer(k)));
        Expr* denom = eval_and_free(mk_times(expr_new_integer(k), kfact));
        Expr* recip = eval_and_free(mk_power(denom, expr_new_integer(-1)));
        Expr* base  = (m % 2 == 0) ? recip
                                   : eval_and_free(mk_times(expr_new_integer(-1), recip));
        Expr* cpow  = eval_and_free(mk_power(expr_copy(c), expr_new_integer(2 * m)));
        coefs[k] = eval_and_free(mk_times(base, cpow));
    }
    expr_free(c);
    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, ncoef);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = expr_copy(x);            /* expansion var */
    sd[1] = expr_new_integer(0);     /* x0            */
    sd[2] = coef_list;               /* coefficients  */
    sd[3] = expr_new_integer(0);     /* nmin          */
    sd[4] = expr_new_integer(n + 1); /* nmax (O-term) */
    sd[5] = expr_new_integer(1);     /* denominator   */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);
    return series;
}

/* CoshIntegral[c x] at x = 0: Chi(0) = -Infinity blocks naive Taylor. Emit
 * the logarithmic series directly (the trig series without the alternating
 * sign):
 *
 *   Chi(z) = EulerGamma + Log[z] + Sum_{m>=1} z^(2m) / (2m (2m)!),
 *
 * principal Log, valid on the whole cut plane; the x^0 coefficient is
 * EulerGamma + Log[c x] arranged by series_log_of_scaled_var (so x < 0 gives
 * Log[-x] + I Pi, not a bare Log[-x]), and only even powers appear thereafter,
 * each with coefficient c^(2m)/(2m (2m)!). */
static Expr* try_series_coshintegral_at_zero(Expr* f, Expr* x, int64_t n, int x_sign,
                                             const AssumeCtx* assume) {
    if (!has_symbol_head(f, "CoshIntegral") || f->data.function.arg_count != 1)
        return NULL;
    Expr* arg = f->data.function.args[0];
    Expr* c = NULL;
    if (expr_eq(arg, x)) {
        c = expr_new_integer(1);
    } else {
        Expr* ratio = eval_and_free(mk_times(expr_copy(arg),
                                             mk_power(expr_copy(x), expr_new_integer(-1))));
        if (!ratio || !expr_free_of(ratio, x)) { if (ratio) expr_free(ratio); return NULL; }
        c = ratio;
    }
    if (n < 0) n = 0;

    size_t ncoef = (size_t)n + 1;            /* exponents 0 .. n */
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    coefs[0] = simp(mk_plus(mk_symbol("EulerGamma"),
                            series_log_of_scaled_var(c, x, x_sign, assume)));
    for (int64_t k = 1; k <= n; k++) {
        if (k % 2 != 0) { coefs[k] = expr_new_integer(0); continue; }
        /* x^(2m) coefficient c^(2m)/(2m (2m)!) -- no sign alternation. */
        Expr* kfact = eval_and_free(mk_fn1("Factorial", expr_new_integer(k)));
        Expr* denom = eval_and_free(mk_times(expr_new_integer(k), kfact));
        Expr* cpow  = eval_and_free(mk_power(expr_copy(c), expr_new_integer(k)));
        coefs[k] = eval_and_free(mk_times(mk_power(denom, expr_new_integer(-1)), cpow));
    }
    expr_free(c);
    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, ncoef);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = expr_copy(x);            /* expansion var */
    sd[1] = expr_new_integer(0);     /* x0            */
    sd[2] = coef_list;               /* coefficients  */
    sd[3] = expr_new_integer(0);     /* nmin          */
    sd[4] = expr_new_integer(n + 1); /* nmax (O-term) */
    sd[5] = expr_new_integer(1);     /* denominator   */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);
    return series;
}

/* Asymptotic series of BesselK[nu, x] at x = Infinity (DLMF 10.40.2):
 *
 *   K_nu(x) ~ sqrt(pi/(2x)) e^{-x} Sum_{k>=0} a_k / x^k,
 *     a_0 = 1,  a_k = a_{k-1} (4 nu^2 - (2k-1)^2) / (8 k).
 *
 * Folding sqrt(pi/(2x)) = sqrt(pi/2) x^{-1/2} in, the sum becomes a Puiseux
 * series in 1/x with half-integer powers (1/2, 3/2, 5/2, ...; denominator 2),
 * coefficient sqrt(pi/2) a_k, and the e^{-x} prefactor is kept symbolic:
 *
 *   E^{-x} SeriesData[1/x, 0, {sqrt(pi/2) a_k at index 2k}, 1, 2n+1, 2].
 *
 * Coefficients are polynomial in nu, so symbolic order works too. Returns NULL
 * unless f is exactly BesselK[nu, x] in the expansion variable. */
static Expr* try_series_besselk_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "BesselK") || f->data.function.arg_count != 2)
        return NULL;
    Expr* nu = f->data.function.args[0];
    /* The order must be a constant: the coefficients below are built from nu,
     * so an order that depends on x (BesselJ[x, x], BesselJ[1/x, x]) would put
     * x inside them -- not an expansion at all. Such a call stays unevaluated. */
    if (!expr_eq(f->data.function.args[1], x) || !expr_free_of(nu, x)) return NULL;

    int64_t kmax = n - 1;                    /* (2k+1)/2 <= n  <=>  k <= n-1/2 */
    if (kmax < 0) kmax = 0;

    /* mu = 4 nu^2 (symbolic if nu is). */
    Expr* mu = simp(mk_times(expr_new_integer(4),
                             mk_power(expr_copy(nu), expr_new_integer(2))));
    Expr* sqrtpi2 = simp(mk_power(mk_times(mk_symbol("Pi"), make_rational(1, 2)),
                                  make_rational(1, 2)));   /* Sqrt[Pi/2] */

    /* a-sequence a_0..a_kmax. */
    Expr** a = calloc((size_t)kmax + 1, sizeof(Expr*));
    a[0] = expr_new_integer(1);
    for (int64_t k = 1; k <= kmax; k++) {
        int64_t odd = 2 * k - 1;
        Expr* num = mk_plus(expr_copy(mu), expr_new_integer(-(odd * odd)));
        Expr* den = mk_power(expr_new_integer(8 * k), expr_new_integer(-1));
        a[k] = simp(mk_times(expr_copy(a[k - 1]), mk_times(num, den)));
    }

    /* Coefficients: index 2k carries sqrt(pi/2) a_k; length 2*(kmax+1). */
    size_t ncoef = (size_t)(2 * kmax + 1);
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    for (size_t i = 0; i < ncoef; i++) coefs[i] = expr_new_integer(0);
    for (int64_t k = 0; k <= kmax; k++) {
        expr_free(coefs[(size_t)(2 * k)]);
        coefs[(size_t)(2 * k)] = simp(mk_times(expr_copy(sqrtpi2), expr_copy(a[k])));
    }

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1));   /* 1/x */
    sd[1] = expr_new_integer(0);
    sd[2] = expr_new_function(mk_symbol("List"), coefs, ncoef);
    sd[3] = expr_new_integer(1);                            /* nmin = 1 (x^{-1/2}) */
    sd[4] = expr_new_integer(2 * kmax + 3);                 /* nmax (O-term)       */
    sd[5] = expr_new_integer(2);                            /* den                 */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd); free(coefs);

    Expr* result = mk_times(mk_fn1("Exp", mk_times(expr_new_integer(-1), expr_copy(x))),
                            series);

    expr_free(mu);
    expr_free(sqrtpi2);
    for (int64_t k = 0; k <= kmax; k++) expr_free(a[k]);
    free(a);
    return result;
}

/* Asymptotic series of BesselI[nu, x] at x = Infinity (DLMF 10.40.5):
 *
 *   I_nu(x) ~ e^x/sqrt(2 pi x) Sum_{k} (-1)^k a_k/x^k
 *           + i e^{i nu pi} e^{-x}/sqrt(2 pi x) Sum_{k} a_k/x^k,
 *     a_0 = 1, a_k = a_{k-1}(4 nu^2 - (2k-1)^2)/(8k),
 *
 * using the upper-sign (arg x = 0) branch e^{i(nu+1/2)pi} = i e^{i nu pi}.
 * Both sums fold sqrt(1/(2 pi)) x^{-1/2} into half-integer-power Puiseux series
 * in 1/x (the same shape as BesselK's), with the two exponential prefactors
 * kept symbolic. The result is a Plus of two E^... * SeriesData terms,
 * reproducing Mathematica's Normal form. Coefficients are polynomial in nu, so
 * symbolic order works. Returns NULL unless f is exactly BesselI[nu, x]. */
static Expr* try_series_besseli_at_infinity(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "BesselI") || f->data.function.arg_count != 2)
        return NULL;
    Expr* nu = f->data.function.args[0];
    /* The order must be a constant: the coefficients below are built from nu,
     * so an order that depends on x (BesselJ[x, x], BesselJ[1/x, x]) would put
     * x inside them -- not an expansion at all. Such a call stays unevaluated. */
    if (!expr_eq(f->data.function.args[1], x) || !expr_free_of(nu, x)) return NULL;

    int64_t kmax = n - 1;
    if (kmax < 0) kmax = 0;

    /* mu = 4 nu^2; sqrt(1/(2 pi)) = (2 pi)^{-1/2}. */
    Expr* mu = simp(mk_times(expr_new_integer(4),
                             mk_power(expr_copy(nu), expr_new_integer(2))));
    Expr* sqrt12pi = simp(mk_power(mk_times(expr_new_integer(2), mk_symbol("Pi")),
                                   make_rational(-1, 2)));   /* 1/Sqrt[2 Pi] */

    /* a-sequence a_0..a_kmax. */
    Expr** a = calloc((size_t)kmax + 1, sizeof(Expr*));
    a[0] = expr_new_integer(1);
    for (int64_t k = 1; k <= kmax; k++) {
        int64_t odd = 2 * k - 1;
        Expr* num = mk_plus(expr_copy(mu), expr_new_integer(-(odd * odd)));
        Expr* den = mk_power(expr_new_integer(8 * k), expr_new_integer(-1));
        a[k] = simp(mk_times(expr_copy(a[k - 1]), mk_times(num, den)));
    }

    size_t ncoef = (size_t)(2 * kmax + 1);

    /* Build a SeriesData[1/x, 0, {c_k}, 1, 2kmax+3, 2] from per-k coefficients;
     * `dom` selects (-1)^k a_k sqrt(1/2pi) (dominant) vs a_k sqrt(1/2pi). */
    /* (constructed inline twice below) */
    Expr** coefs_dom = calloc(ncoef, sizeof(Expr*));
    Expr** coefs_sub = calloc(ncoef, sizeof(Expr*));
    for (size_t i = 0; i < ncoef; i++) {
        coefs_dom[i] = expr_new_integer(0);
        coefs_sub[i] = expr_new_integer(0);
    }
    for (int64_t k = 0; k <= kmax; k++) {
        Expr* base = simp(mk_times(expr_copy(sqrt12pi), expr_copy(a[k])));
        expr_free(coefs_sub[(size_t)(2 * k)]);
        coefs_sub[(size_t)(2 * k)] = expr_copy(base);
        expr_free(coefs_dom[(size_t)(2 * k)]);
        coefs_dom[(size_t)(2 * k)] =
            (k & 1) ? simp(mk_times(expr_new_integer(-1), base))
                    : base;
    }

    Expr** sdd = calloc(6, sizeof(Expr*));
    sdd[0] = mk_power(expr_copy(x), expr_new_integer(-1));
    sdd[1] = expr_new_integer(0);
    sdd[2] = expr_new_function(mk_symbol("List"), coefs_dom, ncoef);
    sdd[3] = expr_new_integer(1);
    sdd[4] = expr_new_integer(2 * kmax + 3);
    sdd[5] = expr_new_integer(2);
    Expr* series_dom = expr_new_function(mk_symbol("SeriesData"), sdd, 6);
    free(sdd); free(coefs_dom);

    Expr** sds = calloc(6, sizeof(Expr*));
    sds[0] = mk_power(expr_copy(x), expr_new_integer(-1));
    sds[1] = expr_new_integer(0);
    sds[2] = expr_new_function(mk_symbol("List"), coefs_sub, ncoef);
    sds[3] = expr_new_integer(1);
    sds[4] = expr_new_integer(2 * kmax + 3);
    sds[5] = expr_new_integer(2);
    Expr* series_sub = expr_new_function(mk_symbol("SeriesData"), sds, 6);
    free(sds); free(coefs_sub);

    /* Dominant: E^x * series_dom. */
    Expr* dom = mk_times(mk_fn1("Exp", expr_copy(x)), series_dom);

    /* Subdominant: E^{I nu pi - x} * I * series_sub. */
    Expr* exparg = mk_plus(
        mk_times(mk_symbol("I"), mk_times(expr_copy(nu), mk_symbol("Pi"))),
        mk_times(expr_new_integer(-1), expr_copy(x)));
    Expr* sub = mk_times(mk_fn1("Exp", exparg),
                         mk_times(mk_symbol("I"), series_sub));

    Expr* result = mk_plus(dom, sub);

    expr_free(mu);
    expr_free(sqrt12pi);
    for (int64_t k = 0; k <= kmax; k++) expr_free(a[k]);
    free(a);
    return result;
}

/* HarmonicNumber H_m = Sum_{j=1}^{m} 1/j, as an exact rational Expr. */
static Expr* bk_harmonic(long m) {
    if (m <= 0) return expr_new_integer(0);
    Expr** terms = calloc((size_t)m, sizeof(Expr*));
    for (long j = 1; j <= m; j++)
        terms[(size_t)(j - 1)] = mk_power(expr_new_integer(j), expr_new_integer(-1));
    Expr* sum = expr_new_function(mk_symbol("Plus"), terms, (size_t)m);
    free(terms);
    return eval_and_free(sum);
}

/* Logarithmic series of BesselK[p, x] at x = 0 for integer order p (DLMF
 * 10.31.1). K_p is even in p (K_{-p}=K_p), so the caller's |p| is used. The
 * coefficient of x^{p+2k} carries the branch term Log[x] and EulerGamma:
 *
 *   coef(x^{p+2k}) = (-1)^p (-2 EulerGamma + 2 Log[2] - 2 Log[x]
 *                            + H_k + H_{p+k}) / (2^{p+2k+1} k! (p+k)!),
 *
 * plus, for p >= 1, the finite principal part at x^{-p+2k}, k = 0..p-1:
 *
 *   coef(x^{-p+2k}) = (-1)^k (p-k-1)! 2^{p-1-2k} / k!.
 *
 * For p = 0 this reproduces Mathematica's Series[BesselK[0,x],{x,0,n}]
 * exactly: x^0 -> -EulerGamma+Log[2]-Log[x], x^2 -> (1-EulerGamma+Log[2]-
 * Log[x])/4, ... Returns NULL unless f is BesselK[<integer>, x] in the
 * expansion variable. Non-integer order (a pure x^nu Puiseux series, with no
 * logarithm) is left to the elementary half-integer rewrites / generic path. */
static Expr* try_series_besselk_at_zero(Expr* f, Expr* x, int64_t n) {
    if (!has_symbol_head(f, "BesselK") || f->data.function.arg_count != 2)
        return NULL;
    if (!expr_eq(f->data.function.args[1], x)) return NULL;
    Expr* ord = f->data.function.args[0];
    if (ord->type != EXPR_INTEGER) return NULL;       /* integer order only */
    int64_t p = ord->data.integer;
    if (p == INT64_MIN) return NULL;
    if (p < 0) p = -p;                                 /* K_{-p} = K_p */
    if (n < 0) n = 0;

    int64_t nmin = (p == 0) ? 0 : -p;
    int64_t nmax = n + 1;
    if (nmax <= nmin) nmax = nmin + 1;
    size_t ncoef = (size_t)(nmax - nmin);
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    for (size_t i = 0; i < ncoef; i++) coefs[i] = expr_new_integer(0);

    long sign_p = (p & 1) ? -1 : 1;

    /* Finite principal part (p >= 1): power -p+2k, k = 0..p-1. */
    for (long k = 0; k <= p - 1; k++) {
        int64_t power = -p + 2 * k;
        if (power < nmin || power >= nmax) continue;
        Expr* fk = eval_and_free(mk_fn1("Factorial", expr_new_integer(p - k - 1)));
        Expr* kf = eval_and_free(mk_fn1("Factorial", expr_new_integer(k)));
        Expr* pow2 = eval_and_free(mk_power(expr_new_integer(2),
                                            expr_new_integer(p - 1 - 2 * k)));
        Expr* c = mk_times(expr_new_integer((k & 1) ? -1 : 1),
                           mk_times(fk, mk_times(pow2,
                                    mk_power(kf, expr_new_integer(-1)))));
        size_t idx = (size_t)(power - nmin);
        expr_free(coefs[idx]);
        coefs[idx] = simp(c);
    }

    /* Main (log + regular) part: power p+2k, k = 0,1,... while p+2k < nmax. */
    for (long k = 0; (int64_t)(p + 2 * k) < nmax; k++) {
        int64_t power = p + 2 * k;
        /* numerator: -2 EulerGamma + 2 Log[2] - 2 Log[x] + H_k + H_{p+k}. */
        Expr* num = mk_plus(
            mk_times(expr_new_integer(-2), mk_symbol("EulerGamma")),
            mk_plus(
                mk_times(expr_new_integer(2), mk_fn1("Log", expr_new_integer(2))),
                mk_plus(
                    mk_times(expr_new_integer(-2), mk_fn1("Log", expr_copy(x))),
                    mk_plus(bk_harmonic(k), bk_harmonic(p + k)))));
        /* denominator: 2^{p+2k+1} k! (p+k)!. */
        Expr* pow2 = eval_and_free(mk_power(expr_new_integer(2),
                                            expr_new_integer(power + 1)));
        Expr* kf = eval_and_free(mk_fn1("Factorial", expr_new_integer(k)));
        Expr* pkf = eval_and_free(mk_fn1("Factorial", expr_new_integer(p + k)));
        Expr* den = eval_and_free(mk_times(pow2, mk_times(kf, pkf)));
        Expr* c = mk_times(expr_new_integer(sign_p),
                           mk_times(num, mk_power(den, expr_new_integer(-1))));
        size_t idx = (size_t)(power - nmin);
        expr_free(coefs[idx]);
        coefs[idx] = simp(c);
    }

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = expr_copy(x);
    sd[1] = expr_new_integer(0);
    sd[2] = expr_new_function(mk_symbol("List"), coefs, ncoef);
    sd[3] = expr_new_integer(nmin);
    sd[4] = expr_new_integer(nmax);
    sd[5] = expr_new_integer(1);
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd); free(coefs);
    return series;
}

/* Logarithmic series of BesselY[p, x] at x = 0 for integer order p (DLMF
 * 10.8.1). Y is odd under order reflection (Y_{-p} = (-1)^p Y_p), so the
 * caller's |p| is used and the (-1)^p sign is folded into the coefficients via
 * the reflection in src/internal/bessel.m for negative p; here p >= 0.
 *
 *   coef(x^{p+2k}) = (-1)^k (2 Log[x] - 2 Log[2] + 2 EulerGamma - H_k - H_{p+k})
 *                    / (Pi 2^{p+2k} k! (p+k)!),
 *
 * plus, for p >= 1, the finite principal part at x^{-p+2k}, k = 0..p-1:
 *
 *   coef(x^{-p+2k}) = -(p-k-1)! 2^{p-2k} / (Pi k!).
 *
 * For p = 0 this reproduces Mathematica's Series[BesselY[0,x],{x,0,n}]:
 * x^0 -> 2(EulerGamma-Log[2]+Log[x])/Pi, x^2 -> (1-EulerGamma+Log[2]-Log[x])
 * /(2 Pi), ... Returns NULL unless f is BesselY[<integer>, x] in the expansion
 * variable. Non-integer order (a pure Puiseux series, no logarithm) is left to
 * the elementary half-integer rewrites / generic path. */
static Expr* try_series_bessely_at_zero(Expr* f, Expr* x, int64_t n) {
    if (!has_symbol_head(f, "BesselY") || f->data.function.arg_count != 2)
        return NULL;
    if (!expr_eq(f->data.function.args[1], x)) return NULL;
    Expr* ord = f->data.function.args[0];
    if (ord->type != EXPR_INTEGER) return NULL;       /* integer order only */
    int64_t p = ord->data.integer;
    if (p == INT64_MIN) return NULL;
    int64_t psign = 1;                                    /* Y_{-p} = (-1)^p Y_p */
    if (p < 0) { if (p & 1) psign = -1; p = -p; }
    if (n < 0) n = 0;

    int64_t nmin = (p == 0) ? 0 : -p;
    int64_t nmax = n + 1;
    if (nmax <= nmin) nmax = nmin + 1;
    size_t ncoef = (size_t)(nmax - nmin);
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    for (size_t i = 0; i < ncoef; i++) coefs[i] = expr_new_integer(0);

    /* Finite principal part (p >= 1): power -p+2k, k = 0..p-1.
     * coef = -(p-k-1)! 2^{p-2k} / (Pi k!). */
    for (long k = 0; k <= p - 1; k++) {
        int64_t power = -p + 2 * k;
        if (power < nmin || power >= nmax) continue;
        Expr* fk = eval_and_free(mk_fn1("Factorial", expr_new_integer(p - k - 1)));
        Expr* kf = eval_and_free(mk_fn1("Factorial", expr_new_integer(k)));
        Expr* pow2 = eval_and_free(mk_power(expr_new_integer(2),
                                            expr_new_integer(p - 1 - 2 * k)));
        /* 2^{p-2k} = 2 * 2^{p-1-2k}; absorb the leading 2 and the 1/2... keep
         * pow2 = 2^{p-1-2k} then multiply by 2 below to get 2^{p-2k}. */
        Expr* c = mk_times(expr_new_integer(-2),
                    mk_times(fk,
                      mk_times(pow2,
                        mk_times(mk_power(kf, expr_new_integer(-1)),
                                 mk_power(mk_symbol("Pi"), expr_new_integer(-1))))));
        size_t idx = (size_t)(power - nmin);
        expr_free(coefs[idx]);
        coefs[idx] = simp(c);
    }

    /* Main (log + regular) part: power p+2k, k = 0,1,... while p+2k < nmax.
     * coef = (-1)^k psign (2 Log[x] - 2 Log[2] + 2 EulerGamma - H_k - H_{p+k})
     *        / (Pi 2^{p+2k} k! (p+k)!). */
    for (long k = 0; (int64_t)(p + 2 * k) < nmax; k++) {
        int64_t power = p + 2 * k;
        /* numerator: 2 Log[x] - 2 Log[2] + 2 EulerGamma - H_k - H_{p+k}. */
        Expr* num = mk_plus(
            mk_times(expr_new_integer(2), mk_fn1("Log", expr_copy(x))),
            mk_plus(
                mk_times(expr_new_integer(-2), mk_fn1("Log", expr_new_integer(2))),
                mk_plus(
                    mk_times(expr_new_integer(2), mk_symbol("EulerGamma")),
                    mk_plus(mk_times(expr_new_integer(-1), bk_harmonic(k)),
                            mk_times(expr_new_integer(-1), bk_harmonic(p + k))))));
        /* denominator: Pi 2^{p+2k} k! (p+k)!. */
        Expr* pow2 = eval_and_free(mk_power(expr_new_integer(2),
                                            expr_new_integer(power)));
        Expr* kf = eval_and_free(mk_fn1("Factorial", expr_new_integer(k)));
        Expr* pkf = eval_and_free(mk_fn1("Factorial", expr_new_integer(p + k)));
        Expr* den = eval_and_free(mk_times(mk_symbol("Pi"),
                                    mk_times(pow2, mk_times(kf, pkf))));
        Expr* c = mk_times(expr_new_integer((k & 1) ? -psign : psign),
                           mk_times(num, mk_power(den, expr_new_integer(-1))));
        size_t idx = (size_t)(power - nmin);
        expr_free(coefs[idx]);
        coefs[idx] = simp(c);
    }

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = expr_copy(x);
    sd[1] = expr_new_integer(0);
    sd[2] = expr_new_function(mk_symbol("List"), coefs, ncoef);
    sd[3] = expr_new_integer(nmin);
    sd[4] = expr_new_integer(nmax);
    sd[5] = expr_new_integer(1);
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd); free(coefs);
    return series;
}

/* LerchPhi[x, s, a] at x = 0: the defining series Sum_{k>=0} x^k (k+a)^-s is
 * already a power series, so the coefficient of x^k is the symmetric power
 * ((k+a)^2)^(-s/2) that Mathematica reports.  Emit it directly: naive
 * Taylor-via-D fails because D[LerchPhi[x,s,a],x] =
 * (LerchPhi[x,s-1,a] - a LerchPhi[x,s,a])/x is a 0/0 form at x = 0.  Only fires
 * when the expansion variable is the first argument and s, a are still symbolic
 * (a reducible a -- positive/non-positive integer -- has already collapsed onto
 * PolyLog before this point, and that form expands fine). */
static Expr* try_series_lerchphi_at_zero(Expr* f, Expr* x, int64_t n) {
    if (!f || f->type != EXPR_FUNCTION) return NULL;
    if (!has_symbol_head(f, "LerchPhi")) return NULL;
    if (f->data.function.arg_count != 3) return NULL;
    Expr* z = f->data.function.args[0];
    Expr* s = f->data.function.args[1];
    Expr* a = f->data.function.args[2];
    if (!expr_eq(z, x)) return NULL;
    /* s and a must be constants: the coefficients ((k+a)^2)^(-s/2) are built
     * from them, so LerchPhi[x, s, x] would put x into every coefficient. */
    if (!expr_free_of(s, x) || !expr_free_of(a, x)) return NULL;
    if (n < 0) return NULL;

    size_t ncoef = (size_t)n + 1;
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    for (int64_t k = 0; k <= n; k++) {
        /* ((k + a)^2)^(-s/2) */
        Expr* kpa  = mk_plus(expr_new_integer(k), expr_copy(a));
        Expr* sq   = mk_power(kpa, expr_new_integer(2));
        Expr* hns  = mk_times(expr_copy(s),
                              mk_power(expr_new_integer(2), expr_new_integer(-1)));
        Expr* c    = mk_power(sq, mk_times(expr_new_integer(-1), hns));
        coefs[(size_t)k] = simp(c);
    }

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = expr_copy(x);
    sd[1] = expr_new_integer(0);
    sd[2] = expr_new_function(mk_symbol("List"), coefs, ncoef);
    sd[3] = expr_new_integer(0);
    sd[4] = expr_new_integer(n + 1);
    sd[5] = expr_new_integer(1);
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd); free(coefs);
    return series;
}

/* ----------------------------------------------------------------------------
 * ProductLog (Lambert W) series expansions.
 * ------------------------------------------------------------------------- */

/* Taylor series of ProductLog[x] at x = 0:
 *   W(x) = Sum_{k>=1} (-k)^(k-1)/k! x^k
 *        = x - x^2 + 3/2 x^3 - 8/3 x^4 + 125/24 x^5 - ...
 * The generic Taylor-via-D path cannot produce this (W'(0) is a 0/0 form), so
 * the closed-form coefficients are emitted directly. Principal branch only. */
static Expr* try_series_productlog_at_zero(Expr* f, Expr* x, int64_t n) {
    if (n < 1) n = 1;
    if (!has_symbol_head(f, "ProductLog") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    /* a_k = (-k)^(k-1)/k! at x-power k, k = 1 .. n. */
    Expr** coefs = calloc((size_t)n, sizeof(Expr*));
    for (int64_t k = 1; k <= n; k++) {
        Expr* num = mk_power(expr_new_integer(-k), expr_new_integer(k - 1));
        Expr* den = mk_power(mk_fn1("Factorial", expr_new_integer(k)),
                             expr_new_integer(-1));
        coefs[k - 1] = eval_and_free(mk_times(num, den));
    }
    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, (size_t)n);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = expr_copy(x);                /* expansion variable */
    sd[1] = expr_new_integer(0);         /* x0                 */
    sd[2] = coef_list;                   /* coefficients       */
    sd[3] = expr_new_integer(1);         /* nmin (x^1)         */
    sd[4] = expr_new_integer(n + 1);     /* nmax (O-term)      */
    sd[5] = expr_new_integer(1);         /* denominator        */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);
    return series;
}

/* Multiply two truncated power series a[0..D], b[0..D] (coefficients are owned
 * Expr*), returning a freshly allocated array c[0..D] with c_p = Sum a_i b_{p-i}
 * simplified. Inputs are left intact (the caller frees them). */
static Expr** pl_poly_mul(Expr** a, Expr** b, int64_t D) {
    Expr** c = calloc((size_t)(D + 1), sizeof(Expr*));
    for (int64_t p = 0; p <= D; p++) {
        Expr* acc = expr_new_integer(0);
        for (int64_t i = 0; i <= p; i++) {
            Expr* term = mk_times(expr_copy(a[i]), expr_copy(b[p - i]));
            acc = eval_and_free(mk_plus(acc, term));
        }
        c[p] = acc;
    }
    return c;
}

/* Compute the rational branch-point coefficients mu_0..mu_K of
 *   W(z) = Sum_{k>=0} mu_k p^k,   p = Sqrt[2(e z + 1)],   z near -1/e,
 * by reverting  p^2/2 = Sum_{j>=2} (j-1)/j! v^j  with v = Sum_{k>=1} mu_k p^k.
 * Returns an array of K+1 owned Expr* (mu_0 = -1, mu_1 = 1, ...). */
static Expr** pl_branch_mu(int64_t K) {
    Expr** mu = calloc((size_t)(K + 1), sizeof(Expr*));
    mu[0] = expr_new_integer(-1);
    if (K >= 1) mu[1] = expr_new_integer(1);

    for (int64_t i = 2; i <= K; i++) {
        int64_t J = i + 1;                       /* solve at p-power J */
        /* v[0..J] from already-known mu_1..mu_{i-1} (mu_i, ... treated as 0). */
        Expr** v = calloc((size_t)(J + 1), sizeof(Expr*));
        for (int64_t t = 0; t <= J; t++)
            v[t] = (t >= 1 && t <= i - 1) ? expr_copy(mu[t]) : expr_new_integer(0);

        /* acc = [p^J] Sum_{j=2}^{J} c_j v^j,  c_j = (j-1)/j!. */
        Expr* acc = expr_new_integer(0);
        Expr** vpow = calloc((size_t)(J + 1), sizeof(Expr*)); /* v^1 */
        for (int64_t t = 0; t <= J; t++) vpow[t] = expr_copy(v[t]);
        for (int64_t j = 2; j <= J; j++) {
            Expr** nxt = pl_poly_mul(vpow, v, J);            /* v^j */
            for (int64_t t = 0; t <= J; t++) expr_free(vpow[t]);
            free(vpow);
            vpow = nxt;
            Expr* cj = eval_and_free(mk_times(expr_new_integer(j - 1),
                          mk_power(mk_fn1("Factorial", expr_new_integer(j)),
                                   expr_new_integer(-1))));
            Expr* contrib = mk_times(cj, expr_copy(vpow[J]));
            acc = eval_and_free(mk_plus(acc, contrib));
        }
        for (int64_t t = 0; t <= J; t++) expr_free(vpow[t]);
        free(vpow);
        for (int64_t t = 0; t <= J; t++) expr_free(v[t]);
        free(v);

        /* mu_i = -[p^J](...). */
        mu[i] = eval_and_free(mk_times(expr_new_integer(-1), acc));
    }
    return mu;
}

/* Puiseux series of ProductLog[x] at the branch point x = -1/E:
 *   W(x) = Sum_{k>=0} mu_k (2E)^(k/2) (x + 1/E)^(k/2)
 *        = -1 + Sqrt[2E] Sqrt[x+1/E] - 2/3 E (x+1/E) + ...
 * Half-integer powers (denominator 2). The O-term convention here keeps powers
 * through (x+1/E)^n (i.e. numerator 2n); it is mathematically a valid degree-n
 * truncation and need not match Mathematica's term count exactly. Principal
 * branch only. */
static Expr* try_series_productlog_at_branchpoint(Expr* f, Expr* x, int64_t n) {
    if (n < 0) n = 0;
    if (!has_symbol_head(f, "ProductLog") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    int64_t K = 2 * n;                          /* highest half-integer numerator */
    if (K < 1) K = 1;
    Expr** mu = pl_branch_mu(K);

    /* coef numerator p -> mu_p (2E)^(p/2) at (x+1/E)^(p/2). */
    size_t ncoef = (size_t)(K + 1);
    Expr** coefs = calloc(ncoef, sizeof(Expr*));
    for (int64_t p = 0; p <= K; p++) {
        Expr* two_e = mk_times(expr_new_integer(2), mk_symbol("E"));
        Expr* fac   = mk_power(two_e, make_rational(p, 2));   /* (2E)^(p/2) */
        coefs[(size_t)p] = eval_and_free(mk_times(expr_copy(mu[p]), fac));
    }
    for (int64_t p = 0; p <= K; p++) expr_free(mu[p]);
    free(mu);

    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, ncoef);
    free(coefs);

    /* x0 = -1/E; the printer forms powers of (x - x0) = x + 1/E. */
    Expr* x0 = mk_times(expr_new_integer(-1),
                        mk_power(mk_symbol("E"), expr_new_integer(-1)));

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = expr_copy(x);                /* expansion variable x       */
    sd[1] = eval_and_free(x0);           /* x0 = -1/E                  */
    sd[2] = coef_list;
    sd[3] = expr_new_integer(0);         /* nmin (numerator)           */
    sd[4] = expr_new_integer(K + 1);     /* nmax (O-term numerator)    */
    sd[5] = expr_new_integer(2);         /* denominator (half powers)  */
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);
    return series;
}

/* Unsigned Stirling numbers of the first kind c1(m, k) (cycle counts), small m. */
static int64_t pl_stirling1u(int64_t m, int64_t k) {
    if (k < 0 || k > m) return 0;
    if (m == 0) return (k == 0) ? 1 : 0;
    /* c1(m,k) = c1(m-1,k-1) + (m-1) c1(m-1,k). */
    return pl_stirling1u(m - 1, k - 1) + (m - 1) * pl_stirling1u(m - 1, k);
}

/* Asymptotic (nested-logarithm) expansion of ProductLog[x] at x = Infinity:
 *   W(x) ~ L1 - L2 + Sum_{k>=0,m>=1} ((-1)^k/m!) c1(k+m, k+1) L2^m / L1^(k+m),
 *   L1 = Log[x],  L2 = Log[Log[x]].
 * This is the coefficient of x^0; it is not a power series in 1/x, so it is
 * emitted as the single x^0 coefficient of a SeriesData[1/x, ...] with an
 * O[1/x]^1 term (matching Mathematica's order-0 output, which keeps 1/L1 powers
 * through 2). Higher 1/x corrections are not produced. */
static Expr* try_series_productlog_at_infinity(Expr* f, Expr* x, int64_t n) {
    (void)n;
    if (!has_symbol_head(f, "ProductLog") || f->data.function.arg_count != 1)
        return NULL;
    if (!expr_eq(f->data.function.args[0], x)) return NULL;

    Expr* L1 = mk_fn1("Log", expr_copy(x));
    Expr* L2 = mk_fn1("Log", mk_fn1("Log", expr_copy(x)));

    /* block = L1 - L2 + double sum (k+m from 1 to DEPTH). */
    const int64_t DEPTH = 2;            /* max power of 1/L1 (matches WL order 0) */
    Expr* block = mk_plus(expr_copy(L1),
                          mk_times(expr_new_integer(-1), expr_copy(L2)));
    for (int64_t d = 1; d <= DEPTH; d++) {           /* d = k + m = 1/L1 power */
        for (int64_t m = 1; m <= d; m++) {
            int64_t k = d - m;
            int64_t s1 = pl_stirling1u(k + m, k + 1);
            if (s1 == 0) continue;
            /* coeff = (-1)^k c1(k+m,k+1) / m!  (a rational). */
            Expr* rat = eval_and_free(mk_times(
                expr_new_integer(((k % 2) == 0) ? s1 : -s1),
                mk_power(mk_fn1("Factorial", expr_new_integer(m)),
                         expr_new_integer(-1))));
            Expr* term = mk_times(rat,
                mk_times(mk_power(expr_copy(L2), expr_new_integer(m)),
                         mk_power(expr_copy(L1), expr_new_integer(-d))));
            block = mk_plus(block, term);
        }
    }
    expr_free(L1);
    expr_free(L2);
    block = eval_and_free(block);

    Expr** coefs = calloc(1, sizeof(Expr*));
    coefs[0] = block;                                /* coefficient of (1/x)^0 */
    Expr* coef_list = expr_new_function(mk_symbol("List"), coefs, 1);
    free(coefs);

    Expr** sd = calloc(6, sizeof(Expr*));
    sd[0] = mk_power(expr_copy(x), expr_new_integer(-1));  /* expansion var 1/x */
    sd[1] = expr_new_integer(0);
    sd[2] = coef_list;
    sd[3] = expr_new_integer(0);         /* nmin (x^0)   */
    sd[4] = expr_new_integer(1);         /* nmax -> O[1/x]^1 */
    sd[5] = expr_new_integer(1);
    Expr* series = expr_new_function(mk_symbol("SeriesData"), sd, 6);
    free(sd);
    return series;
}

/* Expand f around x=x0 to order n and return SeriesData expression. The
 * borrowed `assume` context (NULL == legacy path) drives the sign of the
 * expansion variable (Log-branch selection at x = 0), the non-analytic
 * kernels (Abs/Sign/... of x), and the final-coefficient cleanup. */
/* True iff e is the canonical form of -Infinity, Times[-1, Infinity] (a negative
 * numeric coefficient times the Infinity symbol). Mirrors limit.c:is_neg_infinity
 * so -Infinity expansion routes through the reflection path below. */
static bool series_is_neg_infinity(Expr* e) {
    if (!has_symbol_head(e, "Times") || e->data.function.arg_count != 2) return false;
    Expr* a = e->data.function.args[0];
    Expr* b = e->data.function.args[1];
    bool a_inf = (a->type == EXPR_SYMBOL && a->data.symbol.name == SYM_Infinity);
    bool b_inf = (b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_Infinity);
    if (!a_inf && !b_inf) return false;
    Expr* other = a_inf ? b : a;
    if (other->type == EXPR_INTEGER && other->data.integer < 0) return true;
    if (other->type == EXPR_REAL && other->data.real < 0.0) return true;
    return false;
}

/* Log[Y] split as Log[c] + p Log[w] for Y = c w^p (c a positive real number,
 * p rational with 0 < p <= 1; either part may be absent), or NULL when Y has
 * another shape. The split is exact on the principal branch: Log[c u] =
 * Log[c] + Log[u] for c > 0, and Arg[w^p] = p Arg[w] lies in (-Pi, Pi] for
 * 0 < p <= 1. Owned result, Y borrowed. */
static Expr* bk_log_split(const Expr* Y) {
    const Expr* c = NULL;
    const Expr* f = Y;
    if (Y->type == EXPR_FUNCTION && Y->data.function.head->type == EXPR_SYMBOL &&
        Y->data.function.head->data.symbol.name == SYM_Times) {
        if (Y->data.function.arg_count != 2) return NULL;
        c = Y->data.function.args[0];
        f = Y->data.function.args[1];
        if (so_real_number_sign((Expr*)c) <= 0) return NULL;
    }
    Expr* w = NULL; int64_t pn = 1, pd = 1;
    if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
        f->data.function.head->data.symbol.name == SYM_Power && f->data.function.arg_count == 2) {
        const Expr* pe = f->data.function.args[1];
        if (pe->type == EXPR_INTEGER) { pn = pe->data.integer; pd = 1; }
        else if (!is_rational((Expr*)pe, &pn, &pd)) return NULL;
        if (!(pn > 0 && pn <= pd)) return NULL;          /* 0 < p <= 1 */
        w = f->data.function.args[0];
    } else {
        if (!c) return NULL;                              /* nothing to split */
        w = (Expr*)f;
    }
    Expr* lw = mk_times(make_rational(pn, pd), mk_fn1("Log", expr_copy(w)));
    Expr* r = c ? mk_plus(mk_fn1("Log", expr_copy((Expr*)c)), lw) : lw;
    return eval_and_free(r);
}

/* Find the first MeijerG (or BesselK, via K_nu(y) = (1/2) G^{2,0}_{0,2}(y^2/4 |
 * nu/2, -nu/2)) node of f that expands at the point -- at the origin its
 * argument must vanish there (p <= q), at +Infinity it must be the variable
 * itself (p >= q) -- and return its truncated Slater expansion (owned; *node
 * receives the borrowed node). BesselK[<integer>, x] itself is left to the
 * dedicated DLMF 10.31.1 hook. NULL when there is none. */
static Expr* meijerg_series_find(const Expr* f, Expr* x, bool at0, const Expr** node, int64_t order) {
    if (!f || f->type != EXPR_FUNCTION) return NULL;
    size_t na = f->data.function.arg_count;
    Expr* mg = NULL; Expr* scale = NULL; Expr* zarg = NULL; Expr* bk_u = NULL;
    if (has_symbol_head((Expr*)f, "MeijerG") && (na == 3 || na == 4) &&
        expr_free_of(f->data.function.args[0], x) && expr_free_of(f->data.function.args[1], x) &&
        (na == 3 || expr_free_of(f->data.function.args[3], x))) {
        zarg = f->data.function.args[2];
        if (at0 ? !expr_free_of(zarg, x) : expr_eq(zarg, x)) mg = expr_copy((Expr*)f);
    } else if (at0 && has_symbol_head((Expr*)f, "BesselK") && na == 2 &&
               expr_free_of(f->data.function.args[0], x) &&
               !expr_free_of(f->data.function.args[1], x) &&
               !(f->data.function.args[0]->type == EXPR_INTEGER &&
                 expr_eq(f->data.function.args[1], x))) {
        Expr* Y = f->data.function.args[1];
        Expr* nu = f->data.function.args[0];
        Expr* bl = mk_fn2("List",
                          mk_fn2("List", eval_and_free(mk_times(make_rational(1, 2), expr_copy(nu))),
                                         eval_and_free(mk_times(make_rational(-1, 2), expr_copy(nu)))),
                          mk_fn(mk_symbol("List"), NULL, 0));
        Expr* al = mk_fn2("List", mk_fn(mk_symbol("List"), NULL, 0), mk_fn(mk_symbol("List"), NULL, 0));
        /* The Slater expansion is in powers and a Log of w = Y^2/4.  Built on
         * Y itself it holds Sqrt[Y^2] and Log[Y^2], which equal Y and 2 Log[Y]
         * only for Re Y > 0: BesselK[1, 2 x] at x < 0 came out with the wrong
         * sign, BesselK[0, -I x] with the conjugate branch.  So expand in a
         * placeholder u > 0, where w^s = (u/2)^(2s) and Log[w] = 2 Log[u/2]
         * hold, and put Y back afterwards: the result is then the series of
         * K_nu(Y) in principal powers and Log of Y, which is K_nu's principal
         * branch on the whole cut plane |arg Y| < Pi (analytic continuation of
         * the u-series), the value on the cut taken from above. */
        bk_u = mk_symbol("$SeriesBesselKVar$");
        Expr* w = eval_and_free(mk_times(make_rational(1, 4), mk_power(expr_copy(bk_u), expr_new_integer(2))));
        Expr* margs[3] = { al, bl, w };
        mg = mk_fn(mk_symbol("MeijerG"), margs, 3);      /* NOT evaluated: it would reduce back */
        scale = make_rational(1, 2);
        zarg = Y;
    }
    if (mg && at0) {
        /* The argument must vanish at the origin. */
        Expr* zero = expr_new_integer(0);
        Expr* z0 = eval_and_free(replace_all_of(zarg, x, zero));
        bool vanishes = is_lit_zero(z0);
        expr_free(z0); expr_free(zero);
        if (!vanishes) { expr_free(mg); expr_free(scale); mg = NULL; scale = NULL; }
    }
    if (mg) {
        Expr* E = meijerg_series_terms(mg, !at0, order);
        expr_free(mg);
        if (E && bk_u) {
            /* u > 0: (u^2/4)^s -> (u/2)^(2s), Log[u^2/4] -> 2 Log[u] - 2 Log[2];
             * then u -> Y (see above). */
            Expr* pe = eval_and_free(mk_fn1("PowerExpand", E));
            E = eval_and_free(replace_all_of(pe, bk_u, zarg));
            expr_free(pe);
            /* The substituted Slater sum holds Log[Y] inside products such as
             * 2 (-2 Log[2] + 2 Log[Y/2]); once the series machinery splits
             * Log[Y] of a monomial Y = 2 Sqrt[z] into Log[2] + Log[z]/2 those
             * products no longer collect (the coefficient of Sqrt[z] in
             * Series[2 z^(a+1/2) BesselK[1, 2 Sqrt[z]], {z, 0, 1}] came out as
             * -1 + 2 EulerGamma + 2 Log[2] + 2 (-2 Log[2] + ...) - ... instead
             * of -1 + 2 EulerGamma + Log[z]).  So split Log[Y] here, where it
             * is exact on the principal branch -- Y = c w^p with c > 0 and
             * 0 < p <= 1: Log[c w^p] = Log[c] + p Log[w] (Arg[w^p] = p Arg[w]
             * stays in (-Pi, Pi]) -- and distribute the finite sum so Plus
             * collects the pieces. */
            Expr* lsplit = bk_log_split(zarg);
            if (lsplit) {
                Expr* logY = mk_fn1("Log", expr_copy(zarg));
                Expr* logY_e = eval_and_free(expr_copy(logY));
                Expr* t = replace_all_of(E, logY_e, lsplit);
                expr_free(E); expr_free(logY); expr_free(logY_e); expr_free(lsplit);
                E = eval_and_free(t);
            }
            E = eval_and_free(mk_fn1("Expand", E));
        }
        if (bk_u) { expr_free(bk_u); bk_u = NULL; }
        if (E) {
            *node = f;
            return scale ? eval_and_free(mk_times(scale, E)) : E;
        }
        expr_free(scale);
    }
    if (bk_u) expr_free(bk_u);
    for (size_t i = 0; i < na; i++) {
        Expr* r = meijerg_series_find(f->data.function.args[i], x, at0, node, order);
        if (r) return r;
    }
    return NULL;
}

static Expr* series_subst_structural(const Expr* e, const Expr* from, const Expr* to);
static Expr* do_series_single(Expr* f, Expr* x, Expr* x0, int64_t n, bool leading_only,
                              const AssumeCtx* assume);
static Expr* do_series_single_dense(Expr* f, Expr* x, Expr* x0, int64_t n, bool leading_only,
                                    const AssumeCtx* assume);

/* ----------------------------------------------------------------------------
 * Remapping an expansion about +Infinity to another variable
 *
 * An at-Infinity result G is a sum/product of prefactors in the variable u
 * (E^u, Cos[Pi/4 - u], ...) and SeriesData nodes in 1/u whose coefficients are
 * constants (or Logs of u).  series_inf_remap rewrites it for the substitution
 * u -> s c x, c > 0 a constant and s = +1 or -1, in the canonical form of an
 * expansion in x: prefactors and coefficients get u -> s c x, and every
 * SeriesData is re-expressed in the variable 1/x with the factor between the
 * two monomials folded into its coefficients:
 *
 *   s = +1:  (1/(c x))^(k/d)  = c^(-k/d) (1/x)^(k/d)             (c > 0)
 *   s = -1:  (-1/(c x))^(k/d) = c^(-k/d) (-1)^(-k/d) (1/x)^(k/d)
 *
 * the second on the direction of approach, x < 0, where -1/(c x) > 0 and
 * (1/x)^(k/d) has phase e^(i Pi k/d).  A plain structural substitution would
 * leave a SeriesData in 1/(2 x) or -1/x instead, whose "constant" coefficients
 * then absorb the prefactors (E^(2 x) and Cos[Pi/4 + x] ended up inside the
 * coefficient list, so D of the result was wrong).  A SeriesData in any other
 * variable is substituted structurally.  Returns an owned, unevaluated tree.
 * -------------------------------------------------------------------------- */
static Expr* series_inf_remap_rec(const Expr* G, const Expr* u, const Expr* target,
                                  Expr* x, Expr* c, int s) {
    if (G->type == EXPR_SYMBOL && expr_eq(G, u)) return expr_copy((Expr*)target);
    if (G->type != EXPR_FUNCTION) return expr_copy((Expr*)G);
    size_t na = G->data.function.arg_count;
    if (is_series_data(G) && na == 6) {
        Expr* var = G->data.function.args[0];
        Expr* cl  = G->data.function.args[2];
        Expr* e3 = G->data.function.args[3];
        Expr* e5 = G->data.function.args[5];
        bool recip_u = has_symbol_head(var, "Power") && var->data.function.arg_count == 2 &&
                       expr_eq(var->data.function.args[0], u) &&
                       var->data.function.args[1]->type == EXPR_INTEGER &&
                       var->data.function.args[1]->data.integer == -1;
        if (recip_u && is_lit_zero(G->data.function.args[1]) && has_symbol_head(cl, "List") &&
            e3->type == EXPR_INTEGER && e5->type == EXPR_INTEGER && e5->data.integer > 0) {
            int64_t nmin = e3->data.integer, den = e5->data.integer;
            size_t k = cl->data.function.arg_count;
            Expr** nc = malloc(sizeof(Expr*) * (k ? k : 1));
            bool unit = c->type == EXPR_INTEGER && c->data.integer == 1;
            for (size_t i = 0; i < k; i++) {
                Expr* ci = series_inf_remap_rec(cl->data.function.args[i], u, target, x, c, s);
                int64_t e = nmin + (int64_t)i;
                if (e != 0 && !is_lit_zero(ci)) {
                    if (!unit)
                        ci = mk_times(ci, mk_power(expr_copy(c), make_rational(-e, den)));
                    if (s < 0)
                        ci = mk_times(ci, mk_power(expr_new_integer(-1), make_rational(-e, den)));
                }
                nc[i] = simp(ci);
            }
            Expr* list = expr_new_function(mk_symbol("List"), nc, k);
            free(nc);
            Expr* sargs[6] = { mk_power(expr_copy(x), expr_new_integer(-1)), expr_new_integer(0),
                               list, expr_copy(e3), expr_copy(G->data.function.args[4]),
                               expr_copy(e5) };
            return mk_fn(mk_symbol("SeriesData"), sargs, 6);
        }
    }
    Expr* h = series_inf_remap_rec(G->data.function.head, u, target, x, c, s);
    Expr** args = malloc(sizeof(Expr*) * (na ? na : 1));
    for (size_t i = 0; i < na; i++)
        args[i] = series_inf_remap_rec(G->data.function.args[i], u, target, x, c, s);
    Expr* r = expr_new_function(h, args, na);
    free(args);
    return r;
}

static Expr* series_inf_remap(const Expr* G, const Expr* u, Expr* x, Expr* c, int s) {
    Expr* target = simp(mk_times(expr_new_integer(s), mk_times(expr_copy(c), expr_copy(x))));
    Expr* r = eval_and_free(series_inf_remap_rec(G, u, target, x, c, s));
    expr_free(target);
    return r;
}

/* True when e has an Abs / Sign / Re / Im / Arg / Conjugate node whose
 * argument depends on x (a function that is not analytic in x). */
static bool series_has_nonanalytic_head(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL && e->data.function.arg_count == 1) {
        const char* nm = e->data.function.head->data.symbol.name;
        if ((strcmp(nm, "Abs") == 0 || strcmp(nm, "Sign") == 0 || strcmp(nm, "Re") == 0 ||
             strcmp(nm, "Im") == 0 || strcmp(nm, "Arg") == 0 || strcmp(nm, "Conjugate") == 0) &&
            !expr_free_of(e->data.function.args[0], (Expr*)x))
            return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (series_has_nonanalytic_head(e->data.function.args[i], x)) return true;
    return false;
}

/* Heads with a dedicated expansion at +Infinity (the try_series_*_at_infinity
 * family and the scaled-argument handling): a constant multiple or a constant
 * shift of one of them is expanded through it (series_inf_split), because the
 * generic x -> 1/u path cannot expand any of them. */
static bool series_inf_special_head(const Expr* g) {
    static const char* const heads[] = {
        "ExpIntegralEi", "ExpIntegralE", "SinIntegral", "CosIntegral", "SinhIntegral",
        "CoshIntegral", "FresnelS", "FresnelC", "Erf", "Erfc", "Erfi", "LogGamma",
        "PolyGamma", "HarmonicNumber", "Zeta", "AiryAi", "AiryBi", "AiryAiPrime",
        "AiryBiPrime", "BesselJ", "BesselY", "BesselK", "BesselI", "HermiteH", "ArcTan",
        "ProductLog", "Tanh", "ArcSinh", "ArcCosh", NULL };
    if (!g || g->type != EXPR_FUNCTION || g->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* name = g->data.function.head->data.symbol.name;
    for (size_t i = 0; heads[i]; i++)
        if (strcmp(name, heads[i]) == 0) return true;
    return false;
}

/* Expansion at +Infinity of a linear combination  k0 + Sum_j k_j g_j  (k free of
 * x, each g_j a special head of series_inf_special_head) as the same
 * combination of the expansions of the g_j.  -Erf[x] (which is what Erf[x] at
 * -Infinity reflects to), 1 - Erf[x], 2 ArcTan[x] were all left unevaluated:
 * the dedicated expansions match only the bare head, and the generic path
 * cannot expand the head at all.  NULL unless every x-dependent term has that
 * shape and expands.  In the leading-term form only a single x-dependent term
 * is accepted, since leading terms of a sum can cancel. */
static Expr* series_inf_split(Expr* f, Expr* x, int64_t n, bool leading_only,
                              const AssumeCtx* assume) {
    Expr* const* terms = &f;
    size_t nt = 1;
    if (has_symbol_head(f, "Plus")) { terms = f->data.function.args; nt = f->data.function.arg_count; }
    /* Structural pass first: no expansion is attempted unless every term fits. */
    size_t ndep = 0;
    for (size_t i = 0; i < nt; i++) {
        Expr* t = terms[i];
        if (expr_free_of(t, x)) continue;
        Expr* g = t;
        if (has_symbol_head(t, "Times")) {
            g = NULL;
            for (size_t j = 0; j < t->data.function.arg_count; j++) {
                Expr* fa = t->data.function.args[j];
                if (expr_free_of(fa, x)) continue;
                if (g) return NULL;           /* two x-dependent factors */
                g = fa;
            }
        }
        if (!series_inf_special_head(g)) return NULL;
        ndep++;
    }
    if (ndep == 0 || (leading_only && ndep > 1)) return NULL;
    /* A bare special head reaching here was already declined by its own
     * expansion: nothing to split. */
    if (nt == 1 && !has_symbol_head(f, "Times")) return NULL;
    Expr** out = calloc(nt, sizeof(Expr*));
    Expr* inf = mk_symbol("Infinity");
    bool ok = true;
    for (size_t i = 0; i < nt && ok; i++) {
        Expr* t = terms[i];
        if (expr_free_of(t, x)) { out[i] = expr_copy(t); continue; }
        Expr* k = NULL; Expr* g = t;
        if (has_symbol_head(t, "Times")) {
            size_t na = t->data.function.arg_count, nk = 0;
            Expr** ks = calloc(na, sizeof(Expr*));
            for (size_t j = 0; j < na; j++) {
                Expr* fa = t->data.function.args[j];
                if (expr_free_of(fa, x)) ks[nk++] = expr_copy(fa); else g = fa;
            }
            k = expr_new_function(mk_symbol("Times"), ks, nk);
            free(ks);
        }
        Expr* gs = do_series_single(g, x, inf, n, leading_only, assume);
        if (!gs) { if (k) expr_free(k); ok = false; break; }
        out[i] = k ? mk_times(k, gs) : gs;
    }
    expr_free(inf);
    Expr* r = NULL;
    if (ok) r = eval_and_free(expr_new_function(mk_symbol("Plus"), out, nt));
    else for (size_t i = 0; i < nt; i++) if (out[i]) expr_free(out[i]);
    free(out);
    return r;
}

/* Split arg = k x + a with k, a free of x; false when arg is not linear in x. */
static bool series_linear_parts(Expr* arg, Expr* x, Expr** k_out, Expr** a_out) {
    Expr* zero = expr_new_integer(0);
    Expr* a = replace_all_of(arg, x, zero);
    expr_free(zero);
    Expr* k = simp(mk_times(mk_plus(expr_copy(arg), mk_times(expr_new_integer(-1), expr_copy(a))),
                            mk_power(expr_copy(x), expr_new_integer(-1))));
    if (!expr_free_of(a, x) || !expr_free_of(k, x)) { expr_free(a); expr_free(k); return false; }
    *k_out = k; *a_out = a;
    return true;
}

static bool series_gamma_family(const Expr* g) {
    return has_symbol_head((Expr*)g, "Gamma") || has_symbol_head((Expr*)g, "Factorial") ||
           has_symbol_head((Expr*)g, "Pochhammer") || has_symbol_head((Expr*)g, "Binomial");
}

/* Accumulators of the Stirling expansion of a Gamma product (see below). */
typedef struct {
    Expr* A;       /* coefficient of x (Log[x] - 1)                         */
    Expr* C;       /* exponent of x                                         */
    Expr* K;       /* constant factor                                       */
    Expr* Kpos;    /* constant factor built from 2 Pi and the k_i only (> 0) */
    Expr* P;       /* x Log[P] in the exponent                              */
    Expr** t;      /* t[m], m = 1..M: coefficient of x^-m in the exponent   */
    int64_t M;
} SeriesGammaAcc;

static void sga_mul(Expr** acc, Expr* f) { *acc = simp(mk_times(*acc, f)); }
static void sga_add(Expr** acc, Expr* f) { *acc = simp(mk_plus(*acc, f)); }

/* Fold Gamma[arg]^e into acc: false unless arg = k x + a with k a positive
 * rational number (k x -> +Infinity) or arg free of x (a constant factor). */
static bool sga_gamma(SeriesGammaAcc* acc, Expr* arg, Expr* e, Expr* x) {
    if (expr_free_of(arg, x)) {
        sga_mul(&acc->K, mk_power(mk_fn1("Gamma", expr_copy(arg)), expr_copy(e)));
        return true;
    }
    Expr *k, *a;
    if (!series_linear_parts(arg, x, &k, &a)) return false;
    int64_t kp, kq;
    bool krat = (k->type == EXPR_INTEGER) || is_rational(k, &kp, &kq);
    if (!krat || so_real_number_sign(k) <= 0) { expr_free(k); expr_free(a); return false; }
    /* LogGamma(k x + a) ~ (k x + a - 1/2)(Log k + Log x) - k x + Log(2 Pi)/2
     *                     + Sum_m (-1)^(m+1) B_(m+1)(a) / (m (m+1)) (k x)^-m. */
    Expr* amh = simp(mk_plus(expr_copy(a), make_rational(-1, 2)));
    sga_add(&acc->A, mk_times(expr_copy(e), expr_copy(k)));
    sga_add(&acc->C, mk_times(expr_copy(e), expr_copy(amh)));
    sga_mul(&acc->Kpos, mk_power(expr_copy(k), mk_times(expr_copy(e), expr_copy(amh))));
    sga_mul(&acc->Kpos, mk_power(mk_times(expr_new_integer(2), mk_symbol("Pi")),
                                 mk_times(make_rational(1, 2), expr_copy(e))));
    sga_mul(&acc->P, mk_power(expr_copy(k), mk_times(expr_copy(e), expr_copy(k))));
    for (int64_t m = 1; m <= acc->M; m++) {
        Expr* bm = eval_and_free(expr_new_function(mk_symbol("BernoulliB"),
                       (Expr*[]){ expr_new_integer(m + 1), expr_copy(a) }, 2));
        Expr* term = mk_times(make_rational((m & 1) ? 1 : -1, m * (m + 1)),
                     mk_times(bm, mk_times(expr_copy(e),
                              mk_power(expr_copy(k), expr_new_integer(-m)))));
        sga_add(&acc->t[m], term);
    }
    expr_free(amh); expr_free(k); expr_free(a);
    return true;
}

/* Fold one factor b^e of the product into acc (see try_series_gamma_at_infinity). */
static bool sga_factor(SeriesGammaAcc* acc, Expr* fac, Expr* x) {
    if (expr_free_of(fac, x)) { sga_mul(&acc->K, expr_copy(fac)); return true; }
    Expr* b = fac; Expr* e = NULL;
    if (has_symbol_head(fac, "Power") && fac->data.function.arg_count == 2) {
        b = fac->data.function.args[0];
        Expr* ex = fac->data.function.args[1];
        if (expr_free_of(b, x)) {
            /* b^(p x + q): x Log[b^p] in the exponent, b^q constant. */
            Expr *p, *q;
            if (!series_linear_parts(ex, x, &p, &q)) return false;
            sga_mul(&acc->P, mk_power(expr_copy(b), p));
            sga_mul(&acc->K, mk_power(expr_copy(b), q));
            return true;
        }
        if (!expr_free_of(ex, x)) return false;
        e = ex;
    }
    Expr* one = expr_new_integer(1);
    Expr* ee = e ? e : one;
    bool ok = false;
    if (expr_eq(b, x)) {
        sga_add(&acc->C, expr_copy(ee));
        ok = true;
    } else if (has_symbol_head(b, "Gamma") && b->data.function.arg_count == 1) {
        ok = sga_gamma(acc, b->data.function.args[0], ee, x);
    } else if (has_symbol_head(b, "Factorial") && b->data.function.arg_count == 1) {
        Expr* arg = simp(mk_plus(expr_copy(b->data.function.args[0]), expr_new_integer(1)));
        ok = sga_gamma(acc, arg, ee, x);
        expr_free(arg);
    } else if (has_symbol_head(b, "Pochhammer") && b->data.function.arg_count == 2 &&
               expr_free_of(b->data.function.args[0], x)) {
        /* Pochhammer[a, z] = Gamma[a + z] / Gamma[a]. */
        Expr* a0 = b->data.function.args[0];
        Expr* arg = simp(mk_plus(expr_copy(a0), expr_copy(b->data.function.args[1])));
        ok = sga_gamma(acc, arg, ee, x);
        expr_free(arg);
        if (ok) sga_mul(&acc->K, mk_power(mk_fn1("Gamma", expr_copy(a0)),
                                          mk_times(expr_new_integer(-1), expr_copy(ee))));
    } else if (has_symbol_head(b, "Binomial") && b->data.function.arg_count == 2) {
        /* Binomial[p, q] = Gamma[p + 1] / (Gamma[q + 1] Gamma[p - q + 1]). */
        Expr* p = b->data.function.args[0];
        Expr* q = b->data.function.args[1];
        Expr* g1 = simp(mk_plus(expr_copy(p), expr_new_integer(1)));
        Expr* g2 = simp(mk_plus(expr_copy(q), expr_new_integer(1)));
        Expr* g3 = simp(mk_plus(mk_plus(expr_copy(p), mk_times(expr_new_integer(-1), expr_copy(q))),
                                expr_new_integer(1)));
        Expr* me = simp(mk_times(expr_new_integer(-1), expr_copy(ee)));
        ok = sga_gamma(acc, g1, ee, x) && sga_gamma(acc, g2, me, x) && sga_gamma(acc, g3, me, x);
        expr_free(g1); expr_free(g2); expr_free(g3); expr_free(me);
    }
    expr_free(one);
    return ok;
}

/* Stirling expansion at x = +Infinity of a product of Gamma-type factors:
 *
 *   f = K x^r b^(p x + q) Prod_i Gamma(k_i x + a_i)^(e_i)
 *
 * (Factorial, Pochhammer and Binomial rewritten through Gamma; k_i positive
 * rationals; K, r, b, p, q, a_i, e_i free of x).  Summing DLMF 5.11.8,
 *
 *   LogGamma(k x + a) ~ (k x + a - 1/2) Log(k x) - k x + Log(2 Pi)/2
 *                       + Sum_(m>=1) (-1)^(m+1) B_(m+1)(a) / (m (m+1) (k x)^m),
 *
 * over the factors gives Log f = A x (Log x - 1) + x Log P + C Log x + Log K'
 * + Sum_m t_m x^-m, so
 *
 *   f ~ E^(A x (Log x - 1) + x Log P) * Series[K' x^C E^(Sum t_m x^-m)],
 *
 * where the growth stays an outer factor (as for ExpIntegralEi) and the
 * second factor is an ordinary series in powers of x^-1 (x^C a Puiseux shift,
 * or a peeled prefactor for symbolic C) that the generic path expands.  A
 * ratio with A = 0 and P = 1 (Gamma[x + 1/2]/Gamma[x], Binomial[2x, x] 4^-x)
 * is a plain power series.  NULL unless f has at least one Gamma-type factor
 * in x and every factor has this shape. */
static Expr* try_series_gamma_at_infinity(Expr* f, Expr* x, int64_t n, bool leading_only,
                                          const AssumeCtx* assume) {
    Expr* const* fa = &f;
    size_t nf = 1;
    if (has_symbol_head(f, "Times")) { fa = f->data.function.args; nf = f->data.function.arg_count; }
    bool any = false;
    for (size_t i = 0; i < nf && !any; i++) {
        Expr* b = fa[i];
        if (has_symbol_head(b, "Power") && b->data.function.arg_count == 2) b = b->data.function.args[0];
        any = series_gamma_family(b) && !expr_free_of(b, x);
    }
    if (!any) return NULL;
    if (n < 0) n = 0;

    /* Two passes: the first (no exponent tail) finds C, which fixes how many
     * tail terms are needed -- after the x^C shift the series must reach
     * x^-n, so the exponent needs t_m up to m = n + C (rounded up); for a
     * symbolic C the x^C is peeled as a prefactor and m = n suffices. */
    SeriesGammaAcc acc;
    acc.t = NULL;
    bool ok = true;
    for (int pass = 0; pass < 2 && ok; pass++) {
        int64_t M = 0;
        if (pass == 1) {
            int64_t cp = 0, cq = 1;
            if (acc.C->type == EXPR_INTEGER) { cp = acc.C->data.integer; cq = 1; }
            else if (!is_rational(acc.C, &cp, &cq)) { cp = 0; cq = 1; }
            int64_t cc = cp >= 0 ? (cp + cq - 1) / cq : -((-cp) / cq);   /* ceil(C) */
            if (cc > INT32_MAX || cc < -INT32_MAX) { ok = false; break; }
            M = n + cc + 1;
            if (M < 1) M = 1;
            expr_free(acc.A); expr_free(acc.C); expr_free(acc.K); expr_free(acc.P);
            expr_free(acc.Kpos);
        }
        acc.A = expr_new_integer(0);
        acc.C = expr_new_integer(0);
        acc.K = expr_new_integer(1);
        acc.Kpos = expr_new_integer(1);
        acc.P = expr_new_integer(1);
        acc.M = M;
        if (pass == 1) {
            acc.t = calloc((size_t)M + 1, sizeof(Expr*));
            for (int64_t m = 0; m <= M; m++) acc.t[m] = expr_new_integer(0);
        }
        for (size_t i = 0; i < nf && ok; i++) ok = sga_factor(&acc, fa[i], x);
    }

    Expr* out = NULL;
    if (ok && expr_free_of(acc.C, x)) {
        Expr** tt = calloc((size_t)acc.M, sizeof(Expr*));
        for (int64_t m = 1; m <= acc.M; m++)
            tt[m - 1] = mk_times(expr_copy(acc.t[m]), mk_power(expr_copy(x), expr_new_integer(-m)));
        Expr* tail = expr_new_function(mk_symbol("Plus"), tt, (size_t)acc.M);
        free(tt);
        /* Kpos is a product of powers of positive reals, so PowerExpand is
         * exact on it; take it when it is smaller (Sqrt[2]/Sqrt[2 Pi] becomes
         * 1/Sqrt[Pi], while Sqrt[2 Pi] stays as it is). */
        Expr* kp = eval_and_free(mk_fn1("PowerExpand", expr_copy(acc.Kpos)));
        if (leaf_count_internal(kp, true) < leaf_count_internal(acc.Kpos, true)) {
            sga_mul(&acc.K, kp);
        } else {
            expr_free(kp);
            sga_mul(&acc.K, expr_copy(acc.Kpos));
        }
        Expr* g = simp(mk_times(expr_copy(acc.K),
                       mk_times(mk_power(expr_copy(x), expr_copy(acc.C)), mk_fn1("Exp", tail))));
        Expr* inf = mk_symbol("Infinity");
        Expr* gs = do_series_single(g, x, inf, n, leading_only, assume);
        expr_free(inf);
        expr_free(g);
        if (gs) {
            Expr* pre = simp(mk_plus(
                mk_times(expr_copy(acc.A),
                         mk_times(expr_copy(x), mk_plus(mk_fn1("Log", expr_copy(x)),
                                                        expr_new_integer(-1)))),
                mk_times(expr_copy(x), mk_fn1("Log", expr_copy(acc.P)))));
            if (is_lit_zero(pre)) { out = gs; expr_free(pre); }
            else out = simp(mk_times(mk_fn1("Exp", pre), gs));
        }
    }
    if (acc.t) {
        for (int64_t m = 0; m <= acc.M; m++) expr_free(acc.t[m]);
        free(acc.t);
    }
    expr_free(acc.A); expr_free(acc.C); expr_free(acc.K); expr_free(acc.P);
    expr_free(acc.Kpos);
    return out;
}

/* ----------------------------------------------------------------------------
 * Large-denominator Puiseux factors
 *
 * A dense grid holds x^(p/q) for a large q only at a cost proportional to q
 * (and not at all once q passes int64 on the common grid), yet such a
 * factor contributes only a shift of every exponent: x^(p/q) g(x) has exactly
 * the terms of g, moved by p/q.  So when the grid is fine (q slots per unit
 * of order past SO_GRID_PEEL_FIRST) or the dense expansion overflows, the
 * factors t^(p/q) of the expansion monomial t (x at 0, x - x0 at a finite x0,
 * 1/x at Infinity, where x^e = t^-e) are peeled off a Times (or a bare Power),
 * the cofactor g is expanded on its own (coarse) grid, and the shift is put
 * back by re-indexing g's SeriesData onto the common denominator D: the list
 * then has (terms of g - 1) * D/den_g + 1 slots, which is small whenever g has
 * few terms -- one for a pure monomial, whatever q is.  The O-term follows the
 * dense convention of the ordinary path (terms of exponent < n + 1/D kept), so
 * the answer is the one a dense grid of unlimited size would give.  When the
 * re-indexed list would be longer than SO_GRID_PEEL_FIRST slots -- nearly all
 * of them zeros -- the peeled power stays a prefactor, x^(p/q) (g + O[x]^m),
 * as for a symbolic exponent (try_factor_power_prefactor): a presentation
 * choice between two complete answers to the same order, not a limit on it.
 * NULL when nothing can be peeled (a fine grid intrinsic to a sum such as
 * x^(1/10^6) + x) or the cofactor does not expand.
 * -------------------------------------------------------------------------- */
static Expr* series_peel_rational_powers(Expr* f, Expr* x, Expr* x0, int64_t n,
                                         bool leading_only, const AssumeCtx* assume) {
    Expr* fe = eval_and_free(expr_copy(f));
    Expr* x0e = eval_and_free(expr_copy(x0));
    bool at_inf = x0e->type == EXPR_SYMBOL && x0e->data.symbol.name == SYM_Infinity;
    Expr* tbase = (at_inf || is_lit_zero(x0e)) ? expr_copy(x)
                : (series_is_neg_infinity(x0e) ? NULL : series_build_xmx0(x, x0e));
    Expr* out = NULL;
    if (!tbase) goto done;
    {
        Expr* const* fa = &fe;
        size_t nf = 1;
        if (has_symbol_head(fe, "Times")) { fa = fe->data.function.args; nf = fe->data.function.arg_count; }
        Expr** rest = calloc(nf, sizeof(Expr*));
        Expr** peeled = calloc(nf, sizeof(Expr*));
        size_t nr = 0, np = 0;
        int64_t P = 0, Q = 1;              /* total exponent in t, P/Q */
        bool ok = true;
        for (size_t i = 0; i < nf; i++) {
            Expr* a = fa[i];
            int64_t p, q;
            if (has_symbol_head(a, "Power") && a->data.function.arg_count == 2 &&
                expr_eq(a->data.function.args[0], tbase) &&
                is_rational(a->data.function.args[1], &p, &q) && q > 1) {
                if (at_inf) p = -p;
                /* P/Q + p/q, exactly or not at all */
                int64_t g = gcd_i64(Q, q), l, np1, np2;
                if (ci_mul_i64(Q / g, q, &l) || ci_mul_i64(P, l / Q, &np1) ||
                    ci_mul_i64(p, l / q, &np2) || ci_add_i64(np1, np2, &P)) { ok = false; break; }
                Q = l;
                int64_t r = gcd_i64(abs_i64(P), Q);
                if (r > 1) { P /= r; Q /= r; }
                peeled[np++] = expr_copy(a);
            } else {
                rest[nr++] = expr_copy(a);
            }
        }
        if (!ok || np == 0 || Q == 1) {
            for (size_t i = 0; i < nr; i++) expr_free(rest[i]);
            for (size_t i = 0; i < np; i++) expr_free(peeled[i]);
            free(rest); free(peeled);
            goto done;
        }
        Expr* body = nr == 0 ? expr_new_integer(1)
                   : nr == 1 ? rest[0]
                   : eval_and_free(expr_new_function(mk_symbol("Times"), rest, nr));
        free(rest);
        Expr* pref = np == 1 ? peeled[0]
                   : expr_new_function(mk_symbol("Times"), peeled, np);
        free(peeled);
        /* The cofactor to the order its shifted terms need: exponents up to n
         * - P/Q (rounded up), so its O-term lands past the target n + 1/D. */
        int64_t nb = n;
        if (!leading_only) {
            int64_t num;          /* ceil(n - P/Q) = -floor((P - n Q)/Q) */
            if (ci_mul_i64(n, Q, &num) || ci_sub_i64(P, num, &num)) { expr_free(body); expr_free(pref); goto done; }
            int64_t fl = num >= 0 ? num / Q : -((-num + Q - 1) / Q);
            nb = -fl;
        }
        Expr* B = NULL;
        if (expr_free_of(body, x)) {
            B = body;                         /* a constant: one term, no O-term */
            body = NULL;
        } else {
            B = do_series_single(body, x, x0e, nb, leading_only, assume);
            expr_free(body);
        }
        if (!B) { expr_free(pref); goto done; }
        /* Re-index onto D = lcm(den_g, Q). */
        bool is_sd = is_series_data(B) && B->data.function.args[3]->type == EXPR_INTEGER &&
                     B->data.function.args[4]->type == EXPR_INTEGER &&
                     B->data.function.args[5]->type == EXPR_INTEGER &&
                     B->data.function.args[5]->data.integer > 0 &&
                     has_symbol_head(B->data.function.args[2], "List");
        bool is_const = expr_free_of(B, x);
        Expr* sd = NULL;
        if (is_sd || is_const) {
            int64_t nmin_b = is_sd ? B->data.function.args[3]->data.integer : 0;
            int64_t den_b = is_sd ? B->data.function.args[5]->data.integer : 1;
            bool has_o = is_sd;
            int64_t nmax_b = is_sd ? B->data.function.args[4]->data.integer : 0;
            Expr* const* cs = is_sd ? B->data.function.args[2]->data.function.args : &B;
            size_t nc = is_sd ? B->data.function.args[2]->data.function.arg_count : 1;
            while (nc > 0 && is_lit_zero(cs[nc - 1])) nc--;
            int64_t g = gcd_i64(den_b, Q), D, K, shift, lo, hi = INT64_MAX, tgt;
            bool fits = !ci_mul_i64(den_b / g, Q, &D);
            if (fits) {
                K = D / den_b;
                fits = !ci_mul_i64(P, D / Q, &shift) && !ci_mul_i64(nmin_b, K, &lo) &&
                       !ci_add_i64(lo, shift, &lo);
            }
            if (fits && has_o)
                fits = !ci_mul_i64(nmax_b, K, &hi) && !ci_add_i64(hi, shift, &hi);
            if (fits && !leading_only) {
                fits = !ci_mul_i64(n, D, &tgt) && !ci_add_i64(tgt, 1, &tgt);
                if (fits && tgt < hi) hi = tgt;
            }
            /* a leading-only constant: the O-term one unit past its term */
            if (fits && hi == INT64_MAX) fits = !ci_add_i64(lo, D, &hi);
            size_t keep = 0;                 /* coefficients below the O-term */
            while (fits && keep < nc) {
                int64_t e;
                if (ci_mul_i64((int64_t)keep, K, &e) || ci_add_i64(lo, e, &e) || e >= hi) break;
                keep++;
            }
            int64_t len = 0;
            if (fits && keep > 0 &&
                (ci_mul_i64((int64_t)(keep - 1), K, &len) || ++len > SO_GRID_PEEL_FIRST)) fits = false;
            if (fits && lo > hi) lo = hi;
            if (fits) {
                Expr** dl = len > 0 ? calloc((size_t)len, sizeof(Expr*)) : NULL;
                for (int64_t j = 0; j < len; j++) dl[j] = NULL;
                for (size_t i = 0; i < keep; i++) dl[(size_t)((int64_t)i * K)] = expr_copy(cs[i]);
                for (int64_t j = 0; j < len; j++) if (!dl[j]) dl[j] = expr_new_integer(0);
                Expr* lst = expr_new_function(mk_symbol("List"), dl, (size_t)len);
                free(dl);
                Expr* sx = is_sd ? expr_copy(B->data.function.args[0])
                                 : (at_inf ? mk_power(expr_copy(x), expr_new_integer(-1)) : expr_copy(x));
                Expr* sx0 = is_sd ? expr_copy(B->data.function.args[1])
                                  : (at_inf ? expr_new_integer(0) : expr_copy(x0e));
                Expr* args[6] = { sx, sx0, lst, expr_new_integer(lo), expr_new_integer(hi),
                                  expr_new_integer(D) };
                sd = mk_fn(mk_symbol("SeriesData"), args, 6);
            }
        }
        if (sd) { out = sd; expr_free(pref); expr_free(B); }
        else    out = mk_times(pref, B);   /* x^(p/q) (g + O[x]^m) */
    }
done:
    expr_free(tbase);
    expr_free(x0e);
    expr_free(fe);
    return out;
}

/* Series of one variable: the dense expansion, under its own dense-grid scope.
 * When the grid overflows (a Puiseux exponent with a large denominator, see
 * SO_OVF_*) whatever the dense pass produced is discarded and the input is
 * expanded with its rational power factors peeled off; failing that the call
 * reports General::nomem (memory) or Series::pgrid (an exponent grid past
 * int64) -- never a crash, never a truncated series. */
/* The largest denominator q of an exponent p/q on a base that involves x: the
 * dense grid needs at least q slots per unit of order.  0 when there is none. */
static int64_t series_max_power_den(const Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    int64_t m = 0;
    if (has_symbol_head((Expr*)e, "Power") && e->data.function.arg_count == 2 &&
        !expr_free_of(e->data.function.args[0], x)) {
        const Expr* ex = e->data.function.args[1];
        if (has_symbol_head((Expr*)ex, "Rational") && ex->data.function.arg_count == 2)
            m = ex->data.function.args[1]->type == EXPR_INTEGER
                    ? ex->data.function.args[1]->data.integer : INT64_MAX;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        int64_t d = series_max_power_den(e->data.function.args[i], x);
        if (d > m) m = d;
    }
    return m;
}

static Expr* do_series_single(Expr* f, Expr* x, Expr* x0, int64_t n, bool leading_only,
                              const AssumeCtx* assume) {
    int saved = so_guard_enter();
    SoMemo* saved_memo = so_memo_push();
    /* A grid known up front to be fine (q slots per unit of order, over the
     * requested order and the Laurent pad, past SO_GRID_PEEL_FIRST) tries the
     * peeled representation FIRST: the dense pass would spend time
     * proportional to q in the preprocessing (Apart of k^(-7/100003) (1 + 1/k)
     * treats k^(1/100003) as a generator of degree 100003, and did not finish
     * in 20 s), while the peel expands the cofactor on its own coarse grid.
     * When the peel cannot apply, the dense pass runs after all: a fine grid
     * is expensive, not forbidden. */
    int64_t q = series_max_power_den(f, x), need;
    bool fine = q > 1 && (ci_mul_i64(q, (n < 0 ? 0 : n) + 1 + 12, &need) || need > SO_GRID_PEEL_FIRST);
    Expr* r = NULL;
    bool peeled = false;
    if (fine) {
        r = series_peel_rational_powers(f, x, x0, n, leading_only, assume);
        peeled = true;
        if (g_so_overflow & SO_OVF_ABORT) { if (r) expr_free(r); r = NULL; goto out; }
        if (g_so_overflow) { if (r) expr_free(r); r = NULL; }
        g_so_overflow = 0;
    }
    if (!r) r = do_series_single_dense(f, x, x0, n, leading_only, assume);
    if (g_so_overflow & SO_OVF_ABORT) { if (r) expr_free(r); r = NULL; goto out; }
    if (g_so_overflow && !peeled) {
        /* The dense grid ran past int64 or past memory: the peel represents
         * x^(p/q) g(x) in O(terms of g) space. */
        int ovf = g_so_overflow;
        if (r) expr_free(r);
        g_so_overflow = 0;
        r = series_peel_rational_powers(f, x, x0, n, leading_only, assume);
        if (g_so_overflow & SO_OVF_ABORT) { if (r) expr_free(r); r = NULL; goto out; }
        if (!r || g_so_overflow) { if (r) expr_free(r); r = NULL; g_so_overflow |= ovf; }
    }
    if (g_so_overflow) {
        /* Nothing the machine can hold: memory, or an exponent grid past
         * int64.  The only refusals Series has -- never a fixed order cap. */
        if (r) expr_free(r);
        if (g_so_overflow & SO_OVF_NOMEM) {
            r = mth_nomem_abort();
        } else {
            r = NULL;
            mth_message("Series", "pgrid",
                        "the expansion needs fractional exponents on a grid finer than "
                        "64-bit exponents can index; the call is left unevaluated.");
        }
    }
out:
    so_memo_pop(saved_memo);
    so_guard_leave(saved);
    return r;
}

/* ----------------------------------------------------------------------------
 * Valuation hints for the widening loop
 *
 * When an expansion comes back with nothing to show -- a denominator zero to
 * the whole internal order, or a leading-term call whose coefficients are all
 * zero -- the loop needs to know how far to widen.  series_valuation_hint
 * DERIVES the valuation v of an expression at x0 (f = c (x - x0)^v + ...) on
 * its own, from cheap structural rules:
 *
 *   constant c != 0     0                 x at 0              1
 *   a b                 v(a) + v(b)       a^r (r rational)    r v(a)
 *   F[u], v(u) > 0      m_F v(u), m_F the order of the zero of F at 0, read
 *                       off a short expansion of F[w] at w = 0
 *   F[u], v(u) = 0      0 when F[u(x0)] is provably nonzero
 *   a + b + ...         the unique minimum of the terms' valuations
 *   P(w) a sum whose terms all depend on x only through one subexpression w
 *                       (g[f[x]] written out as a sum of compositions):
 *                       m_P v(w - w0), m_P the valuation of P(y) at y = w0
 *
 * and only failing those (a tie in a sum with no common argument) from an
 * expansion of that subexpression alone, doubled until a nonzero coefficient
 * appears.  The hint is never trusted for correctness -- the widened
 * expansion is checked like any other -- only for how far to widen, so an
 * estimate that is low costs another round and one that is high costs extra
 * terms that are then truncated.
 *
 * Returns 1 with *v set, 0 when no valuation can be derived, and -1 when the
 * expression was found to be identically zero (literal 0, or an expansion
 * fallback that vanished to its widening threshold and then passed the zero
 * test).  `depth` 0 forbids the expansion fallback on e itself: the caller is
 * the loop that is already expanding e.  Every recursive call is on a
 * strictly smaller expression (a subterm, or P(y) with a compound w replaced
 * by a symbol), so the recursion ends; the expansion fallback ends by the
 * argument above (finite valuation, or the zero test).
 * -------------------------------------------------------------------------- */
static bool so_rat_add(SoRat a, SoRat b, SoRat* out) {
    int64_t x, y, n, d;
    if (ci_mul_i64(a.n, b.d, &x) || ci_mul_i64(b.n, a.d, &y) || ci_add_i64(x, y, &n) ||
        ci_mul_i64(a.d, b.d, &d)) return false;
    out->n = n; out->d = d;
    return so_rat_norm(out);
}

static bool so_rat_mul(SoRat a, SoRat b, SoRat* out) {
    int64_t n, d;
    if (ci_mul_i64(a.n, b.n, &n) || ci_mul_i64(a.d, b.d, &d)) return false;
    out->n = n; out->d = d;
    return so_rat_norm(out);
}

static int so_rat_cmp(SoRat a, SoRat b) {
    /* exact for the small rationals valuations are */
    long double x = (long double)a.n / (long double)a.d, y = (long double)b.n / (long double)b.d;
    return x < y ? -1 : x > y ? 1 : 0;
}

/* ceil(v * k) for v, k >= 0; -1 on overflow or a negative product. */
static int64_t so_rat_ceil_mul(SoRat v, SoRat k) {
    SoRat p;
    if (!so_rat_mul(v, k, &p) || p.n < 0) return -1;
    return p.n / p.d + (p.n % p.d != 0);
}

/* Expand e about x0 (nested: no branch wrapper) to `order`, with the vanish
 * flags of the enclosing expansion preserved. */
static SeriesObj* so_hint_expand(Expr* e, Expr* x, Expr* x0, const AssumeCtx* assume,
                                 int tsign, int64_t order) {
    SeriesCtx c = { x, x0, order, order, false, NULL, NULL, NULL, assume, tsign };
    int sv = g_so_vanished;
    Expr* sn = g_so_vanish_node;
    g_so_vanished = 0;
    g_so_vanish_node = NULL;
    SeriesObj* s = series_expand_nested(e, &c);
    if (g_so_vanish_node) expr_free(g_so_vanish_node);
    g_so_vanished = sv;
    g_so_vanish_node = sn;
    if (c.pending_add_const) expr_free(c.pending_add_const);
    if (c.pending_log_coef) expr_free(c.pending_log_coef);
    if (c.pending_discriminator) expr_free(c.pending_discriminator);
    if (s && g_so_overflow) { so_free(s); s = NULL; }
    return s;
}

/* The expansion fallback: expand e alone, doubling, until a nonzero
 * coefficient appears.  After the first doubling that still finds nothing,
 * e is put to the zero test: zero (or undecided) ends the search. */
static int series_valuation_by_expansion(Expr* e, Expr* x, Expr* x0, const AssumeCtx* assume,
                                         int tsign, int64_t start, SoRat* v) {
    int64_t N = start < 2 ? 2 : start;
    bool tested = false;
    for (int round = 0; ; round++) {
        if (so_poll_abort()) return 0;
        SeriesObj* s = so_hint_expand(e, x, x0, assume, tsign, N);
        if (!s) return 0;
        int64_t e1 = so_first_nonzero_exp(s, s->nmin);
        int64_t den = s->den;
        so_free(s);
        if (e1 != INT64_MAX) { v->n = e1; v->d = den; return so_rat_norm(v) ? 1 : 0; }
        if (round >= 1 && !tested) {
            tested = true;
            ZeroTestResult zt = zero_test_decide(e);
            if (zt == ZERO_TEST_TRUE) return -1;
            if (zt == ZERO_TEST_UNKNOWN) return 0;
        }
        if (ci_add_i64(N, N, &N)) return 0;
    }
}

/* Does e have a subtree equal to w (hash wh)? */
static bool series_has_subtree(const Expr* e, const Expr* w, uint64_t wh) {
    if (e->type != EXPR_FUNCTION) return expr_eq((Expr*)e, (Expr*)w);
    if (expr_hash(e) == wh && expr_eq((Expr*)e, (Expr*)w)) return true;
    if (series_has_subtree(e->data.function.head, w, wh)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (series_has_subtree(e->data.function.args[i], w, wh)) return true;
    return false;
}

/* Does every occurrence of x in e lie inside a subtree equal to w? */
static bool series_only_through(const Expr* e, const Expr* w, uint64_t wh, const Expr* x) {
    if (e->type == EXPR_FUNCTION && expr_hash(e) == wh && expr_eq((Expr*)e, (Expr*)w)) return true;
    if (expr_eq((Expr*)e, (Expr*)x)) return false;
    if (e->type != EXPR_FUNCTION) return true;
    if (!series_only_through(e->data.function.head, w, wh, x)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!series_only_through(e->data.function.args[i], w, wh, x)) return false;
    return true;
}

/* A compound subexpression w (a function node, not e itself) through which
 * alone every term of the sum e depends on x: g[f[x]] written out as a sum of
 * compositions has w = f[x].  The largest such w is taken (breadth first
 * through the first term); borrowed from e, NULL when there is none. */
static const Expr* series_find_carrier(const Expr* e, const Expr* x) {
    if (!has_symbol_head((Expr*)e, "Plus") || e->data.function.arg_count < 2) return NULL;
    const Expr* t1 = e->data.function.args[0];
    const Expr* tl = e->data.function.args[e->data.function.arg_count - 1];
    size_t cap = 64, head = 0, tail = 0;
    const Expr** q = malloc(cap * sizeof(Expr*));
    if (!q) return NULL;
    q[tail++] = t1;
    const Expr* found = NULL;
    while (head < tail && !found) {
        const Expr* c = q[head++];
        if (c->type != EXPR_FUNCTION || expr_free_of((Expr*)c, (Expr*)x)) continue;
        /* a candidate must occur in the last term as well (cheap filter) */
        uint64_t ch = expr_hash(c);
        if (series_has_subtree(tl, c, ch) && series_only_through(e, c, ch, x)) { found = c; break; }
        for (size_t i = 0; i < c->data.function.arg_count; i++) {
            if (tail == cap) {
                cap *= 2;
                const Expr** nq = realloc(q, cap * sizeof(Expr*));
                if (!nq) { free(q); return NULL; }
                q = nq;
            }
            q[tail++] = c->data.function.args[i];
        }
    }
    free(q);
    return found;
}

/* A sum P(w) whose terms all depend on x only through one compound inner
 * expression w (series_find_carrier: g[f[x]] written out as a sum of
 * compositions), expanded as a composition: P's series in y about w0 = w(x0)
 * to the K = ceil(order / v) terms that can reach the O-term (v the
 * valuation of u = w - w0), and u only to the precision those terms need --
 * order - (m - 1) v, m the first k >= 1 with p_k != 0 -- instead of every
 * term of the sum expanding w to the full order.  For the ISSAC '97 pair the
 * inner series is needed to 12 or 16 terms where the direct expansion took it
 * to 178.  Taken only when it saves work (v >= 2 or m >= 2) and every
 * coefficient involved is rational, so the result is the exact series the
 * term-by-term expansion gives; NULL to fall through to it. */
static SeriesObj* series_plus_via_carrier(Expr* e, SeriesCtx* ctx) {
    if (e->data.function.arg_count < 2 || ctx->order < 2 || g_so_overflow) return NULL;
    const Expr* wb = series_find_carrier(e, ctx->x);
    if (!wb) return NULL;
    Expr* w = expr_copy((Expr*)wb);
    SeriesObj* r = NULL;
    Expr* y = NULL;
    Expr* P = NULL;
    Expr* w0 = NULL;
    SeriesObj* ps = NULL;
    SeriesObj* ws = NULL;
    /* 1. w0 and the valuation v of u = w - w0, from short expansions of w. */
    int64_t v = 0;
    for (int64_t lo = 4; ; lo = lo < ctx->order / 2 ? 2 * lo : ctx->order) {
        if (lo > ctx->order) lo = ctx->order;
        SeriesObj* wl = so_hint_expand(w, ctx->x, ctx->x0, ctx->assume, ctx->tsign, lo);
        if (!wl || wl->den != 1 || (wl->coef_count > 0 && wl->nmin < 0)) { if (wl) so_free(wl); goto out; }
        if (!w0) {
            w0 = (wl->nmin == 0 && wl->coef_count > 0) ? expr_copy(wl->coefs[0]) : expr_new_integer(0);
            if (!srp_is_rational(w0)) { so_free(wl); goto out; }
        }
        for (size_t i = 0; i < wl->coef_count; i++) {
            int64_t ex = wl->nmin + (int64_t)i;
            if (ex > 0 && !is_lit_zero(wl->coefs[i])) { v = ex; break; }
        }
        so_free(wl);
        if (v > 0 || lo >= ctx->order) break;
    }
    if (v <= 0) goto out;                      /* u = O(t^order): leave it alone */
    /* 2. P(y) about y0 = w0, to K terms. */
    y = mk_symbol("Series`Private`cy");
    P = simp(replace_all_of(e, w, y));
    if (!P || !expr_free_of(P, ctx->x)) goto out;
    int64_t K = (ctx->order + v - 1) / v;
    {
        SeriesCtx cy = { y, w0, K + 12, K, false, NULL, NULL, NULL, ctx->assume, 0 };
        ps = series_expand_nested(P, &cy);
        if (cy.pending_add_const) expr_free(cy.pending_add_const);
        if (cy.pending_log_coef) expr_free(cy.pending_log_coef);
        if (cy.pending_discriminator) expr_free(cy.pending_discriminator);
    }
    if (!ps || g_so_overflow || ps->den != 1 || (ps->coef_count > 0 && ps->nmin < 0)) goto out;
    int64_t Kp = ps->order < K ? ps->order : K;   /* p_k known for k < Kp */
    if (Kp < 1) goto out;
    Expr** kern = calloc((size_t)Kp, sizeof(Expr*));
    int64_t m = 0;
    bool rational = true;
    for (int64_t k = 0; k < Kp; k++) {
        int64_t i = k - ps->nmin;
        kern[k] = (i >= 0 && (size_t)i < ps->coef_count) ? expr_copy(ps->coefs[i]) : expr_new_integer(0);
        if (!srp_is_rational(kern[k])) rational = false;
        if (k >= 1 && m == 0 && !is_lit_zero(kern[k])) m = k;
    }
    /* 3. Worth it?  The saving is (m - 1) v orders of w, or v-fold fewer
     * kernel terms. */
    if (!rational || (v < 2 && m < 2)) {
        for (int64_t k = 0; k < Kp; k++) expr_free(kern[k]);
        free(kern);
        goto out;
    }
    /* result known to n: the O-term of u^m, and of the kernel's tail */
    int64_t n = ctx->order, cap;
    if (ps->order < K && !ci_mul_i64(Kp, v, &cap) && cap < n) n = cap;
    int64_t nw = n;
    if (m >= 1) {
        int64_t red;
        if (!ci_mul_i64(m - 1, v, &red)) nw = n - red;
    }
    if (m == 0 || nw <= v) {
        /* P(w) - p0 lies past the O-term: the constant p0 alone. */
        r = so_from_constant(kern[0], ctx->x, ctx->x0, n, 1);
    } else {
        SeriesCtx cw = *ctx;
        cw.order = nw;
        cw.target_order = ctx->target_order < nw ? ctx->target_order : nw;
        cw.allow_branch_wrap = false;
        cw.pending_add_const = cw.pending_log_coef = cw.pending_discriminator = NULL;
        ws = series_expand_nested(w, &cw);
        if (cw.pending_add_const) expr_free(cw.pending_add_const);
        if (cw.pending_log_coef) expr_free(cw.pending_log_coef);
        if (cw.pending_discriminator) expr_free(cw.pending_discriminator);
        if (ws && !g_so_overflow && ws->den == 1 && (ws->coef_count == 0 || ws->nmin >= 0)) {
            int64_t ow = ws->order;
            int64_t reach;
            if (!ci_mul_i64(m - 1, v, &reach) && !ci_add_i64(reach, ow, &reach) && reach < n) n = reach;
            Expr** uu = malloc((size_t)n * sizeof(Expr*));
            Expr** out = malloc((size_t)n * sizeof(Expr*));
            Expr* zero = expr_new_integer(0);
            bool ok = uu && out;
            for (int64_t j = 0; ok && j < n; j++) {
                int64_t i = j - ws->nmin;
                Expr* c = (j >= 1 && j < ow && i >= 0 && (size_t)i < ws->coef_count) ? ws->coefs[i] : zero;
                if (!srp_is_rational(c)) ok = false;
                uu[j] = c;
            }
            if (ok && srp_compose_series(kern, (size_t)Kp, uu, (size_t)n, (size_t)n, out)) {
                r = so_alloc(ctx->x, ctx->x0, 0, n, 1);
                for (int64_t j = 0; j < n; j++) {
                    if ((size_t)j < r->coef_count) so_set_coef(r, (size_t)j, out[j]);
                    else expr_free(out[j]);
                }
            }
            expr_free(zero);
            free(uu); free(out);
        }
    }
    for (int64_t k = 0; k < Kp; k++) expr_free(kern[k]);
    free(kern);
out:
    if (ws) so_free(ws);
    if (ps) so_free(ps);
    if (P) expr_free(P);
    if (y) expr_free(y);
    if (w0) expr_free(w0);
    expr_free(w);
    return r;
}

/* The order m of the zero at 0 of the one-argument head F (F[w] = c w^m +
 * ...), 0 when F[0] != 0; false when a short expansion does not tell. */
static bool series_head_zero_order(Expr* head, int64_t pad, SoRat* m) {
    Expr* w = mk_symbol("Series`Private`vw");
    Expr* zero = expr_new_integer(0);
    Expr* Fw = simp(mk_fn(expr_copy(head), (Expr*[]){ expr_copy(w) }, 1));
    bool ok = false;
    SeriesObj* s = Fw ? so_hint_expand(Fw, w, zero, NULL, 0, pad < 4 ? 4 : pad) : NULL;
    if (s) {
        int64_t e1 = so_first_nonzero_exp(s, s->nmin);
        if (e1 != INT64_MAX && e1 >= 0) { m->n = e1; m->d = s->den; ok = so_rat_norm(m); }
        so_free(s);
    }
    if (Fw) expr_free(Fw);
    expr_free(zero);
    expr_free(w);
    return ok;
}

static int series_valuation_hint(Expr* e, Expr* x, Expr* x0, const AssumeCtx* assume,
                                 int tsign, int64_t pad, int depth, SoRat* v) {
    if (so_poll_abort()) return 0;
    if (expr_free_of(e, x)) {
        if (is_lit_zero(e)) return -1;
        v->n = 0; v->d = 1;
        return 1;
    }
    if (expr_eq(e, x)) { v->n = is_lit_zero(x0) ? 1 : 0; v->d = 1; return 1; }
    if (e->type != EXPR_FUNCTION) return 0;
    Expr* hd = e->data.function.head;
    const char* h = hd->type == EXPR_SYMBOL ? hd->data.symbol.name : NULL;
    size_t na = e->data.function.arg_count;
    if (h == SYM_Times) {
        SoRat acc = { 0, 1 };
        for (size_t i = 0; i < na; i++) {
            SoRat t;
            int r = series_valuation_hint(e->data.function.args[i], x, x0, assume, tsign, pad, depth + 1, &t);
            if (r != 1) return r;                       /* a zero factor: zero */
            if (!so_rat_add(acc, t, &acc)) return 0;
        }
        *v = acc;
        return 1;
    }
    if (h == SYM_Power && na == 2) {
        SoRat r, t;
        if (!so_rat_of(e->data.function.args[1], &r)) return 0;
        int k = series_valuation_hint(e->data.function.args[0], x, x0, assume, tsign, pad, depth + 1, &t);
        if (k == -1) return r.n > 0 ? -1 : 0;
        if (k != 1) return 0;
        return so_rat_mul(r, t, v) ? 1 : 0;
    }
    if (h == SYM_Plus) {
        SoRat mn = { 0, 1 };
        size_t nmin = 0, nlive = 0;
        int unknown = 0;
        for (size_t i = 0; i < na; i++) {
            SoRat t;
            int r = series_valuation_hint(e->data.function.args[i], x, x0, assume, tsign, pad, depth + 1, &t);
            if (r == -1) continue;
            if (r == 0) { unknown = 1; break; }
            if (nlive == 0 || so_rat_cmp(t, mn) < 0) { mn = t; nmin = 1; }
            else if (so_rat_cmp(t, mn) == 0) nmin++;
            nlive++;
        }
        if (!unknown && nlive == 0) return -1;
        if (!unknown && nmin == 1) { *v = mn; return 1; }
        /* A tie (or an unknown term): the common-argument rule. */
        const Expr* w = series_find_carrier(e, x);
        if (w) {
            int res = 0;
            Expr* wc = expr_copy((Expr*)w);
            SeriesObj* ws = so_hint_expand(wc, x, x0, assume, tsign, pad);
            if (ws) {
                Expr* w0 = NULL;
                SoRat vw = { 0, 1 };
                bool have_vw = false;
                for (size_t i = 0; i < ws->coef_count; i++) {
                    int64_t ex = ws->nmin + (int64_t)i;
                    if (ex < 0 && !is_lit_zero(ws->coefs[i])) { have_vw = false; w0 = NULL; break; }
                    if (ex == 0) w0 = ws->coefs[i];
                    if (ex > 0 && !is_lit_zero(ws->coefs[i])) {
                        vw.n = ex; vw.d = ws->den; have_vw = so_rat_norm(&vw); break;
                    }
                }
                Expr* w0c = w0 ? expr_copy(w0) : expr_new_integer(0);
                so_free(ws);
                if (!have_vw && is_lit_zero(w0c)) {
                    /* w vanishes to the short order: its own hint */
                    have_vw = series_valuation_hint(wc, x, x0, assume, tsign, pad, depth + 1, &vw) == 1 &&
                              vw.n > 0;
                }
                if (have_vw && expr_free_of(w0c, x)) {
                    Expr* y = mk_symbol("Series`Private`vy");
                    Expr* P = simp(replace_all_of(e, wc, y));
                    SoRat m;
                    int pr = P ? series_valuation_hint(P, y, w0c, assume, 0, pad, depth + 1, &m) : 0;
                    if (pr == 1 && so_rat_mul(m, vw, v)) res = 1;
                    else if (pr == -1) res = -1;
                    if (P) expr_free(P);
                    expr_free(y);
                }
                expr_free(w0c);
            }
            expr_free(wc);
            if (res != 0) return res;
        }
        if (depth == 0) return 0;
        SoRat lo = (nlive > 0 && !unknown) ? mn : (SoRat){ 0, 1 };
        int64_t start = so_rat_ceil_mul(lo, (SoRat){ 1, 1 });
        if (start < 0 || ci_add_i64(start, pad, &start)) start = pad;
        return series_valuation_by_expansion(e, x, x0, assume, tsign, start, v);
    }
    /* F[u]: one argument, a symbolic head, the only x-dependence in u. */
    if (h && na == 1 && !expr_free_of(e->data.function.args[0], x)) {
        Expr* u = e->data.function.args[0];
        SoRat vu;
        int r = series_valuation_hint(u, x, x0, assume, tsign, pad, depth + 1, &vu);
        if (r == 1 && vu.n > 0) {
            SoRat m;
            if (series_head_zero_order(hd, pad, &m)) {
                if (m.n == 0) { v->n = 0; v->d = 1; return 1; }
                return so_rat_mul(m, vu, v) ? 1 : 0;
            }
        } else if (r == 1 && vu.n == 0) {
            arith_warnings_mute_push();
            Expr* Fu0 = eval_and_free(replace_all_of(e, x, x0));
            arith_warnings_mute_pop();
            bool nz = Fu0 && expr_free_of(Fu0, x) && !has_infinity(Fu0) &&
                      expr_is_numeric_quantity(Fu0) && zero_test_decide(Fu0) == ZERO_TEST_FALSE;
            if (Fu0) expr_free(Fu0);
            if (nz) { v->n = 0; v->d = 1; return 1; }
        }
    }
    if (depth == 0) return 0;
    return series_valuation_by_expansion(e, x, x0, assume, tsign, pad, v);
}

static Expr* do_series_single_dense(Expr* f, Expr* x, Expr* x0, int64_t n, bool leading_only,
                              const AssumeCtx* assume) {
    /* Sign of the expansion variable under the assumptions: -1 forces the
     * Log[-x] branch, +1 (and 0, "unknown") the principal Log[x] branch, in
     * the LogIntegral / ExpIntegralEi / CosIntegral / CoshIntegral handlers
     * at x = 0. Derived on the user variable, before the x -> 1/u remap. */
    int x_sign = 0;
    if (assume) {
        if      (assume_known_negative(assume, x)) x_sign = -1;
        else if (assume_known_positive(assume, x)) x_sign = +1;
    }

    /* Series no longer holds its arguments, so f normally arrives evaluated;
     * this stays because builtin_series is also re-entered DIRECTLY (bypassing
     * the evaluator) by internal_rationalize_then_numericalize with rebuilt
     * args, and because the expansion below needs an owned copy either way. */
    Expr* f_eval = eval_and_free(expr_copy(f));
    Expr* x0_eval = eval_and_free(expr_copy(x0));

    /* Mathematica convention: Series[c, {x, ...}] where c is free of x
     * returns c verbatim (not SeriesData[...]). Applies to Series[0, ...]
     * and Series[Sin[y], {x, 0, 4}] alike. */
    if (expr_free_of(f_eval, x)) {
        expr_free(x0_eval);
        return f_eval;
    }

    /* Opaque non-holomorphic subterms and symbolic powers of vanishing bases
     * are kept outside the SeriesData (series_split_opaque,
     * series_split_symbolic_powers). */
    {
        bool handled = false;
        Expr* sp = series_split_opaque(f_eval, x, x0_eval, n, leading_only, assume, &handled);
        if (!handled)
            sp = series_split_symbolic_powers(f_eval, x, x0_eval, n, leading_only, assume, &handled);
        if (handled) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return sp;
        }
    }

    /* A series in another variable whose coefficients depend on x:
     * Series[SeriesData[y, .., {Sin[x], ..}, ..], {x, ..}] expands each
     * coefficient, a series in y with series-in-x coefficients, as the
     * reference does.  The variable and point of the outer series must not
     * involve x. */
    if (is_series_data(f_eval) && expr_free_of(f_eval->data.function.args[0], x) &&
        expr_free_of(f_eval->data.function.args[1], x) &&
        has_symbol_head(f_eval->data.function.args[2], "List")) {
        Expr* cl = f_eval->data.function.args[2];
        size_t k = cl->data.function.arg_count;
        Expr** nc = malloc(sizeof(Expr*) * (k ? k : 1));
        for (size_t i = 0; i < k; i++) {
            Expr* spec_args[3] = { expr_copy(x), expr_copy(x0_eval), expr_new_integer(n) };
            nc[i] = simp(mk_fn2("Series", expr_copy(cl->data.function.args[i]),
                                mk_fn(mk_symbol("List"), spec_args, 3)));
        }
        Expr* list = expr_new_function(mk_symbol("List"), nc, k);
        free(nc);
        Expr* sargs[6] = { expr_copy(f_eval->data.function.args[0]),
                           expr_copy(f_eval->data.function.args[1]), list,
                           expr_copy(f_eval->data.function.args[3]),
                           expr_copy(f_eval->data.function.args[4]),
                           expr_copy(f_eval->data.function.args[5]) };
        expr_free(f_eval);
        expr_free(x0_eval);
        return simp(mk_fn(mk_symbol("SeriesData"), sargs, 6));
    }

    /* The expansion is dense: a SeriesObj holds one coefficient slot per
     * exponent from nmin to the internal order (n + 1 plus a pad of at most
     * SERIES_ORDER_SLACK, see below).  An order the machine cannot hold --
     * Series[x, {x, 0, 2^62}] used to size that buffer unchecked and segfault
     * -- aborts with General::nomem, the reference's answer to a computation
     * that cannot fit.  Each slot costs at least a pointer and an Expr. */
    /* A very negative order (the coefficients of 1/x^100 from x^-100 on)
     * needs no slots at all; it is not a refusal. */
    if (!leading_only &&
        (n > INT64_MAX - SERIES_ORDER_SLACK ||
         (n + SERIES_ORDER_SLACK > 0 &&
          !mth_alloc_ok(n + SERIES_ORDER_SLACK, sizeof(Expr*) + sizeof(Expr), NULL)))) {
        expr_free(f_eval);
        expr_free(x0_eval);
        return mth_nomem_abort();
    }

    /* WhittakerM at the origin has a branch point (leading power z^(m+1/2)), so
     * the generic Taylor-via-D path bails. Rewrite it to its confluent closed
     * form Exp[-z/2] z^(m+1/2) Hypergeometric1F1[m-k+1/2, 2m+1, z] and let the
     * ordinary machinery expand it: the symbolic-power-prefactor pass
     * (try_factor_power_prefactor) peels z^(m+1/2) -- yielding the
     * x^(1/2+m)(1 + ... + O[x]^N) Puiseux form for symbolic m, or a plain
     * SeriesData for a concrete m that makes the exponent an integer -- and
     * Exp / 1F1 (analytic at 0) expand through series_taylor_via_D. Fires only
     * when the expansion variable enters WhittakerM through its THIRD argument
     * (z) and the point is the origin. */
    if (has_symbol_head(f_eval, "WhittakerM") &&
        f_eval->data.function.arg_count == 3 && is_lit_zero(x0_eval) &&
        expr_free_of(f_eval->data.function.args[0], x) &&
        expr_free_of(f_eval->data.function.args[1], x)) {
        Expr* K = f_eval->data.function.args[0];
        Expr* M = f_eval->data.function.args[1];
        Expr* Z = f_eval->data.function.args[2];
        Expr* a = mk_plus(mk_plus(expr_copy(M),
                          mk_times(expr_new_integer(-1), expr_copy(K))),
                          mk_fn2("Rational", expr_new_integer(1), expr_new_integer(2)));
        Expr* b = mk_plus(mk_times(expr_new_integer(2), expr_copy(M)),
                          expr_new_integer(1));
        Expr* hyp_args[3] = { a, b, expr_copy(Z) };
        Expr* hyp = mk_fn(mk_symbol("Hypergeometric1F1"), hyp_args, 3);
        Expr* expfac = mk_fn1("Exp",
                          mk_times(mk_fn2("Rational", expr_new_integer(-1),
                                          expr_new_integer(2)), expr_copy(Z)));
        Expr* zpow = mk_power(expr_copy(Z),
                          mk_plus(expr_copy(M),
                                  mk_fn2("Rational", expr_new_integer(1),
                                         expr_new_integer(2))));
        Expr* closed = mk_times(mk_times(expfac, zpow), hyp);
        expr_free(f_eval);
        f_eval = eval_and_free(closed);
    }

    /* WhittakerW at the origin: U is NOT analytic at 0 (a two-branch
     * z^(1/2 +- m) / log structure), so unlike WhittakerM only the TERMINATING
     * case is reachable here -- when a = m-k+1/2 is a non-positive integer, W is
     * e^(-z/2) z^(m+1/2) times an (analytic) LaguerreL polynomial, which the
     * prefactor-peel + Taylor machinery expands. The general (non-terminating)
     * origin series is deferred (stays symbolic). */
    if (has_symbol_head(f_eval, "WhittakerW") &&
        f_eval->data.function.arg_count == 3 && is_lit_zero(x0_eval) &&
        expr_free_of(f_eval->data.function.args[0], x) &&
        expr_free_of(f_eval->data.function.args[1], x)) {
        Expr* closed = whittakerw_terminating_closed(f_eval->data.function.args[0],
                                                     f_eval->data.function.args[1],
                                                     f_eval->data.function.args[2]);
        if (closed) {
            expr_free(f_eval);
            f_eval = eval_and_free(closed);
        }
    }

    /* Expansion at -Infinity by reflection: Series[f, {x, -Inf, n}] ==
     * Series[f[x -> -x], {x, +Inf, n}] evaluated, then x -> -x. This reuses the
     * whole +Infinity machinery (special-function asymptotics and the generic
     * x -> 1/u path) verbatim, and -- because -Infinity never reaches the
     * finite-x0 arithmetic -- avoids the spurious Infinity::indet warnings that
     * path would spray. Placed before the SYM_Infinity handlers so the recursive
     * call (which uses +Infinity) cannot re-enter this branch. An assumption on
     * the expansion variable itself would also need reflecting; out of scope
     * here (these cases assume only the parameters). */
    if (series_is_neg_infinity(x0_eval)) {
        Expr* neg_x = simp(mk_times(expr_new_integer(-1), expr_copy(x)));
        Expr* f_refl = replace_all_of(f_eval, x, neg_x);
        Expr* pos_inf = mk_symbol("Infinity");
        Expr* H = do_series_single(f_refl, x, pos_inf, n, leading_only, assume);
        expr_free(f_refl);
        expr_free(pos_inf);
        expr_free(f_eval);
        expr_free(x0_eval);
        Expr* out = NULL;
        if (H) {
            /* H is an expansion of f(-x) about +Infinity; map it back with
             * x -> -x in the canonical 1/x variable (series_inf_remap, s = -1):
             * a term c_k (1/x)^(k/d) becomes c_k(-x) (-1)^(-k/d) (1/x)^(k/d),
             * i.e. odd terms flip for d = 1, and the substitution also reaches
             * the coefficients -- a Log[1/x] coefficient (ArcSinh, Log[-x],
             * Log[x^2 + 1]) must become Log[-1/x], or the result is off by
             * I Pi -- and the prefactors outside the SeriesData (Cos[Pi/4 - x],
             * E^(-x^2)), which stay outside. */
            Expr* one = expr_new_integer(1);
            out = series_inf_remap(H, x, x, one, -1);
            expr_free(one);
            expr_free(H);
        }
        expr_free(neg_x);
        return out;
    }

    /* MeijerG at the origin (p <= q) or at +Infinity (p >= q): rewrite it to its
     * truncated Slater expansion -- a finite sum of z^(b_h + k) (powers of 1/z at
     * Infinity), with Log[z] / PolyGamma terms in the log case of integer-spaced
     * parameters -- and let the ordinary machinery (the symbolic-power-prefactor
     * peel, as for WhittakerM) expand that. BesselK, which a G^{2,0}_{0,2}
     * reduces to, has a log branch at the origin for every integer order; when
     * the dedicated integer-order hook below does not apply (an argument other
     * than the bare variable, e.g. BesselK[1, 2 Sqrt[z]]), route it through the
     * same expansion via K_nu(y) = (1/2) G^{2,0}_{0,2}(y^2/4 | nu/2, -nu/2). */
    {
        bool at0 = is_lit_zero(x0_eval);
        bool atinf = x0_eval->type == EXPR_SYMBOL && x0_eval->data.symbol.name == SYM_Infinity;
        if (at0 || atinf) {
            /* Expand every MeijerG / BesselK node of f in place (a product such
             * as 2 z^(a+1/2) BesselK[1, 2 Sqrt[z]] is the common shape: it is
             * what a G^{2,0}_{0,2} reduces to). Every node is expanded --
             * each replacement removes one; a replacement that leaves the
             * expression unchanged ends the loop. */
            for (;;) {
                const Expr* node = NULL;
                Expr* E = meijerg_series_find(f_eval, x, at0, &node, (n < 0 ? 0 : n) + 1);
                if (!E) break;
                Expr* nf = eval_and_free(replace_all_of(f_eval, (Expr*)node, E));
                expr_free(E);
                bool same = expr_eq(nf, f_eval);
                expr_free(f_eval);
                f_eval = nf;
                if (same || so_poll_abort()) break;
            }
        }
    }

    /* Special functions with essential singularities at Infinity (e.g.
     * ExpIntegralEi) have no Laurent series there -- the generic x -> 1/u
     * substitution would hand a pole to naive Taylor. Emit their known
     * asymptotic expansions (with the E^x prefactor kept symbolic) directly. */
    if (x0_eval->type == EXPR_SYMBOL && x0_eval->data.symbol.name == SYM_Infinity) {
        /* WhittakerM at +Infinity: only the terminating/elementary case has a
         * closed form reachable here. When a = m-k+1/2 is a non-positive integer
         * the 1F1 reduces to a polynomial and M_{k,m}(z) = e^(-z/2) z^(m+1/2) *
         * poly(z) exactly, so return that (its Normal is itself). The general
         * asymptotic is a two-scale Stokes transseries with no machinery here, so
         * a non-terminating / symbolic case falls through and stays unevaluated. */
        if (has_symbol_head(f_eval, "WhittakerM") &&
            f_eval->data.function.arg_count == 3 &&
            expr_free_of(f_eval->data.function.args[0], x) &&
            expr_free_of(f_eval->data.function.args[1], x) &&
            expr_eq(f_eval->data.function.args[2], x)) {
            Expr* K = f_eval->data.function.args[0];
            Expr* M = f_eval->data.function.args[1];
            Expr* Z = f_eval->data.function.args[2];
            Expr* a = mk_plus(mk_plus(expr_copy(M),
                              mk_times(expr_new_integer(-1), expr_copy(K))),
                              make_rational(1, 2));
            Expr* b = mk_plus(mk_times(expr_new_integer(2), expr_copy(M)),
                              expr_new_integer(1));
            Expr* hyp_args[3] = { a, b, expr_copy(Z) };
            Expr* hyp_ev = eval_and_free(mk_fn(mk_symbol("Hypergeometric1F1"),
                                               hyp_args, 3));
            /* Terminating iff the 1F1 collapsed to a polynomial, i.e. the result
             * carries neither the 1F1 head nor the HypergeometricPFQ head it
             * canonicalises to. A residual PFQ means a NON-terminating closed
             * form -- returning that would be FunctionExpand, not a series. */
            Expr* sym1 = mk_symbol("Hypergeometric1F1");
            Expr* sym2 = mk_symbol("HypergeometricPFQ");
            bool terminating = expr_free_of(hyp_ev, sym1) && expr_free_of(hyp_ev, sym2);
            expr_free(sym1); expr_free(sym2);
            if (terminating) {
                Expr* expfac = mk_fn1("Exp",
                                  mk_times(make_rational(-1, 2), expr_copy(Z)));
                Expr* zpow = mk_power(expr_copy(Z),
                                  mk_plus(expr_copy(M), make_rational(1, 2)));
                Expr* out = simp(mk_times(mk_times(expfac, zpow), hyp_ev));
                expr_free(f_eval); expr_free(x0_eval);
                return out;
            }
            expr_free(hyp_ev);   /* non-terminating: fall through, stays symbolic */
        }

        /* WhittakerW at +Infinity: the same terminating-only reduction. W is the
         * recessive solution, so it reduces to e^(-z/2) z^(m+1/2) (-1)^n n!
         * LaguerreL[n, 2m, z] exactly when a = m-k+1/2 = -n; return that (its
         * Normal is itself). The general asymptotic is deferred. */
        if (has_symbol_head(f_eval, "WhittakerW") &&
            f_eval->data.function.arg_count == 3 &&
            expr_free_of(f_eval->data.function.args[0], x) &&
            expr_free_of(f_eval->data.function.args[1], x) &&
            expr_eq(f_eval->data.function.args[2], x)) {
            Expr* closed = whittakerw_terminating_closed(f_eval->data.function.args[0],
                                                         f_eval->data.function.args[1],
                                                         f_eval->data.function.args[2]);
            if (closed) {
                Expr* out = simp(closed);
                expr_free(f_eval); expr_free(x0_eval);
                return out;
            }
        }

        /* Parametric (scaled) argument: for a recognised head H applied to a
         * homogeneous linear argument c*x (c free of x, sign known -- a real
         * number, or under the assumptions), the bare-x emitters below decline
         * (they match only the bare variable). Expand the bare H[u] at
         * +Infinity and map it to u -> |c| x with series_inf_remap, which keeps
         * prefactors outside and rescales the SeriesData coefficients; then
         *  - saturating heads Erf/Erfc/Tanh/FresnelS/FresnelC: for c < 0 use the
         *    symmetry H[c x] = -H[|c| x] (odd heads) or Erfc[c x] =
         *    2 - Erfc[|c| x], so the exponential / oscillatory tail is kept on
         *    both sides (a bare 1 or 2 claimed exactness it does not have);
         *  - growth/decay heads ExpIntegralEi, ExpIntegralE[1,.]: c > 0 only,
         *    the direction the bare expansion covers;
         *  - ArcCosh/ArcSinh with c < 0: the reflections ArcCosh[c x] =
         *    I Pi + ArcCosh[|c| x], ArcSinh[c x] = -ArcSinh[|c| x] pick the
         *    principal branch (the direct path gives -I Pi / Log[2 c x]).
         * A fresh variable u is essential: building H[|c| x] directly would let
         * the odd-function fold re-negate ArcSinh / Erf and loop. */
        if (f_eval->type == EXPR_FUNCTION &&
            f_eval->data.function.head->type == EXPR_SYMBOL) {
            const char* hh = f_eval->data.function.head->data.symbol.name;
            size_t ac = f_eval->data.function.arg_count;
            Expr* arg = NULL;
            int kind = 0;  /* 1 = odd saturating, 5 = Erfc, 2 = Ei, 3 = E_1 (2-arg), 4 = ArcCosh/ArcSinh */
            if (ac == 1) {
                if (strcmp(hh, "Erf") == 0 || strcmp(hh, "Tanh") == 0 ||
                    strcmp(hh, "FresnelS") == 0 || strcmp(hh, "FresnelC") == 0) kind = 1;
                else if (strcmp(hh, "Erfc") == 0) kind = 5;
                else if (strcmp(hh, "ExpIntegralEi") == 0) kind = 2;
                else if (strcmp(hh, "ArcCosh") == 0 ||
                         strcmp(hh, "ArcSinh") == 0) kind = 4;
                if (kind) arg = f_eval->data.function.args[0];
            } else if (ac == 2 && strcmp(hh, "ExpIntegralE") == 0 &&
                       f_eval->data.function.args[0]->type == EXPR_INTEGER &&
                       f_eval->data.function.args[0]->data.integer == 1) {
                kind = 3; arg = f_eval->data.function.args[1];
            }
            if (kind && arg && !expr_free_of(arg, x) && !expr_eq(arg, x)) {
                Expr* c = simp(mk_times(expr_copy(arg),
                                        mk_power(expr_copy(x), expr_new_integer(-1))));
                if (expr_free_of(c, x) && !is_lit_zero(c)) {
                    int csign = so_real_number_sign(c);
                    if (csign == 0 && assume) {
                        if      (assume_known_positive(assume, c)) csign = +1;
                        else if (assume_known_negative(assume, c)) csign = -1;
                        else {
                            Expr* gt = mk_fn2("Greater", expr_copy(c), expr_new_integer(0));
                            Expr* lt = mk_fn2("Less",    expr_copy(c), expr_new_integer(0));
                            if      (assume_reduce_entails(assume, gt) == 1) csign = +1;
                            else if (assume_reduce_entails(assume, lt) == 1) csign = -1;
                            expr_free(gt); expr_free(lt);
                        }
                    }
                    bool go = (kind == 1 || kind == 5) ? csign != 0
                            : (kind == 2 || kind == 3) ? csign > 0
                            : csign < 0;                                 /* kind 4 */
                    if (go) {
                        Expr* u = mk_symbol("$SeriesScaleVar$");
                        Expr* h_u = (kind == 3)
                            ? mk_fn2("ExpIntegralE", expr_new_integer(1), expr_copy(u))
                            : mk_fn1(hh, expr_copy(u));
                        Expr* inf = mk_symbol("Infinity");
                        Expr* G = do_series_single(h_u, u, inf, n, leading_only, assume);
                        expr_free(h_u); expr_free(inf);
                        if (G) {
                            Expr* absc = csign > 0 ? expr_copy(c)
                                       : simp(mk_times(expr_new_integer(-1), expr_copy(c)));
                            Expr* sub = series_inf_remap(G, u, x, absc, +1);
                            expr_free(G); expr_free(absc);
                            Expr* res;
                            if (csign > 0)
                                res = sub;
                            else if (kind == 5)
                                res = simp(mk_plus(expr_new_integer(2),
                                                   mk_times(expr_new_integer(-1), sub)));
                            else if (kind == 4 && strcmp(hh, "ArcCosh") == 0)
                                res = simp(mk_plus(mk_times(mk_symbol("I"), mk_symbol("Pi")), sub));
                            else
                                res = simp(mk_times(expr_new_integer(-1), sub));
                            expr_free(u); expr_free(c);
                            expr_free(f_eval); expr_free(x0_eval);
                            return res;
                        }
                        expr_free(u);
                    }
                }
                expr_free(c);
            }
        }
        /* ArcTan[x] -> Pi/2 - 1/x + ...: generic Taylor probes the
         * Indeterminate ArcTan[ComplexInfinity], so emit its series directly. */
        Expr* atn = try_series_arctan_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (atn) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return atn;
        }
        Expr* ei = try_series_ei_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (ei) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return ei;
        }
        Expr* e1 = try_series_expintegralE1_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (e1) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return e1;
        }
        Expr* si = try_series_sinintegral_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (si) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return si;
        }
        Expr* ci = try_series_cosintegral_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (ci) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return ci;
        }
        Expr* shi = try_series_sinhintegral_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (shi) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return shi;
        }
        Expr* chi = try_series_coshintegral_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (chi) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return chi;
        }
        Expr* frc = try_series_fresnelc_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (frc) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return frc;
        }
        Expr* frs = try_series_fresnels_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (frs) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return frs;
        }
        Expr* ai = try_series_airyai_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (ai) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return ai;
        }
        Expr* bi = try_series_airybi_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (bi) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return bi;
        }
        Expr* aip = try_series_airyaiprime_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (aip) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return aip;
        }
        Expr* bip = try_series_airybiprime_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (bip) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return bip;
        }
        Expr* bj = try_series_besselj_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (bj) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return bj;
        }
        Expr* bk = try_series_besselk_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (bk) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return bk;
        }
        Expr* besi = try_series_besseli_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (besi) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return besi;
        }
        Expr* by = try_series_bessely_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (by) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return by;
        }
        Expr* hh = try_series_hermiteh_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (hh) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return hh;
        }
        /* Error functions at Infinity: DLMF 7.12.1 asymptotic expansions,
         * each an Exp[±x^2] essential singularity times a Laurent series. */
        Expr* erf = try_series_erf_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (erf) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return erf;
        }
        Expr* erfc = try_series_erfc_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (erfc) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return erfc;
        }
        Expr* erfi = try_series_erfi_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (erfi) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return erfi;
        }
        /* LogGamma[x] at Infinity: Stirling series, growth head (x-1/2)Log[x]-x
         * kept symbolic plus a Bernoulli Laurent tail. */
        Expr* lgam = try_series_loggamma_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (lgam) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return lgam;
        }
        /* PolyGamma[m, x] at Infinity: digamma (m=0) has a Log[x] growth head
         * plus a Laurent tail; m>=1 is a pure 1/x Laurent series (DLMF 5.11.2). */
        /* The leading-term form asks for order 1, but PolyGamma[m, x] starts at
         * x^-m: for m >= 2 order 1 would hold no term at all (an empty
         * O[1/x]^2), so ask for order m instead. */
        int64_t pg_n = leading_only ? 1 : n;
        if (leading_only && has_symbol_head(f_eval, "PolyGamma") &&
            f_eval->data.function.arg_count == 2 &&
            f_eval->data.function.args[0]->type == EXPR_INTEGER &&
            f_eval->data.function.args[0]->data.integer > 1)
            pg_n = f_eval->data.function.args[0]->data.integer;
        Expr* pg = try_series_polygamma_at_infinity(f_eval, x, pg_n);
        if (pg) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return pg;
        }
        /* HarmonicNumber[x] at Infinity: Log[x] + EulerGamma growth head plus
         * the digamma Laurent tail shifted by 1/x. */
        Expr* hn = try_series_harmonicnumber_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (hn) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return hn;
        }
        /* Zeta[x] at Infinity: exponential-scale asymptotic 1 + 2^-x + 3^-x +
         * ... (truncated exp-log Dirichlet sum, not a 1/x Laurent series). */
        Expr* zta = try_series_zeta_at_infinity(f_eval, x, leading_only ? 1 : n);
        if (zta) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return zta;
        }
        /* ProductLog[x] at Infinity: nested-logarithm asymptotic expansion
         * (the x^0 coefficient), not a power series in 1/x. */
        Expr* plw = try_series_productlog_at_infinity(f_eval, x, leading_only ? 0 : n);
        if (plw) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return plw;
        }
        /* Tanh[x] at Infinity: 1 + O[1/x]^(n+1) (the remainder is exponentially
         * small). */
        Expr* th = try_series_tanh_at_infinity(f_eval, x, leading_only ? 0 : n);
        if (th) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return th;
        }
        /* Products of Gamma-type factors: Stirling's expansion. */
        Expr* gam = try_series_gamma_at_infinity(f_eval, x, n, leading_only, assume);
        if (gam) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return gam;
        }
        /* A constant multiple or shift of a special head (-Erf[x], 1 - Erf[x]). */
        Expr* spl = series_inf_split(f_eval, x, n, leading_only, assume);
        if (spl) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return spl;
        }
    }

    /* LogIntegral[x] = Ei(Log[x]) has no Taylor series at x = 0 -- Log[x]
     * drives it into Ei's asymptotic regime, yielding a generalized series
     * whose x^1 coefficient is a series in 1/Log[x]. Emit it directly so
     * naive Taylor-via-D does not hit (and leak) the 1/0 pole of the second
     * derivative. */
    /* ExpIntegralEi[g] with g(x0) = 0 and g not the bare variable: expand the
     * explicit representation EulerGamma + (Log[g] - Log[1/g])/2 +
     * Sum_{k>=1} g^k/(k k!) (valid on both sides of g's zero and off the axis;
     * see try_series_ei_at_zero), whose pieces the composition rules expand.
     * Without it Series[ExpIntegralEi[(5 + 6 Log[x])/6], {x, E^(-5/6), 1}]
     * stayed unevaluated and Limit fell back on a form with a spurious I Pi. */
    if (!leading_only && has_symbol_head(f_eval, "ExpIntegralEi") &&
        f_eval->data.function.arg_count == 1 &&
        !expr_eq(f_eval->data.function.args[0], x) &&
        !expr_free_of(f_eval->data.function.args[0], x) &&
        !has_infinity(x0_eval)) {
        Expr* g = f_eval->data.function.args[0];
        Expr* g0 = simp(series_subst_structural(g, x, x0_eval));
        bool vanishes = g0 && is_lit_zero(g0);
        if (g0) expr_free(g0);
        if (vanishes) {
            int64_t nt = (n < 0 ? 0 : n) + 1;
            Expr** terms = calloc((size_t)nt + 2, sizeof(Expr*));
            size_t nterm = 0;
            terms[nterm++] = mk_symbol("EulerGamma");
            terms[nterm++] = mk_times(make_rational(1, 2),
                mk_plus(mk_fn1("Log", expr_copy(g)),
                        mk_times(expr_new_integer(-1),
                                 mk_fn1("Log", mk_power(expr_copy(g), expr_new_integer(-1))))));
            for (int64_t k = 1; k <= nt; k++) {
                Expr* kfact = eval_and_free(mk_fn1("Factorial", expr_new_integer(k)));
                Expr* denom = eval_and_free(mk_times(expr_new_integer(k), kfact));
                terms[nterm++] = mk_times(mk_power(denom, expr_new_integer(-1)),
                                          mk_power(expr_copy(g), expr_new_integer(k)));
            }
            Expr* rep = simp(expr_new_function(mk_symbol("Plus"), terms, nterm));
            free(terms);
            Expr* r = rep ? do_series_single(rep, x, x0_eval, n, leading_only, assume) : NULL;
            if (rep) expr_free(rep);
            if (r) {
                expr_free(f_eval);
                expr_free(x0_eval);
                return r;
            }
        }
    }
    if (is_lit_zero(x0_eval)) {
        Expr* li = try_series_logintegral_at_zero(f_eval, x, leading_only ? 1 : n, x_sign);
        if (li) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return li;
        }
        /* ExpIntegralEi[x] at x = 0: Ei(0) = -Infinity blocks naive Taylor;
         * emit the DLMF 6.6.2 logarithmic series directly. */
        Expr* ei0 = try_series_ei_at_zero(f_eval, x, leading_only ? 0 : n, x_sign);
        if (ei0) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return ei0;
        }
        /* CosIntegral[x] at x = 0: Ci(0) = -Infinity blocks naive Taylor;
         * emit the DLMF 6.6.2 logarithmic series directly. */
        Expr* ci0 = try_series_cosintegral_at_zero(f_eval, x, leading_only ? 0 : n, x_sign,
                                                   assume);
        if (ci0) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return ci0;
        }
        /* CoshIntegral[x] at x = 0: Chi(0) = -Infinity blocks naive Taylor;
         * emit the logarithmic series directly. */
        Expr* chi0 = try_series_coshintegral_at_zero(f_eval, x, leading_only ? 0 : n, x_sign,
                                                   assume);
        if (chi0) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return chi0;
        }
        /* BesselK[p, x] at x = 0 (integer p): K_p has a pole and a logarithmic
         * branch term, so naive Taylor-via-D cannot produce it. Emit the
         * DLMF 10.31.1 logarithmic series directly. */
        Expr* bk0 = try_series_besselk_at_zero(f_eval, x, leading_only ? 0 : n);
        if (bk0) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return bk0;
        }
        /* BesselY[p, x] at x = 0 (integer p): logarithmic singularity (DLMF
         * 10.8.1), so naive Taylor-via-D cannot produce it. */
        Expr* by0 = try_series_bessely_at_zero(f_eval, x, leading_only ? 0 : n);
        if (by0) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return by0;
        }
        /* LerchPhi[x, s, a] at x = 0 (symbolic s, a): the defining power series,
         * coefficient ((k+a)^2)^(-s/2). Naive Taylor-via-D hits a 0/0 form. */
        Expr* lp0 = try_series_lerchphi_at_zero(f_eval, x, leading_only ? 0 : n);
        if (lp0) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return lp0;
        }
        /* ProductLog[x] at x = 0: closed-form Taylor coefficients (-k)^(k-1)/k!
         * (W'(0) is a 0/0 form, so naive Taylor-via-D fails). */
        Expr* plw0 = try_series_productlog_at_zero(f_eval, x, leading_only ? 1 : n);
        if (plw0) {
            expr_free(f_eval);
            expr_free(x0_eval);
            return plw0;
        }
    }

    /* ProductLog[x] at the branch point x = -1/E: Puiseux series in
     * Sqrt[x + 1/E] (W'(-1/e) = Infinity blocks naive Taylor-via-D). */
    {
        Expr* neg_inv_e = eval_and_free(
            mk_times(expr_new_integer(-1),
                     mk_power(mk_symbol("E"), expr_new_integer(-1))));
        bool at_bp = expr_eq(neg_inv_e, x0_eval);
        expr_free(neg_inv_e);
        if (at_bp) {
            Expr* plbp = try_series_productlog_at_branchpoint(
                f_eval, x, leading_only ? 0 : n);
            if (plbp) {
                expr_free(f_eval);
                expr_free(x0_eval);
                return plbp;
            }
        }
    }

    /* Abs, Sign, Re, Im, Arg, Conjugate of the variable at +Infinity: the
     * x -> 1/u remap hands them to Taylor-via-D at u = 0, which produced
     * Derivative[k][Abs][0] coefficients -- not an expansion.  They are not
     * analytic in 1/x in any neighbourhood of Infinity, so the call is left
     * unevaluated. */
    if (x0_eval->type == EXPR_SYMBOL && x0_eval->data.symbol.name == SYM_Infinity &&
        series_has_nonanalytic_head(f_eval, x)) {
        expr_free(f_eval);
        expr_free(x0_eval);
        return NULL;
    }

    /* Apart preprocessing: if f_eval is (or contains) a rational function
     * in x, decompose it into partial fractions first. Each term in the
     * decomposition is cheaper to expand (c/(a + b*x)^m -> monomial fast
     * path) and avoids the O(N*deg(q)) Newton inversion of the composite
     * denominator. Gated by a cheap check so non-rational inputs pay no
     * overhead. */
    {
        Expr* apart_result = try_apart_preprocess(f_eval, x);
        if (apart_result) {
            expr_free(f_eval);
            f_eval = apart_result;
            /* Re-check the "free of x" early-out after Apart; a rational
             * function whose simplification collapses to a constant would
             * otherwise take the generic path unnecessarily. */
            if (expr_free_of(f_eval, x)) {
                expr_free(x0_eval);
                return f_eval;
            }
        }
    }

    /* Factor out x^alpha for symbolic alpha (e.g. Series[x^a Exp[x], ...]).
     * We detect only the top-level Times case; nested occurrences are rare
     * and harder to match Mathematica's output form on. */
    /* Factor out x^alpha only when the expansion point is 0 or Infinity.
     * At x0 = 0, `x^alpha` literally is the prefactor (Laurent monomial
     * with fractional exponent), and at Infinity we substitute x -> 1/u
     * which turns x^alpha into u^(-alpha), still a clean prefactor. At
     * any other x0, `x^alpha = (x0 + (x-x0))^alpha = x0^alpha (1 + u/x0)^alpha`
     * which the binomial kernel can expand exactly, so pulling `x^alpha`
     * out as a symbolic prefactor would SKIP that expansion and leave
     * trailing factors (e.g. `(x-1)^-2`) computed at the wrong point. */
    Expr* prefactor = NULL;
    Expr* f_used_for_expand = f_eval;
    Expr* f_body_owned = NULL;
    bool at_zero_or_infinity =
        is_lit_zero(x0_eval) ||
        (x0_eval->type == EXPR_SYMBOL &&
         x0_eval->data.symbol.name == SYM_Infinity);
    if (at_zero_or_infinity) {
        Expr* body = NULL;
        Expr* pf = try_factor_power_prefactor(f_eval, x, &body);
        if (pf) {
            prefactor = pf;
            f_body_owned = body;
            f_used_for_expand = body;
        }
    }

    /* Handle expansion at Infinity by substituting x -> 1/u. */
    bool at_infinity = (x0_eval->type == EXPR_SYMBOL &&
                        (x0_eval->data.symbol.name == SYM_Infinity));
    Expr* f_use  = f_used_for_expand;
    Expr* x_use  = x;
    Expr* x0_use = x0_eval;
    Expr* u_sym  = NULL;
    Expr* f_sub_owned = NULL;
    if (at_infinity) {
        u_sym = mk_symbol("$SeriesInvVar$");
        Expr* inv_u = mk_power(expr_copy(u_sym), expr_new_integer(-1));
        f_sub_owned = replace_all_of(f_used_for_expand, x, inv_u);
        expr_free(inv_u);
        f_use = f_sub_owned;
        x_use = u_sym;
        expr_free(x0_eval);
        x0_use = expr_new_integer(0);
    }

    /* target_exp_n is the user-facing O-term exponent, i.e. x^target_exp_n
     * is the smallest power that has been dropped. For Series[f, {x, x0, n}]
     * this is n. For the leading-term form Series[f, x -> x0] we set it to
     * 0 initially, then widen it by scanning the computed series so the
     * O-term lands at the next non-zero exponent (matching Mathematica's
     * extension-on-cancellation behaviour, e.g. Sin[x]-x -> -x^3/6 + O[x]^5). */
    int64_t target_exp_n = leading_only ? 0 : n;
    int64_t order = target_exp_n + 1;
    if (order < 1) order = 1;

    /* Laurent and compound expressions lose O-term accuracy when negative
     * exponents flow through multiplication; we compensate by expanding
     * internally to a padded order, then truncating the result back down
     * to the user-requested O-term. Padding = 12 is chosen to survive
     * deep Laurent expansions like 1/Sin[x]^10 while keeping big-rational
     * coefficient arithmetic (Puiseux, logarithmic) tractable.
     *
     * When x0 is not a literal number, coefficients are symbolic
     * (e.g. Sinh[a], Cosh[a]) and so_inv's O(N^2) symbolic convolution
     * explodes expression size via evaluate(): e.g. Series[Coth[x],
     * {x, a, 1}] with pad=12 would grow unbounded. Cap pad tight in that
     * case -- real poles/roots at a symbolic point are uncommon, and
     * compound expressions still get a couple of correction slots. */
    /* Complex[num, num] (every upper-half-plane pole) and Rational are concrete
     * numbers: so_inv keeps their coefficients numeric and bounded, so they earn
     * the full Laurent pad. Restricting to INTEGER/REAL/BIGINT wrongly demoted a
     * complex pole like I = Complex[0,1] to pad=2, one term short -- the residue
     * at a double/triple complex pole (Fourier/Jordan family) then dropped its
     * product-rule cross term. Only a free/symbolic x0 keeps the tight pad.
     *
     * A SYMBOLIC x0 over a higher-order pole has the same one-term-short failure
     * (e.g. Series[Exp[I z]/(z^2+a^2)^2, {z, I a, 0}] drops its 1/a^3 cross term),
     * but widening the symbolic pad here regresses every symbolic-centre Series
     * consumer -- notably DSolve's power-series / Frobenius methods, where the
     * extra orders in a hot loop blow past per-ODE TimeConstrained budgets. So the
     * tight symbolic pad stays, and the correctness fix lives where it is cheap:
     * residue extraction (residue.c) raises the expansion ORDER until the (z-z0)^-1
     * coefficient agrees across two consecutive orders, which compensates for the
     * tight pad only in the residues that actually need it. */
    bool x0_is_numeric = expr_is_numeric_like(x0_use);
    int64_t pad = x0_is_numeric ? 12 : 2;

    /* The pad is a guess: every order of pole that flows through so_inv /
     * so_mul (an Apart-merged denominator e^7 + e^8, 1/e^k squared up by
     * so_pow_int) costs one order of relative precision, so a pole of order
     * k >= 7 consumes the whole pad and the expansion comes back SHORT of the
     * requested O-term.  Returning it short was a silent precision loss:
     * Series[Sqrt[(1+e)^2+e^6]/(e^7 (1+e)), {e,0,0}] gave 1/e^7 + O[e]^-1
     * and SeriesCoefficient read the missing e^-1 coefficient as 0 -- a
     * zero residue that made ParallelMixedTower certify an elementary
     * integral non-elementary.  So the expansion is repeated, wider, until it
     * reaches the requested order.  There is no round limit and no work
     * budget; three kinds of shortfall, each with its own widening:
     *
     *   1. MEASURED: the series came back with an O-term below the request.
     *      Widen by exactly the shortfall (extrapolated by the last round's
     *      yield when the loss grows with the order).  The tight symbolic pad
     *      stays (see above), so a symbolic centre pays for a wider expansion
     *      only when the first one is measurably short -- the common,
     *      DSolve-style expansion that already reaches its O-term costs
     *      nothing extra.
     *   2. VANISHED: a denominator or fractional-power base was zero to the
     *      whole internal order (1/(x^20 + x^21), x^13/Sin[x^13] at
     *      {x, 0, 0}, the g[f[x]] of a deep cancellation that vanishes to
     *      x^165).  The node that vanished is known (g_so_vanish_node), and
     *      its valuation is DERIVED on its own (series_valuation_hint: the
     *      structural rules for products, powers and compositions, the
     *      common-argument rule for a sum of functions of one inner
     *      expression, and only failing those an expansion of that node
     *      alone), so the internal order moves to request + deficit in one
     *      step instead of doubling the whole expansion blindly.
     *   3. LEADING-TERM form x -> x0 with every computed coefficient zero:
     *      the valuation of f itself is derived the same way.
     *
     * Only when no valuation can be derived does the order double.
     *
     * Termination.  A function analytic at x0 -- or Laurent or Puiseux
     * there -- that is not identically zero has a FINITE valuation v, and
     * every quantity the loop compares against grows with the internal
     * order: a doubling or derived step therefore reaches v + request after
     * finitely many rounds.  What could keep it widening forever is an
     * IDENTICALLY ZERO expression (Sin[x]^2 + Cos[x]^2 - 1 as a denominator
     * or in leading-term form): after the first blind round that expression
     * is put to the zero test (zero_test_decide), and a zero verdict (or an
     * undecided one) ends the loop -- a vanished denominator declines, an
     * identically zero leading-term input answers 0.  An essential
     * singularity or flat function (Exp[-1/x^2]) never comes back as a zero
     * series: its expansion declines structurally, which is a genuine
     * decline and leaves the loop at once.  A measured shortfall that makes
     * no progress between two rounds (a kernel whose series is inherently
     * finite) also ends it, with the honest O-term it has.  The cooperative
     * poll (so_poll_abort) ends any round early under TimeConstrained,
     * MemoryConstrained or an interrupt. */
    /* Side of the expansion point, for the branch phase of fractional powers
     * (so_pow_lead_coef): +Infinity is the u = 1/x > 0 remap; at a finite
     * point only an assumption (x > x0 / x < x0) decides it. */
    int tsign = 0;
    if (at_infinity) tsign = 1;
    else if (assume) {
        Expr* t = series_build_xmx0(x_use, x0_use);
        tsign = series_real_sign(t, assume);
        expr_free(t);
    }
    SeriesObj* s = NULL;
    int64_t internal_order = order + pad;
    /* The Taylor-via-D kernel stops at target_order + 2 whatever the pad
     * (its coefficients are independent, so padding them buys nothing in one
     * pass), so a widening round raises the target with the order: otherwise
     * f[x]/x^3 at {x, 0, 0} stayed one term short however wide the pad. */
    int64_t ctx_target = order;
    int64_t prev_have = INT64_MIN, prev_grow = 0;   /* measured rounds' yield */
    bool blind_tested = false;                      /* zero test spent */
    bool ident_zero = false;                        /* f is identically 0 */
    SeriesCtx ctx;
    for (int round = 0; ; round++) {
        SeriesCtx c0 = {
            x_use, x0_use, internal_order, ctx_target,
            /* allow_branch_wrap */ true,
            /* pending_add_const  */ NULL,
            /* pending_log_coef   */ NULL,
            /* pending_discriminator */ NULL,
            /* assume */ assume,
            /* tsign */ tsign,
        };
        ctx = c0;
        int saved_vanished = g_so_vanished;
        Expr* saved_vnode = g_so_vanish_node;
        g_so_vanished = 0;
        g_so_vanish_node = NULL;
        s = series_expand(f_use, &ctx);
        bool vanished = g_so_vanished != 0;
        Expr* vnode = g_so_vanish_node;
        g_so_vanished = saved_vanished;
        g_so_vanish_node = saved_vnode;
        if (g_so_overflow || so_poll_abort()) { if (vnode) expr_free(vnode); break; }
        int64_t grow = 0;                                   /* exponent units */
        if (!s) {
            if (!vanished) { if (vnode) expr_free(vnode); break; }   /* a genuine decline */
            /* 2. VANISHED: derive the valuation of the node that vanished.
             * A Power[D, -k] needs D to its valuation and k times that much
             * relative precision; any other node's pole order is -v. */
            Expr* node = vnode ? vnode : f_use;
            Expr* D = node;
            SoRat k = { 1, 1 };
            if (has_symbol_head(node, "Power") && node->data.function.arg_count == 2 &&
                so_rat_of(node->data.function.args[1], &k) && k.n < 0) {
                D = node->data.function.args[0];
                k.n = -k.n;
            } else {
                k.n = -1;                                   /* a pole: -v(node) */
            }
            SoRat v;
            int hv = series_valuation_hint(D, x_use, x0_use, assume, tsign, pad, 1, &v);
            if (hv == 1 && k.n > 0) {
                int64_t need = so_rat_ceil_mul(v, k);       /* order D must reach */
                if (need > 0 && !ci_add_i64(need, pad, &grow)) {
                    if (grow > internal_order - order) grow -= internal_order - order;
                    else grow = pad;
                } else {
                    grow = 0;
                }
            }
            if (grow <= 0) {
                /* No valuation: the vanishing part might be identically zero.
                 * Settle that once, then double. */
                if (!blind_tested && round >= 1) {
                    blind_tested = true;
                    ZeroTestResult zt = zero_test_decide(D);
                    if (zt != ZERO_TEST_FALSE) { if (vnode) expr_free(vnode); break; }
                }
                grow = internal_order - order > pad ? internal_order - order : pad;
            }
            if (vnode) expr_free(vnode);
        } else if (leading_only) {
            if (vnode) expr_free(vnode);
            if (so_first_nonzero_exp(s, s->nmin) != INT64_MAX) break;
            /* 3. LEADING-TERM form, zero to the internal order. */
            SoRat v;
            int hv = series_valuation_hint(f_use, x_use, x0_use, assume, tsign, pad, 0, &v);
            if (hv == -1) { ident_zero = true; so_free(s); s = NULL; break; }
            if (hv == 1) {
                int64_t need = so_rat_ceil_mul(v, (SoRat){ 1, 1 });
                if (need >= 0 && !ci_add_i64(need, pad + 1, &grow))
                    grow = grow > internal_order ? grow - internal_order : 0;
                else
                    grow = 0;
            }
            if (grow <= 0) {
                if (!blind_tested && round >= 1) {
                    blind_tested = true;
                    ZeroTestResult zt = zero_test_decide(f_use);
                    if (zt == ZERO_TEST_TRUE) { ident_zero = true; so_free(s); s = NULL; break; }
                    if (zt == ZERO_TEST_UNKNOWN) break;     /* left unevaluated below */
                }
                grow = internal_order - order > pad ? internal_order - order : pad;
            }
        } else {
            if (vnode) expr_free(vnode);
            /* 1. MEASURED shortfall. */
            int64_t want;                                   /* numerator units */
            if (ci_mul_i64(target_exp_n, s->den, &want) || want == INT64_MAX) break;
            want += 1;
            if (s->order >= want) break;
            int64_t have = s->order / s->den;               /* exponent units */
            /* No progress since the last round: the shortfall is not a pad
             * effect (an inherently finite kernel); keep the honest O-term. */
            if (prev_have != INT64_MIN && have <= prev_have) break;
            grow = (want - s->order + s->den - 1) / s->den;
            /* The last round bought have - prev_have orders for prev_grow:
             * when the loss grows with the order, extrapolate. */
            if (prev_have != INT64_MIN && have - prev_have < prev_grow) {
                int64_t scaled;
                if (!ci_mul_i64(grow, prev_grow, &scaled)) {
                    int64_t g2 = scaled / (have - prev_have);
                    if (g2 > grow) grow = g2;
                }
            }
            prev_have = have;
            prev_grow = grow;
            if (grow <= 0) break;
        }
        if (ctx.pending_add_const) { expr_free(ctx.pending_add_const); ctx.pending_add_const = NULL; }
        if (ctx.pending_log_coef) { expr_free(ctx.pending_log_coef); ctx.pending_log_coef = NULL; }
        if (ctx.pending_discriminator) { expr_free(ctx.pending_discriminator); ctx.pending_discriminator = NULL; }
        if (s) { so_free(s); s = NULL; }
        int64_t next, nt;
        if (ci_add_i64(internal_order, grow, &next) || ci_add_i64(ctx_target, grow, &nt)) {
            g_so_overflow |= SO_OVF_GRID;                    /* past int64: cannot be held */
            break;
        }
        internal_order = next;
        ctx_target = nt;
    }
    if (ident_zero) {
        /* The leading-term form of an identically zero input: its value. */
        if (ctx.pending_add_const) expr_free(ctx.pending_add_const);
        if (ctx.pending_log_coef) expr_free(ctx.pending_log_coef);
        if (ctx.pending_discriminator) expr_free(ctx.pending_discriminator);
        if (at_infinity) { expr_free(f_sub_owned); expr_free(u_sym); expr_free(x0_use); }
        else             expr_free(x0_eval);
        if (f_body_owned) expr_free(f_body_owned);
        expr_free(f_eval);
        if (prefactor) expr_free(prefactor);
        return expr_new_integer(0);
    }
    /* A leading-term call whose expansion is zero to every order tried has no
     * leading term to report: leave it unevaluated. */
    if (s && leading_only && so_first_nonzero_exp(s, s->nmin) == INT64_MAX) {
        so_free(s);
        s = NULL;
    }
    Expr* result = NULL;
    if (s) {
        /* Scan for leading-term extension in the rule form: find the first
         * non-zero coefficient at exponent e1, then the next at e2, and
         * place the O-term at e2 (or e1+1 if no next term within the
         * internal expansion, or at the original target otherwise). */
        /* so_first_nonzero_exp counts in grid steps of 1/den, so the O-term
         * is placed in grid units too: at the next nonzero term, else one
         * whole exponent past the leading one (Sqrt[x] + x -> Sqrt[x] +
         * O[x]; reading the grid step as an exponent put it at x^2).  It is
         * never placed below x^1. */
        int64_t lead_target_num = 0;
        if (leading_only) {
            int64_t e1 = so_first_nonzero_exp(s, s->nmin);  /* found: checked above */
            int64_t e2 = so_first_nonzero_exp(s, e1 + 1);
            lead_target_num = (e2 != INT64_MAX) ? e2 : e1 + s->den;
            if (lead_target_num < s->den) lead_target_num = s->den;
        }
        /* Truncate to the user-facing O-term exponent.
         * User asked for x^target_exp_n to be the first dropped term.
         * In the series's internal denominator this is target_exp_n*den
         * plus one step: terms at exponents strictly less than
         * target_exp_n + 1/den are kept, and the O-term is placed at
         * the next valid step beyond target_exp_n. */
        int64_t target_num;
        if (leading_only) {
            target_num = lead_target_num;        /* O-term exactly there. */
        } else if (ci_mul_i64(target_exp_n, s->den, &target_num) ||
                   target_num == INT64_MAX) {
            target_num = INT64_MAX;              /* past any real order: keep all */
        } else {
            target_num += 1;
        }
        if (s->order > target_num) {
            /* A series that vanishes past the target is O[x]^target. */
            SeriesObj* t = so_alloc(s->x, s->x0, s->nmin < target_num ? s->nmin : target_num,
                                    target_num, s->den);
            for (size_t i = 0; i < t->coef_count && i < s->coef_count; i++) {
                so_set_coef(t, i, expr_copy(s->coefs[i]));
            }
            so_free(s);
            s = t;
        }
        if (at_infinity) {
            Expr* inv_x = mk_power(expr_copy(x), expr_new_integer(-1));
            expr_free(s->x);
            s->x = inv_x;
            /* Coefficients computed during expansion may still reference the
             * internal inverse variable u = $SeriesInvVar$ -- any part of
             * the input that ended up treated as "constant in u" keeps it
             * in closed form (Log[x] expands to Log[1/u] -> -Log[u], which
             * is constant in u and so lives in the coefficient). Substitute
             * u -> 1/x in every coefficient so $SeriesInvVar$ never leaks
             * back to the user. simp() normalises 1/(1/x) back to x. */
            Expr* u_to_inv_x = mk_power(expr_copy(x), expr_new_integer(-1));
            for (size_t ci = 0; ci < s->coef_count; ci++) {
                Expr* new_c = replace_all_of(s->coefs[ci], u_sym, u_to_inv_x);
                Expr* simp_c = simp(new_c);
                expr_free(s->coefs[ci]);
                s->coefs[ci] = simp_c;
            }
            expr_free(u_to_inv_x);
        }
        /* Assumption-aware cleanup of the final, user-visible coefficients:
         * Sqrt[a^2] -> a, Abs[a] -> a, Log[a^p] -> p Log[a], etc. under the
         * assumptions. Guarded on ctx.assume, and apply_assumption_rules only
         * rewrites subterms keyed on symbols the ctx proves positive/negative/
         * real/integer/even -- a coefficient free of such symbols (the entire
         * no-assumption case) is returned structurally unchanged, so the legacy
         * path is byte-for-byte identical. Intermediate coefficient arithmetic
         * is deliberately NOT touched; only the emitted coefficients are cleaned. */
        if (ctx.assume) {
            for (size_t ci = 0; ci < s->coef_count; ci++) {
                /* A purely numeric coefficient keys on no assumed symbol;
                 * the positive-real cascade would only respell it
                 * (Sqrt[Pi/2] -> Sqrt[Pi]/Sqrt[2]). Leave it as computed. */
                if (expr_is_numeric_quantity(s->coefs[ci])) continue;
                /* Nor does one that mentions no assumed symbol: the cascade
                 * would otherwise apply its positive-real rewrites to free
                 * parameters (Sqrt[E^(4 c)] -> E^(2 c) under x > 0, false for
                 * complex c) -- which a Limit side probe (x > x0) exposed. */
                if (!coef_mentions_assumed_symbol(s->coefs[ci], ctx.assume)) continue;
                /* The positive-real Log/Power cascade first: the per-symbol
                 * rules below do not reach a radical of a PRODUCT, so
                 * Sqrt[a^2 b^2]/(2 a^2 b^2) stayed put under a, b > 0 while
                 * the order-0 coefficient (computed by substitution) was a b. */
                Expr* lx = apply_logexp_rules(s->coefs[ci], ctx.assume);
                if (lx) { expr_free(s->coefs[ci]); s->coefs[ci] = lx; }
                Expr* cleaned = apply_assumption_rules(s->coefs[ci], ctx.assume);
                if (cleaned) {
                    expr_free(s->coefs[ci]);
                    s->coefs[ci] = cleaned;
                }
            }
        }
        result = so_to_expr(s);
        so_free(s);
    }

    /* MMA-faithful branch-point wrapper. A top-level branch-point handler
     * populated ctx.pending_* with (add_const, log_coef, discriminator).
     * Build
     *     Plus[ add_const,
     *           Times[ log_coef, Log[x - x0] ],   (omitted if log_coef NULL)
     *           Times[ discriminator, result ] ]
     * (omitting trivial 0/1 factors). For at_infinity the substituted variable
     * makes the metadata's x/x0 stale; just discard the wrapper there. */
    if (result && !at_infinity && ctx.pending_discriminator) {
        Expr** parts = calloc(3, sizeof(Expr*));
        size_t pc = 0;
        if (ctx.pending_add_const && !is_lit_zero(ctx.pending_add_const)) {
            parts[pc++] = ctx.pending_add_const;
            ctx.pending_add_const = NULL;
        }
        if (ctx.pending_log_coef) {
            parts[pc++] = build_log_term(ctx.pending_log_coef, x, x0_eval);
        }
        Expr* wrapped_series = simp(mk_times(ctx.pending_discriminator, result));
        ctx.pending_discriminator = NULL;
        parts[pc++] = wrapped_series;
        Expr* sum;
        if (pc == 1) { sum = parts[0]; free(parts); }
        else         { sum = expr_new_function(mk_symbol("Plus"), parts, pc); free(parts); }
        result = simp(sum);
    }
    /* Clean up any remaining pending metadata (e.g. if the wrap was skipped). */
    if (ctx.pending_add_const)     { expr_free(ctx.pending_add_const);     ctx.pending_add_const = NULL; }
    if (ctx.pending_log_coef)      { expr_free(ctx.pending_log_coef);      ctx.pending_log_coef = NULL; }
    if (ctx.pending_discriminator) { expr_free(ctx.pending_discriminator); ctx.pending_discriminator = NULL; }

    if (at_infinity) { expr_free(f_sub_owned); expr_free(u_sym); expr_free(x0_use); }
    else             expr_free(x0_eval);
    if (f_body_owned) expr_free(f_body_owned);
    expr_free(f_eval);

    /* Wrap the result in the factored-out prefactor, if any. We keep the
     * factorisation at the *expression* level (Times[x^a, SeriesData[...]])
     * so the SeriesData printer still formats the series and the outer
     * Times adds the symbolic x^a factor. */
    if (prefactor) {
        if (!result) { expr_free(prefactor); return NULL; }
        Expr* wrapped = mk_times(prefactor, result);
        return wrapped;
    }
    return result;
}

/* A compound expansion variable -- g[q], a[1], Log[y], Derivative[1][f][x] --
 * is accepted as the reference accepts it: anything that is not a numeric
 * quantity and not built by Plus, Times or Power (x^2 and x + y stay
 * Series::ivar).  Like D, the variable is treated as an independent symbol:
 * every occurrence in the body and the spec is replaced by a fresh symbol, the
 * expansion runs on that, and the variable is put back into the result
 * (SeriesData[g[q], 0, {f[0], f'[0], f''[0]/2}, 0, 3, 1]).  Returns the
 * result, or NULL when no spec has a compound variable or the expansion of
 * the substituted call declines. */
static bool series_compound_var_ok(const Expr* v) {
    if (v->type != EXPR_FUNCTION) return false;
    if (v->data.function.head->type == EXPR_SYMBOL) {
        const char* h = v->data.function.head->data.symbol.name;
        if (h == SYM_Plus || h == SYM_Times || h == SYM_Power) return false;
    }
    return !expr_is_numeric_quantity(v);
}

/* Structural substitution (no evaluation): an owned copy of `e` with every
 * subexpression equal to `from` replaced by `to`. */
static Expr* series_subst_structural(const Expr* e, const Expr* from, const Expr* to) {
    if (expr_eq((Expr*)e, (Expr*)from)) return expr_copy((Expr*)to);
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** args = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++)
        args[i] = series_subst_structural(e->data.function.args[i], from, to);
    Expr* h = series_subst_structural(e->data.function.head, from, to);
    Expr* out = expr_new_function(h, args, n);
    free(args);
    return out;
}

static Expr* series_with_compound_vars(Expr* res, Expr* (*self)(Expr*)) {
    size_t n = res->data.function.arg_count;
    Expr* call = NULL;                 /* rewritten call, once one is needed */
    Expr** froms = NULL; Expr** tos = NULL; size_t nsub = 0;
    for (size_t i = 1; i < n; i++) {
        Expr* sp = (call ? call : res)->data.function.args[i];
        if (sp->type != EXPR_FUNCTION) continue;
        size_t ac = sp->data.function.arg_count;
        bool is_spec = (has_symbol_head(sp, "List") && ac >= 2) ||
                       (has_symbol_head(sp, "Rule") && ac == 2);
        if (!is_spec || !series_compound_var_ok(sp->data.function.args[0])) continue;
        char name[64];
        snprintf(name, sizeof name, "Series`Private`var%zu", nsub + 1);
        Expr* sym = mk_symbol(name);
        Expr* var = expr_copy(sp->data.function.args[0]);
        Expr* src = call ? call : res;
        Expr* next = series_subst_structural(src, var, sym);
        if (call) expr_free(call);
        call = next;
        froms = (Expr**)realloc(froms, sizeof(Expr*) * (nsub + 1));
        tos = (Expr**)realloc(tos, sizeof(Expr*) * (nsub + 1));
        froms[nsub] = sym; tos[nsub] = var; nsub++;
    }
    if (!call) return NULL;
    Expr* out = NULL;
    /* The body's arguments are evaluated afresh on the substituted symbol
     * (f[s] may evaluate differently than f[g[q]] did), then the expansion
     * runs; putting the variable back is structural, then one evaluation. */
    Expr* ev = eval_and_free(expr_copy(call));
    if (ev->type == EXPR_FUNCTION && expr_eq(ev->data.function.head, res->data.function.head)) {
        expr_free(ev);
        out = NULL;
    } else {
        out = ev;
    }
    if (out) {
        for (size_t k = 0; k < nsub; k++) {
            Expr* back = series_subst_structural(out, froms[k], tos[k]);
            expr_free(out);
            out = back;
        }
        out = eval_and_free(out);
    }
    (void)self;
    expr_free(call);
    for (size_t k = 0; k < nsub; k++) { expr_free(froms[k]); expr_free(tos[k]); }
    free(froms); free(tos);
    return out;
}

/* Restore the exact expansion points of an inexact Series round trip.
 *
 * Series of an inexact expression runs the exact core on a rationalised copy
 * and numericalises the result.  N leaves a SeriesData's order fields exact
 * (numeric.c), but it also numericalises the point, and an exact point the
 * user wrote must stay exact: Series[Exp[0.5 x], {x, 0, 3}] is
 * SeriesData[x, 0, {1., 0.5, 0.125, 0.0208333}, 0, 4, 1], as in the reference.
 * A point of 0. made Normal produce powers of (0. + x) and kept the series from
 * combining with an exact series at the same point.
 *
 * For every spec {x, x0, n} (or x -> x0) whose x0 is free of inexact numbers,
 * each SeriesData in `out` in the variable x -- at the top, threaded over a
 * List, or nested as a coefficient of a multivariate series -- gets x0 back.
 * Mutates `out` in place (it is freshly built and owned by the caller). */
static void series_restore_exact_points_in(Expr* e, const Expr* x, const Expr* x0) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_SeriesData
        && e->data.function.arg_count == 6
        && expr_eq(e->data.function.args[0], (Expr*)x)
        && !expr_eq(e->data.function.args[1], (Expr*)x0)) {
        expr_free(e->data.function.args[1]);
        e->data.function.args[1] = expr_copy((Expr*)x0);
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        series_restore_exact_points_in(e->data.function.args[i], x, x0);
}

static Expr* series_restore_exact_points(Expr* out, const Expr* res) {
    if (!out) return out;
    for (size_t i = 1; i < res->data.function.arg_count; i++) {
        Expr* spec = res->data.function.args[i];
        Expr* x = NULL; Expr* x0 = NULL;
        if (has_symbol_head(spec, "List") && spec->data.function.arg_count == 3) {
            x = spec->data.function.args[0]; x0 = spec->data.function.args[1];
        } else if (has_symbol_head(spec, "Rule") && spec->data.function.arg_count == 2) {
            x = spec->data.function.args[0]; x0 = spec->data.function.args[1];
        }
        if (!x || x->type != EXPR_SYMBOL || internal_contains_inexact(x0)) continue;
        Expr* x0e = eval_and_free(expr_copy(x0));
        if (x0e && !internal_contains_inexact(x0e))
            series_restore_exact_points_in(out, x, x0e);
        expr_free(x0e);
    }
    return out;
}

/* ComplexInfinity, or an infinity in a non-real direction (DirectedInfinity[I]
 * evaluates to I Infinity, DirectedInfinity[1 + I] to (1 + I)/Sqrt[2]
 * Infinity); +-Infinity are the real ones. */
static bool series_is_complex_infinity(const Expr* x0) {
    if (x0->type == EXPR_SYMBOL) return x0->data.symbol.name == SYM_ComplexInfinity;
    if (x0->type != EXPR_FUNCTION) return false;
    if (x0->data.function.head->type == EXPR_SYMBOL &&
        x0->data.function.head->data.symbol.name == SYM_DirectedInfinity)
        return true;
    switch (infinity_direction(x0, NULL)) {
        case INF_DIR_I: case INF_DIR_NEG_I: case INF_DIR_CINF: case INF_DIR_OTHER:
            return true;
        default:
            return false;
    }
}

/* Is e a rational function of x: built from x and x-free subexpressions by
 * Plus, Times and integer Powers? */
static bool series_rational_in(const Expr* e, const Expr* x) {
    if (expr_free_of((Expr*)e, (Expr*)x)) return true;
    if (e->type == EXPR_SYMBOL) return expr_eq((Expr*)e, (Expr*)x);
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    if (h == SYM_Power)
        return n == 2 && e->data.function.args[1]->type == EXPR_INTEGER &&
               series_rational_in(e->data.function.args[0], x);
    if (h != SYM_Plus && h != SYM_Times) return false;
    for (size_t i = 0; i < n; i++)
        if (!series_rational_in(e->data.function.args[i], x)) return false;
    return true;
}

/* Series[body, specs[0], ..., specs[n-1], Assumptions -> assm], evaluated.
 * Consumes `body`; borrows the specs and assm. */
static Expr* series_call_rest(Expr* body, Expr** specs, size_t n, Expr* assm) {
    size_t extra = assm ? 1 : 0;
    Expr** args = calloc(n + 1 + extra, sizeof(Expr*));
    args[0] = body;
    for (size_t j = 0; j < n; j++) args[j + 1] = expr_copy(specs[j]);
    if (assm) args[n + 1] = mk_fn2("Rule", mk_symbol("Assumptions"), expr_copy(assm));
    Expr* call = expr_new_function(mk_symbol("Series"), args, n + 1 + extra);
    free(args);
    return eval_and_free(call);
}

/* Does e contain a SeriesData in the variable x? */
static bool series_has_sd_in(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (is_series_data(e) && expr_eq(e->data.function.args[0], (Expr*)x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (series_has_sd_in(e->data.function.args[i], x)) return true;
    return false;
}

/* Is e free of the variable of every spec in specs[0..n)? */
static bool series_free_of_spec_vars(const Expr* e, Expr** specs, size_t n) {
    for (size_t j = 0; j < n; j++) {
        Expr* v; Expr* v0; int64_t k; bool lead;
        if (!parse_series_spec(specs[j], &v, &v0, &k, &lead)) return false;
        if (!expr_free_of((Expr*)e, v)) return false;
    }
    return true;
}

/* Apply the remaining expansion specs of a multivariate Series to the result
 * `r` of the expansion in the outer variable x.  Consumes r; returns the
 * result, or NULL to leave the whole call unevaluated.
 *
 *   - SeriesData in x: each coefficient is expanded in the remaining
 *     variables (the coefficients are what depend on them).
 *   - No SeriesData in x anywhere (r free of x, or a body whose x-dependence
 *     is not a power series, x^a E^y): r as a whole is expanded in the
 *     remaining variables -- x is a constant to them.
 *   - Times around one SeriesData in x: a factor free of x but not of the
 *     remaining variables is a constant of the x-expansion, so it is
 *     multiplied into the coefficients before they are expanded; a factor
 *     free of the remaining variables (x^a) stays outside untouched.
 *   - Plus: each term on its own, by the same rules, except that a term
 *     without a SeriesData in x must be free of the remaining variables (a
 *     series in y could not be added to a series in x with series-in-y
 *     coefficients without restructuring both).
 * Anything else -- a factor depending on both x and an inner variable
 * outside the series, two series factors -- declines: answering with the
 * inner variables left unexpanded would silently skip them. */
/* A fresh copy of the SeriesData sd with each coefficient c replaced by
 * Series[factor c, specs...] (factor omitted when NULL).  Borrows sd. */
static Expr* series_sd_map_rest(const Expr* sd, const Expr* factor, Expr** specs,
                                size_t n, Expr* assm) {
    const Expr* cl = sd->data.function.args[2];
    size_t k = cl->data.function.arg_count;
    Expr** nc = malloc(sizeof(Expr*) * (k ? k : 1));
    for (size_t i = 0; i < k; i++) {
        Expr* c = expr_copy(cl->data.function.args[i]);
        if (factor) c = mk_times(expr_copy((Expr*)factor), c);
        nc[i] = series_call_rest(c, specs, n, assm);
    }
    Expr* list = expr_new_function(mk_symbol("List"), nc, k);
    free(nc);
    Expr* sargs[6] = { expr_copy(sd->data.function.args[0]),
                       expr_copy(sd->data.function.args[1]), list,
                       expr_copy(sd->data.function.args[3]),
                       expr_copy(sd->data.function.args[4]),
                       expr_copy(sd->data.function.args[5]) };
    return mk_fn(mk_symbol("SeriesData"), sargs, 6);
}

static bool series_is_sd_in(const Expr* e, const Expr* x) {
    return is_series_data(e) && expr_eq(e->data.function.args[0], (Expr*)x) &&
           has_symbol_head(e->data.function.args[2], "List");
}

static Expr* series_inner_specs(Expr* r, Expr* x, Expr** specs, size_t n, Expr* assm) {
    if (!r) return NULL;
    if (series_is_sd_in(r, x)) {
        Expr* out = series_sd_map_rest(r, NULL, specs, n, assm);
        expr_free(r);
        return out;
    }
    if (!series_has_sd_in(r, x)) return series_call_rest(r, specs, n, assm);
    bool is_times = has_symbol_head(r, "Times");
    if (!is_times && !has_symbol_head(r, "Plus")) { expr_free(r); return NULL; }
    size_t m = r->data.function.arg_count;
    if (is_times) {
        size_t sd_at = m;
        Expr* absorb = NULL;            /* product of the factors to push in */
        for (size_t i = 0; i < m; i++) {
            Expr* a = r->data.function.args[i];
            if (series_has_sd_in(a, x)) {
                if (sd_at != m || !series_is_sd_in(a, x)) { sd_at = m + 1; break; }
                sd_at = i;
            } else if (!series_free_of_spec_vars(a, specs, n)) {
                if (!expr_free_of(a, x)) { sd_at = m + 1; break; }
                absorb = absorb ? mk_times(absorb, expr_copy(a)) : expr_copy(a);
            }
        }
        if (sd_at >= m) { if (absorb) expr_free(absorb); expr_free(r); return NULL; }
        Expr* nsd = series_sd_map_rest(r->data.function.args[sd_at], absorb, specs, n, assm);
        if (absorb) expr_free(absorb);
        Expr** fs = calloc(m, sizeof(Expr*));
        size_t k = 0;
        for (size_t i = 0; i < m; i++) {
            Expr* a = r->data.function.args[i];
            if (i == sd_at) fs[k++] = nsd;
            else if (series_free_of_spec_vars(a, specs, n)) fs[k++] = expr_copy(a);
        }
        Expr* prod = expr_new_function(mk_symbol("Times"), fs, k);
        free(fs);
        expr_free(r);
        return simp(prod);
    }
    Expr** ts = calloc(m, sizeof(Expr*));
    for (size_t i = 0; i < m; i++) {
        Expr* a = r->data.function.args[i];
        Expr* t = NULL;
        if (series_has_sd_in(a, x)) t = series_inner_specs(expr_copy(a), x, specs, n, assm);
        else if (series_free_of_spec_vars(a, specs, n)) t = expr_copy(a);
        if (!t) {
            for (size_t j = 0; j < i; j++) expr_free(ts[j]);
            free(ts);
            expr_free(r);
            return NULL;
        }
        ts[i] = t;
    }
    Expr* sum = expr_new_function(mk_symbol("Plus"), ts, m);
    free(ts);
    expr_free(r);
    return simp(sum);
}

Expr* builtin_series(Expr* res) {
    /* Assumptions :> a is Assumptions -> a (it was taken for one more
     * expansion spec and threaded into every coefficient); Assumptions ->
     * Automatic, the registered default, is no option (options.h). */
    {
        static const OptDefault defaults[] = { { "Assumptions", "Automatic" } };
        bool handled;
        Expr* r = options_call_normalized(res, builtin_series, defaults, 1, &handled);
        if (handled) return r;
    }
    /* An Assumptions -> lo < x < hi option is read as the Inequality it
     * abbreviates (the assumption readers are written against Inequality). */
    { Expr* cc = comparison_chains_assumptions_call(res); if (cc) return cc; }
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;

    {
        Expr* cv = series_with_compound_vars(res, builtin_series);
        if (cv) return cv;
    }

    /* The expansion variable must be a symbol (see series_spec_vars_ok). This
     * must precede every other branch: each of them reads the spec. */
    if (!series_spec_vars_ok(res, 1, SERIES_IVAR_SERIES, "Series")) return NULL;

    /* Series uses PolynomialQuotient/Remainder, GCD and Together while
     * extracting the leading-term expansion — coefficients must be
     * rational. Convert inexact inputs, run, and numericalise the
     * resulting series back. */
    if (internal_args_contain_inexact(res)) {
        /* A plain Taylor expansion of real analytic operations is computed
         * numerically, on the same rationalised input (series_numeric.h): the
         * exact expansion of 2^(z/2 + 1) carries Log[2]^k symbolically, and
         * its 30th power cost ~30 ms of symbolic convolution for coefficients
         * the round trip then rounds to doubles.  Anything else (a pole, a
         * branch point, a symbolic parameter) declines to the exact path. */
        Expr* fast = series_inexact_taylor(res);
        if (fast) return fast;
        return series_restore_exact_points(
            internal_rationalize_then_numericalize(res, builtin_series), res);
    }

    Expr* f = res->data.function.args[0];
    /* A LinkedList maps as a List does (below): one Series per element, the
     * answers in a new LinkedList (linkedlist.h, ll_map_arg). */
    if (f->type == EXPR_LINKEDLIST) return ll_map_arg(res, 0);

    /* List threading on the first argument (not ATTR_LISTABLE since the
     * specs must not thread).  Equations and inequalities thread the same
     * way: Series[lhs == rhs, spec] is Series[lhs, spec] == Series[rhs, spec]
     * (audit Series#2 -- the relation used to be expanded as a function of
     * x, giving True/False coefficients). */
    if (has_symbol_head(f, "List") || has_symbol_head(f, "Equal") ||
        has_symbol_head(f, "Unequal") || has_symbol_head(f, "Less") ||
        has_symbol_head(f, "LessEqual") || has_symbol_head(f, "Greater") ||
        has_symbol_head(f, "GreaterEqual")) {
        size_t n = f->data.function.arg_count;
        Expr** threaded = calloc(n, sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            Expr** new_args = calloc(res->data.function.arg_count, sizeof(Expr*));
            new_args[0] = expr_copy(f->data.function.args[i]);
            for (size_t j = 1; j < res->data.function.arg_count; j++) {
                new_args[j] = expr_copy(res->data.function.args[j]);
            }
            Expr* call = expr_new_function(mk_symbol("Series"), new_args,
                                           res->data.function.arg_count);
            free(new_args);   /* expr_new_function adopts the elements, not the
                               * array -- as the multivariate path below does. */
            threaded[i] = eval_and_free(call);
        }
        Expr* lst = expr_new_function(expr_copy(f->data.function.head), threaded, n);
        free(threaded);
        return lst;
    }

    /* Separate the Assumptions option (if present) from the expansion specs.
     * Series[f, spec..., Assumptions -> assm]: the option may appear in any
     * trailing position. We pull it out so it is not mistaken for an extra
     * expansion spec (a leading-order spec `x -> x0` is also a Rule, so we
     * key on the LHS symbol being exactly Assumptions). `assm` and the
     * entries of `specs` borrow pointers into `res`. */
    size_t raw_count = res->data.function.arg_count - 1;
    Expr** raw = res->data.function.args + 1;
    Expr* assm = NULL;
    Expr** specs = calloc(raw_count, sizeof(Expr*));
    size_t spec_count = 0;
    for (size_t i = 0; i < raw_count; i++) {
        Expr* s = raw[i];
        if (has_symbol_head(s, "Rule") && s->data.function.arg_count == 2 &&
            s->data.function.args[0]->type == EXPR_SYMBOL &&
            s->data.function.args[0]->data.symbol.name == SYM_Assumptions) {
            assm = s->data.function.args[1];
            continue;
        }
        specs[spec_count++] = s;
    }
    if (spec_count == 0) { free(specs); return NULL; }

    /* Build the effective assumption context once (Assumptions option, else
     * ambient $Assumptions / Assuming[]). NULL == legacy assumption-free path.
     * Freed on every path below that returns after this point. */
    AssumeCtx* actx = series_effective_assumptions(assm);

    /* Multivariate: process right-to-left. Expand f first in the rightmost
     * variable, which produces a series whose coefficients are themselves
     * expressions in the remaining variables. Then expand each coefficient
     * in the next variable. */
    if (spec_count == 1) {
        Expr* x_arg; Expr* x0_arg; int64_t n_val; bool leading;
        if (!parse_series_spec(specs[0], &x_arg, &x0_arg, &n_val, &leading)) {
            free(specs); assume_ctx_free(actx); return NULL;
        }
        /* ComplexInfinity, or DirectedInfinity in a non-real direction (the
         * real ones evaluate to +-Infinity): the finite-point machinery read
         * the point as a number (Exp[ComplexInfinity] -> Indeterminate
         * coefficients; 1/x came out as O[x]^3).  A rational function has
         * one Laurent expansion in 1/x valid in every direction, the one at
         * +Infinity, so that is the answer; anything else -- Exp's essential
         * singularity, a branch point whose phase depends on the direction --
         * stays unevaluated. */
        if (series_is_complex_infinity(x0_arg)) {
            Expr* out = NULL;
            if (series_rational_in(f, x_arg)) {
                Expr* inf = mk_symbol("Infinity");
                out = do_series_single(f, x_arg, inf, n_val, leading, actx);
                expr_free(inf);
            }
            free(specs);
            assume_ctx_free(actx);
            return out;
        }
        Expr* out = do_series_single(f, x_arg, x0_arg, n_val, leading, actx);
        free(specs);
        assume_ctx_free(actx);
        return out;
    }

    /* For multivariate: expand outermost (leftmost) first -- the natural
     * reading matches Mathematica: Series[f, spec_x, spec_y] means
     * expand in x first, getting coefs that are expressions in y, then
     * expand each coef in y. */
    Expr* x_arg; Expr* x0_arg; int64_t n_val; bool leading;
    if (!parse_series_spec(specs[0], &x_arg, &x0_arg, &n_val, &leading) ||
        series_is_complex_infinity(x0_arg)) {
        free(specs); assume_ctx_free(actx); return NULL;
    }
    Expr* outer = do_series_single(f, x_arg, x0_arg, n_val, leading, actx);
    if (!outer) { free(specs); assume_ctx_free(actx); return NULL; }

    /* outer is usually SeriesData[x, x0, {a0, a1, ...}, ...], but it may also
     * be free of x (Series[Exp[y], {x,0,2}, {y,0,2}]) or a SeriesData under
     * a prefactor (x^a SeriesData[x, ...] for x^a Exp[x+y]); each shape gets
     * the remaining specs applied (series_inner_specs), forwarding the
     * Assumptions option so the inner variables see it too. */
    Expr* out = series_inner_specs(outer, x_arg, specs + 1, spec_count - 1, assm);
    free(specs);
    assume_ctx_free(actx);
    return out;
}

/* SeriesCoefficient[f, {x, x0, k}] -- the coefficient of (x - x0)^k in the
 * power-series expansion of f about x = x0. Computed by expanding with Series
 * and extracting the k-th coefficient from the resulting SeriesData; this is
 * general (works for any head Series can expand) for a concrete integer index
 * and a finite expansion point. Composite results (a prefactor times a
 * SeriesData, e.g. the asymptotic expansions at Infinity) and non-integer
 * indices are left unevaluated. The symbolic-index general term (a Piecewise)
 * is not produced. */
/* Read an exponent that is an integer or a small Rational into num/den. */
static bool sd_exponent(const Expr* e, int64_t* num, int64_t* den) {
    if (e->type == EXPR_INTEGER) { *num = e->data.integer; *den = 1; return true; }
    if (has_symbol_head((Expr*)e, "Rational") && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_INTEGER &&
        e->data.function.args[1]->type == EXPR_INTEGER &&
        e->data.function.args[1]->data.integer > 0) {
        *num = e->data.function.args[0]->data.integer;
        *den = e->data.function.args[1]->data.integer;
        return true;
    }
    return false;
}

/* SeriesCoefficient[SeriesData[x, x0, {c...}, nmin, nmax, den], n]: the
 * coefficient of (x - x0)^n read straight out of an existing series.  n may be
 * a single exponent, or a List {n1, n2, ...} for a nested (multivariate)
 * series, consumed outermost variable first.  The coefficient is 0 below the
 * first term and for an exponent off the series' den-grid, and Indeterminate
 * at or past the O-term -- the series carries no information there.  Returns
 * a fresh value, or NULL to leave the call unevaluated. */
static Expr* sd_coefficient(const Expr* sd, const Expr* const* idx, size_t nidx) {
    if (nidx == 0) return expr_copy((Expr*)sd);
    if (!has_symbol_head((Expr*)sd, "SeriesData") || sd->data.function.arg_count != 6)
        return NULL;
    const Expr* coefs = sd->data.function.args[2];
    const Expr* nminE = sd->data.function.args[3];
    const Expr* nmaxE = sd->data.function.args[4];
    const Expr* denE  = sd->data.function.args[5];
    if (!has_symbol_head((Expr*)coefs, "List") || nminE->type != EXPR_INTEGER ||
        nmaxE->type != EXPR_INTEGER || denE->type != EXPR_INTEGER ||
        denE->data.integer <= 0)
        return NULL;
    int64_t pn, pd;
    if (!sd_exponent(idx[0], &pn, &pd)) return NULL;
    int64_t den = denE->data.integer;
    /* Grid position of x^(pn/pd) is pn*den/pd; off the grid -> no term. */
    if (pn > INT64_MAX / den || pn < INT64_MIN / den) return NULL;
    int64_t scaled = pn * den;
    if (scaled % pd != 0) return expr_new_integer(0);
    int64_t g = scaled / pd;
    if (g >= nmaxE->data.integer) return expr_new_symbol(SYM_Indeterminate);
    int64_t j = g - nminE->data.integer;
    if (j < 0 || (size_t)j >= coefs->data.function.arg_count)
        return expr_new_integer(0);
    const Expr* c = coefs->data.function.args[(size_t)j];
    if (nidx == 1) return expr_copy((Expr*)c);
    /* A further index into a coefficient free of the inner variable: only its
     * constant term is nonzero. */
    if (!has_symbol_head((Expr*)c, "SeriesData")) {
        for (size_t i = 1; i < nidx; i++) {
            int64_t a, b;
            if (!sd_exponent(idx[i], &a, &b)) return NULL;
            if (a != 0) return expr_new_integer(0);
        }
        return expr_copy((Expr*)c);
    }
    return sd_coefficient(c, idx + 1, nidx - 1);
}

/* Does e contain a SeriesCoefficient call (an inner level that declined)? */
static bool sc_contains_seriescoefficient(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (has_symbol_head((Expr*)e, "SeriesCoefficient")) return true;
    if (sc_contains_seriescoefficient(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (sc_contains_seriescoefficient(e->data.function.args[i])) return true;
    return false;
}

static bool sc_is_assumptions_rule(const Expr* e) {
    return has_symbol_head((Expr*)e, "Rule") && e->data.function.arg_count == 2 &&
           e->data.function.args[0]->type == EXPR_SYMBOL &&
           e->data.function.args[0]->data.symbol.name == SYM_Assumptions;
}

Expr* builtin_seriescoefficient(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;

    /* SeriesCoefficient[f, spec_1, ..., spec_k, Assumptions -> a].  The
     * option is the Assumptions of the underlying Series: the single-spec
     * call is evaluated with $Assumptions bound to it (the default of that
     * option), which every assumption reader of Series consults. */
    if (res->data.function.arg_count >= 3) {
        size_t argc = res->data.function.arg_count;
        Expr* assm = NULL;
        size_t nspec = 0;
        for (size_t i = 1; i < argc; i++) {
            Expr* sp = res->data.function.args[i];
            if (sc_is_assumptions_rule(sp)) { assm = sp->data.function.args[1]; continue; }
            if (!has_symbol_head(sp, "List") || sp->data.function.arg_count != 3) return NULL;
            nspec++;
        }
        if (nspec == 0) return NULL;
        if (nspec == 1) {
            Expr* spec = NULL;
            for (size_t i = 1; i < argc; i++)
                if (!sc_is_assumptions_rule(res->data.function.args[i]))
                    spec = res->data.function.args[i];
            Expr* inner = mk_fn2("SeriesCoefficient", expr_copy(res->data.function.args[0]),
                                 expr_copy(spec));
            Expr* bind = mk_fn2("Set", mk_symbol("$Assumptions"), expr_copy(assm));
            Expr* blk = mk_fn2("Block", mk_fn(mk_symbol("List"), &bind, 1), inner);
            Expr* r = eval_and_free(blk);
            if (eval_is_inflight_unwind(r)) return r;
            if (sc_contains_seriescoefficient(r)) { expr_free(r); return NULL; }
            return r;
        }
        /* SeriesCoefficient[f, {x, x0, m}, {y, y0, n}, ...]: the coefficient
         * of x^m in f, then of y^n in that, ... (audit SeriesCoefficient#1);
         * the first spec is taken first, as in Series.  Each level is
         * evaluated before the next one is built: a level that declines
         * leaves the whole call unevaluated, where nesting the calls had the
         * next level expand -- and differentiate -- the unevaluated inner
         * SeriesCoefficient as an unknown function. */
        Expr* cur = expr_copy(res->data.function.args[0]);
        for (size_t i = 1; i < argc; i++) {
            Expr* sp = res->data.function.args[i];
            if (sc_is_assumptions_rule(sp)) continue;
            Expr* call = assm
                ? expr_new_function(mk_symbol("SeriesCoefficient"),
                      (Expr*[]){ cur, expr_copy(sp),
                                 mk_fn2("Rule", mk_symbol("Assumptions"), expr_copy(assm)) }, 3)
                : mk_fn2("SeriesCoefficient", cur, expr_copy(sp));
            cur = eval_and_free(call);
            if (eval_is_inflight_unwind(cur)) return cur;
            if (sc_contains_seriescoefficient(cur)) { expr_free(cur); return NULL; }
        }
        return cur;
    }

    /* SeriesCoefficient[series, n] / [series, {n1, n2, ...}]: read the
     * coefficient out of an already-computed SeriesData.  The spec form
     * SeriesCoefficient[series, {x, x0, n}] in the series' own variable and
     * point reads it the same way; past the O-term the series carries no
     * information, and that call stays unevaluated. */
    {
        Expr* f0 = res->data.function.args[0];
        Expr* n0 = res->data.function.args[1];
        if (has_symbol_head(f0, "SeriesData") && f0->data.function.arg_count == 6) {
            if (has_symbol_head(n0, "List") && n0->data.function.arg_count == 3 &&
                expr_eq(n0->data.function.args[0], f0->data.function.args[0])) {
                if (!expr_eq(n0->data.function.args[1], f0->data.function.args[1]))
                    return NULL;
                Expr* r = sd_coefficient(f0, (const Expr* const*)&n0->data.function.args[2], 1);
                if (r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_Indeterminate) {
                    expr_free(r);
                    return NULL;
                }
                return r;
            }
            if (has_symbol_head(n0, "List") && n0->data.function.arg_count >= 1)
                return sd_coefficient(f0, (const Expr* const*)n0->data.function.args,
                                      n0->data.function.arg_count);
            if (!has_symbol_head(n0, "List"))
                return sd_coefficient(f0, (const Expr* const*)&n0, 1);
        }
    }
    {
        Expr* cv = series_with_compound_vars(res, builtin_seriescoefficient);
        if (cv) return cv;
    }

    /* Same variable check as Series (series_spec_vars_ok). It must come before
     * the symbolic-index special cases below, which match on the raw spec: with
     * `x = 5` in scope, {5, 0, n} would otherwise satisfy
     * `expr_eq(f->args[0], xv)` for ProductLog[5] and emit a general term. */
    if (!series_spec_vars_ok(res, 1, SERIES_IVAR_COEFF, "SeriesCoefficient"))
        return NULL;

    /* General term SeriesCoefficient[ProductLog[x], {x, 0, n}] with symbolic n:
     *   Piecewise[{{(-n)^(n-1)/n!, n >= 1}}, 0]. */
    {
        Expr* f0  = res->data.function.args[0];
        Expr* sp0 = res->data.function.args[1];
        if (has_symbol_head(f0, "ProductLog") && f0->data.function.arg_count == 1 &&
            sp0->type == EXPR_FUNCTION && has_symbol_head(sp0, "List") &&
            sp0->data.function.arg_count == 3) {
            Expr* xv  = sp0->data.function.args[0];
            Expr* x0v = sp0->data.function.args[1];
            Expr* nv  = sp0->data.function.args[2];
            if (expr_eq(f0->data.function.args[0], xv) &&
                is_lit_zero(x0v) && nv->type == EXPR_SYMBOL) {
                Expr* val = mk_times(
                    mk_power(mk_times(expr_new_integer(-1), expr_copy(nv)),
                             mk_plus(expr_new_integer(-1), expr_copy(nv))),
                    mk_power(mk_fn1("Factorial", expr_copy(nv)),
                             expr_new_integer(-1)));
                Expr* cond = mk_fn2("GreaterEqual", expr_copy(nv), expr_new_integer(1));
                Expr* pair = expr_new_function(mk_symbol("List"),
                                 (Expr*[]){ val, cond }, 2);
                Expr* pairs = expr_new_function(mk_symbol("List"),
                                  (Expr*[]){ pair }, 1);
                Expr* pw = expr_new_function(mk_symbol("Piecewise"),
                               (Expr*[]){ pairs, expr_new_integer(0) }, 2);
                return eval_and_free(pw);
            }
        }
    }

    /* General term SeriesCoefficient[FresnelC/FresnelS[x], {x, 0, n}], symbolic n:
     *   FresnelC: Piecewise[{{ (-1)^((n-1)/4) 2^(1-n) Pi^(n/2) /
     *                          (n Gamma[(1+n)/4] Gamma[(3+n)/4]), Mod[n-1,4]==0 && n>=1 }}, 0]
     *   FresnelS: same value with the (-1) exponent (n-3)/4 and Mod[n-3,4]==0 && n>=3. */
    {
        Expr* f0  = res->data.function.args[0];
        Expr* sp0 = res->data.function.args[1];
        int isC = has_symbol_head(f0, "FresnelC");
        int isS = has_symbol_head(f0, "FresnelS");
        if ((isC || isS) && f0->data.function.arg_count == 1 &&
            sp0->type == EXPR_FUNCTION && has_symbol_head(sp0, "List") &&
            sp0->data.function.arg_count == 3) {
            Expr* xv  = sp0->data.function.args[0];
            Expr* x0v = sp0->data.function.args[1];
            Expr* nv  = sp0->data.function.args[2];
            if (expr_eq(f0->data.function.args[0], xv) &&
                is_lit_zero(x0v) && nv->type == EXPR_SYMBOL) {
                int64_t off = isC ? 1 : 3;                 /* power class 4m+off */
                Expr* nmoff = mk_plus(expr_copy(nv), expr_new_integer(-off));  /* n-off */
                /* (-1)^((n-off)/4) */
                Expr* sign = mk_power(expr_new_integer(-1),
                                 mk_times(make_rational(1, 4), expr_copy(nmoff)));
                /* 2^(1-n) */
                Expr* pow2 = mk_power(expr_new_integer(2),
                                 mk_plus(expr_new_integer(1),
                                         mk_times(expr_new_integer(-1), expr_copy(nv))));
                /* Pi^(n/2) */
                Expr* pipow = mk_power(mk_symbol("Pi"),
                                 mk_times(make_rational(1, 2), expr_copy(nv)));
                /* n Gamma[(1+n)/4] Gamma[(3+n)/4] */
                Expr* gam1 = mk_fn1("Gamma", mk_times(make_rational(1, 4),
                                 mk_plus(expr_new_integer(1), expr_copy(nv))));
                Expr* gam2 = mk_fn1("Gamma", mk_times(make_rational(1, 4),
                                 mk_plus(expr_new_integer(3), expr_copy(nv))));
                Expr* denom = mk_times(expr_copy(nv), mk_times(gam1, gam2));
                Expr* val = mk_times(mk_times(sign, pow2),
                                 mk_times(pipow, mk_power(denom, expr_new_integer(-1))));
                /* Mod[n-off, 4] == 0 && n >= off */
                Expr* cond = mk_fn2("And",
                    mk_fn2("Equal",
                        mk_fn2("Mod", expr_copy(nmoff), expr_new_integer(4)),
                        expr_new_integer(0)),
                    mk_fn2("GreaterEqual", expr_copy(nv), expr_new_integer(off)));
                expr_free(nmoff);
                Expr* pair = expr_new_function(mk_symbol("List"),
                                 (Expr*[]){ val, cond }, 2);
                Expr* pairs = expr_new_function(mk_symbol("List"),
                                  (Expr*[]){ pair }, 1);
                Expr* pw = expr_new_function(mk_symbol("Piecewise"),
                               (Expr*[]){ pairs, expr_new_integer(0) }, 2);
                return eval_and_free(pw);
            }
        }
    }

    /* General term SeriesCoefficient[HermiteH[nu, x], {x, 0, m}], symbolic m:
     *   even m=2j:  2^nu Sqrt[Pi] Pochhammer[-nu/2, j]
     *                 / (Pochhammer[1/2, j] j! Gamma[(1-nu)/2])
     *   odd  m=2j+1: -2^(nu+1) Sqrt[Pi] Pochhammer[(1-nu)/2, j]
     *                 / (Pochhammer[3/2, j] j! Gamma[-nu/2])
     * with j = m/2 resp. (m-1)/2 and j! = Gamma[j+1], as a Piecewise on Mod[m,2]
     * (the x0=1 holonomic form in Mathematica's docs is not produced). */
    {
        Expr* f0  = res->data.function.args[0];
        Expr* sp0 = res->data.function.args[1];
        if (has_symbol_head(f0, "HermiteH") && f0->data.function.arg_count == 2 &&
            sp0->type == EXPR_FUNCTION && has_symbol_head(sp0, "List") &&
            sp0->data.function.arg_count == 3) {
            Expr* nu  = f0->data.function.args[0];
            Expr* xv  = sp0->data.function.args[0];
            Expr* x0v = sp0->data.function.args[1];
            Expr* mv  = sp0->data.function.args[2];
            if (expr_eq(f0->data.function.args[1], xv) &&
                is_lit_zero(x0v) && mv->type == EXPR_SYMBOL) {
                Expr* sqrtpi = mk_power(mk_symbol("Pi"), make_rational(1, 2));
                /* (1-nu)/2 helper builder is inlined twice below. */
                /* Even branch, j = m/2. */
                Expr* jE = mk_times(make_rational(1, 2), expr_copy(mv));
                Expr* evNum = mk_times(mk_power(expr_new_integer(2), expr_copy(nu)),
                    mk_times(expr_copy(sqrtpi),
                        expr_new_function(mk_symbol("Pochhammer"),
                            (Expr*[]){ mk_times(make_rational(-1, 2), expr_copy(nu)),
                                       expr_copy(jE) }, 2)));
                Expr* evDen = mk_times(
                    expr_new_function(mk_symbol("Pochhammer"),
                        (Expr*[]){ make_rational(1, 2), expr_copy(jE) }, 2),
                    mk_times(mk_fn1("Gamma", mk_plus(expr_copy(jE), expr_new_integer(1))),
                             mk_fn1("Gamma", mk_times(make_rational(1, 2),
                                 mk_plus(expr_new_integer(1),
                                     mk_times(expr_new_integer(-1), expr_copy(nu)))))));
                Expr* evVal = mk_times(evNum, mk_power(evDen, expr_new_integer(-1)));
                Expr* evCond = mk_fn2("Equal",
                    mk_fn2("Mod", expr_copy(mv), expr_new_integer(2)), expr_new_integer(0));
                expr_free(jE);
                /* Odd branch, j = (m-1)/2. */
                Expr* jO = mk_times(make_rational(1, 2),
                    mk_plus(expr_copy(mv), expr_new_integer(-1)));
                Expr* odNum = mk_times(
                    mk_times(expr_new_integer(-1),
                        mk_power(expr_new_integer(2),
                            mk_plus(expr_copy(nu), expr_new_integer(1)))),
                    mk_times(expr_copy(sqrtpi),
                        expr_new_function(mk_symbol("Pochhammer"),
                            (Expr*[]){ mk_times(make_rational(1, 2),
                                           mk_plus(expr_new_integer(1),
                                               mk_times(expr_new_integer(-1), expr_copy(nu)))),
                                       expr_copy(jO) }, 2)));
                Expr* odDen = mk_times(
                    expr_new_function(mk_symbol("Pochhammer"),
                        (Expr*[]){ make_rational(3, 2), expr_copy(jO) }, 2),
                    mk_times(mk_fn1("Gamma", mk_plus(expr_copy(jO), expr_new_integer(1))),
                             mk_fn1("Gamma", mk_times(make_rational(-1, 2), expr_copy(nu)))));
                Expr* odVal = mk_times(odNum, mk_power(odDen, expr_new_integer(-1)));
                Expr* odCond = mk_fn2("Equal",
                    mk_fn2("Mod", expr_copy(mv), expr_new_integer(2)), expr_new_integer(1));
                expr_free(jO);
                expr_free(sqrtpi);
                Expr* pairE = expr_new_function(mk_symbol("List"),
                                  (Expr*[]){ evVal, evCond }, 2);
                Expr* pairO = expr_new_function(mk_symbol("List"),
                                  (Expr*[]){ odVal, odCond }, 2);
                Expr* pairs = expr_new_function(mk_symbol("List"),
                                  (Expr*[]){ pairE, pairO }, 2);
                Expr* pw = expr_new_function(mk_symbol("Piecewise"),
                               (Expr*[]){ pairs, expr_new_integer(0) }, 2);
                return eval_and_free(pw);
            }
        }
    }

    if (internal_args_contain_inexact(res)) {
        return internal_rationalize_then_numericalize(res, builtin_seriescoefficient);
    }

    Expr* f    = res->data.function.args[0];
    Expr* spec = res->data.function.args[1];

    /* {x, x0, k}: k an integer, or a rational exponent of a Puiseux series
     * (SeriesCoefficient[Sqrt[x] + x, {x, 0, 1/2}] is 1).  The {x, x0} and
     * x -> x0 forms have no coefficient index. */
    if (!has_symbol_head(spec, "List") || spec->data.function.arg_count != 3) return NULL;
    Expr* x_arg  = spec->data.function.args[0];
    Expr* x0_arg = spec->data.function.args[1];
    int64_t kn, kd;
    {
        Expr* kE = eval_and_free(expr_copy(spec->data.function.args[2]));
        bool ok = sd_exponent(kE, &kn, &kd);
        expr_free(kE);
        if (!ok) return NULL;
    }
    /* At +Infinity the expansion is a series in 1/x, SeriesData[1/x, 0, ...];
     * k indexes the powers of 1/x, as at a finite point it indexes x - x0. */
    bool at_inf = x0_arg->type == EXPR_SYMBOL && x0_arg->data.symbol.name == SYM_Infinity;
    Expr* sd_var = at_inf ? mk_power(expr_copy(x_arg), expr_new_integer(-1)) : expr_copy(x_arg);

    /* Expand to an order that includes (x - x0)^k: ceil(k), at least 0. */
    int64_t order = kn <= 0 ? 0 : kn / kd + (kn % kd != 0);
    Expr* result = NULL;
    /* Re-expand until the coefficient is determined: Series reaches the order
     * it is asked for (see the widening loop in do_series_single_dense), so a
     * shortfall here is rare; each retry asks for more, and one whose O-term
     * did not move ends the loop (the call stays unevaluated). */
    int64_t prev_nmax_q = INT64_MIN;          /* O-term of the last try, x-units */
    for (;;) {
        Expr* call = mk_fn2("Series", expr_copy(f),
                            mk_fn(mk_symbol("List"),
                                  (Expr*[]){ expr_copy(x_arg), expr_copy(x0_arg),
                                             expr_new_integer(order) }, 3));
        Expr* s = eval_and_free(call);
        if (eval_is_inflight_unwind(s)) { expr_free(sd_var); return s; }
        bool retry = false;
        if (has_symbol_head(s, "SeriesData") && s->data.function.arg_count == 6 &&
            expr_eq(s->data.function.args[0], sd_var) &&
            (!at_inf || is_lit_zero(s->data.function.args[1]))) {
            Expr* coefs = s->data.function.args[2];
            Expr* nminE = s->data.function.args[3];
            Expr* nmaxE = s->data.function.args[4];
            Expr* denE  = s->data.function.args[5];
            if (has_symbol_head(coefs, "List") && nminE->type == EXPR_INTEGER &&
                nmaxE->type == EXPR_INTEGER && denE->type == EXPR_INTEGER &&
                denE->data.integer > 0) {
                int64_t nmin = nminE->data.integer, nmax = nmaxE->data.integer;
                int64_t den = denE->data.integer, scaled, g;
                /* Grid position of x^(kn/kd) is kn*den/kd (checked: an index
                 * near the int64 range used to wrap onto the grid). */
                if (ci_mul_i64(kn, den, &scaled)) {
                    if (kn < 0) result = expr_new_integer(0);   /* far below nmin */
                } else if (scaled % kd != 0) {
                    result = expr_new_integer(0);              /* off the grid */
                } else if ((g = scaled / kd) < nmin) {
                    result = expr_new_integer(0);
                } else if (g < nmax) {
                    size_t j = (size_t)(g - nmin);
                    result = j < coefs->data.function.arg_count
                                 ? expr_copy(coefs->data.function.args[j])
                                 : expr_new_integer(0);
                } else {
                    /* At or past the O-term the series says nothing about the
                     * coefficient -- it is not 0.  Expand further: by the
                     * measured shortfall, plus one. */
                    int64_t more = (g - nmax) / den + 2, next;
                    int64_t nq = nmax / den;
                    if (nq > prev_nmax_q && !ci_add_i64(order, more, &next)) {
                        prev_nmax_q = nq;
                        order = next;
                        retry = true;
                    }
                }
            }
        } else if (expr_free_of(s, x_arg)) {
            /* Series collapsed to something free of x (e.g. a constant). */
            result = (kn == 0) ? expr_copy(s) : expr_new_integer(0);
        }
        /* Otherwise (composite prefactor * SeriesData, unevaluated Series)
         * leave unevaluated. */
        expr_free(s);
        if (!retry) break;
    }
    expr_free(sd_var);
    return result;
}

/* ----------------------------------------------------------------------------
 * Initialization
 * -------------------------------------------------------------------------- */

void series_init(void) {
    /* restored on a TimeConstrained timeout unwind (a deadline check can fire
     * inside the expander that g_apply_unary_depth guards) */
    tc_register_unwind_counter(&g_apply_unary_depth);
    tc_register_unwind_counter(&g_split_powers_depth);
    symtab_add_builtin("SeriesData", builtin_seriesdata);
    symtab_get_def("SeriesData")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("O", builtin_O);
    symtab_get_def("O")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("O",
        "O[x]^n\n\trepresents a term of order x^n, the truncation of a power series about x = 0.\n"
        "O[x, x0]^n\n\trepresents a term of order (x - x0)^n.\n"
        "O[x] is SeriesData[x, 0, {}, 1, 1, 1]: added to an expression it makes a series "
        "(x + Sin[x] + O[x]^4).");
    symtab_add_builtin("ComposeSeries", builtin_composeseries);
    symtab_get_def("ComposeSeries")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ComposeSeries",
        "ComposeSeries[s1, s2, ...]\n\tcomposes the power series s1, s2, ...: the variable of "
        "s1 is replaced by s2, whose variable is replaced by s3, and so on. Each inner series "
        "must vanish at, or tend to, the expansion point of the one it is substituted into.");
    symtab_add_builtin("Series", builtin_series);

    /* Series and SeriesCoefficient do NOT hold their arguments in Mathematica --
     * Attributes[Series] is {Protected} -- and neither do Mathilda's Limit, D or
     * NSeries. Holding bought nothing here (do_series_single evaluates f and x0
     * itself) and cost real bugs: a named spec was dead (`s = {x, 0, 3};
     * Series[Exp[x], s]` froze), `Sequence @@` did not splice, and the
     * list-threading test read the head of the UNEVALUATED first argument, so a
     * named list gave a different answer from the literal one. Evaluated
     * arguments also resolve a spec variable that names another symbol (the
     * `w = Unique["w"]` case) for free. The variable is type-checked instead, by
     * series_spec_vars_ok. */
    symtab_get_def("Series")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Normal", builtin_normal);
    symtab_get_def("Normal")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("SeriesCoefficient", builtin_seriescoefficient);
    symtab_get_def("SeriesCoefficient")->attributes |= ATTR_PROTECTED;
}
